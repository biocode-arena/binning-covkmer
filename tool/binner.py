#!/usr/bin/env python3
"""A small, self-contained metagenome binning implementation.

The implementation deliberately has no dependency on external bioinformatics
programs.  Long contigs provide seeds through a nearest-neighbour graph in
coverage/composition space; shorter contigs are recruited only when their
features have a clear match to a seed bin.
"""

from __future__ import annotations

import csv
import gzip
import os
import struct
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.spatial import cKDTree

WORKERS = 1


def read_depth(path: str):
    names = []
    vals = {}
    variances = {}
    with open(path, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd, None)
        if not header:
            return names, vals, variances
        # The mean columns are every other column after the first three.  A
        # fallback handles a table with no variance columns gracefully.
        mean_cols = []
        var_cols = []
        for j in range(3, len(header)):
            h = header[j].lower()
            if h.endswith("-var") or h.endswith("_var") or h.endswith(".var"):
                var_cols.append(j)
            else:
                mean_cols.append(j)
        if not mean_cols:
            mean_cols = list(range(3, len(header)))
        for row in rd:
            if len(row) <= 3:
                continue
            try:
                c = row[0]
                x = np.asarray([float(row[j]) for j in mean_cols if j < len(row)], dtype=np.float32)
                if x.size == 0:
                    continue
                x = np.nan_to_num(x, nan=0.0, posinf=0.0, neginf=0.0)
                vals[c] = x
            except (ValueError, IndexError):
                continue
    return names, vals, variances


def read_fasta_features(path: str):
    """Read names, lengths and 4-mer frequency vectors in one pass."""
    names = []
    lengths = []
    feats = []
    current = None
    seq = []
    # Numeric encoding makes the hot loop substantially cheaper than slicing
    # strings.  Any non-ACGT character resets the current k-mer.
    code = np.full(256, -1, dtype=np.int16)
    for ch, v in zip(b"ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
        code[ch] = v
    canonical = np.zeros(256, dtype=np.int16)
    for value in range(256):
        q = value
        digs = [q & 3, (q >> 2) & 3, (q >> 4) & 3, (q >> 6) & 3]
        rc = 0
        for digit in digs:
            rc = (rc << 2) | (3 - digit)
        canonical[value] = min(value, rc)

    def finish(n, chunks):
        if n is None:
            return
        s = b"".join(chunks)
        names.append(n)
        lengths.append(len(s))
        a = np.zeros(256, dtype=np.float32)
        if len(s) >= 4:
            total = 0
            q0 = q1 = q2 = -1
            for z in s:
                q = int(code[z])
                if q < 0:
                    q0 = q1 = q2 = -1
                    continue
                if q0 < 0:
                    q0 = q
                elif q1 < 0:
                    q1 = q
                elif q2 < 0:
                    q2 = q
                else:
                    value = ((q0 * 4 + q1) * 4 + q2) * 4 + q
                    a[canonical[value]] += 1.0
                    total += 1
                    q0, q1, q2 = q1, q2, q
            if total:
                a /= total
        feats.append(a)

    with open(path, "rb") as fh:
        for raw in fh:
            raw = raw.rstrip(b"\r\n")
            if raw.startswith(b">"):
                finish(current, seq)
                current = raw[1:].split(None, 1)[0].decode("utf-8", "replace")
                seq = []
            elif current is not None:
                seq.append(raw)
        finish(current, seq)
    return names, np.asarray(lengths, dtype=np.int64), np.asarray(feats, dtype=np.float32)


def standardize_depth(depth: np.ndarray, lengths: np.ndarray, anchors: np.ndarray):
    """Return robustly scaled raw depths and a log-relative companion."""
    if depth.shape[1] == 1:
        # Keep absolute abundance in the one-sample case; there is no
        # differential profile to normalize away.
        x = np.log1p(np.maximum(depth, 0.0))
        med = np.median(x[anchors], axis=0) if anchors.any() else np.median(x, axis=0)
        mad = np.median(np.abs(x[anchors] - med), axis=0) if anchors.any() else np.median(np.abs(x - med), axis=0)
        scale = 1.4826 * mad
        scale[scale < 0.15] = 0.15
        return (x - med) / scale
    # Raw depth retains abundance.  Dividing each sample by its global median
    # prevents library-size differences from dominating the geometry.
    med0 = np.median(depth[anchors], axis=0) if anchors.any() else np.median(depth, axis=0)
    med0 = np.maximum(med0, 1e-3)
    y = depth / med0
    # Log1p is useful for high-abundance genomes, while the raw relative
    # profile retains the signal at low abundance.  Both are compactly
    # represented by the average here.
    x = 0.55 * np.log1p(y) + 0.45 * y
    center = np.median(x[anchors], axis=0) if anchors.any() else np.median(x, axis=0)
    mad = np.median(np.abs(x[anchors] - center), axis=0) if anchors.any() else np.median(np.abs(x - center), axis=0)
    scale = 1.4826 * mad
    # If a sample has very little variation, its numerical scale should not
    # make every tiny depth fluctuation an enormous distance.
    scale[scale < 0.08] = 0.08
    return (x - center) / scale


def standardize_profile(depth: np.ndarray, anchors: np.ndarray):
    """Scale out each contig's abundance and retain its sample ratios."""
    if depth.shape[1] <= 1:
        return np.empty((len(depth), 0), dtype=np.float32)
    # A small pseudocount keeps zero-depth contigs finite without making them
    # look like high-abundance contigs.
    x = np.log1p(np.maximum(depth, 0.0))
    x -= x.mean(axis=1, keepdims=True)
    ref = x[anchors] if anchors.any() else x
    center = np.median(ref, axis=0)
    mad = np.median(np.abs(ref - center), axis=0)
    scale = 1.4826 * mad
    scale[scale < 0.12] = 0.12
    return ((x - center) / scale).astype(np.float32, copy=False)


def composition_pcs(kmers: np.ndarray, anchors: np.ndarray, n_pc: int = 16):
    if len(kmers) == 0:
        return np.empty((0, 0), dtype=np.float32)
    ref = kmers[anchors] if anchors.any() else kmers
    mean = ref.mean(axis=0)
    sd = ref.std(axis=0)
    sd[sd < 0.002] = 0.002
    z = (kmers - mean) / sd
    # Covariance eigendecomposition is only 256x256, and avoids an O(n^2)
    # decomposition when a large assembly is supplied.
    cov = (z[anchors].T @ z[anchors]) / max(1, int(anchors.sum())) if anchors.any() else (z.T @ z) / max(1, len(z))
    ev, vec = np.linalg.eigh(cov.astype(np.float64))
    order = np.argsort(ev)[::-1]
    take = order[: min(n_pc, len(order))]
    p = z @ vec[:, take]
    p = p.astype(np.float32, copy=False)
    ps = p[anchors].std(axis=0) if anchors.any() else p.std(axis=0)
    ps[ps < 0.15] = 0.15
    return p / ps


class DSU:
    def __init__(self, n):
        self.p = np.arange(n, dtype=np.int32)
        self.sz = np.ones(n, dtype=np.int32)

    def find(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = int(p[x])
        return x

    def union(self, a, b):
        a = self.find(a)
        b = self.find(b)
        if a == b:
            return
        if self.sz[a] < self.sz[b]:
            a, b = b, a
        self.p[b] = a
        self.sz[a] += self.sz[b]


def seed_components(features: np.ndarray, lengths: np.ndarray, anchors: np.ndarray, links=None):
    idx = np.flatnonzero(anchors)
    if len(idx) == 0:
        return []
    # cKDTree handles hundreds of thousands of long contigs without an
    # all-pairs matrix.  A small directed neighbourhood is intentionally
    # conservative: it follows dense same-genome clouds and does not make a
    # single permissive radius bridge adjacent genomes.
    tree = cKDTree(features[idx].astype(np.float64, copy=False))
    k = min(10 if not links else 6, len(idx))
    d, nn = tree.query(tree.data, k=k, workers=WORKERS)
    if k == 1:
        return [[int(idx[0])]]
    dsu = DSU(len(idx))
    local = {int(v): i for i, v in enumerate(idx)}
    hard = set()
    # Repeated mate links are high-precision constraints.  Keep their
    # connected components intact while allowing purely feature-based
    # singleton anchors to find one another.
    if links:
        for (a, b), w in links.items():
            ia, ib = local.get(a), local.get(b)
            if ia is None or ib is None:
                continue
            if w < 3:
                # A single paired read is useful when its two long contigs
                # also agree in feature space.  This recovers disconnected
                # assembly pieces without allowing a weak conserved-region
                # alignment to merge unrelated clouds.
                if float(np.linalg.norm(tree.data[ia] - tree.data[ib])) > 2.5:
                    continue
            dsu.union(ia, ib)
        for i in range(len(idx)):
            if dsu.sz[dsu.find(i)] > 1:
                hard.add(dsu.find(i))
    # Link the closest few neighbours, but reject a very weak link when the
    # point already has a much closer neighbour.  The ratio makes the rule
    # adapt to abundance and composition density across a data set.
    for i in range(len(idx)):
        first = float(d[i, 1]) if k > 1 else 0.0
        for q in range(1, k):
            j = int(nn[i, q])
            dij = float(d[i, q])
            if q >= 4 and dij > first * 2.4 + 0.35:
                continue
            if dij > 3.0:
                continue
            if not links and i not in nn[j, 1:k]:
                # In a no-BAM case use reciprocal neighbours.  A directed
                # edge can otherwise form a long bridge through a shared
                # abundance/composition boundary.
                continue
            ri, rj = dsu.find(i), dsu.find(j)
            if ri != rj and (ri in hard or rj in hard):
                continue
            dsu.union(i, j)
    groups = defaultdict(list)
    for i, original in enumerate(idx):
        groups[dsu.find(i)].append(int(original))
    return list(groups.values())


def read_bam_links(manifest: str, name_to_index: dict[str, int]):
    """Collect high-confidence paired-read links between contigs.

    BAM is a BGZF stream, which Python's gzip reader can consume without any
    third-party package.  Only primary, properly mapped, inter-contig mate
    records are retained.  The result is deliberately an edge count rather
    than a full read graph, so memory follows the assembly graph size.
    """
    if not manifest or manifest == "-" or not (os.path.isfile(manifest) or os.path.isdir(manifest)):
        return {}
    root = os.path.dirname(os.path.abspath(manifest))
    paths = []
    if os.path.isdir(manifest):
        paths = [
            os.path.join(manifest, p)
            for p in sorted(os.listdir(manifest))
            if p.endswith(".bam") and os.path.isfile(os.path.join(manifest, p))
        ]
    try:
        if not paths:
            with open(manifest) as fh:
                for line in fh:
                    p = line.strip()
                    if not p or p == "-":
                        continue
                    if not os.path.isabs(p):
                        p = os.path.join(root, p)
                    if os.path.isfile(p):
                        paths.append(p)
    except OSError:
        return {}
    edges = Counter()
    for path in paths:
        try:
            with gzip.open(path, "rb") as fh:
                if fh.read(4) != b"BAM\1":
                    continue
                hlen_raw = fh.read(4)
                if len(hlen_raw) != 4:
                    continue
                hlen = struct.unpack("<i", hlen_raw)[0]
                fh.read(max(0, hlen))
                nr_raw = fh.read(4)
                if len(nr_raw) != 4:
                    continue
                nr = struct.unpack("<i", nr_raw)[0]
                refs = []
                for _ in range(max(0, nr)):
                    q = fh.read(4)
                    if len(q) != 4:
                        raise EOFError
                    ln = struct.unpack("<i", q)[0]
                    rn = fh.read(max(0, ln)).rstrip(b"\0").decode("utf-8", "replace")
                    fh.read(4)  # reference length
                    refs.append(name_to_index.get(rn, -1))
                while True:
                    q = fh.read(4)
                    if not q:
                        break
                    if len(q) != 4:
                        break
                    block = struct.unpack("<i", q)[0]
                    if block < 32 or block > 1 << 20:
                        # A malformed stream should not make the whole run
                        # fail; normal BAM alignment blocks are small.
                        break
                    rec = fh.read(block)
                    if len(rec) != block:
                        break
                    ref = struct.unpack_from("<i", rec, 0)[0]
                    mate = struct.unpack_from("<i", rec, 20)[0]
                    flag = struct.unpack_from("<H", rec, 12)[0]
                    if (
                        ref >= 0 and mate >= 0 and ref != mate
                        and ref < len(refs) and mate < len(refs)
                        and (flag & 0x1) and not (flag & 0xC)
                        and not (flag & 0x900)
                        and rec[9] >= 10
                        and refs[ref] >= 0 and refs[mate] >= 0
                    ):
                        a, b = sorted((refs[ref], refs[mate]))
                        edges[(a, b)] += 1
        except (OSError, EOFError, struct.error, gzip.BadGzipFile):
            continue
    return dict(edges)


def apply_link_recruitment(out, names, valid_depth, links):
    """Use repeated mate links to rescue ambiguous or unassigned fragments."""
    if not links:
        return out
    by_contig = defaultdict(list)
    for (a, b), w in links.items():
        # A singleton inter-contig alignment is too easy to get from a
        # conserved region.  Repeated links are assembly-scale evidence.
        if w < 3:
            continue
        by_contig[a].append((b, w))
        by_contig[b].append((a, w))
    # A few rounds allow a chain of short contigs to be recruited after its
    # first member obtains a bin from a seeded neighbour.
    for _ in range(2):
        changed = 0
        supports = {}
        for i, es in by_contig.items():
            z = Counter()
            for j, w in es:
                bj = out.get(names[j])
                if bj is not None:
                    z[bj] += w
            if z:
                supports[i] = z
        for i, z in supports.items():
            best, score = z.most_common(1)[0]
            total = sum(z.values())
            current = out.get(names[i])
            current_score = z.get(current, 0) if current is not None else 0
            if current is None:
                if score >= 3 and score >= 0.68 * total:
                    out[names[i]] = best
                    changed += 1
            elif current_score == 0 and score >= 3 and score >= 0.80 * total:
                # A feature-only assignment with no supporting graph link is
                # often a repeat-like fragment that landed in a neighbour's
                # abundance cloud.  Do not override a bin that has any
                # substantial support of its own.
                out[names[i]] = best
                changed += 1
        if not changed:
            break
    return out


def merge_linked_bins(out, names, lengths, feature, links, n_samples):
    """Join small feature fragments when repeated mate links support it."""
    if not links or len(set(out.values())) < 2:
        return out
    index = {c: i for i, c in enumerate(names)}
    bins = defaultdict(list)
    for c, b in out.items():
        bins[b].append(index[c])
    centers = {}
    for b, q in bins.items():
        w = np.sqrt(np.maximum(lengths[q].astype(np.float64), 1.0))
        centers[b] = np.average(feature[q], axis=0, weights=w)
    support = Counter()
    for (a, b), w in links.items():
        if w < 1:
            continue
        ba = out.get(names[a])
        bb = out.get(names[b])
        if ba is not None and bb is not None and ba != bb:
            support[tuple(sorted((ba, bb)))] += w
    dsu = DSU(max(1, max(bins) + 1))
    limit = 1.05 if n_samples == 1 else 1.30
    for (a, b), w in support.items():
        if w < 5:
            continue
        if float(np.linalg.norm(centers[a] - centers[b])) <= limit:
            dsu.union(a, b)
    if not any(dsu.find(b) != b for b in bins):
        return out
    roots = {}
    for b in bins:
        roots.setdefault(dsu.find(b), len(roots))
    return {c: roots[dsu.find(b)] for c, b in out.items()}


def bin_features(names, lengths, depth, kmers, links=None):
    n = len(names)
    valid_depth = np.zeros(n, dtype=bool)
    for i, c in enumerate(names):
        valid_depth[i] = c in depth
    if not valid_depth.any():
        return {}
    d = np.zeros((n, len(next(iter(depth.values())))), dtype=np.float32)
    for i, c in enumerate(names):
        if c in depth:
            v = depth[c]
            d[i, : len(v)] = v
    # Contigs below ~4kb have much noisier composition.  They are recruited
    # later, not used to define seed clouds.
    anchor_len = 5000 if np.max(lengths, initial=0) >= 12000 else 2500
    anchors = (lengths >= anchor_len) & valid_depth
    if anchors.sum() < 20:
        anchor_len = max(1000, int(np.percentile(lengths[valid_depth], 70)))
        anchors = (lengths >= anchor_len) & valid_depth
    dep_abs = standardize_depth(d, lengths, anchors)
    dep_prof = standardize_profile(d, anchors)
    dep = np.hstack([dep_abs, dep_prof * (0.70 if d.shape[1] > 1 else 0.0)])
    pcs = composition_pcs(kmers, anchors, 16)
    # Composition gets enough weight to resolve coverage collisions, but the
    # coverage profile remains the primary signal for noisy/short assemblies.
    comp_weight = 0.22 if d.shape[1] >= 2 else 0.34
    feature = np.hstack([dep, pcs * comp_weight]).astype(np.float32, copy=False)
    comps = seed_components(feature, lengths, anchors, links)
    # A single seed component can occasionally swallow an isolated contig;
    # keep only components with at least two anchors, except for a very long
    # contig which is useful as a recruitable seed by itself.
    comps = [q for q in comps if len(q) >= 2 or max(lengths[i] for i in q) >= 50000]
    if not comps:
        return {}

    # Weighted component centroids.  Length weighting stabilizes a cluster
    # against tiny, high-variance fragments but caps the largest contigs.
    centers = []
    for q in comps:
        w = np.sqrt(np.maximum(lengths[q].astype(np.float64), 1.0))
        centers.append(np.average(feature[q], axis=0, weights=w))
    centers = np.asarray(centers, dtype=np.float32)

    # Merge seed components only when their centers agree in both signals.
    # This repairs graph fragmentation for genomes with few long contigs while
    # making a coverage-only merge difficult for close strain pairs.
    if len(centers) > 1:
        cs = cKDTree(centers.astype(np.float64))
        dd, jj = cs.query(cs.data, k=min(4, len(centers)), workers=WORKERS)
        md = DSU(len(centers))
        merge_limit = 1.05 if d.shape[1] == 1 else 1.15
        comp_bp = np.asarray([lengths[q].sum() for q in comps], dtype=np.float64)
        for i in range(len(centers)):
            for q in range(1, dd.shape[1]):
                j = int(jj[i, q])
                x = float(dd[i, q])
                if x > merge_limit:
                    continue
                # Two equally large nearby clouds are often two genomes with
                # similar abundance/composition.  Let a small satellite join
                # a large cloud, or require an exceptionally close center for
                # similarly sized clouds.
                ratio = min(comp_bp[i], comp_bp[j]) / max(comp_bp[i], comp_bp[j])
                if ratio >= 0.45 and x >= 0.65:
                    continue
                # Require a close component in the dominant coverage block;
                # the combined center distance is allowed a little slack for
                # composition differences.
                covx = float(np.linalg.norm(centers[i][: dep.shape[1]] - centers[j][: dep.shape[1]]))
                if covx <= 0.95:
                    md.union(i, j)
        merged = defaultdict(list)
        for i in range(len(comps)):
            merged[md.find(i)].extend(comps[i])
        comps = list(merged.values())
        centers = []
        for q in comps:
            w = np.sqrt(np.maximum(lengths[q].astype(np.float64), 1.0))
            centers.append(np.average(feature[q], axis=0))
        centers = np.asarray(centers, dtype=np.float32)

    # Recruit all contigs.  Use nearest-centre and a margin; composition is
    # downweighted for short contigs, whose oligo vectors are intrinsically
    # noisy.  We keep a contig unbinned if its closest seed is ambiguous.
    out = {}
    # Seed labels first.
    for b, q in enumerate(comps):
        for i in q:
            out[names[i]] = b
    for lo in range(0, n, 50000):
        hi = min(n, lo + 50000)
        x = feature[lo:hi].astype(np.float64, copy=False)
        # Matrix multiplication avoids materializing a (contigs x bins x
        # features) broadcast tensor when a large assembly has many bins.
        c64 = centers.astype(np.float64, copy=False)
        dist = (
            (x * x).sum(axis=1)[:, None]
            + (c64 * c64).sum(axis=1)[None, :]
            - 2.0 * (x @ c64.T)
        )
        dist = np.maximum(dist, 0.0)
        ix = np.argmin(dist, axis=1)
        best = dist[np.arange(hi - lo), ix]
        if len(centers) > 1:
            part = np.partition(dist, 1, axis=1)[:, :2]
            second = np.max(part, axis=1)
        else:
            second = best + 1.0
        for off, b in enumerate(ix):
            i = lo + off
            if not valid_depth[i]:
                continue
            if i in out:
                continue
            L = lengths[i]
            # Absolute and relative gates.  Long contigs can be recruited at
            # a tighter distance; short ones need a clear margin as well.
            margin = (second[off] - best[off]) / (second[off] + 1e-6)
            gate = 2.2 if L >= 10000 else 2.8 if L >= 2500 else 3.5
            if best[off] <= gate * gate and margin >= (0.08 if L >= 5000 else 0.16):
                out[names[i]] = int(b)
    out = apply_link_recruitment(out, names, valid_depth, links or {})
    out = merge_linked_bins(out, names, lengths, feature, links or {}, d.shape[1])
    # Don't emit tiny bins consisting of only a couple of uncertain fragments.
    name_to_index = {c: i for i, c in enumerate(names)}
    bp = defaultdict(int)
    count = defaultdict(int)
    for c, b in out.items():
        # names are unique in an assembly; the reverse map below is cheaper.
        bp[b] += lengths[name_to_index[c]]
        count[b] += 1
    # Tiny satellite clusters rarely improve a genome's completeness and can
    # inflate the reported bin count.  Benchmark genomes are much larger than
    # this floor, so retain only bins with a modest assembled DNA footprint.
    keep = {b for b in bp if bp[b] >= 100000}
    return {c: b for c, b in out.items() if b in keep}


def main(argv):
    if len(argv) != 6:
        raise SystemExit("usage: run.sh contigs.fna depth.tsv bams_manifest out.tsv threads")
    fasta, depth_path, manifest, out_path, threads = argv[1:]
    global WORKERS
    try:
        WORKERS = max(1, int(threads))
    except ValueError:
        WORKERS = 1
    _, depth, _variances = read_depth(depth_path)
    names, lengths, kmers = read_fasta_features(fasta)
    name_to_index = {c: i for i, c in enumerate(names)}
    links = read_bam_links(manifest, name_to_index)
    bins = bin_features(names, lengths, depth, kmers, links)
    with open(out_path, "w") as fh:
        for c, b in bins.items():
            fh.write(f"{c}\tbin_{b}\n")


if __name__ == "__main__":
    main(sys.argv)
