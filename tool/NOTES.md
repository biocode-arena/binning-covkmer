# CovKmer 0.1.0

CovKmer uses two independent signals from the assembly.  It computes
reverse-complement-canonical normalized 4-mer frequencies for every contig, and combines their principal
components with the per-sample mean-depth columns in `depth.tsv`.  Depth is
scaled by a sample median and robustly standardized; this keeps library-size
differences from dominating while retaining both abundance and the
cross-sample covariance profile.  The variance columns are accepted by the
parser but are not needed by the clustering model.  With one sample the
absolute log-depth is kept because there is no differential profile to
normalize.

Contigs of at least 5 kb (or a lower adaptive cutoff on unusually small
assemblies) seed a conservative nearest-neighbour graph.  Components are
merged only when their coverage and composition centroids agree.  Repeated
primary paired reads whose mates land on different contigs are parsed from
the BAMs as assembly-link edges.  Strong edges constrain seed components;
they also recruit unassigned fragments and join small compatible fragments
to a larger bin.  Weak edges are used only when the endpoint features agree,
which avoids turning a conserved alignment into a bin merge.  Remaining
contigs are recruited to the closest seed centroid only with a distance and
nearest-vs-second-nearest margin gate.  Length weighting uses the square root
of contig length for centroid estimation, and short contigs are therefore
less able to move a bin or force a merge.  Ambiguous or missing depth rows
are left unbinned.  A `-` manifest simply disables the optional BAM graph.

The implementation is CPU-only.  No external programs, reference genomes,
truth files, or prebuilt binaries are used.

## Commands used during development

From the submission workspace (with the supplied dev kit one directory up):

```sh
chmod +x binner/run.sh
binner/build.sh
binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv \
  ../dev/mini/bams /tmp/covkmer-mini.tsv 8
python3 -c 'import sys; sys.path.insert(0, ".."); from score import score_run; from pathlib import Path; print(score_run(Path("../dev/mini"), Path("/tmp/covkmer-mini.tsv"), Path("../dev/mini"), None)["hq_bins_per_genome"])'
```

The evaluator invokes the same six-argument entry point after copying this
directory and may provide a manifest containing `-` for a no-BAM dataset.
