# Design card: covkmer (binning-v2)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty.

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| MetaBAT2 | 0.245 | 0.214 |
| VAMB | 0.273 | 0.214 |
| SemiBin2 | 0.231 | 0.214 |
| QuickBin | 0.225 | 0.286 |
| CONCOCT | 0.400 | 0.286 |

QuickBin and CONCOCT explain the largest share of this tool's components alone (0.286).

## Outside the library

RUS is 0.286: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.250; counting it as unexplained gives 0.375.

The reference tools score 0.429 to 0.714 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: MetaBAT2 0.429, VAMB 0.625, SemiBin2 0.438, QuickBin 0.714, CONCOCT 0.500. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.143, related_in_field 0.143, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| auxiliary_evidence | `auxiliary_evidence/read_pair_links/hard_link_grouping/unlisted` | published_in_field | Binnacle (Muralidharan et al. 2021) builds scaffolds from paired-end links and bins the scaffolds as units. | binner.py:238-245; binner.py:246-248; binner.py:267-267; binner.py:243-243; binner.py:247-248; binner.py:348-355 |
| distance | `distance/heuristic_distance/weighted_feature_distance/hand_weighted` | related_in_field | MetaBAT 2 (Kang et al. 2019) joins a tetranucleotide score and an abundance score in a weighted geometric mean with a weight set by the number of samples; the ontology method is a sum with hand-set weights. | binner.py:222-222; binner.py:539-544; binner.py:469-469; binner.py:470-470; binner.py:465-465 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| clustering_core | Seed groups are the connected components (union-find) of the anchor graph made of link unions and kNN edges; the number of groups is not preset. | no family/method fits |

Slots in which the mapping found no component: clustering_core.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: claude-opus-5-5, prompt version extraction_v1, 153 anchors checked against the source.
- Mapper: claude-opus-5-5, prompt version mapping_v1.
- Ontology: ontology_v2.yaml, version 2, sha256 5a37c13c698f.
- Reference library: binning_sota_v2 (MetaBAT2, VAMB, SemiBin2, QuickBin, CONCOCT).
- Prior-art file: prior_art_v2.yaml, version 2, status draft.
