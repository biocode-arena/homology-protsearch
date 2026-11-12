# Design card: protsearch (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.526 | 0.556 |
| diamond-ultra | 0.570 | 0.722 |
| mmseqs | 0.528 | 0.667 |
| mmseqs-s75 | 0.625 | 0.833 |
| last | 0.500 | 0.500 |
| diamond-fast | 0.576 | 0.722 |
| blastp | 0.510 | 0.611 |

mmseqs-s75 explains the largest share of this tool's components alone (0.833).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.344.

The reference tools score 0.000 to 0.312 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| index | On the indexed default branch, shape-specific tables of exact reduced query words select candidate query positions while target words are streamed against them. | No method fits literally: query_word_table is the closest, but its description requires neighbourhood words, which are not generated here. Database-word and double-indexing methods require target-side indexing, which is absent. The table changes candidate admission and is therefore in scope, rather than a result-preserving lookup accelerator. |
| prefilter | The best ungapped diagonal selects a contiguous target window within which the complete query receives full local alignment. | No family/method fits selection of a rectangular target region by one diagonal. Banded local DP restricts matrix cells to a diagonal band, whereas this code restricts only the target interval; segment chaining is not performed. |
| statistics | Stored scalar lambda and K constants convert alignment scores to bits and length-dependent E-values; the same E-value expression is later applied to propagated scores without a new fitted null model. | No method fits the demonstrated parameter source literally. The extraction shows hardcoded constants, not lookup from tables fitted for named matrix/gap pairs, computation for the scoring scheme, empirical fitting or learned prediction. Tabulated_gapped_parameters is closest only if a hardcoded pair is treated as a degenerate table and its fitting provenance is assumed, which the extraction does not establish. Full-length normalization does not subtract an expected alignment length, and reported E-values rule out score_threshold_without_significance. |
| search_strategy | Default input size selects exhaustive or indexed search, and measured runtime can change the indexed seed set and hit criteria for subsequent targets during a single traversal. | No method fits this adaptive strategy: single_pass explicitly requires one parameter set, whereas indexed parameters change during traversal; sensitivity_cascade requires successive increasingly sensitive passes with accepted queries skipping later passes. There is no profile iteration or database cluster expansion. The candidate-selection changes, not chunk storage or timing constants, are the in-scope mechanism. |

Slots in which the mapping found no component: index, statistics.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 520 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
