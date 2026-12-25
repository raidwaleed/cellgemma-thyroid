# What the thyroid comparison adds

**25 December 2026 · Exploratory interpretation of archived predictions**

The candidate finding is an association between a prediction’s overlap with other thyroid lines’ abundant genes and how poorly it identifies the drug in a measured thyroid response. A line’s own input was unnecessary to see the separation in the ten old cases. Because the same 13 lists share genes, this is a sensitivity check on the same data. It does not provide 13 independent replications, prove input copying or establish a threshold for discarding predictions.

## Related work

A targeted Treg literature search identified relevant preprints and research deposits. The screening below used public abstracts and repository descriptions together with the project’s earlier novelty review. It cannot establish priority.

| Source | Relevance |
|---|---|
| [CellGemma authors](https://doi.org/10.64898/2026.12.02.770332) | Thyroid cancer already appears in the model’s GPNMB and CAR T cell work. |
| [Dong et al., matched exposures](https://doi.org/10.64898/2026.12.04.771352) | Matched versus mismatched exposure tests and input echo have precedent. |
| [Li, Duan et al.](https://doi.org/10.64898/2026.08.19.745729) | Generic responses and nonmatching signature controls are established benchmark concerns. |
| [Chai and Karniadakis](https://doi.org/10.64898/2026.12.11.773294) | Prompt coverage and target visibility were studied in gene knockdown settings. |
| [Dong et al., cadmium](https://doi.org/10.64898/2026.12.07.771870) | A recurring set of predicted decreases was found across inputs. Their fixed decoder-derived set differs from our external baseline lists. |
| [Pham et al.](https://doi.org/10.64898/2026.12.06.771668) | A comparison against the model’s static prior reinforces the need to distinguish a shared response from drug-specific information. |
| [Clisham, Zenodo benchmark](https://doi.org/10.5281/zenodo.24845574) | A CellGemma signature-retrieval and decoy benchmark covers A549, HT-29, HepG2 and MCF7. |
| [Rocha-Gomes](https://doi.org/10.64898/2026.12.06.771718) | An independent audit already used GSE346114. A shared reference matrix by itself cannot establish novelty. |

## Wording for the manuscript

Across ten evaluable historical drug–line comparisons, the four poorest matches to measured thyroid responses had the largest fractions of predicted decreases in each of 13 thyroid baseline gene lists. The pattern persisted when the reference came from a different line. We observed the separation retrospectively and specified a directional within-line test in Round 3 before new generations. The proposed explanation remains uncertain.

The prospective statistic uses the mean overlap across 12 fixed reference lines and all informative comparisons. The rank groups shown in the retrospective table play no part in its decision rule. The signed gene calls are model predictions. The measured endpoint is the rank of the applied drug among the candidate predictions.
