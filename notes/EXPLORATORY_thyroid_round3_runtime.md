# Round 3 preparation and verification

**25 December 2026 · HOLD · 0 of 915 new generations**

The [analysis lock](EXPLORATORY_PROTOCOL_thyroid_round3.md) and [qualification review](EXPLORATORY_thyroid_round3_qualification/README.md) remain unchanged. This implementation supports the full 12-candidate design at 5 µM. The two preflight commands still stop because there is no qualified execution record. No Round 3 treated expression was inspected.

The [follow-up review](EXPLORATORY_thyroid_round3_followup/README.md) adds the CAL3 sample reconciliation, stereochemical controls, KHM-5M project checks and cumulative spending tests.

## Independent baselines

The [input checker](../scripts/EXPLORATORY_thyroid_round3_inputs.py) rebuilt all 26 ordered Source and Mean Global lists for the 13 archived lines exactly. The pinned decoder contained 19,720 unique uppercase genes, of which 18,937 were in the archived DepMap file. This replay uses the exact earlier feature names. The separate controls_sample.json comparison, TPC-1 matrix and parental KHM-5M profile remain outstanding.

- **TPC-1.** [Secondary analysis code](https://github.com/jonugos/virtual-cell-audit/blob/7fbad2d437940301fec0b2d5fe12539c7922dd20/papers/03-therapeutic-window-immunotherapy/src/build_cell_sentences.py) identifies gene_id and TPC1R1, TPC1R2, TPC1R3 for [GSE346114](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE346114). The original matrix still needs to establish the mapping. The checker rejects missing or ambiguous labels, sums duplicate mapped TPM within a sample and averages the three samples on the linear scale. It reports the following five genes for comparison with [supplementary Table S2](https://github.com/jonugos/virtual-cell-audit/blob/7fbad2d437940301fec0b2d5fe12539c7922dd20/papers/flagship-cellgemma-audit/manuscript/supplementary.md). Reported mean ± SD in TPM was GPNMB 0.00 ± 0.00, TIMP3 0.00 ± 0.00, ADAM10 75.44 ± 3.08, BCL2L1 95.32 ± 1.27 and PVR 116.83 ± 7.40. These values come from a secondary analysis of the same data. They supply a cross-check only. No missing value is inferred from them.
- **KHM-5M.** [GSM9219984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9219984) says NC1 and control. [Section 2.12](https://pmc.ncbi.nlm.nih.gov/articles/PMC12540127/) describes siGDF15 and negative controls with three biological replicates per arm. The paper also describes siNC. Parental status remains unverified. Do not use these samples as an untreated baseline.
- **Additional lead outside the locked set.** [Cao and colleagues](https://doi.org/10.1186/s11658-026-00863-6) report RNA sequencing following MKC8866 treatment of KHM-5M in Figure 6A–C and give [CNP0008154](https://db.cngb.org/search/project/CNP0008154/) for raw sequencing. The paper includes multiple assays. File membership, exposure and biological replicate provenance need confirmation. The drug contrast is outside the locked inventory. A treatment control cannot supply the parental input. Only separately documented untreated parental material would be relevant here.

## Further public records

A [Europe PMC search](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%28%22SCSP549%22%20OR%20%22NIHS0194%22%20OR%20%22JCRB0148%22%20OR%20%22CVCL_2975%22%20OR%20%22KHM%2F5M%22%29%20AND%20%28%22RNA-seq%22%20OR%20%22RNA%20sequencing%22%20OR%20transcriptome%29&format=json&pageSize=100) using [cell line identifiers and aliases](https://www.cellosaurus.org/CVCL_2975) and RNA sequencing terms returned 24 records. For [PMC7191164](https://pmc.ncbi.nlm.nih.gov/articles/PMC7191164), [PMC10154385](https://pmc.ncbi.nlm.nih.gov/articles/PMC10154385) and [PMC4930244](https://pmc.ncbi.nlm.nih.gov/articles/PMC4930244) only abstracts and bibliographic records were accessible. This targeted screen looked for references to untreated parental material and separately labeled drug exposures. The accessible text and accession records support the following distinctions.

| Evidence | Relevance |
|---|---|
| [DataCite record for CNP0008154](https://api.datacite.org/dois/10.26036/cnp0008154) | The repository metadata also confirm KHM-5M and raw sequencing reads. The record gives no sample-to-assay assignment. It cannot establish that the MKC8866 arm or a separate untreated reference is retrievable. |
| [Zhao et al., Figure 2F](https://doi.org/10.1038/s41419-026-08878-9) | The report describes B-CPAP RNA sequencing with and without sunitinib. The data availability section offers data on reasonable request. Confirm per-culture counts, replicate independence, matched vehicle and RNA-specific exposure before considering it for a future design. The paper also uses KHM-5M in other assays. |
| [KU-57788 study](https://doi.org/10.1038/s41419-026-08595-3) | GSE319513 is the 8505C dataset already used in Round 2. KHM-5M viability measurements in the same article provide no new transcriptome contrast. |
| [Selenite study](https://doi.org/10.3389/fonc.2021.668424) | The authors describe early KHM-5M RNA sequencing in GSE168843. They specify BGISEQ-500 and RSEM, but the RNA methods do not resolve the SS5 dose and duration. Separate ROS and viability assays cannot establish those conditions. |
| [NUF2](https://doi.org/10.1038/s41419-024-07041-6), [TRIM11](https://doi.org/10.7150/ijbs.54194) and [CDK2](https://doi.org/10.1002/advs.202413514) studies | The sequencing descriptions examined concern 8505C knockdown, CAL-62 perturbation or cohort RNA. They establish no independent untreated parental KHM-5M profile. |

The search yielded no verified new parental baseline. Both MKC8866 and sunitinib remain separate leads outside the 12 locked comparisons. Neither contributes to the planned sample size.

## Tests and limits

The [inference code](../scripts/EXPLORATORY_thyroid_round3_inference.py) selects the 146 names specified by the grid from a 158-drug catalog. Four included drugs come from GDSC1. The tests use synthetic new profiles and a stand-in tokenizer. They check the archived bridge prompt hashes, scheduling of 305 conditions into 20 batches, the expected 915 rows, and rejection of changes to prompts, seeds, settings, repeats or signed-gene counts. All three archived bridge comparisons recovered rank 1 of 146. The actual tokenizer, weights, new prompt lengths and GPU code have yet to be verified.

The [measurement functions](../scripts/EXPLORATORY_thyroid_round3_measure.py) operate in memory. They check assignment of every selected column in a preselected table, combine technical runs at the raw-count stage and use the earlier scaling, HGNC, expression filter, reliability and moderated t functions. Tests account for 58 runs across 56 RNA samples and ten array samples. The three repeated KHM_5M_T1 descriptions fail the assignment check. Exact Spearman comparisons use integer midranks and the sign of the correlation to retain ties. New drugs are compared only with the original panel. The archived CAL-62 panel stays separate from new bridge outputs.

Real readers still need verified, original column headers before any automatic name repair, sample maps, scale choices, array probe mappings and a defined processing path for raw-only experiments. Ineligible or ambiguous samples cannot be resolved by reordering columns or using expression similarity. The measurement functions have no study download or scoring entry point. The [operating guide](EXPLORATORY_thyroid_round3_operations.md) governs all stage transitions.

## Reproduce without a GPU

Use an intact checkout with the analysis tag. The checks ran with Python 3.12.14, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, RDKit 2026.09.3 and pytest 9.2.0. The two test modules passed 80 checks, including 38 locked tests. All 10 additional audit checks passed. All 88 entries across the four integrity manifests matched.

```sh
python3 -I -B scripts/EXPLORATORY_thyroid_round3.py verify-lock
python3 -I -B -m pytest -q -p no:cacheprovider tests/test_EXPLORATORY_thyroid_round3.py tests/test_EXPLORATORY_thyroid_round3_runtime.py
python3 -I -B notes/EXPLORATORY_thyroid_round3_qualification/scripts/test_audit.py
python3 -I -B scripts/EXPLORATORY_thyroid_round3_inputs.py --delta "$ASSETS/decoders/tahoe/mean_delta_global.json" --expression data/processed/depmap_26q3_thyroid_expression_log2tpm1.csv
```

Set ASSETS to the directory containing the pinned decoder. The optional inputs `--tpc` and `--controls` accept the original GSE346114_RSEM_gene_TPM.csv.gz and pinned controls_sample.json, respectively. The checker reports quality metrics and hashes without granting qualification.

## Remaining execution work

1. Complete the [study evidence](EXPLORATORY_thyroid_round3_qualification/README.md#dataset-and-chemical-checks), including actual BLU-667 and RPI-1 stereochemistry, CAL3 compound, units and line, unresolved exposure conditions and independence of controls. The current structure checks implement only the specified cis, 3Z and baicalin candidates. They cannot determine what was in a reagent vial.
2. Verify the two independent baselines and freeze transformations, exact SMILES, sample assignments and readers. Use the inference script's offline `plan` stage only with reviewed inputs and an isolated directory containing the pinned tokenizer, configuration and model index files. Use a separate directory for decoders. The actual bridge token counts must also match the archive. Include the input builder, rank builder, environment, plan and all listed dependencies in the later execution record.
3. Verify all three weight shards and the exact GPU environment. Run both `preflight` commands. The [budget guard](../scripts/EXPLORATORY_thyroid_round3_budget.py) must be recorded under `budget_guard`. The worker uses the original billing start, all-in hourly rate, prior charges, prior seconds and fixed costs. It checks time for all remaining batches and reserves four additional minutes for transfer and deletion. It cannot independently verify prior charges or terminate the provider resource. Before renting, verify the balance, current all-in price, available time across attempts, transfer and a separate provider shutdown mechanism within the **$2.25 total**. There is no provisioner, retry or scheduled job here. Raw sequencing analysis has separate costs.
4. Preserve all worker records. Check the complete output and bridge ranks, then commit the model-only overlap report separately. Require the locked `before-measurement` check before any acquisition of treated expression. Preserve all failures and use the one-shot scorer only at the specified stage.
