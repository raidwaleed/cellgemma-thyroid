# Round 3 · Thyroid drug retrieval and baseline gene overlap

**Analysis lock v1 · 25 December 2026 · EXPLORATORY · Paper 2**

The Git tag `thyroid-round3-analysis-v1` fixes the two questions, eligibility rules, test statistics, decision rules, code and candidate inventory before new inference or inspection of Round 3 treatment expression. The [SHA-256 inventory](EXPLORATORY_thyroid_round3_LOCK_SHA256.txt) identifies the exact files. The Git commit supplies the timestamp. This is a local prospective analysis lock. It has no external registration.

**Execution status at lock — HOLD.** The full design would use 915 generations. No Round 3 generation has been made, no treated expression values have been scored, and no spending is authorized by this document. The qualification record, final generation inputs, sample maps, measurement readers and execution environment need their own later commit before a run. They cannot change either statistical test.

## Questions and interpretation

1. **Primary, drug identity.** Does the model match drug predictions to their own measured responses better than other pairings of the same drugs in the same line? Retain the proposed Round 3 exact test and decision thresholds.
2. **Prespecified secondary, baseline overlap.** Within a line, do predictions with a larger share of down calls found in a fixed collection of other thyroid baselines have worse true-drug retrieval percentiles? Use a single directional test with no fit or tuning. Report it regardless of the primary outcome if the inputs are valid. It can never rescue, downgrade or replace the primary verdict.

The secondary hypothesis arose after inspecting ten evaluable primary comparisons from Rounds 1 and 2. The four weakest matches had the four largest overlaps against each of 13 reference lists. This split was observed retrospectively. The older within-line analysis of own-input overlap in eight Round 2 cases had a two-sided permutation fraction of 170/576. Neither observation sets a cutoff. [Dong et al.](https://doi.org/10.64898/2026.12.04.771352) previously described input echo in CellGemma. Shared abundance, model conditioning, dose, drug class, platform and output truncation are possible explanations. This test addresses association. It cannot establish copying, forecast clinical effects or validate a prediction filter.

## Cohort and data separation

The [candidate table](../data/EXPLORATORY_thyroid_round3/candidates.tsv) limits the scope to six TPC-1, three CAL-62 and three KHM-5M comparisons from 12 projects. The [sample map](../data/EXPLORATORY_thyroid_round3/samples.tsv) fixes the 66 candidate sample labels. The [grid](../data/EXPLORATORY_thyroid_round3/grid.tsv) is the maximum plan. All 12 candidates were on hold when this analysis was locked.

- Qualify one single-agent contrast per project, with at least two biological cultures per arm and contemporaneous controls. Confirm line, reagent, concentration, timing, vehicle, culture independence and retrievable individual profiles using metadata before outcome inspection. Do not use resistant derivatives or combinations. Merge technical runs per sample, including GSM5740091 and GSM5740093. Confirm the KHM-5M projects used different cultures and control RNA.
- Qualify an independent baseline for each line. Reuse the frozen CAL-62 input. Verify the untreated TPC-1 matrix from GSE346114 and a genuinely parental KHM-5M reference. Neither treatment-study controls nor unverified transfections may supply model inputs. Use frozen HGNC mapping, sum duplicate mapped-gene TPM within each sample, then average linear TPM with equal sample weights. Fix handling of missing genes and baseline QC in the execution record before generation.
- Require two-source structure checks, including PubChem. Retain original panel strings, the earlier Y15 parent and the intact sodium selenite salt with both sodium ions. Resolve BLU-667 and RPI-1 stereochemistry, chaetomugilin O exposure, gallic acid and sodium selenite dose and time, and CAL3 compound identity and units. Never convert “50M” by assumption or substitute baicalein for baicalin.
- Keep the specified sample arms. If arm metadata change, check the original selection rule of closest to 5 µM by absolute log distance, then closest to 24 hours, then lower dose and shorter exposure. An incompatible arm, changed identity or new sample requires exclusion or a separately versioned prospective design before generation. No silent substitutions. Document every exclusion and its evidence. Retain every eligible drug. Drop an entire line with fewer than three qualifying drugs. Never select on predicted overlap, measured results, rank or expected direction.
- Neither previous rounds nor technical controls enter either test. No early stopping for a favorable result. Preserve logs and failures. If a rule must change, keep v1 intact, describe why and date a new protocol before further work. Any change after unblinding is exploratory.

## Predictions and quality gates

At full eligibility the plan comprises 151 TPC-1 conditions, 148 KHM-5M, three new CAL-62 drugs and three historical controls. Generate the frozen 146-drug panel for each new line. Reuse the original CAL-62 panel. Excluding a study use of a panel drug does not remove that decoy. The three bridge conditions are dabrafenib and NU7441 in 8505C and dabrafenib in CAL-62. Three draws per condition give 305 × 3 = 915 outputs, including nine bridge outputs. One informative line–drug comparison contributes one observation. No extra generations are needed for overlap.

Fix [CellGemma revision 6212145](https://huggingface.co/google/cellgemma-e4b/tree/6212145e0131d3744171739ea5232afc6aaa7c76), its tokenizer, the archived prompt builder and the original gene universe. Rescale TPM over that universe to sum to 1,543, then log1p. For Mean Global add the Tahoe global delta, clipping at zero. Take the top 1,000 positive genes of each profile with alphabetical tie breaking. Use native bfloat16, 5 µM, temperature 0.7, top-k 64, top-p 0.95, 1,024 maximum new tokens, base seed 20261202 and the archived batch seed scheme. Fix batch order and software versions before generating. This is distinct from a dose-matched rerun.

Require exact prompt identity, every expected line, drug and repeat once, finite outputs and no errors. Rank each regenerated bridge against its historical 146 predictions using Spearman similarity over the frozen vocabulary, resolving ties against the target. At least two of three must rank ≤14. The bridge mean called-gene count and fraction reaching the token cap must each be within 25% relative of the historical 8505C and CAL-62 panels, excluding DMSO. The historical values are 422,029/876 and 848/876. Report new-line QC separately. Any failed or missing generation check stops both tests with no verdict. Preserve the record. Technical success cannot establish baseline comparability.

**Order of operations.** Verify the analysis lock, then separately commit the qualified execution record and verify preflight. Generate once and pass generation QC. Compute and commit the complete model-only overlap report before accessing treated measurements. Keep the measurement reader blind to overlap and prediction ranks. Commit sample labels, transformations and QC logic before accessing expression. Never change eligibility based on the model-only report. Preserve raw outputs and every QC exclusion.

## Measured responses and primary test

Use Round 2 scale and mapping conventions, including the fixed HGNC identifiers, probe collapse and moderated t statistic for treated minus matched controls. Fix study-specific technical processing before generation. Do not pool expression magnitudes across experiments.

1. G3 requires unique, documented sample-to-file or column matches. Reject ambiguous or duplicate assignments.
2. G0 retains the top 60% of mapped model-vocabulary genes by mean expression using deterministic ties. Require at least 5,000 genes retained.
3. G1 requires Spearman–Brown replicate reliability ≥0.50 under the fixed replicate order. No proposed drug qualifies for the previous BRAF/MEK-specific G2 gate. No additional pathway filtering is allowed.

Use only lines with at least three distinct informative study drugs after QC. Form the complete square rank matrix for each line. Rows are predicted drugs and columns are measured responses. Average the three signed vote vectors with the frozen parser, earliest mapped symbol prevailing, logging out-of-vocabulary calls. Rank by Spearman correlation against the moderated statistic on the retained genes. Let each entry be one plus the number of **other panel drugs** with correlation at least as high, divided by 146 for a panel drug or 147 for an added drug. Ties count against the target. Smaller is better.

The primary statistic is the sum of the matched diagonal percentiles across lines. Enumerate independent within-line assignments of prediction rows to response columns. Count assignments with a sum **at most** the observed sum. Include identity and ties, divide by all assignments and use exact rational arithmetic. The full design has 6! × 3! × 3! = 25,920 assignments. No qualifying line or a theoretical minimum 1/N above 0.05 gives **NO VERDICT**. Otherwise p ≤ 0.01 gives **PASS**, 0.01 < p ≤ 0.05 gives **SUGGESTIVE**, and p > 0.05 gives **NOT SUPPORTED**.

## Secondary test of cross-line baseline overlap

**Fixed reference.** Use the same 12 [archived Source lists](../data/EXPLORATORY_thyroid_round3/references.tsv) for every drug, omitting CAL-62 because it is a possible target. Neither TPC-1 nor KHM-5M is in the archive. Do not change the reference set if a line drops out. These are 12 equally weighted top-1,000 lists from the pinned bundle. No Mean Global list, generated profile, treatment response, or target's own baseline enters this predictor. Highly shared genes intentionally count in every list that contains them.

**Predictor.** In each raw generation, split on whitespace. Keep tokens beginning with + or − (ASCII signs) and at least one following character. Uppercase the suffix. Keep the earliest signed occurrence of each literal symbol regardless of sign. Apply no HGNC remapping, vocabulary filter, gene weighting, truncation correction or list-length cutoff. Let Dᵣ be the resulting negative set for repeat r, and Rⱼ reference list j. Define

```text
X = sum over r and j of |Dᵣ ∩ Rⱼ| / (12 × sum over r of |Dᵣ|)
Y = matched rank / panel size from the same primary matrix
```

Pool calls across all three draws. An empty down list contributes zero slots. If all three are empty, record X as undefined for that case and exclude it only from the secondary analysis. Missing generations fail the generation gate. Retain the counts and overlap fractions for every admitted study drug before any treated measurements are opened.

**Outcome and statistic.** Use the exact matched percentiles already calculated for the primary analysis. Larger Y means worse retrieval. Start with the primary qualifying lines. Within each, require at least three informative cases with defined X and variation in both X and Y. Report any loss or constant block. For each variable within a line of size n, assign doubled centered midranks, equal to the count strictly smaller minus the count strictly larger. Denote them aᵢ and bᵢ. The line contribution is

```text
U = sum_i (aᵢ × bᵢ) / [n × (n² − 1) / 3]
```

Take the arithmetic mean of U over qualifying lines. Each line receives equal weight. With no ties this is the mean within-line Spearman correlation. With ties the fixed untied denominator attenuates the contribution. Positive values support the proposed direction.

**Reference distribution.** Hold X and the matched Y values fixed. Independently permute the **matched Y labels within each line**. Do not rematch the prediction matrix, rerank the 146-drug panel, permute individual genes or shuffle generations. Enumerate every labelled permutation, retaining multiplicities, identity and ties. The one-sided p-value is the fraction with mean U **at least** the observed mean. Exact integer enumeration independently cross-checks both tests.

**Reporting rule.** With no eligible line, or if the probability mass at the maximum attainable statistic exceeds 0.05 after ties, report **NO VERDICT**. Otherwise p ≤ 0.05 gives **SECONDARY SIGNAL**, and p > 0.05 gives **NOT SUPPORTED**. Show the line contributions, matched ranks, all overlaps, denominators, exclusions, labelled assignment count, tail count and exact p. If the original primary decision is negative, it remains negative. This is one prespecified secondary analysis at nominal 0.05 with no joint familywise error claim. No split at rank 100, overlap cutoff, optimized threshold, alternative direction or subgroup can supply another success criterion.

## Limits and reproducibility

Both permutation interpretations require exchangeability within line under their respective nulls. Small numbers, repeated agents, shared laboratory practices, different platforms and treatment conditions may violate that assumption. For the primary analysis, report RNA-seq only, leave-one-comparison-out and leave-one-line-out as descriptive sensitivity analyses with eligibility recalculated. In the assay-blocked diagnostic, qualify lines first then restrict permutations to assay groups, including smaller groups. At full enrollment that gives 4! × 2! × 3! × 3! = 1,728 assignments. None alters a verdict. No pooled p-value with earlier rounds.

The [execution guide](EXPLORATORY_thyroid_round3_operations.md) describes the locked interfaces, audit trail and tests. The [statistical code](../scripts/EXPLORATORY_thyroid_round3_stats.py) defines both endpoints. The [stage checks](../scripts/EXPLORATORY_thyroid_round3.py) bind them to the same cases and committed model-only report. The earlier draft and exploratory overlap tables remain separate historical records.
