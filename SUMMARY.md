# cellgemma-thyroid: five-minute summary

## What this project is
An EXPLORATORY computational project on public data and public model outputs only. No wet-lab work was done and no wet-lab validation exists. Nothing here is medical advice. It has two parts: (1) an outside test of a published AI model, google/cellgemma-e4b, which predicts how cancer cells change gene expression after a drug; (2) six analyses of public data on anaplastic thyroid cancer (ATC, a rare, aggressive thyroid cancer), using cell lines (cultured cancer cells), CRISPR/RNAi dependency screens (which genes a line needs to grow), drug screens and patient tumour expression.

## Terms used below
- DepMap: public cancer cell-line resource with CRISPR dependency scores (Chronos; more negative = the line needs the gene more). GDSC, PRISM, CTRPv2: public drug-screen datasets. MIX-Seq: pooled single-cell screen of many cell lines. GEO: public gene-expression archive.
- q = p-value adjusted for testing many genes; delta = difference in dependency score between groups; null = what random gene or line sets give.

## What was tested (pre-registered = analysis rules written down and hashed before the data were analysed)
- Held-out test of the model on 62 MIX-Seq cell lines, trametinib (a MEK inhibitor): model beats a drug-agnostic prior, loses to a generic drug average. Outcome: partly supported, main comparison NOT supported.
- Follow-up on input platform and prompt dose: platform effect supported on lines the model has probably seen; lower dose NOT supported.
- ATC CRISPR dependencies (DepMap): null (no more selective genes than chance).
- ATC patient-tumour expression of those candidates: null (one pass, at chance rate).
- ATC drug sensitivity (five public drug screens): null (0 replicated leads).
- ATC adhesion/RNAi cross-check: UNINFORMATIVE as frozen; relaxed post hoc version NOT REPLICATED.
- BRAF-inhibitor-resistance expression (GSE178267): NOT SUPPORTED, no nominees.
- Genotype-context dependencies: four of five classes null or uninformative; NF2 loss gave one weak, fragile hit (FOSL1); frozen outcome SUPPORTED (discovery level; hypothesis only).
- Earlier input-shift and aggregation tests on lung line A549 (two pre-registrations plus addenda): see `results/EXPLORATORY_input_shift*`; the aggregation-degradation hypothesis was NOT SUPPORTED. The original thyroid benchmark (Paper 1) gave a null (H1 not supported; T = -0.013, p = 0.399).
- PREREG II (components of the score, Test A): neither component supported (exploratory; the outcome data were already known).
- A549 PREREG III: bulk input shift statistically supported but negligible (0.0195, below the 0.02 cut-off). Addenda A and B (A549, HT-29): no pooling penalty, equivalent within 0.02; Tahoe in-distribution conditions.
- Study 2 (AlphaGenome, `notes/PREREG_ALPHAGENOME2.md`): plan, hash and results were committed together, so the order cannot be verified; treat as exploratory (CORRECTIONS C-1).

## The model finding
Metric M1 = sign agreement: of the top 100 genes the model lists as up and the top 100 as down, the fraction whose direction matches measured data (chance = 0.50). Data: Tahoe-100M (the large drug-screen dataset the model was trained on) and MIX-Seq (an independent pooled cell-line screen).
- 62 MIX-Seq lines not in Tahoe, trametinib (model revision 6212145e0131d3744171739ea5232afc6aaa7c76; 198 trametinib generations, 3 per line): model 0.677 (0.680 on replicates 0-1, the subset matched to the dose arm); drug-agnostic prior 0.509; Tahoe average trametinib response (DM) 0.771. Model minus DM = -0.094 (95% interval -0.116 to -0.073); 55 of 62 lines negative.
- A nearest-Tahoe-line copy scores 0.682 against the model's 0.680 on replicates 0-1 (post hoc): the model is level with it.
- Lowering the prompt dose from 0.5 to 0.05 uM made it worse (0.602 vs 0.680).
- 17 lines present in both datasets: Tahoe-style control input scored 0.986, MIX-Seq-style input 0.890 against Tahoe truth (difference +0.096, 17 of 17 lines). Against MIX-Seq truth on 4 lines the two inputs tie (0.766 vs 0.765). The two inputs give almost different gene lists for the same line (top-100 overlap 0.104).
- Dabrafenib, 7 BRAF-flagged lines: model 0.426, below chance and below the prior.
Already reported by others (self-published, unreviewed unless stated): simple baselines hard to beat and sensitivity to input format, for other models in peer-reviewed work and for this model in community posts and preprints on other data; the model's own report claims the opposite on its internal splits (different data, baseline and metric). Not found: an independent test on MIX-Seq lines, or a same-line swap of input platform scored against two truths. "Not found" reflects a limited search.
Claimable wording: an independent pre-registered check on outside data of limitations others have begun to report; not a first report.
Not shown: that the model fails on unseen lines (platform shift and unseen-line status are confounded; the training split is unpublished, so "held out" is an assumption).

## The disease-side result (six tracks, 7 ATC lines in CRISPR and GDSC, 4 in PRISM and CTRPv2)
| Track | Outcome |
|---|---|
| 1 CRISPR dependencies | 3 weak genes (FERMT2, BRAT1, TLN1), not above chance; strict tier 0 |
| 2 Patient expression | 1 of 11 candidates passed, expected 0.60 by chance |
| 3 Drug sensitivity | 0 replicated leads; MEK/BRAF sensitivity in one screen (GDSC1) is consistent with line genotype; not tested within ATC |
| 4 Adhesion RNAi check | UNINFORMATIVE (genes lacked complete columns); post hoc NOT REPLICATED |
| 5 BRAF-inhibitor resistance | NOT SUPPORTED; no nominees |
| 6 Genotype dependencies | NF2 loss: FOSL1 hit, fragile (below) |
These are null results, and the adhesion RNAi check was uninformative as frozen. With 4-7 ATC lines they are weak evidence of absence: for the drug-screen track only, simulations put power at 5-45% if only a genetic subset (60%) of lines responds.

## The one question for a lab
Does the NF2-altered subset of ATC depend on the YAP/TEAD-AP-1 axis (a growth-signalling route in which the YAP/TEAD protein pair works with AP-1 transcription factors such as FOSL1)? This is a question, not a result.
FOSL1 in 34 NF2-loss lines versus 1,019 others, adjusted for tissue of origin: delta -0.261 (floor -0.25, cleared by 0.011), q 0.016. About half comes from 7 lung lines (without lung, -0.163). 30 of 34 NF2 calls are mutation-only. Only 2 NF2-loss thyroid lines exist, so the thyroid check was UNINFORMATIVE. The related genes YAP1, TEAD1, JUN, WWTR1 lean the same way but none is near threshold. The biology is already published (AP-1 with YAP/TAZ-TEAD: Zanconato 2015; FOSL1 and TEAD-inhibitor resistance: Paul 2025; FOSL1 in ATC via NK-cell immune escape, not as a cell-intrinsic dependency: Huo 2026, abstract only; NF2 loss acting through YAP-TEAD in RAS-driven thyroid cancer: Garcia-Rendueles 2015). TEAD inhibitors are in early trials, with an NF2-altered solid-tumour cohort in NCT04665206; no thyroid cohort was found in a limited search.

## Known limitations
- Tiny ATC sample; line identity taken from DepMap labels; cell lines are not patients.
- The six tracks share lines and are not independent evidence.
- Multiple tests, uncorrected across tracks; nominal thresholds.
- Model: one drug mainly (trametinib), 1,024-token output cap hit by 99.7% and 95.4% of generations (audited as largely immaterial to the metric, with two untested caveats), truth is one replicate at 0.1 uM, M1 is not effect size.
- No wet-lab validation; no clinical, mechanistic or therapeutic claim is made.

## The December 2026 follow-ups (ATC trials and laboratory models)

Six further EXPLORATORY analyses, each pre-registered and hashed before the data were read. All coding was done by AI agents; **no clinician or bench scientist reviewed any of it**. Registry snapshots are dated 8 and 14 December 2026. "Eligible" throughout means the registry text does not exclude the patient, not that any site is open or any patient was enrolled.

| Analysis | Verdict as frozen | What it found |
|---|---|---|
| Trial/model gap map | No priority gap | Every ATC subtype common enough to assess has an approved drug or at least one open trial. TP53-altered and NF2-loss each rest on a single trial and a partial genotype match. |
| Practical eligibility of open trials | INFORMATIVE | 43 of 70 open matched trials (61%, CI 49-73) carry a restrictive barrier for a typical ATC patient: performance status ceiling 50%, must swallow pills 39%, CNS restriction 49%, prior therapy required 54%. Per genotype, the enterable count falls sharply (SWI/SNF 3 open to 0; TP53 1 to 0). |
| Why ATC trials stop | INFORMATIVE | 43% of closed ATC treatment trials stopped early (18/42, CI 28-59) against 19% for other thyroid trials and 32% for a comparison cancer. Slow accrual is the commonest stated reason (41%). Median accrual 0.54 patients/month against 1.00 in both comparators. |
| Did baskets enrol thyroid patients? | UNINFORMATIVE | Only 5 basket trials reported enrolment by tumour type cleanly, against a pre-set minimum of 25. Descriptively, 32 of 51 basket trials with posted results give no breakdown by tumour type at all. |
| Cell-line re-genotyping | UNINFORMATIVE | Filled in only 1.2% of unknown entries against a 25% minimum. Both controls passed (BRAF V600E 33/33, TP53 39/41). |
| ATC model catalogue | Resource, no verdict | 77 database cell lines (74 donors) plus 29 models read from papers, with genotypes and sources. |

**What a lab could act on.** No authenticated human ATC model carries loss of one of the six core SWI/SNF tumour-suppressor subunits (ARID1A, ARID1B, ARID2, SMARCA4, SMARCB1, PBRM1); the only such models are mouse. THJ-21T's SMARCA2 deletion is a different, non-core subunit. Mismatch-repair deficiency has no ATC model on real MMR evidence, and MTAP and CDKN2A deletion have two each.

**No novelty is claimed.** A systematic prior-art search found that ATC trialists already state the eligibility and accrual problems in print, without counting them. That search was AI-run and limited to indexed literature reachable without a subscription, so it cannot show whether the counts above have been published before, and nothing here should be read as a priority claim. Two findings were corrected after the fact and are in the register (C-8 SWI/SNF wording, C-10 the mismatch-repair cell-line count). Frequencies in the gap map pool two cohorts that disagree, so TP53 at 37% is probably too low (C-9).

## Corrections to earlier work
`notes/CORRECTIONS.md` lists ten corrections to earlier work (for example "pre-registered" for Study 2, "wet-lab" for public Tahoe-100M data, counts of "independent hospitals", novelty from zero PubMed hits).
Read the original files together with that register; it supersedes the quoted wording.

## Where to find things
- Model evaluation: `results/EXPLORATORY_heldout_mixseq/ANALYSIS.md`, `results/EXPLORATORY_heldout_mixseq_followup/ANALYSIS.md`
- Prior art and truncation audit: `notes/EXPLORATORY_PRIOR_ART_CELLGEMMA.md`, `notes/EXPLORATORY_PRIOR_ART_CELLGEMMA_FOLLOWUP.md`
- Disease side: `results/EXPLORATORY_atc_public_data/ANALYSIS.md`, `ANALYSIS_FOLLOWUP.md` (genotype track: section 7)
- Pre-registrations and hashes: `notes/PREREG_*.md` (most with a `.sha256.txt`; Study 2 uses `STUDY2_PREREG_SHA256.txt`; `PREREG_FOLLOWUP.md`, `PREREG_INPUT_SHIFT.md` and `PREREGISTRATION.md` have none)
- Corrections: `notes/CORRECTIONS.md`; licences: `LICENSING.md`

## Licence
Code MIT; text, tables and figures made by the project CC BY 4.0; third-party data and model weights keep their own terms (see `LICENSING.md`).
