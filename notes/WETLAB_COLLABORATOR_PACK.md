# Wet-Lab Collaborator Validation Pack — Exploratory ATC Surfaceome, Drug-Sequencing & MHC-I Priming Hypotheses

> **PRIVATE COLLABORATION BRIEF — DO NOT DISTRIBUTE WITHOUT OWNER APPROVAL**
> **Prepared for:** Raidh Shaaz Waleed (5 December 2026, WITA)
> **Scope:** Strictly non-clinical **exploratory computational hypotheses** derived from foundation-model outputs (`AlphaGenome 2`, strict target-gene masking, `0` ML models trained on outputs; `CellGemma`, `814` bf16 generations) conditioned on **6 public hospital cohorts** (`GSE193581`, `GSE148673`, `GSE33630`, `GSE65144`, `GSE76039`, `GSE250521` 2D Visium spatial), cross-checked against public `TCGA-THCA` (`n = 501`), `GATCI 2024` (`n = 113` patient-deduplicated GISTIC), `HPA v25` (antibody IHC + 155-cell normal atlas), and the pre-existing public `Tahoe-100M` pan-cancer cell-line screen (~50 lines). **No new wet-lab or clinical experiments have been performed; these exploratory multi-scan hypotheses carry false-positive risk until tested prospectively at the bench.**

---

## 1. Executive Pitch (Why These Four Bench Experiments Matter)

Anaplastic thyroid carcinoma (ATC) has a median survival of ~5 months and lacks broadly validated surface targets beyond early-stage `CD276` (`B7-H3`) and affinity-tuned `ICAM1` (`AIC100`). Across an exploratory computational screen combining masked chromatin predictions (`AlphaGenome 2`), perturbation-model predictions (`CellGemma`), a `2,770`-protein surfaceome scan across `91,399` public single cells, `10,415` public 2D Visium spatial spots, HPA v25 antibody IHC, and pre-existing public `Tahoe-100M` pan-cancer drug screens, we prioritized **four concrete, falsifiable bench experiments** designed to test — or falsify — the top computational hypotheses:

1. **Two unstudied ATC surface-target hypotheses (`0` PubMed ATC papers, `0` thyroid trials):**
   - **`TPBG` (`5T4`):** Expressed across **`6/6` public cohorts** (`4/4` Visium ATC slices, `55–87%` tumor cells in `8/13` ATC profiles, masked AG2 predicted `H3K27ac 2.50× p = 0.0098`, intronless Exon 2, `155`-cell normal RNA max `33.6 nCPM` & `0.1` cardiomyocytes = `436× < CD276`) — **HOWEVER**, HPA `Enhanced` antibody IHC flags `11` High / `37` Medium normal tissues (lung alveolar/endo, kidney tubules), creating a major RNA-vs-protein safety question that only direct clinical-mAb staining can resolve.
   - **`LY6K` (`URLC10`):** **`0` High / `0` Medium / `63/63` non-reproductive tissues `Not detected`** in HPA `Enhanced` IHC, **`4.17×` 2D spatial tumor-core/fibroblast enrichment**, masked AG2 predicted `H3K27ac 5.12× (p = 0.0044)`, co-amplified with **`MYC 8q24` (`78.8% vs 2.5%, OR = 144.9, BH q = 1.9×10⁻¹⁵`)** and `TP53` mutation (`q = 0.045`), and concordantly elevated under predicted `KO_DNMT1` (`+34.6%`) and public `Tahoe-100M` `Decitabine 0.5 µM` (`+0.945 log2FC, q = 1.8×10⁻⁴`).
2. **Testable Drug-Sequencing Hypotheses (`Palbociclib`, `Dabrafenib`, `Decitabine` vs. `Trametinib` & `HDACi`):**
   - **`Palbociclib` (`0.5 µM`)** ranked above `Abemaciclib` and `Ribociclib` on predicted pan-MHC-I (`HLA-A/B/C/B2M`, `13/13` ATC profiles `p = 2.4×10⁻⁴`; public `Tahoe-100M` `0.5 µM` `71–96%` pos with `IDO1 −0.34`), showed `1.7–1.9×` larger predicted MHC-I shifts in ATC vs. normal-thyrocyte profiles (`0.0000` thyroid-hormone transcript shift), and left `TPBG`/`CD276` intact.
   - **`Dabrafenib` (`0.5 µM`)** was associated with elevated **`TPBG`** (`+34.6%` CellGemma; `+0.373, q = 1.6×10⁻⁵` public Tahoe); **`Decitabine` (`0.5 µM`)** was associated with elevated **`LY6K`** (`+0.945`).
   - **Hypothesized Antigen-Loss Warnings:** **HDAC inhibitors (`Vorinostat`/`Panobinostat`)** lowered all candidate CAR-T targets + MHC-I (`−0.65` to `−2.05`, all `q < 10⁻³`), and **`Trametinib`** lowered `PLAUR`, `CDCP1`, and `CD276` (`q ≤ 1.4×10⁻⁸`).

---

## 2. Four Concrete Bench Validation Protocols (Go / No-Go Criteria Built In)

### Experiment 1 — Clinical-mAb TMA IHC & Surface Flow Cytometry for `TPBG` (`5T4`) & `LY6K` *(Resolves HPA RNA-vs-IHC Discrepancy)*
- **Primary Question:** Is `TPBG` (`5T4`) truly accessible on the plasma membrane of normal human lung alveolar/endothelial, kidney tubular, and cerebellar Purkinje cells when stained with a *clinical therapeutic* monoclonal anti-`5T4` binder (e.g., `H8` / `JK06` / `TUB-030` epitope) vs. HPA's polyclonal antibody, and does `LY6K` protein confirm `0/63` non-reproductive background alongside staining in `8q24`/`MYC`-amplified ATC?
- **Samples:**
  - **Tumor TMA:** `n ≥ 20` archival primary human ATC FFPE cores stratified by `BRAF V600E`, `TP53`, and `MYC 8q24` FISH/NGS amplification (plus `n = 10` PTC and `n = 10` normal thyroid controls).
  - **Critical Normal-Organ Safety TMA:** Human normal **lung** (alveolar type I/II + endothelium), **kidney** (tubules/glomeruli), **heart** (cardiomyocytes), **cerebellum** (Purkinje/granular), **esophagus** (apical epithelium), **liver**, **bone marrow**, and **testis** (positive control for `LY6K`).
  - **Authenticated ATC Cell-Line Surface Flow (non-permeabilized live cells):** `8505C` (`BRAF V600E`), `8305C` (`BRAF V600E`), `BHT-101` (`BRAF V600E`), `CAL-62` (`KRAS G12R`), `SW1736`, and `C643` (plus non-thyroid `5T4+`/`LY6K+` positive controls & primary human bronchial/alveolar epithelial + renal proximal tubular epithelial cells).
- **Readout & Go/No-Go:** Membrane H-score (`0–300`) and quantitative flow molecules-of-equivalent-soluble-fluorochrome (MESF/cell) for `TPBG`, `LY6K`, and benchmark `CD276`. **Go for `5T4` CAR-T** requires clear membrane tumor-over-normal lung/kidney differential (`≥ 10×` MESF); if normal lung/kidney membrane staining is high, restrict `TPBG` to **ADC / `AND`-gated / affinity-tuned** hypotheses while prioritizing **`LY6K`** for high-affinity CAR-T testing in `MYC 8q24`-amplified ATC.

### Experiment 2 — Drug-Sequencing Surface Protein Kinetics (`24h, 48h, 72h, 96h` Flow Cytometry)
- **Primary Question:** Do our computational **priming** (`Palbociclib`, `Dabrafenib`, `Decitabine`) vs. **antigen-loss** (`Trametinib`, `Vorinostat`/`Panobinostat`) hypotheses hold at the *cell-surface protein level* in authenticated human ATC lines and primary ATC organoids?
- **Design (`6` ATC lines: `8505C`, `8305C`, `BHT-101`, `CAL-62`, `SW1736`, `C643` + `2` primary normal human thyrocyte cultures):**
  - **Arms (clinically relevant plasma `C_max` & benchmark doses):**
    1. Vehicle (`DMSO`)
    2. **`Palbociclib` (`0.5 µM` & `2.5 µM`)** vs. **`Abemaciclib` (`0.05 µM` & `0.5 µM`)** vs. **`Ribociclib` (`0.5 µM` & `2.5 µM`)** — head-to-head CDK4/6i class test!
    3. **`Dabrafenib` (`0.5 µM`)**, **`Trametinib` (`0.05 µM` & `0.5 µM`)**, **`Dab + Tram`**, and **`Palbo + Dab + Tram`**
    4. **`Decitabine` (`0.2 µM` & `0.5 µM`, 72h–96h daily refresh for replication-dependent demethylation)** — testing `LY6K` & `TPBG` induction in `LY6K`-low ATC lines
    5. **`Vorinostat` (`1.0 µM`)** or **`Panobinostat` (`0.05 µM` & `0.5 µM`)** — testing the predicted class-wide antigen-loss warning
    6. **`IFN-γ` (`10 ng/mL`)** positive control (MHC-I + `IDO1`/`PD-L1` induction).
  - **Multicolor Live-Cell Surface Flow Panel (+ Intracellular `IDO1`):** `HLA-A/B/C (W6/32)`, `B2M`, `TPBG (5T4)`, `LY6K`, `CD276 (B7-H3)`, `CDCP1`, `PLAUR`, `GPNMB`, `PD-L1 (CD274)`, intracellular `IDO1`, plus live/dead viability dye.
- **Success Benchmarks:** (i) `Palbociclib 0.5 µM` increases surface `HLA-A/B/C` & `B2M` (`≥ 1.5×` MFI) without `IDO1`/`PD-L1` surge and outperforms `Abemaciclib`/`Ribociclib`; (ii) `Decitabine 72–96h` induces detectable surface `LY6K` on `LY6K`-low ATC lines; (iii) `Dabrafenib` preserves/boosts surface `TPBG`, while `HDACi` and `Trametinib` test predicted antigen depletion (defining washout windows if replicated).

### Experiment 3 — Dual `TPBG OR CD276` & `LY6K` CAR-T / ADC Organoid Killing + Normal-Cell Toxicity Counter-Screen
- **Primary Question:** Does a dual **`TPBG OR CD276`** construct overcome heterogeneous single-antigen escape (`56%–93%` simulated coverage across `10/13` ATC profiles), and do `LY6K` constructs selectively kill `8q24`-amplified (or `Decitabine`-primed) ATC organoids while sparing primary normal human cells?
- **Design:** Co-culture `TPBG`, `CD276`, dual `TPBG OR CD276`, and `LY6K` CAR-T cells (or clinical `5T4` ADC benchmark) across heterogeneous ATC spheroids/organoids (`E:T = 1:1, 2:1, 5:1`, `48–72h` real-time impedance/incucyte lysis + `IFN-γ`/`IL-2` ELISA) alongside normal-tissue counter-screens (**iPSC-derived human cardiomyocytes, primary human pulmonary alveolar/endothelial cells, and primary renal tubular epithelial cells**).

### Experiment 4 — Targeted Deep Amplicon / WGS Screen of `TPBG` (`−132 bp`) & `LY6K` Promoters in Primary ATC
- **Primary Question:** Because `GATCI`/`MSKCC`/`TCGA` are panel/WES-dominant (`PCAWG` had only `n = 48` thyroid WGS), do primary ATC tumors harbor recurrent somatic or germline eQTL variants at `TPBG −132 bp` (`chr6:82363068`, `rs2127869406` in-silico AP-1/Polycomb hypothesis) or flanking `TPBG`/`LY6K` promoter motifs?
- **Design:** Targeted `±500 bp` deep amplicon sequencing (`≥ 500×` depth, paired tumor/normal) across `50+` primary ATCs with matched RNA/IHC expression.

---

## 3. Draft Academic Outreach Email Template *(Strictly Local Template — Review, Edit & Send Yourself)*

> **Subject:** Exploratory computational ATC hypotheses for critique (`TPBG/5T4`, `LY6K`, `Palbociclib` MHC-I sequencing)
>
> Dear Dr. [Last Name],
>
> I have followed your group's work on [e.g., B7-H3 CAR-T in anaplastic thyroid cancer / ATC genomics and dedifferentiation] closely. I recently completed an independent, strictly computational study of thyroid cancer — starting with a locked pre-registered CellGemma cell-line benchmark (which yielded a clean null for 72h viability prediction) followed by exploratory multi-omic hypothesis generation across six public ATC cohorts (`GSE193581`, `GSE148673`, `GSE250521` 2D Visium, Brussels/Mayo/MSKCC, TCGA 450K, GATCI `n = 113`, HPA v25 IHC, and public Tahoe-100M screens) using AlphaGenome 2 and CellGemma.
>
> Two falsifiable computational hypotheses stood out that I would love to share for critique or potential bench testing:
> 1. **Surface-target hypotheses:** **`LY6K`** (`0/63` non-reproductive tissues in HPA `Enhanced` IHC, `4.17×` 2D spatial tumor-core enrichment, `MYC 8q24` co-amplification `OR = 144.9`, and elevated `+0.95 log2FC` under `0.5 µM` `Decitabine` in public Tahoe-100M) and **`TPBG` (`5T4`)** (6/6 cohorts, simulated `TPBG OR CD276` spanning `56–93%` of malignant cells in `10/13` ATCs — with an honest HPA IHC lung/kidney caveat that requires clinical-mAb TMA staining).
> 2. **Drug-sequencing hypotheses:** In model predictions and public pan-cancer Tahoe-100M screens, `Palbociclib (0.5 µM)` ranks above `Abemaciclib`/`Ribociclib` on pan-MHC-I without `IDO1` elevation while preserving `TPBG`/`CD276`, `Dabrafenib` elevates `TPBG`, and `HDACi`/`Trametinib` deplete candidate surface targets.
>
> All code, negative controls, limitations, and a short 4-experiment validation protocol are packaged privately, and I would be glad to share the draft if this aligns with your lab's priorities.
>
> Best regards,
> Raidh Shaaz Waleed

