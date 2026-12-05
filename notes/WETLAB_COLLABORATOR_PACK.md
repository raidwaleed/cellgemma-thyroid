# Wet-Lab Collaborator Validation Pack — Anaplastic Thyroid Cancer (ATC) Surfaceome, Drug-Sequencing & MHC-I Priming

> **PRIVATE COLLABORATION BRIEF — DO NOT DISTRIBUTE WITHOUT OWNER APPROVAL**
> **Prepared for:** Raidh Shaaz Waleed (5 December 2026, WITA)
> **Scope:** Strictly non-clinical computational hypotheses derived across **6 independent human hospital cohorts** (`GSE193581`, `GSE148673`, `GSE33630`, `GSE65144`, `GSE76039`, `GSE250521` 2D Visium spatial), `TCGA-THCA` (`n = 501`), `GATCI 2024` (`n = 113` patient-deduplicated GISTIC), `HPA v25` (real IHC + 155-cell normal atlas), `Tahoe-100M` (~50 wet-lab cancer lines), `AlphaGenome 2` (strict target-gene masking, `0` ML models trained on AG2), and `CellGemma` (`814` real-patient bf16 generations).

---

## 1. Executive Pitch (Why These Four Bench Experiments Matter)

Anaplastic thyroid carcinoma (ATC) has a median survival of ~5 months and lacks broadly safe, validated surface targets beyond early-stage `CD276` (`B7-H3`) and affinity-tuned `ICAM1` (`AIC100`). By combining strictly masked chromatin modeling (`AlphaGenome 2`), real-patient single-cell perturbation modeling (`CellGemma`), an unbiased `2,770`-protein surfaceome screen across `91,399` single cells, `10,415` 2D Visium spatial spots, HPA v25 protein IHC, and ~50-line wet-lab `Tahoe-100M` drug screens, we identified **four concrete, high-signal, falsifiable bench experiments** that directly resolve the key translational bottlenecks computational data cannot settle:

1. **Two unstudied ATC surface targets (`0` PubMed ATC papers, `0` thyroid trials):**
   - **`TPBG` (`5T4`):** Replicated in **`6/6` hospitals** (`4/4` Visium ATC slices, `55–87%` tumor cells in `8/13` ATCs, masked AG2 `H3K27ac 2.50× p = 0.0098`, intronless Exon 2 immune to exon-skipping, `155`-cell normal max `33.6 nCPM` & `0.1` cardiomyocytes = `436× < CD276`) — **BUT** HPA `Enhanced` antibody IHC flags `11` High / `37` Medium normal tissues (lung alveolar/endo, kidney tubules), creating a critical RNA-vs-protein safety question.
   - **`LY6K` (`URLC10`):** **`0` High / `0` Medium / `63/63` non-reproductive tissues `Not detected`** in HPA `Enhanced` IHC, **`4.17×` 2D spatial tumor-core/fibroblast enrichment**, masked AG2 `H3K27ac 5.12× (p = 0.0044)`, strongly driven by **`MYC 8q24` co-amplification (`78.8% vs 2.5%, OR = 144.9, BH q = 1.9×10⁻¹⁵`)** and `TP53` mutation (`q = 0.045`), and causally inducible by DNA demethylation (`Decitabine 0.5 µM` wet-lab `+0.945 log2FC, q = 1.8×10⁻⁴`; genetic `KO_DNMT1` `+34.6%`).
2. **Actionable Drug-Sequencing Rules (`Palbociclib`, `Dabrafenib`, `Decitabine` vs. `Trametinib` & `HDACi`):**
   - **`Palbociclib` (`0.5 µM`)** uniquely outperforms `Abemaciclib` and `Ribociclib` on pan-MHC-I (`HLA-A/B/C/B2M`, `13/13` ATCs `p = 2.4×10⁻⁴`; wet-lab Tahoe `0.5 µM` `71–96%` pos with `IDO1 −0.34`), spares healthy normal thyroid (`1.7–1.9×` tumor-selective, `0.0000` thyroid-hormone loss), and preserves `TPBG`/`CD276`.
   - **`Dabrafenib` (`0.5 µM`)** induces **`TPBG`** (`+34.6%` real-ATC CellGemma; `+0.373, q = 1.6×10⁻⁵` Tahoe); **`Decitabine` (`0.5 µM`)** induces **`LY6K`** (`+0.945`).
   - **Safety Warnings:** **HDAC inhibitors (`Vorinostat`/`Panobinostat`)** wipe out ALL CAR-T targets + MHC-I (`−0.65` to `−2.05`, all `q < 10⁻³`), and **`Trametinib`** strips `PLAUR`, `CDCP1`, and `CD276` (`q ≤ 1.4×10⁻⁸`).

---

## 2. Four Concrete Bench Validation Protocols (Go / No-Go Criteria Built In)

### Experiment 1 — Clinical-mAb TMA IHC & Surface Flow Cytometry for `TPBG` (`5T4`) & `LY6K` *(Resolves HPA RNA-vs-IHC Discrepancy)*
- **Primary Question:** Is `TPBG` (`5T4`) truly accessible on the plasma membrane of normal human lung alveolar/endothelial, kidney tubular, and cerebellar Purkinje cells when stained with a *clinical therapeutic* monoclonal anti-`5T4` binder (e.g., `H8` / `JK06` / `TUB-030` epitope) vs. HPA's polyclonal antibody, and does `LY6K` protein confirm `0/63` non-reproductive background alongside strong staining in `8q24`/`MYC`-amplified ATC?
- **Samples:**
  - **Tumor TMA:** `n ≥ 20` archival primary human ATC FFPE cores stratified by `BRAF V600E`, `TP53`, and `MYC 8q24` FISH/NGS amplification (plus `n = 10` PTC and `n = 10` normal thyroid controls).
  - **Critical Normal-Organ Safety TMA:** Human normal **lung** (alveolar type I/II + endothelium), **kidney** (tubules/glomeruli), **heart** (cardiomyocytes), **cerebellum** (Purkinje/granular), **esophagus** (apical epithelium), **liver**, **bone marrow**, and **testis** (positive control for `LY6K`).
  - **Authenticated ATC Cell-Line Surface Flow (non-permeabilized live cells):** `8505C` (`BRAF V600E`), `8305C` (`BRAF V600E`), `BHT-101` (`BRAF V600E`), `CAL-62` (`KRAS G12R`), `SW1736`, and `C643` (plus non-thyroid `5T4+`/`LY6K+` positive controls & primary human bronchial/alveolar epithelial + renal proximal tubular epithelial cells).
- **Readout & Go/No-Go:** Membrane H-score (`0–300`) and quantitative flow molecules-of-equivalent-soluble-fluorochrome (MESF/cell) for `TPBG`, `LY6K`, and benchmark `CD276`. **Go for `5T4` CAR-T** requires clear membrane tumor-over-normal lung/kidney differential (`≥ 10×` MESF); if normal lung/kidney membrane staining is high, pivot `TPBG` strictly to **ADC / `AND`-gated / affinity-tuned** formats while prioritizing **`LY6K`** for high-affinity CAR-T in `MYC 8q24`-amplified ATC.

### Experiment 2 — Drug-Sequencing Surface Protein Kinetics (`24h, 48h, 72h, 96h` Flow Cytometry)
- **Primary Question:** Do our predicted **priming** (`Palbociclib`, `Dabrafenib`, `Decitabine`) vs. **antigen-stripping** (`Trametinib`, `Vorinostat`/`Panobinostat`) drug-sequencing rules hold at the *cell-surface protein level* in authenticated human ATC lines and primary ATC organoids?
- **Design (`6` ATC lines: `8505C`, `8305C`, `BHT-101`, `CAL-62`, `SW1736`, `C643` + `2` primary normal human thyrocyte cultures):**
  - **Arms (clinically relevant plasma `C_max` & benchmark doses):**
    1. Vehicle (`DMSO`)
    2. **`Palbociclib` (`0.5 µM` & `2.5 µM`)** vs. **`Abemaciclib` (`0.05 µM` & `0.5 µM`)** vs. **`Ribociclib` (`0.5 µM` & `2.5 µM`)** — head-to-head CDK4/6i class test!
    3. **`Dabrafenib` (`0.5 µM`)**, **`Trametinib` (`0.05 µM` & `0.5 µM`)**, **`Dab + Tram`**, and **`Palbo + Dab + Tram`**
    4. **`Decitabine` (`0.2 µM` & `0.5 µM`, 72h–96h daily refresh for replication-dependent demethylation!)** — testing `LY6K` & `TPBG` de-repression in `LY6K`-low ATC lines!
    5. **`Vorinostat` (`1.0 µM`)** or **`Panobinostat` (`0.05 µM` & `0.5 µM`)** — verifying the class-wide antigen-loss hazard!
    6. **`IFN-γ` (`10 ng/mL`)** positive control (MHC-I + `IDO1`/`PD-L1` induction).
  - **Multicolor Live-Cell Surface Flow Panel (+ Intracellular `IDO1`):** `HLA-A/B/C (W6/32)`, `B2M`, `TPBG (5T4)`, `LY6K`, `CD276 (B7-H3)`, `CDCP1`, `PLAUR`, `GPNMB`, `PD-L1 (CD274)`, intracellular `IDO1`, plus live/dead viability dye.
- **Success Benchmarks:** (i) `Palbociclib 0.5 µM` increases surface `HLA-A/B/C` & `B2M` (`≥ 1.5×` MFI) without `IDO1`/`PD-L1` surge and outperforms `Abemaciclib`/`Ribociclib`; (ii) `Decitabine 72–96h` induces detectable surface `LY6K` on `LY6K`-low ATC lines; (iii) `Dabrafenib` preserves/boosts surface `TPBG`, while `HDACi` and `Trametinib` confirm predicted antigen loss (defining washout windows).

### Experiment 3 — Dual `TPBG OR CD276` & `LY6K` CAR-T / ADC Organoid Killing + Normal-Cell Toxicity Counter-Screen
- **Primary Question:** Does a dual **`TPBG OR CD276`** construct overcome heterogeneous single-antigen escape (`56%–93%` coverage across `10/13` primary ATCs), and do `LY6K` constructs selectively kill `8q24`-amplified (or `Decitabine`-primed) ATC organoids while sparing primary normal human cells?
- **Design:** Co-culture `TPBG`, `CD276`, dual `TPBG OR CD276`, and `LY6K` CAR-T cells (or clinical `5T4` ADC benchmark) across heterogeneous ATC spheroids/organoids (`E:T = 1:1, 2:1, 5:1`, `48–72h` real-time impedance/incucyte lysis + `IFN-γ`/`IL-2` ELISA) alongside normal-tissue counter-screens (**iPSC-derived human cardiomyocytes, primary human pulmonary alveolar/endothelial cells, and primary renal tubular epithelial cells**).

### Experiment 4 — Targeted Deep Amplicon / WGS Screen of `TPBG` (`−132 bp`) & `LY6K` Promoters in Primary ATC
- **Primary Question:** Because `GATCI`/`MSKCC`/`TCGA` are panel/WES-dominant (`PCAWG` had only `n = 48` thyroid WGS), do primary ATC tumors harbor recurrent somatic or germline eQTL variants at `TPBG −132 bp` (`chr6:82363068`, `rs2127869406` AP-1/Polycomb switch) or flanking `TPBG`/`LY6K` promoter motifs?
- **Design:** Targeted `±500 bp` deep amplicon sequencing (`≥ 500×` depth, paired tumor/normal) across `50+` primary ATCs with matched RNA/IHC expression.

---

## 3. Draft Academic Outreach Email Template *(Strictly Local Template — Review, Edit & Send Yourself)*

> **Subject:** Computational multi-omic dataset + testable CAR-T/MHC-I hypotheses in ATC (`TPBG/5T4`, `LY6K`, `Palbociclib` sequencing)
>
> Dear Dr. [Last Name],
>
> I have followed your group's work on [e.g., B7-H3 CAR-T in anaplastic thyroid cancer / ATC genomics and dedifferentiation] closely. I recently completed an independent, strictly computational multi-omic analysis of primary human ATC across six public hospital cohorts (single-cell `GSE193581` & `GSE148673`, 2D Visium spatial `GSE250521`, Brussels/Mayo/MSKCC, plus TCGA 450K methylation, GATCI `n = 113`, HPA v25 IHC, and Tahoe-100M wet-lab screens) integrating AlphaGenome 2 and CellGemma.
>
> Two falsifiable bench directions stood out that I would love to share for critique or potential collaboration:
> 1. **`LY6K`** (`0/63` non-repro tissues in HPA `Enhanced` IHC, `4.17×` 2D spatial tumor-core enrichment, `MYC 8q24` co-amplification `OR = 144.9`, and causally induced `+0.95 log2FC` by `0.5 µM` `Decitabine` in wet-lab Tahoe-100M) and **`TPBG` (`5T4`)** (6/6 hospitals, dual `TPBG OR CD276` covering `56–93%` of malignant cells in `10/13` ATCs — with an honest HPA IHC lung/kidney caveat that needs clinical-mAb TMA staining).
> 2. **Drug-sequencing rules:** clinical-dose `Palbociclib (0.5 µM)` outperforms `Abemaciclib`/`Ribociclib` on pan-MHC-I without `IDO1` spike while preserving `TPBG`/`CD276`, `Dabrafenib` induces `TPBG`, and `HDACi`/`Trametinib` strip CAR-T targets.
>
> All code, pre-registered benchmarks, negative controls, and a 2-page validation protocol are packaged privately and I would be glad to share the PDF draft if this aligns with your lab's bench priorities.
>
> Best regards,
> Raidh Shaaz Waleed
