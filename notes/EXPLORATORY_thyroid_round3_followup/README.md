# Round 3 follow-up on reagents, samples and the spending limit

**25 December 2026 · HOLD · zero new generations**

The [analysis lock](../EXPLORATORY_PROTOCOL_thyroid_round3.md) is unchanged. This review used public study metadata, chemical registries, archived model outputs and synthetic checks. No new treated expression matrices or sequencing reads were opened. The full grid still requires 12 qualified candidates, two external baselines and a separate execution commit.

## CAL3 has six selected libraries and unresolved drug identity

[NCBI links 24 BioSamples](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=bioproject&db=biosample&id=1107941&retmode=json) to PRJNA1107941, six per label. The [sample-level SRA links](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?dbfrom=biosample&db=sra&id=41218108&id=41218109&id=41218110&id=41218111&id=41218112&id=41218113&id=41218114&id=41218115&id=41218116&id=41218117&id=41218118&id=41218119&id=41218120&id=41218121&id=41218122&id=41218123&id=41218124&id=41218125&id=41218126&id=41218127&id=41218128&id=41218129&id=41218130&id=41218131&retmode=json) and [ENA run list](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1107941&result=read_run&fields=run_accession,sample_accession,sample_title,experiment_alias,library_name&format=json) agree on **12 sequenced samples**. Replicates 1–3 have linked runs in each group. The other registrations lack such links in these records. The three DMSO and three B50 runs match the locked sample IDs exactly. See the [24-row reconciliation](cal3_samples.tsv) and original [first 12](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=41218108,41218109,41218110,41218111,41218112,41218113,41218114,41218115,41218116,41218117,41218118,41218119&retmode=xml) and [last 12](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=41218120,41218121,41218122,41218123,41218124,41218125,41218126,41218127,41218128,41218129,41218130,41218131&retmode=xml) BioSamples.

The recorded contact on both arms matches a data collection author by name and institution in the [CAL62 article](https://doi.org/10.21037/tcr-2025-aw-2437). Its dose series also resembles the archive labels. Neither establishes a unique study link, dose unit or reagent. The archive says “Baicalin 50M”. The paper describes baicalein at 50, 100 and 150 µM for 24 h in CAL62 and mentions KTC-1 in a caption.

| Evidence | Product and identity checks | Consequence |
|---|---|---|
| [Archive label](https://www.ncbi.nlm.nih.gov/biosample/SAMN41218116) | Baicalin maps to [PubChem 64982](https://pubchem.ncbi.nlm.nih.gov/compound/64982). [HY-N0197](https://file.medchemexpress.com/batch_PDF/HY-N0197/Baicalin-DataSheet-MedChemExpress.pdf) is a manufacturer reference for that compound. | No evidence that this particular catalog product was used. |
| [CAL62 article](https://doi.org/10.21037/tcr-2025-aw-2437) | [HY-N0196](https://file.medchemexpress.com/batch_PDF/HY-N0196/Baicalein-DataSheet-MedChemExpress.pdf) and [PubChem 5281605](https://pubchem.ncbi.nlm.nih.gov/compound/5281605) agree on baicalein. | It has a different structure from the locked candidate. |
| [Second thyroid study from the same group](https://doi.org/10.3389/fendo.2026.1739944) | Its reagent section describes baicalein and lists HY-N0159. The [manufacturer sheet](https://file.medchemexpress.com/batch_PDF/HY-N0159/Paeonol-DataSheet-MedChemExpress.pdf) and [PubChem 11092](https://pubchem.ncbi.nlm.nih.gov/compound/11092) identify that code as paeonol. | This discrepancy concerns a separate paper describing KTC-1. There is no basis for assigning paeonol to the GEO or SRA samples. |

Retain HOLD until the experimenters resolve the accession, cell line, vial, dose, duration, vehicle and independent cultures. Do not infer µM from “M” or substitute a compound.

## What the registry resolves for T1 and T3

The [seven structures](chemical_checks.tsv) include diagnostic alternatives. The [NIH GSRS entry for pralsetinib](https://gsrs.ncats.nih.gov/api/v1/substances/1WPE73O1WV?view=full) lists BLU-667, cis-pralsetinib and CAS 2097132-94-8. Its RDKit InChIKey matches [CHEMBL4582651](https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL4582651.json). Both the trans and R records generate different keys, and the worker rejects them. The [PubChem name lookup](https://pubchem.ncbi.nlm.nih.gov/compound/129073603) leaves the ring relationship unspecified. A reference structure alone cannot establish what the GSE211371 investigators obtained.

For RPI-1, [GSRS LJ66VPR7DB](https://gsrs.ncats.nih.gov/api/v1/substances/LJ66VPR7DB?view=full) agrees with [PubChem 1749978](https://pubchem.ncbi.nlm.nih.gov/compound/1749978) on the 3Z reference. The GSE49414 synthesis still needs a preparation-specific isomer assignment. The T6 [treated](https://www.ncbi.nlm.nih.gov/biosample/SAMN49524231) and [control](https://www.ncbi.nlm.nih.gov/biosample/SAMN49524227) records agree on the depositor, but omit the gallic acid exposure details.

## Parental KHM-5M remains unverified

All [13 project libraries](khm_libraries.tsv) share the same “4d”, “female”, “connective tissue” and “GENOMIC” fields across KHM5M, 8305C and KIF2C experiments. They include nine RNA-Seq, two ATAC-seq and two OTHER entries. This repetition raises a concern about shared submission defaults. It cannot authenticate a donor or establish a transcriptome. The [reference cell line](https://www.cellosaurus.org/CVCL_2975) has a different donor description. Only SRR31230473 carries the bare KHM5M library name. The resistant derivative, CRISPR controls and KIF2C-WT constructs cannot stand in for an independent parental sample.

Sources include the [project BioSamples](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=44590950,44590951,44590952,44590953,44590954,44590956,44590957,44590958,44590959,44590960,44590961,44590962,44590963&retmode=xml), [SRA RunInfo](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=35953246,35953245,35953244,35953243,35953242,35953241,35953240,35953239,35953238,35953237,35953236,35953235,35953234&rettype=runinfo&retmode=text) and [ENA libraries](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1182309&result=read_run&fields=run_accession,sample_accession,sample_title,experiment_alias,library_name,library_strategy,library_source&format=json). Separate RNA provenance, parental status and usable linear TPM remain necessary.

## Protecting the total cost

[Runpod CLI v3.2.0](https://github.com/runpod/runpodctl/releases/tag/v3.2.0) was checked against the published Linux amd64 checksums. The create help says a wait timeout keeps the pod. This build offers no automatic termination flag. The [provider's correction](https://github.com/runpod/runpod-plugins-official/commit/f3b44517356b9acc29d106d81329e5bb17efd866) also removes that advice. A stopped pod can still incur disk charges.

The [budget code](../../scripts/EXPLORATORY_thyroid_round3_budget.py) subtracts prior charges and non-hourly costs before rounding the remaining budget down to billable seconds. It also enforces the 60-minute aggregate time limit. At the earlier illustrative all-in rate of $2.198334 per hour with no prior charges, the 42–47 minute estimate remains $1.54–$1.73. One hour rounds up to $2.20. These are historical estimates. Current credit, capacity, fees and provider-side controls are unverified.

The worker reserves 90 seconds per remaining call, 120 seconds for collection and 120 seconds for deletion. With the full hour available this places the last possible batch start at 54 min 30 s and the deletion trigger at 58 min. Offline tests simulate a hung worker, a failed transfer, lost connectivity, unconfirmed deletion, clock rollback and a different pod ID or name. A provider outage raises an alarm condition. It cannot guarantee a final charge.

The supervisor is a library. It requires independent provider inspection and deletion callbacks with bounded timeouts, a unique creation receipt and a nonblocking collector. No live rental, controller or provider-enforced limit was exercised. The controller must check recent account charges, current stock and credit, enforce the total across attempts, ensure exclusive ownership of this run and verify cleanup even on failure. If the $2.25 cap cannot be assured, remain on HOLD.

## Verification

The [reproduction commands](../EXPLORATORY_thyroid_round3_runtime.md#reproduce-without-a-gpu) passed 80 tests plus 10 separate metadata checks. All 88 frozen entries matched. Both preflight commands stopped before execution because the required qualification commit is absent.
