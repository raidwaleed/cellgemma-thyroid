# EXPLORATORY structure look at the measured data files (P4; no data value is printed or stored)

Created 2026-12-22 15:08:09 UTC. Approved by Raidh on 22 December 2026 (reply "Read file headers"). Everything below is a file name, size, shape, label, share of entries or yes/no flag; numeric-looking labels are blanked.

| series | file | bytes | sha256 | container |
|---|---|---|---|---|
| GSE327924 | GSE327924_RSEM.tsv.gz | 1489355 | `31f5bc4242156ea6...` | gzip > text |
| GSE319513 | GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx | 13104454 | `7782277449123993...` | xlsx |
| GSE319513 | GSE319513_KU_48HVSCON_48H_Gene_differential_expression.xlsx | 13068145 | `7151cf9c3d137d26...` | xlsx |
| GSE266999 | GSE266999_RAW.tar | 993280 | `51cd5971e355b6cf...` | tar |
| GSE190711 | GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx | 5797194 | `2ed7364e5b50cecd...` | xlsx |
| GSE137697 | GSE137697_RAW.tar | 624640 | `e02cd1da37a2d07d...` | tar |
| GSE120176 | GSE120176_RAW.tar | 849920 | `f882a8dc70bd3b01...` | tar |
| GSE299493 | GSE299493_TPM.txt.gz | 554473 | `2875f53b72e7e657...` | gzip > text |
| GSE299493 | GSE299493_raw_counts.txt.gz | 344970 | `c93842686c803f91...` | gzip > text |

## GSE327924 / GSE327924_RSEM.tsv.gz
- container: gzip > text
  - shape: 61906 data rows x 18 columns; delimiter tab; header row present
  - column names (18): gene_id, GeneName, MB_01_S1_001, MB_02_S2_001, MB_03_S3_001, MB_04_S4_001, MB_05_S5_001, MB_06_S6_001, MB_07_S7_001, MB_08_S8_001, MB_09_S9_001, MB_10_S10_001, MB_11_S11_001, MB_12_S12_001, MB_13_S13_001, MB_14_S14_001, MB_15_S15_001, MB_16_S16_001
  - ID column (index 0, named gene_id): 61906 entries, 61906 distinct; share of entries that look like: Ensembl gene 0.0, Ensembl gene with version 1.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 1.0; share that is an approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); character-class patterns ad.d 1.0; ad.d_a_a 0.0
  - other text column (index 1, named GeneName): 61906 entries, 60645 distinct; Ensembl gene 0.33, with version 0.0, gene-symbol-like 0.98; approved HGNC symbol 0.64 (approved or previous 0.65; some part of a composite 0.64); patterns ad 0.61; adad 0.15; ada 0.06
  - numeric columns: 16 of 17 checked (whole numbers only: 0; with non-whole numbers: 16); non-numeric columns (1): GeneName

  Matching of the manifest's samples against table columns (18 labels; 8 matched to a manifest sample):
  - response A1: controls 4/4, treated 4/4; rules description
  - sample to label: GSM9668717 (8505c_shCtrl_Vehicle_1) -> MB_01_S1_001 [description]; GSM9668718 (8505c_shCtrl_Vehicle_2) -> MB_02_S2_001 [description]; GSM9668719 (8505c_shCtrl_Vehicle_3) -> MB_03_S3_001 [description]; GSM9668720 (8505c_shCtrl_Vehicle_4) -> MB_04_S4_001 [description]; GSM9668721 (8505c_shCtrl+dabrafenib_1) -> MB_05_S5_001 [description]; GSM9668722 (8505c_shCtrl+dabrafenib_2) -> MB_06_S6_001 [description]; GSM9668723 (8505c_shCtrl+dabrafenib_3) -> MB_07_S7_001 [description]; GSM9668724 (8505c_shCtrl+dabrafenib_4) -> MB_08_S8_001 [description]

## GSE319513 / GSE319513_KU_24HVSCON_24H_Gene_differential_expression.xlsx
- Excel workbook with 1 sheet(s)
  - sheet Sheet1
    - shape: 38211 data rows x 25 columns; header row 1
    - column names (25): gene_id, gene_name, EntrezID, transcript_id, GO, KEGG, KO_ENTRY, EC, TF_Family, Description, trans_type, DO, Reactome, FPKM.KU_24H1, FPKM.KU_24H2, FPKM.KU_24H3, FPKM.CON_24H1, FPKM.CON_24H2, FPKM.CON_24H3, fc, log2(fc), pval, qval, regulation, significant
    - ID column (index 0, named gene_id): 38211 entries, 38211 distinct; share of entries that look like: Ensembl gene 1.0, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 1.0; share that is an approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); character-class patterns ad 1.0
    - other text column (index 1, named gene_name): 38211 entries, 37784 distinct; Ensembl gene 0.27, with version 0.0, gene-symbol-like 0.99; approved HGNC symbol 0.71 (approved or previous 0.72; some part of a composite 0.71); patterns ad 0.62; adad 0.13; ada 0.07
    - other text column (index 3, named transcript_id): 38211 entries, 38211 distinct; Ensembl gene 0.0, with version 0.0, gene-symbol-like 0.54; approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); patterns ad 0.54; ad;ad;ad;ad;ad;ad;ad;ad; 0.14; ad;ad 0.09
    - other text column (index 4, named GO): 38211 entries, 16006 distinct; Ensembl gene 0.0, with version 0.0, gene-symbol-like 0.51; approved HGNC symbol 0.0 (approved or previous 0.51; some part of a composite 0.01); patterns a 0.51; a:d(a a);a:d(a a);a:d(a  0.05; a:d(a a a);a:d(a a);a:d( 0.04
    - other text column (index 5, named KEGG): 38211 entries, 2748 distinct; Ensembl gene 0.0, with version 0.0, gene-symbol-like 0.81; approved HGNC symbol 0.0 (approved or previous 0.81; some part of a composite 0.0); patterns a 0.81; d(a a);d(a a) 0.01; d(a a a);d(a a a) 0.01
    - numeric columns: 11 of 24 checked (whole numbers only: 1; with non-whole numbers: 10); non-numeric columns (13): gene_name, transcript_id, GO, KEGG, KO_ENTRY, EC, TF_Family, Description, trans_type, DO, Reactome, regulation, significant

  Matching of the manifest's samples against sheet Sheet1 (25 labels; 6 matched to a manifest sample):
  - response A3: controls 3/3, treated 3/3; rules contains
  - response A3:sensitivity: controls 0/3, treated 0/3 **NOT all matched**; rules none
  - sample to label: GSM9518966 (CON_24H1) -> FPKM.CON_24H1 [contains]; GSM9518967 (CON_24H2) -> FPKM.CON_24H2 [contains]; GSM9518968 (CON_24H3) -> FPKM.CON_24H3 [contains]; GSM9518960 (KU_24H1) -> FPKM.KU_24H1 [contains]; GSM9518961 (KU_24H2) -> FPKM.KU_24H2 [contains]; GSM9518962 (KU_24H3) -> FPKM.KU_24H3 [contains]; GSM9518969 (CON_48H1) -> none [none]; GSM9518970 (CON_48H2) -> none [none]; GSM9518971 (CON_48H3) -> none [none]; GSM9518963 (KU_48H1) -> none [none]; GSM9518964 (KU_48H2) -> none [none]; GSM9518965 (KU_48H3) -> none [none]

## GSE319513 / GSE319513_KU_48HVSCON_48H_Gene_differential_expression.xlsx
- Excel workbook with 1 sheet(s)
  - sheet Sheet1
    - shape: 38211 data rows x 25 columns; header row 1
    - column names (25): gene_id, gene_name, EntrezID, transcript_id, GO, KEGG, KO_ENTRY, EC, TF_Family, Description, trans_type, DO, Reactome, FPKM.KU_48H1, FPKM.KU_48H2, FPKM.KU_48H3, FPKM.CON_48H1, FPKM.CON_48H2, FPKM.CON_48H3, fc, log2(fc), pval, qval, regulation, significant
    - ID column (index 0, named gene_id): 38211 entries, 38211 distinct; share of entries that look like: Ensembl gene 1.0, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 1.0; share that is an approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); character-class patterns ad 1.0
    - other text column (index 1, named gene_name): 38211 entries, 37784 distinct; Ensembl gene 0.27, with version 0.0, gene-symbol-like 0.99; approved HGNC symbol 0.71 (approved or previous 0.72; some part of a composite 0.71); patterns ad 0.62; adad 0.13; ada 0.07
    - other text column (index 3, named transcript_id): 38211 entries, 38211 distinct; Ensembl gene 0.0, with version 0.0, gene-symbol-like 0.54; approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); patterns ad 0.54; ad;ad;ad;ad;ad;ad;ad;ad; 0.14; ad;ad 0.09
    - other text column (index 4, named GO): 38211 entries, 16006 distinct; Ensembl gene 0.0, with version 0.0, gene-symbol-like 0.51; approved HGNC symbol 0.0 (approved or previous 0.51; some part of a composite 0.01); patterns a 0.51; a:d(a a);a:d(a a);a:d(a  0.05; a:d(a a a);a:d(a a);a:d( 0.04
    - other text column (index 5, named KEGG): 38211 entries, 2748 distinct; Ensembl gene 0.0, with version 0.0, gene-symbol-like 0.81; approved HGNC symbol 0.0 (approved or previous 0.81; some part of a composite 0.0); patterns a 0.81; d(a a);d(a a) 0.01; d(a a a);d(a a a) 0.01
    - numeric columns: 11 of 24 checked (whole numbers only: 1; with non-whole numbers: 10); non-numeric columns (13): gene_name, transcript_id, GO, KEGG, KO_ENTRY, EC, TF_Family, Description, trans_type, DO, Reactome, regulation, significant

  Matching of the manifest's samples against sheet Sheet1 (25 labels; 6 matched to a manifest sample):
  - response A3: controls 0/3, treated 0/3 **NOT all matched**; rules none
  - response A3:sensitivity: controls 3/3, treated 3/3; rules contains
  - sample to label: GSM9518966 (CON_24H1) -> none [none]; GSM9518967 (CON_24H2) -> none [none]; GSM9518968 (CON_24H3) -> none [none]; GSM9518960 (KU_24H1) -> none [none]; GSM9518961 (KU_24H2) -> none [none]; GSM9518962 (KU_24H3) -> none [none]; GSM9518969 (CON_48H1) -> FPKM.CON_48H1 [contains]; GSM9518970 (CON_48H2) -> FPKM.CON_48H2 [contains]; GSM9518971 (CON_48H3) -> FPKM.CON_48H3 [contains]; GSM9518963 (KU_48H1) -> FPKM.KU_48H1 [contains]; GSM9518964 (KU_48H2) -> FPKM.KU_48H2 [contains]; GSM9518965 (KU_48H3) -> FPKM.KU_48H3 [contains]

## GSE266999 / GSE266999_RAW.tar
- tar archive with 8 member files
  - 8 member(s) share one structure (columns, header, ID column and whole-number pattern); each: file (bytes, data rows, column names):
    - GSM8257964_85-3_1.txt.gz (123650 bytes, 25737 rows, columns: Gene symbol, 85-3_1)
    - GSM8257965_85-3_2.txt.gz (123414 bytes, 25737 rows, columns: Gene symbol, 85-3_2)
    - GSM8257966_85-C_1.txt.gz (123140 bytes, 25737 rows, columns: Gene symbol, 85-C_1)
    - GSM8257967_85-C_2.txt.gz (123355 bytes, 25737 rows, columns: Gene symbol, 85-C_2)
    - GSM8257968_FR-3_1.txt.gz (123225 bytes, 25737 rows, columns: Gene symbol, FR-3_1)
    - GSM8257969_FR-3_2.txt.gz (123065 bytes, 25737 rows, columns: Gene symbol, FR-3_2)
    - GSM8257970_FR-C_1.txt.gz (122559 bytes, 25737 rows, columns: Gene symbol, FR-C_1)
    - GSM8257971_FR-C_2.txt.gz (122847 bytes, 25737 rows, columns: Gene symbol, FR-C_2)
    - shape: 25737 data rows x 2 columns; delimiter tab; header row present
    - column names (2): Gene symbol, 85-3_1
    - ID column (index 0, named Gene symbol): 25737 entries, 24462 distinct; share of entries that look like: Ensembl gene 0.0, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 1.0; share that is an approved HGNC symbol 0.86 (approved or previous 0.93; some part of a composite 0.86); character-class patterns ad 0.58; adad 0.12; a 0.11; ada 0.1; ad-ad 0.03
    - numeric columns: 1 of 1 checked (whole numbers only: 1; with non-whole numbers: 0); non-numeric columns (0): 
    - (the ID-column and numeric lines above are those of the first member listed)

  Matching of the manifest's samples against tar members (8 labels; 4 matched to a manifest sample):
  - response B5: controls 2/2, treated 2/2; rules gsm
  - sample to label: GSM8257966 (8505c-cont-1) -> GSM8257966_85-C_1.txt.gz [gsm]; GSM8257967 (8505c-cont-2) -> GSM8257967_85-C_2.txt.gz [gsm]; GSM8257964 (8505c- 3μM-1) -> GSM8257964_85-3_1.txt.gz [gsm]; GSM8257965 (8505c- 3μM-2) -> GSM8257965_85-3_2.txt.gz [gsm]

## GSE190711 / GSE190711_SANTISTEBANPIL_03_norm_counts.xlsx
- Excel workbook with 1 sheet(s)
  - sheet SANTISTEBANPIL_03_norm_counts
    - shape: 60715 data rows x 17 columns; header row 1
    - column names (17): <empty>, 8505c cells_1mM-DEL-22379-treated_Rep1, 8505c cells_1mM-DEL-22379-treated_Rep2, 8505c cells_10mM-DEL-22379-treated_Rep1, 8505c cells_10mM-DEL-22379-treated_Rep2, 8505c cells_DMSO-treated_Rep1, 8505c cells_DMSO-treated_Rep2, 8505c cells_U0126-treated_Rep1, 8505c cells_U0126-treated_Rep2, CAL62 cells_1mM-DEL-22379-treated_Rep1, CAL62 cells_1mM-DEL-22379-treated_Rep2, CAL62 cells_10mM-DEL-22379-treated_Rep1, CAL62 cells_10mM-DEL-22379-treated_Rep2, CAL62 cells_DMSO-treated_Rep1, CAL62 cells_DMSO-treated_Rep2, CAL62 cells_U0126-treated_Rep1, CAL62 cells_U0126-treated_Rep2
    - ID column (index 0, named <empty>): 60715 entries, 60715 distinct; share of entries that look like: Ensembl gene 0.0, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 0.0; share that is an approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.64); character-class patterns ad.d,ad.d,a 0.23; ad.d,ad,a_a 0.21; ad.d,adad,a_a 0.13; ad.d,ad.d,a_a 0.11; ad.d,ad,a 0.07
    - numeric columns: 16 of 16 checked (whole numbers only: 0; with non-whole numbers: 16); non-numeric columns (0): 

  Matching of the manifest's samples against sheet SANTISTEBANPIL_03_norm_counts (17 labels; 16 matched to a manifest sample):
  - response B6: controls 2/2, treated 2/2; rules title
  - response B7: controls 2/2, treated 2/2; rules title
  - response B8: controls 2/2, treated 2/2; rules title
  - response B8:sensitivity: controls 2/2, treated 2/2; rules title
  - response B9: controls 2/2, treated 2/2; rules title
  - response B9:sensitivity: controls 2/2, treated 2/2; rules title
  - sample to label: GSM5729443 (8505c cells_DMSO-treated_Rep1) -> 8505c cells_DMSO-treated_Rep1 [title]; GSM5729451 (8505c cells_DMSO-treated_Rep2) -> 8505c cells_DMSO-treated_Rep2 [title]; GSM5729446 (8505c cells_U0126-treated_Rep1) -> 8505c cells_U0126-treated_Rep1 [title]; GSM5729454 (8505c cells_U0126-treated_Rep2) -> 8505c cells_U0126-treated_Rep2 [title]; GSM5729447 (CAL62 cells_DMSO-treated_Rep1) -> CAL62 cells_DMSO-treated_Rep1 [title]; GSM5729455 (CAL62 cells_DMSO-treated_Rep2) -> CAL62 cells_DMSO-treated_Rep2 [title]; GSM5729450 (CAL62 cells_U0126-treated_Rep1) -> CAL62 cells_U0126-treated_Rep1 [title]; GSM5729458 (CAL62 cells_U0126-treated_Rep2) -> CAL62 cells_U0126-treated_Rep2 [title]; GSM5729445 (8505c cells_10mM-DEL-22379-treated_Rep1) -> 8505c cells_10mM-DEL-22379-treated_Rep1 [title]; GSM5729453 (8505c cells_10mM-DEL-22379-treated_Rep2) -> 8505c cells_10mM-DEL-22379-treated_Rep2 [title]; GSM5729444 (8505c cells_1mM-DEL-22379-treated_Rep1) -> 8505c cells_1mM-DEL-22379-treated_Rep1 [title]; GSM5729452 (8505c cells_1mM-DEL-22379-treated_Rep2) -> 8505c cells_1mM-DEL-22379-treated_Rep2 [title]; GSM5729449 (CAL62 cells_10mM-DEL-22379-treated_Rep1) -> CAL62 cells_10mM-DEL-22379-treated_Rep1 [title]; GSM5729457 (CAL62 cells_10mM-DEL-22379-treated_Rep2) -> CAL62 cells_10mM-DEL-22379-treated_Rep2 [title]; GSM5729448 (CAL62 cells_1mM-DEL-22379-treated_Rep1) -> CAL62 cells_1mM-DEL-22379-treated_Rep1 [title]; GSM5729456 (CAL62 cells_1mM-DEL-22379-treated_Rep2) -> CAL62 cells_1mM-DEL-22379-treated_Rep2 [title]

## GSE137697 / GSE137697_RAW.tar
- tar archive with 6 member files
  - 6 member(s) share one structure (columns, header, ID column and whole-number pattern); each: file (bytes, data rows, column names):
    - GSM4085080_DMSO_rep1.txt.gz (103486 bytes, 15267 rows, columns: DMSO rep1, Symbol)
    - GSM4085081_DMSO_rep2.txt.gz (105783 bytes, 16018 rows, columns: DMSO rep2, Symbol)
    - GSM4085082_100_rep1.txt.gz (101949 bytes, 15620 rows, columns: 100 rep1, Symbol)
    - GSM4085083_100_rep2.txt.gz (99115 bytes, 15443 rows, columns: 100 rep2, Symbol)
    - GSM4085084_400_rep1.txt.gz (100543 bytes, 15614 rows, columns: 400 rep1, Symbol)
    - GSM4085085_400_rep2.txt.gz (99509 bytes, 15589 rows, columns: 400 rep2, Symbol)
    - shape: 15267 data rows x 2 columns; delimiter tab; header row present
    - column names (2): DMSO rep1, Symbol
    - ID column (index 1, named Symbol): 15267 entries, 15250 distinct; share of entries that look like: Ensembl gene 0.0, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 1.0; share that is an approved HGNC symbol 0.93 (approved or previous 0.97; some part of a composite 0.93); character-class patterns ad 0.62; a 0.13; ada 0.11; adad 0.1; ad-ad 0.02
    - numeric columns: 1 of 1 checked (whole numbers only: 0; with non-whole numbers: 1); non-numeric columns (0): 
    - (the ID-column and numeric lines above are those of the first member listed)

  Matching of the manifest's samples against tar members (6 labels; 6 matched to a manifest sample):
  - response B1: controls 2/2, treated 2/2; rules gsm
  - response B1:sensitivity: controls 2/2, treated 2/2; rules gsm
  - sample to label: GSM4085080 (CAL-62_DMSO rep1) -> GSM4085080_DMSO_rep1.txt.gz [gsm]; GSM4085081 (CAL-62_DMSO rep2) -> GSM4085081_DMSO_rep2.txt.gz [gsm]; GSM4085084 (CAL-62_400 nM THZ531 rep1) -> GSM4085084_400_rep1.txt.gz [gsm]; GSM4085085 (CAL-62_400 nM THZ531 rep2) -> GSM4085085_400_rep2.txt.gz [gsm]; GSM4085082 (CAL-62_100 nM THZ531 rep1) -> GSM4085082_100_rep1.txt.gz [gsm]; GSM4085083 (CAL-62_100 nM THZ531 rep2) -> GSM4085083_100_rep2.txt.gz [gsm]

## GSE120176 / GSE120176_RAW.tar
- tar archive with 8 member files
  - 8 member(s) share one structure (columns, header, ID column and whole-number pattern); each: file (bytes, data rows, column names):
    - GSM3395257.txt.gz (106532 bytes, 11900 rows, columns: gene, BCPAP_DMSO_rep1)
    - GSM3395258.txt.gz (106490 bytes, 11900 rows, columns: gene, BCPAP_DMSO_rep2)
    - GSM3395259.txt.gz (106559 bytes, 11900 rows, columns: gene, BCPAP_THZ1_rep1)
    - GSM3395260.txt.gz (106388 bytes, 11900 rows, columns: gene, BCPAP_THZ1_rep2)
    - GSM3395261.txt.gz (103279 bytes, 11513 rows, columns: gene, CAL_62_DMSO_rep1)
    - GSM3395262.txt.gz (103029 bytes, 11513 rows, columns: gene, CAL_62_DMSO_rep2)
    - GSM3395263.txt.gz (103216 bytes, 11513 rows, columns: gene, CAL_62_THZ1_rep1)
    - GSM3395264.txt.gz (103085 bytes, 11513 rows, columns: gene, CAL_62_THZ1_rep2)
    - shape: 11900 data rows x 2 columns; delimiter tab; header row present
    - column names (2): gene, BCPAP_DMSO_rep1
    - ID column (index 0, named gene): 11900 entries, 11900 distinct; share of entries that look like: Ensembl gene 0.0, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 1.0; share that is an approved HGNC symbol 0.84 (approved or previous 0.94; some part of a composite 0.84); character-class patterns ad 0.64; a 0.12; adad 0.12; ada 0.11; adada 0.01
    - numeric columns: 1 of 1 checked (whole numbers only: 0; with non-whole numbers: 1); non-numeric columns (0): 
    - (the ID-column and numeric lines above are those of the first member listed)

  Matching of the manifest's samples against tar members (8 labels; 8 matched to a manifest sample):
  - response B2: controls 2/2, treated 2/2; rules gsm
  - response B3: controls 2/2, treated 2/2; rules gsm
  - sample to label: GSM3395257 (BCPAP_DMSO_rep1) -> GSM3395257.txt.gz [gsm]; GSM3395258 (BCPAP_DMSO_rep2) -> GSM3395258.txt.gz [gsm]; GSM3395259 (BCPAP_THZ1_rep1) -> GSM3395259.txt.gz [gsm]; GSM3395260 (BCPAP_THZ1_rep2) -> GSM3395260.txt.gz [gsm]; GSM3395261 (CAL_62_DMSO_rep1) -> GSM3395261.txt.gz [gsm]; GSM3395262 (CAL_62_DMSO_rep2) -> GSM3395262.txt.gz [gsm]; GSM3395263 (CAL_62_THZ1_rep1) -> GSM3395263.txt.gz [gsm]; GSM3395264 (CAL_62_THZ1_rep2) -> GSM3395264.txt.gz [gsm]

## GSE299493 / GSE299493_TPM.txt.gz
- container: gzip > text
  - shape: 65807 data rows x 7 columns; delimiter tab; header row present
  - column names (7): Ensemble, Cal62_0E_1 TPM, Cal62_0E_2 TPM, Cal62_0E_3 TPM, Cal62_50E_1 TPM, Cal62_50E_2 TPM, Cal62_50E_3 TPM
  - ID column (index 0, named Ensemble): 65807 entries, 39169 distinct; share of entries that look like: Ensembl gene 0.6, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 0.6; share that is an approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); character-class patterns ad 0.6; - 0.4
  - numeric columns: 6 of 6 checked (whole numbers only: 0; with non-whole numbers: 6); non-numeric columns (0): 

  Matching of the manifest's samples against table columns (7 labels; 6 matched to a manifest sample):
  - response B4: controls 3/3, treated 3/3; rules description-contains
  - sample to label: GSM9039776 (CAL62 cells,DMSO,48h,rep1) -> Cal62_0E_1 TPM [description-contains]; GSM9039777 (CAL62 cells,DMSO,48h,rep2) -> Cal62_0E_2 TPM [description-contains]; GSM9039778 (CAL62 cells,DMSO,48h,rep3) -> Cal62_0E_3 TPM [description-contains]; GSM9039779 (CAL62 cells,Erianin 50nM,48h,rep1) -> Cal62_50E_1 TPM [description-contains]; GSM9039780 (CAL62 cells,Erianin 50nM,48h,rep2) -> Cal62_50E_2 TPM [description-contains]; GSM9039781 (CAL62 cells,Erianin 50nM,48h,rep3) -> Cal62_50E_3 TPM [description-contains]

## GSE299493 / GSE299493_raw_counts.txt.gz
- container: gzip > text
  - shape: 65807 data rows x 7 columns; delimiter tab; header row present
  - column names (7): Ensemble, Cal62_0E_1 Read Count, Cal62_0E_2 Read Count, Cal62_0E_3 Read Count, Cal62_50E_1 Read Count, Cal62_50E_2 Read Count, Cal62_50E_3 Read Count
  - ID column (index 0, named Ensemble): 65807 entries, 39169 distinct; share of entries that look like: Ensembl gene 0.6, Ensembl gene with version 0.0, Ensembl with a suffix 0.0, symbol-then-Ensembl 0.0, whole-number ID 0.0, gene-symbol-like 0.6; share that is an approved HGNC symbol 0.0 (approved or previous 0.0; some part of a composite 0.0); character-class patterns ad 0.6; - 0.4
  - numeric columns: 6 of 6 checked (whole numbers only: 6; with non-whole numbers: 0); non-numeric columns (0): 

  Matching of the manifest's samples against table columns (7 labels; 6 matched to a manifest sample):
  - response B4: controls 3/3, treated 3/3; rules description-contains
  - sample to label: GSM9039776 (CAL62 cells,DMSO,48h,rep1) -> Cal62_0E_1 Read Count [description-contains]; GSM9039777 (CAL62 cells,DMSO,48h,rep2) -> Cal62_0E_2 Read Count [description-contains]; GSM9039778 (CAL62 cells,DMSO,48h,rep3) -> Cal62_0E_3 Read Count [description-contains]; GSM9039779 (CAL62 cells,Erianin 50nM,48h,rep1) -> Cal62_50E_1 Read Count [description-contains]; GSM9039780 (CAL62 cells,Erianin 50nM,48h,rep2) -> Cal62_50E_2 Read Count [description-contains]; GSM9039781 (CAL62 cells,Erianin 50nM,48h,rep3) -> Cal62_50E_3 Read Count [description-contains]
