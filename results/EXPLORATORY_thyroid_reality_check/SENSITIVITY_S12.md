# S12 sensitivity (EXPLORATORY): dinaciclib pairs under an ASSUMED column order

**ASSUMED COLUMN ORDER: column 'Sample k' of the dinaciclib count table is the k-th sample of the GEO listing (GSM3132043 .. GSM3132058). This is an assumption, not a documented fact; the checks below test the cell-line blocks and the replicate pairing only, not which replicate pair is treated.**

Locked headline verdict (computed without P3 and S-c, which are 'data not usable' under protocol 5.1): **NOT SUPPORTED**

Checks (outcome-blind; counts only): K0 layout ok = True
A1 cell-line blocks: 16 of 16 samples closer to their own block (16 required) -> PASS. A2 replicate pairing: 14 of 16 samples have their assumed replicate as nearest neighbour (12 required) -> PASS. Genes used: 16561.

Status: **computed**

| Pair | Informative | Gates | Rank of dinaciclib (of 146) | Top 14? | Same-target class best rank | S11 luck rate (shuffled z) |
|---|---|---|---|---|---|---|
| P3x | True | G0 ok, G1 ok | 1 | True | 1 | 0.123 |
| S-cx | True | G0 ok, G1 ok | 1 | True | 1 | 0.124 |

Descriptive three-pair verdict, as if P3x counted as P3: **SUGGESTIVE** (k = 3 informative, 2 successes; nominal chance of this or better 0.0258; chance with the shuffled-z rates 0.0274). Differs from the locked verdict: **YES**.

This table never replaces the locked verdict. The checks cannot show which replicate pair is treated; that rests on the GEO listing order.
