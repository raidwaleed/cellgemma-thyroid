# EXPLORATORY: email DRAFT to the GSE114069 authors (sample key for the dinaciclib count table)

**Status:** DRAFT, **NOT SENT.** Written Tuesday 22 December 2026, about 08:44 WITA by a Claude Code session (AI assistant) for Raidh Shaaz Waleed. Nothing has been sent to anyone; sending is your step. Related: `results/EXPLORATORY_thyroid_reality_check/ANALYSIS.md` (section 5) and `DEVIATIONS.md` (Entry 1).

## Who to send it to (public records only)
- **GEO series contact (the submitter):** Matthew Ringel, Division of Endocrinology, Diabetes, and Metabolism, The Ohio State University Wexner Medical Center and Arthur G. James Comprehensive Cancer Center, Columbus, Ohio. He is also the last author of the paper (Valenciaga et al., JCI Insight 2018, PMID 30135308, doi 10.1172/jci.insight.122225).
- **No email address:** the GEO text record I could read shows none, and I did not guess one. Look for his address on the GEO series page (GSE114069, the contact link) or on the paper's page, or use the Ohio State directory.
- **Worth a cc if you can find their addresses:** the GEO series lists three contributors besides the contact: Anisley Valenciaga (the paper's first author), Ayse S. Yilmaz (Department of Biomedical Informatics) and Lianbo Yu (Center for Biostatistics). The GEO sample records describe the processing (TopHat 2.0.13, featureCounts 1.4.6, limma-voom), so one of them probably made the count table; that is my inference, not a fact. If you write to the first author instead of Dr. Ringel, change the greeting.

## The email (copy from here)

**Subject:** Question about the sample order in GSE114069_FeatureCounts.txt.gz (dinaciclib RNA-seq)

Dear Dr. Ringel,

I am writing about your public dataset GSE114069 ("Transcriptional targeting of oncogene addiction in medullary thyroid cancer [RNA-Seq]", Valenciaga et al., JCI Insight 2018), with one small question about the count file.

The supplementary file GSE114069_FeatureCounts.txt.gz has sixteen sample columns named "Sample 1" to "Sample 16". GEO lists sixteen samples (GSM3132043 to GSM3132058: TT and MZ-CRC-1 cells, vehicle or dinaciclib, 12 h or 24 h, from "TT 12h_0nM_1" to "MZ-CRC-1 24h_20nM_2"), but the file does not say which column belongs to which sample, and I do not want to guess.

Could you tell me which GEO sample each column corresponds to? If the columns simply follow the GEO listing order, a one-line confirmation is all I need. If someone else on your team prepared the count table, please feel free to forward this message.

I am using public thyroid cancer drug-response data in a small exploratory computational analysis that is not yet published. I will cite your paper and the GEO series, and I am glad to acknowledge your help in whatever way you prefer.

Thank you very much for your time, and for sharing the data.

Kind regards,
[Your name]
[Your role and affiliation]
[Your email address]

*(about 200 words)*

## Optional lines you may add or drop
- To help later users of the dataset: "If it is easy to do, it may also help others if the sample key were added to the GEO series description."
- To say more about the purpose: "The analysis compares the measured drug responses with predictions from a published computational model." Leave this out if you prefer to keep the project private; it is not needed to answer the question.
- To get a written record: "If you still have the original sample sheet, or the table that maps the columns to the GEO samples, a copy would be ideal."

## Before you send
1. Fill in the recipient address and the three signature lines, and check the greeting and title (I left the blanks on purpose; I put no personal details in the draft).
2. Do not attach data or results. The question is deliberately neutral: it does not say what we found or which order we need.

## What a reply can and cannot change
- **The locked verdict stays NOT SUPPORTED either way.** The protocol said the dinaciclib pair is unscorable without a documented key, and `DEVIATIONS.md` Entry 1 fixed that reporting rule before any score existed. A reply arrives after the results are known, so it is post hoc.
- **If they say "Sample k is the k-th GEO sample":** I add a dated note that the S12 assumption is now documented (the S12 result of rank 1 for dinaciclib then rests on a confirmed key), and update `ANALYSIS.md` section 5. It stays a sensitivity result.
- **If they send a different key:** I write a small dated script that applies their key (the existing S12 script assumes the GEO listing order), run it once, log it in `DEVIATIONS.md`, and report both versions side by side. The locked verdict still stays as it is.
- **If there is no reply:** nothing changes; S12 stays labelled "assumed column order".
