# Round 3 analysis lock v1 · Operating guide

The [protocol](EXPLORATORY_PROTOCOL_thyroid_round3.md) fixes the decision rules. This guide documents the handoff between later data preparation, generation and the locked scorer. None of the commands below rents hardware, contacts authors, downloads data or submits an inference job.

## Verify the analysis lock

Run at the Git project root with Python 3.12. The reference profiles come from the original repository bundle. The test suite requires pytest. Run in an intact checkout including the local tag.

```sh
git rev-parse thyroid-round3-analysis-v1^{commit}
sha256sum notes/EXPLORATORY_thyroid_round3_LOCK_SHA256.txt
sha256sum --quiet -c notes/EXPLORATORY_thyroid_round3_LOCK_SHA256.txt
python3 -I -B scripts/EXPLORATORY_thyroid_round3.py verify-lock
python3 -I -B -m pytest -q -p no:cacheprovider tests/test_EXPLORATORY_thyroid_round3.py
python3 -I -B scripts/EXPLORATORY_thyroid_round3.py preflight
```

Compare the commit and manifest digest to the separately supplied receipt. At lock time the last command **must stop** because the execution file does not exist. The [38 checks](../tests/test_EXPLORATORY_thyroid_round3.py) include a full grid of artificial calls and synthetic ranks, a separate rank formula, ties, omission and drift checks, changed input rejection and a temporary Git repository to test the order of operations. Artificial values are never saved as study results.

## Steps before spending

1. Verify a suitable untreated TPC-1 matrix and parental KHM-5M source, identities, exposures, independent controls and sample data availability. Qualify all input and analysis code in the [protocol](EXPLORATORY_PROTOCOL_thyroid_round3.md). Confirm model access and test the separate Round 3 runner. The old Round 2 runner is fixed at 13 conditions. Use the same bridge and drift rules as the lock.
2. In a **later separate Git commit**, supply `notes/EXPLORATORY_thyroid_round3_EXECUTION.json` with the following fields. No permissive example is included. The runner and its wrapper must require successful preflight before provisioning or inference. A passing manifest check alone cannot validate study provenance, prove blindness or authorize a payment.
   - `analysis_sha256` is the SHA-256 of the analysis manifest itself. `state` must be `QUALIFIED` after scientific review.
   - `excluded` maps every excluded candidate ID to a nonempty reason with supporting evidence, including other members of underfilled lines. Use an empty object for full eligibility. No additions or relabeling.
   - `generations` is three times the final number of conditions. Keep all bridges, all panel rows for included lines and only eligible extra study rows. Any reduction must be recorded before inference and repriced.
   - `files` maps roles to objects with repository-relative `path` and bytewise `sha256`. Supply at least `qualification`, `baselines`, `structures`, `prompt_hashes`, `runner`, `bridge_checker`, `sample_map`, `readers`, `rank_builder` and `environment`. List every other executable dependency or input manifest as an additional role. Include batch order, version pins, baseline QC and study-specific transformations. Check external assets against the frozen hashes in their reader before use. Keep restricted source data outside distribution packages.
3. Run preflight again. Reconfirm actual rates, stock, access, time limit, teardown and explicit spending approval. The previous generation-only budget does not cover raw sequencing analysis. No inference or model scoring was performed at the analysis lock.

## After generation

All paths below are in `results/EXPLORATORY_thyroid_round3/`. Keep stage artifacts immutable. The guard checks both Git history and current files for the required commits. Independent stage timing and full logs still matter. Local Git alone cannot prove chronology to an external party.

1. Preserve `generations.csv` with at least the original fields `cell_line,drug_name,rep,raw_text,n_up,n_down,finite_ok,error,conc_uM,finished_eos,new_tokens`. Repeats are 0, 1, 2. Preserve the complete generation metadata. The separately qualified bridge checker must write `ggen.json` with `raw_sha256`, `execution_sha256` (of the execution JSON), boolean `passed` and `prompts_verified`, and integer `bridge_ranks` keyed by exact line and drug names joined with a vertical bar. The analysis stage rechecks completeness, counts, bridge rank requirements and drift. It relies on that checker for prompt verification and computation of bridge ranks.
2. Run the same CLI with `capture`. It consumes model-side data only and creates `overlap.json` once. In a separate commit preserve the exact report before treated measurements. The raw and gate file digests are bound to that report. Run `before-measurement` and require success before allowing the blinded measurement process to acquire values.
3. The frozen measurement and rank code supplies `measured_ranks.json` with `overlap_sha256` (of the committed report), `gates` (every admitted ID mapped to PASS, G3_FAIL, G0_FAIL or G1_FAIL, reporting the earliest failure), and `ranks`. The ranks object contains exactly the lines with at least three passing drugs. Each maps prediction IDs to objects keyed by measured IDs. Each inner value is an integer rank, using the prediction row's panel size. Keep all QC evidence, including failures. Preserve separate descriptive sensitivities.
4. Run `score` once. The tool reconstructs the model report, checks its committed bytes, then reserves the attempt in `score_started.json` before reading the measured file. Both tests are written together to `test_result.json`. Preserve and commit the complete audit trail including failed attempts. There is no overwrite option. If a check fails, stop and document the failure before considering any separately versioned work.

## Provenance

Based on archived revision `7c49f1021907d92d7a55d67c611687385ce36521`. The local protocol and logistics review were kept as separate records. These source digests identify the earlier workspace snapshots used for planning. The discovery outputs do not enter either test.

| Historical file | SHA-256 |
|---|---|
| Round 3 draft | `b95efa14978d38b99bfaccf68dadd9b6f8581c1293a2371182c6296c2b3871b3` |
| Readiness report | `50b55b34f81aabfae88d4a9296dd5de1faa3ce0d879c38c627cb42b13e85c1b0` |
| Costing grid | `6c7b37eba0a4fa530b9cbc1c526008f03e7e24feb0991886a49fec684265d14b` |
| Post hoc overlap report | `5ac4ba47569afc463315cd96a4d1800f30595f040587719c8c0774c84b5ffe6b` |
| Discovery sensitivity table | `b18c9f827e69e3f7e7011af9bac610bc67c484a3ce46ef9bfd23b24e88e5d281` |
