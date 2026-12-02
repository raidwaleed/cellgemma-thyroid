# cellgemma-thyroid

Testing whether Google DeepMind's CellGemma (`google/cellgemma-e4b`) can predict drug responses in 13 thyroid cancer cell lines, scored with a pre-registered rule and compared with GDSC lab sensitivity. Work in progress; nothing here is a finished finding.

**AI assistants and collaborators: read [`CONTEXT.md`](CONTEXT.md) first.** It lists the frozen files (which must not be edited), the honesty and safety rules, and the current status.

- Design (frozen): `notes/PREREGISTRATION.md`
- Main results so far: `results/tierA_runpod/` (raw model outputs) and `results/step4_comparison/ANALYSIS.md` (comparison with GDSC: the pre-registered primary test did not support the hypothesis)
- Check frozen files: `sha256sum -c FROZEN_SHA256SUMS.txt`
- Score the raw outputs: `python scripts/score_cellgemma_outputs.py results/tierA_runpod/cellgemma_raw_outputs.csv results/my_scores`

Large files (model weights, raw GDSC/DepMap downloads) are not stored in git; `CONTEXT.md` section 10 says how to re-fetch them. No license has been chosen yet.
