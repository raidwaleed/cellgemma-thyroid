# G-gen report (model outputs only; no measured data)

- verdict: **PASS**  (checked 2026-12-25 15:11:00 WITA)
- all 13 conditions x 3 repeats present: True (39 generations)
- bridging combinations (existing vector of the same drug must rank in the top 14 of 146; need 2 of 3):
  - 8505C x Dabrafenib: rank 1 -> ok
  - 8505C x NU7441: rank 1 -> ok
  - CAL-62 x Dabrafenib: rank 1 -> ok
- mean called genes per generation: new 459.3 vs existing 453.3 (1314 generations): within 25%: True
- share of generations stopping at the token cap: new 0.923 vs existing 0.903: within 25%: True
- calls outside the model vocabulary (ignored): 2
- new outputs file sha256: f65420d42234dc53c88b5ac575f7912e7f53e1321e31756c0627ff8a855bef99
