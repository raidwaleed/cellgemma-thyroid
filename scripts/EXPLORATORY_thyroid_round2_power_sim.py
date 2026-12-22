#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check, ROUND 2 DRAFT: power simulation for the within-line pairing test (Appendix C).

Synthetic numbers only; no CellGemma output and no measured data are used.
Setup: two lines with 4 responses each; matrix entries are panel percentiles (lower = better match). The true drug's
percentile for its own response is drawn as U^g (g=1 no skill, 2 moderate, 3 strong); every other entry is uniform
(optionally shifted by a per-drug "hub" effect on the logit scale). The test sums the four own-response percentiles per
line and compares with all 24 x 24 = 576 re-pairings of drugs to responses within lines (exact, no random numbers
inside the test). For comparison it also counts successes (percentile <= 14/146) over 9 pairs (the 8 plus one extra).
Pairs are treated as independent (optimistic). Run:  python3 -I scripts/EXPLORATORY_thyroid_round2_power_sim.py
"""
import itertools
from math import comb
import numpy as np

rng = np.random.default_rng(20261222)
P4 = np.array(list(itertools.permutations(range(4))))          # 24 x 4


def pairing_p(M1, M2):
    s1 = np.array([sum(M1[p[r], r] for r in range(4)) for p in P4])
    s2 = np.array([sum(M2[p[r], r] for r in range(4)) for p in P4])
    obs = np.trace(M1) + np.trace(M2)
    tot = (s1[:, None] + s2[None, :]).ravel()
    return (tot <= obs + 1e-12).mean()


def sim(g, nsim=6000, hub_sd=0.0):
    ps, cnt3, cnt4, both3, both4 = [], 0, 0, 0, 0
    for _ in range(nsim):
        Ms = []
        for line in range(2):
            M = rng.random((4, 4))
            if hub_sd > 0:
                a = rng.normal(0, hub_sd, 4)[:, None]
                M = 1 / (1 + np.exp(-(np.log(M / (1 - M)) + a)))
            d = rng.random(4) ** g
            for r in range(4):
                M[r, r] = d[r]
            Ms.append(M)
        p = pairing_p(*Ms)
        ps.append(p)
        diag = np.concatenate([np.diag(Ms[0]), np.diag(Ms[1]), [rng.random() ** g]])
        x = int((diag <= 14 / 146).sum())
        c3, c4 = x >= 3, x >= 4
        cnt3 += c3; cnt4 += c4
        both3 += (c3 and p <= 0.05); both4 += (c4 and p <= 0.05)
    ps = np.array(ps)
    return dict(g=g, hub_sd=hub_sd, pairing_p_le_0_05=float((ps <= 0.05).mean()), pairing_p_le_0_01=float((ps <= 0.01).mean()),
                count_ge3_of9=cnt3 / nsim, count_ge4_of9=cnt4 / nsim,
                both_count3_and_pairing05=both3 / nsim, both_count4_and_pairing05=both4 / nsim)


if __name__ == "__main__":
    p = 14 / 146
    tail = lambda k, c: sum(comb(k, i) * p**i * (1 - p)**(k - i) for i in range(c, k + 1))
    print("count test, k=9 nominal chance 0.0959: P(X>=3)=%.4f P(X>=4)=%.4f P(X>=5)=%.4f" % (tail(9, 3), tail(9, 4), tail(9, 5)))
    for g in (1, 2, 3):
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in sim(g).items()})
    print("with drug-side hubness (logit-percentile shift SD 1.0), NO skill (g=1):")
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in sim(1, hub_sd=1.0).items()})
