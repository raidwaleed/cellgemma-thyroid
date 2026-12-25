"""EXPLORATORY: power of the dose-matched Stage 2 design (7 responses, 3 in 8505C + 4 in CAL-62).

Round 2 ran 4 + 4 responses and enumerated 4! x 4! = 576 joint re-pairings. Stage 2 cannot dose-match the
dabrafenib pair (its dose is in neither the GEO record nor the paper), so it runs 3 + 4 and enumerates
3! x 4! = 144. This script asks what that costs in power, and calibrates both endpoints under no skill.

Matrix entries are percentiles of the fit among the other candidate drugs predicted at the same dose; lower
is a better match. Skill is simulated as diagonal entries drawn as U^g: g = 1 is no skill, larger g pulls the
applied drug's own percentile towards 0. hub_sd adds a per-drug offset on the logit scale, i.e. a drug whose
prediction fits every response, to check the test cannot be fooled by one.

No measured data and no model output is read. Deterministic: fixed seed, exact enumeration of the re-pairings.
"""
import itertools, json, sys
import numpy as np

SEED = 20261225
rng = np.random.default_rng(SEED)
P3 = np.array(list(itertools.permutations(range(3))))          # 6 x 3
P4 = np.array(list(itertools.permutations(range(4))))          # 24 x 4
N_REPAIR = len(P3) * len(P4)                                   # 144


def pairing_p(M3, M4):
    """Exact p: share of the 144 joint re-pairings whose summed percentile is <= the observed diagonal's."""
    s3 = np.array([sum(M3[p[r], r] for r in range(3)) for p in P3])
    s4 = np.array([sum(M4[p[r], r] for r in range(4)) for p in P4])
    obs = np.trace(M3) + np.trace(M4)
    tot = (s3[:, None] + s4[None, :]).ravel()
    return float((tot <= obs + 1e-12).mean())


def sign_p(n_better, n_pairs):
    """One-sided exact sign test: P(at least n_better of n_pairs improve) under a fair coin."""
    from math import comb
    return sum(comb(n_pairs, k) for k in range(n_better, n_pairs + 1)) / 2 ** n_pairs


def sim(g, nsim=20000, hub_sd=0.0, boost=0.0):
    """boost models the secondary endpoint: how much dose-matching helps. The 5 uM percentile of a response is
    drawn U(0,1); its dose-matched percentile is drawn U(0,1)**(1+boost), so boost = 0 means dose does not matter
    (each response is a fair coin) and larger boost pulls the dose-matched percentile towards a better fit."""
    ps, better, pass_, sugg, sign_hit = [], [], 0, 0, 0
    for _ in range(nsim):
        Ms, diag = [], []
        for n in (3, 4):
            M = rng.random((n, n))
            if hub_sd > 0:
                a = rng.normal(0, hub_sd, n)[:, None]
                M = 1 / (1 + np.exp(-(np.log(M / (1 - M)) + a)))
            d = rng.random(n) ** g
            for r in range(n):
                M[r, r] = d[r]
            Ms.append(M); diag.append(d)
        p = pairing_p(*Ms)
        ps.append(p)
        pass_ += p <= 0.01; sugg += p <= 0.05
        # secondary: 5 uM vs dose-matched percentile for each of the 7 responses
        old = rng.random(7)
        dm_eff = rng.random(7) ** (1 + boost)
        nb = int((dm_eff < old).sum())
        better.append(nb)
        sign_hit += sign_p(nb, 7) <= 0.05
    ps = np.array(ps)
    return dict(g=g, hub_sd=hub_sd, boost=boost, nsim=nsim,
                pairing_PASS_rate=pass_ / nsim, pairing_SUGGESTIVE_rate=sugg / nsim,
                pairing_p_median=float(np.median(ps)), pairing_p_min=float(ps.min()),
                mean_n_better_of_7=float(np.mean(better)), sign_test_reject_rate=sign_hit / nsim)


if __name__ == "__main__":
    out = {"seed": SEED, "n_repairings": N_REPAIR, "min_reachable_p": 1 / N_REPAIR,
           "PASS_reachable": 1 / N_REPAIR <= 0.01, "rows": []}
    print("re-pairings %d | smallest reachable p = %.5f | PASS (<=0.01) reachable: %s"
          % (N_REPAIR, 1 / N_REPAIR, 1 / N_REPAIR <= 0.01))
    print("\n%-5s %-8s %-7s | %-9s %-11s %-9s | %-9s %s"
          % ("g", "hub_sd", "boost", "PASS", "SUGGESTIVE", "median p", "n_better", "sign p<=.05"))
    for g, hub, boost in [(1, 0.0, 0.0), (1, 1.0, 0.0), (1.5, 0.0, 0.0), (2, 0.0, 0.0), (2, 1.0, 0.0),
                          (3, 0.0, 0.0), (4, 0.0, 0.0), (1, 0.0, 1.0), (1, 0.0, 3.0), (1, 0.0, 9.0)]:
        r = sim(g, hub_sd=hub, boost=boost)
        out["rows"].append(r)
        print("%-5s %-8s %-7s | %-9.3f %-11.3f %-9.3f | %-9.2f %.3f"
              % (g, hub, boost, r["pairing_PASS_rate"], r["pairing_SUGGESTIVE_rate"], r["pairing_p_median"],
                 r["mean_n_better_of_7"], r["sign_test_reject_rate"]))
    print("\nsign test, one-sided exact, 7 pairs: p for k of 7 improving")
    out["sign_table"] = {str(k): sign_p(k, 7) for k in range(8)}
    print("  " + "  ".join("%d:%.4f" % (k, sign_p(k, 7)) for k in range(4, 8)))
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=1)
        print("\nwrote", sys.argv[1])
