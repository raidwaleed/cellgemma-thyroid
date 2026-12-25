"""EXPLORATORY: two-panel figure for the Paper #2 thyroid reality-check write-up.
Reads only committed result files. No model or measured data is re-derived."""
import json, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = "/home/user/cellgemma-thyroid"
D2 = REPO + "/results/EXPLORATORY_thyroid_round2/"
D1 = REPO + "/results/EXPLORATORY_thyroid_reality_check/"

pr = json.load(open(D2 + "pair_results.json"))
P = pr["primary"]; R = pr["responses"]
r1 = json.load(open(D1 + "pair_results.json"))

m85 = pd.read_csv(D2 + "percentile_matrix_8505C.csv", index_col=0)
m62 = pd.read_csv(D2 + "percentile_matrix_CAL62.csv", index_col=0)

# assert the CSVs agree with the JSON matrices
for ln, m in (("8505C", m85), ("CAL-62", m62)):
    pl = P["per_line"][ln]
    assert list(m.columns) == pl["responses"], (ln, list(m.columns), pl["responses"])
    got = np.array(m.values, dtype=float)
    want = np.array(pl["pct_matrix_float"], dtype=float)
    assert np.allclose(got, want, atol=1e-12), ln

DRUG_OF = {k: R[k]["drug"].split(" (")[0] for k in R}
P_STR = P["p"]; VERDICT = P["verdict"]
assert P_STR == "5/48" and VERDICT == "NOT SUPPORTED", (P_STR, VERDICT)

fig = plt.figure(figsize=(12.6, 8.2))
gs_top = fig.add_gridspec(1, 2, wspace=0.30, left=0.085, right=0.885, top=0.890, bottom=0.555)
gs_bot = fig.add_gridspec(1, 1, left=0.215, right=0.965, top=0.395, bottom=0.095)

def heat(ax, m, line, letter):
    v = np.array(m.values, dtype=float)
    im = ax.imshow(v, cmap="RdYlBu_r", vmin=0.0, vmax=1.0, aspect="auto")
    cols = ["%s\n(%s)" % (c, DRUG_OF[c]) for c in m.columns]
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, fontsize=8)
    ax.set_yticks(range(len(m.index))); ax.set_yticklabels(list(m.index), fontsize=8.5)
    for i in range(v.shape[0]):
        for j in range(v.shape[1]):
            on_diag = (i == j)
            ax.text(j, i, ("%.3f" % v[i, j]), ha="center", va="center", fontsize=8.5,
                    fontweight="bold" if on_diag else "normal",
                    color="black" if 0.2 < v[i, j] < 0.8 else "white")
            if on_diag:
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fill=False, ec="black", lw=2.2))
    tl = float(__import__("fractions").Fraction(P["per_line"][line]["T_obs"]))
    ax.set_title("%s  %s  (real pairing total T = %.3f; boxed cells)"
                 % (letter, line, tl), fontsize=10, loc="left")
    ax.set_xlabel("measured response (drug actually applied)", fontsize=8.5)
    ax.set_ylabel("prediction used", fontsize=8.5)
    return im

ax1 = fig.add_subplot(gs_top[0, 0]); im = heat(ax1, m85, "8505C", "A")
ax2 = fig.add_subplot(gs_top[0, 1]); heat(ax2, m62, "CAL-62", "B")
cax = fig.add_axes([0.905, 0.555, 0.016, 0.335])
cb = fig.colorbar(im, cax=cax)
cb.set_label("percentile of the fit among the other candidate drugs (lower = better fit)", fontsize=8.0)
cb.ax.tick_params(labelsize=8)

# Panel C: ranks of the true drug, both rounds
rows = []
for k in ("P1", "P2", "S-b"):
    v = r1["pairs"][k]
    if v.get("informative"):
        rows.append(("Round 1", "%s %s" % (v["line"], v["drug"]), int(v["rank"]), v["tier"]))
for k in ("A1", "A3", "B5", "B6", "B1", "B3", "B4", "B7"):
    v = R[k]
    rows.append(("Round 2", "%s %s" % (v["line"], DRUG_OF[k]), int(v["secondary"]["per_drug"][DRUG_OF[k]]["rank"]), "primary"))
ax3 = fig.add_subplot(gs_bot[0, 0])
ys = np.arange(len(rows))[::-1]
cols = ["#2166ac" if r[0] == "Round 2" else "#777777" for r in rows]
ax3.barh(ys, [r[2] for r in rows], color=cols, height=0.62)
ax3.axvline(14, color="#b2182b", lw=1.6, ls="--")
ax3.text(16.5, ys[0] + 0.72, "top 14 (Round 1's success line; chance 0.096)", color="#b2182b", fontsize=8.2, va="center")
ax3.set_yticks(ys); ax3.set_yticklabels(["%s  %s%s" % (r[0].replace("Round ", "R"), r[1], "" if r[3] == "primary" else " [secondary]") for r in rows], fontsize=8.2)
for y, r in zip(ys, rows):
    ax3.text(r[2] + 2, y, str(r[2]), va="center", fontsize=8.2)
ax3.set_xlim(0, 152); ax3.set_xlabel("rank of the applied drug's own prediction among the candidate drugs (1 = best fit; 146 panel drugs, or 147 where the applied drug was added)", fontsize=8.0)
ax3.set_title("C  Every informative response of both locked rounds (Round 1: NOT SUPPORTED; Round 2: %s, exact p = %s = %.3f)"
              % (VERDICT, P_STR, float(__import__("fractions").Fraction(P_STR))), fontsize=10, loc="left")
ax3.spines[["top", "right"]].set_visible(False)

fig.suptitle("EXPLORATORY — thyroid reality checks, Rounds 1 and 2: does CellGemma's predicted response single out the drug that was really applied?",
             fontsize=11.5, y=0.967)
fig.text(0.085, 0.016, "EXPLORATORY, hypothesis-generating. Public GEO data; locked, one-shot analyses. Round 2's exact within-line pairing test (A, B) is the primary endpoint; Round 1's top-14 rule (C, dashed line) is shown for comparison only.",
         fontsize=7.6, color="#444444")
out = sys.argv[1] if len(sys.argv) > 1 else D2 + "fig_thyroid_reality_checks"
fig.savefig(out + ".png", dpi=200, facecolor="white")
fig.savefig(out + ".pdf")
print("wrote", out + ".png", "and", out + ".pdf")
print("rows in panel C:", len(rows), "| Round 2 primary rows:", sum(1 for r in rows if r[0] == "Round 2"))
