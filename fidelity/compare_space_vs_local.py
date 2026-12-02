#!/usr/bin/env python3
"""Compare the official HF Space (google/cellgemma) greedy outputs with our local outputs (bf16 reference and fp16-fix / 4-bit candidate).
Usage:  python fidelity/compare_space_vs_local.py --local space_fidelity_fp16fix-2gpu.json --space-dir fidelity/space_outputs [--out report.json]
        python fidelity/compare_space_vs_local.py --selftest
Space outputs: one text file per condition id (A549_trametinib.txt, A549_dasatinib.txt, K562_MYC_knockdown.txt), containing the generated signed-gene text
('+GENE -GENE ...', the 'raw_text' of the Space's final event / the gene list in its output order). No dependencies beyond numpy-free stdlib python.
The verdict thresholds are heuristics chosen by me; they are NOT from the CellGemma preprint."""
import argparse, json, math, sys
from pathlib import Path

def parse(text, drop_last=False):
    seen, out = set(), []
    for t in text.split():
        if len(t) > 1 and t[0] in "+-" and t[1:].upper() not in seen:
            seen.add(t[1:].upper()); out.append(t[0] + t[1:].upper())
    return out[:-1] if drop_last and out else out

def spearman(a, b):
    ga = {t[1:]: i for i, t in enumerate(a)}; gb = {t[1:]: i for i, t in enumerate(b)}
    shared = [g for g in ga if g in gb]
    n = len(shared)
    if n < 3: return float("nan")
    ra = {g: r for r, g in enumerate(sorted(shared, key=ga.get))}; rb = {g: r for r, g in enumerate(sorted(shared, key=gb.get))}
    d2 = sum((ra[g] - rb[g]) ** 2 for g in shared)
    return 1 - 6 * d2 / (n * (n * n - 1))

def rbo(a, b, p=0.9):
    """Rank-biased overlap (truncated, with extrapolation of the final agreement) on signed tokens."""
    k = min(len(a), len(b))
    if k == 0: return float("nan")
    s, A, B = 0.0, set(), set()
    for d in range(1, k + 1):
        A.add(a[d - 1]); B.add(b[d - 1]); s += (p ** (d - 1)) * len(A & B) / d
    agree_k = len(A & B) / k
    return (1 - p) * s + agree_k * p ** k

def pair_metrics(a, b):
    n = min(len(a), len(b)); a, b = a[:n], b[:n]
    A, B = set(a), set(b); ga = {t[1:] for t in a}; gb = {t[1:] for t in b}
    shared_genes = ga & gb
    sa = {t[1:]: t[0] for t in a}; sb = {t[1:]: t[0] for t in b}
    lead = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), n)
    return dict(n_compared=n, identical_leading_tokens=lead, jaccard_signed=len(A & B) / max(1, len(A | B)), jaccard_gene_only=len(ga & gb) / max(1, len(ga | gb)),
                sign_agree_on_shared=(sum(sa[g] == sb[g] for g in shared_genes) / len(shared_genes)) if shared_genes else float("nan"),
                top10_overlap=len(set(a[:10]) & set(b[:10])), spearman_shared=spearman(a, b), rbo_p0_9=rbo(a, b))

def verdict(cid, m_ref, m_cand, tf_ref, tf_cand):
    notes = []; bad = False; warn = False
    if m_ref is not None:
        if m_cand["jaccard_signed"] < m_ref["jaccard_signed"] - 0.10: bad = True; notes.append(f"signed-gene Jaccard vs Space {m_cand['jaccard_signed']:.2f} is >0.10 below the bf16 reference's {m_ref['jaccard_signed']:.2f}")
        elif m_cand["jaccard_signed"] < m_ref["jaccard_signed"] - 0.03: warn = True; notes.append("Jaccard vs Space slightly below the bf16 reference's")
        if m_cand["identical_leading_tokens"] < 0.5 * m_ref["identical_leading_tokens"] and m_ref["identical_leading_tokens"] >= 6: warn = True; notes.append("leading-token agreement with the Space is less than half the bf16 reference's")
    elif m_cand["jaccard_signed"] < 0.5: warn = True; notes.append("no bf16 reference available; absolute Jaccard vs Space below 0.5")
    if tf_cand and tf_ref:
        if tf_cand["top1_agree"] < tf_ref["top1_agree"] - 0.05: bad = True; notes.append(f"teacher-forced top-1 agreement with the Space's tokens {tf_cand['top1_agree']:.1%} vs reference {tf_ref['top1_agree']:.1%}")
        elif tf_cand["top1_agree"] < tf_ref["top1_agree"] - 0.02: warn = True; notes.append("teacher-forced top-1 slightly below reference")
    elif tf_cand and tf_cand["top1_agree"] < 0.90: warn = True; notes.append(f"teacher-forced top-1 agreement with Space {tf_cand['top1_agree']:.1%} (<90%), no reference to compare")
    return ("FAIL" if bad else "WARN" if warn else "PASS"), notes

def compare(local, space_texts, max_tokens=None):
    out = {}; cand = local.get("candidate") or {}; ref = local.get("reference") or {}
    mx = max_tokens or local.get("max_new_tokens")
    for cid, c in cand.items():
        entry = dict(candidate_tokens=c["new_tokens"])
        cl = parse(c["text"], drop_last=(mx is not None and c["new_tokens"] >= mx))
        rl = parse(ref[cid]["text"], drop_last=(mx is not None and ref[cid]["new_tokens"] >= mx)) if cid in ref else None
        entry["cand_vs_ref"] = pair_metrics(rl, cl) if rl else None
        if cid in space_texts:
            sl = parse(space_texts[cid])
            entry["space_signed_genes"] = len(sl)
            entry["space_vs_cand"] = pair_metrics(sl, cl)
            entry["space_vs_ref"] = pair_metrics(sl, rl) if rl else None
            entry["verdict"], entry["notes"] = verdict(cid, entry["space_vs_ref"], entry["space_vs_cand"], (ref.get(cid) or {}).get("tf"), c.get("tf"))
        out[cid] = entry
    return out

def render(rep):
    L = []
    for cid, e in rep.items():
        L.append(f"== {cid} ==")
        f = lambda m: "n/a" if m is None else f"n={m['n_compared']} lead={m['identical_leading_tokens']} Jacc={m['jaccard_signed']:.2f} geneJ={m['jaccard_gene_only']:.2f} sign={m['sign_agree_on_shared']:.2f} top10={m['top10_overlap']}/10 rho={m['spearman_shared']:.2f} RBO={m['rbo_p0_9']:.2f}"
        L.append("  local bf16-ref vs candidate : " + f(e["cand_vs_ref"]))
        if "space_vs_cand" in e:
            L.append("  Space vs local bf16-ref    : " + f(e["space_vs_ref"])); L.append("  Space vs local candidate   : " + f(e["space_vs_cand"]))
            L.append(f"  VERDICT {e['verdict']}" + (": " + "; ".join(e["notes"]) if e["notes"] else ""))
        else: L.append("  (no Space text for this condition)")
    return "\n".join(L)

def selftest():
    S = " ".join(("+" if i % 2 else "-") + f"GENE{i}" for i in range(60))
    ident = {"text": S, "new_tokens": 100, "gene_tokens": []}
    cand_close = " ".join(S.split()[:40] + S.split()[41:] + ["+X1"]); cand_far = " ".join(("+" if i % 2 else "-") + f"OTHER{i}" for i in range(60))
    mk = lambda c, r: dict(max_new_tokens=180, candidate={"c1": dict(text=c, new_tokens=100)}, reference={"c1": dict(text=r, new_tokens=100)})
    rep = compare(mk(S, S), {"c1": S}); assert rep["c1"]["verdict"] == "PASS" and rep["c1"]["space_vs_cand"]["jaccard_signed"] == 1.0
    rep = compare(mk(cand_close, S), {"c1": S}); assert rep["c1"]["verdict"] in ("PASS", "WARN"), rep
    rep = compare(mk(cand_far, S), {"c1": S}); assert rep["c1"]["verdict"] == "FAIL" and rep["c1"]["space_vs_cand"]["jaccard_signed"] == 0.0
    assert math.isclose(spearman(parse(S), parse(S)), 1.0) and math.isclose(rbo(parse(S), parse(S)), 1.0, rel_tol=1e-9)
    assert parse("+a -b +A junk", drop_last=True) == ["+A"]
    print(render(compare(mk(cand_close, S), {"c1": S}))); print("SELFTEST OK")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--local"); ap.add_argument("--space-dir", default=str(Path(__file__).parent / "space_outputs")); ap.add_argument("--out"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: selftest(); sys.exit(0)
    local = json.load(open(a.local)); sd = Path(a.space_dir)
    texts = {p.stem: p.read_text() for p in sd.glob("*.txt")} if sd.is_dir() else {}
    rep = compare(local, texts); print(render(rep))
    if a.out: Path(a.out).write_text(json.dumps(rep, indent=1))
