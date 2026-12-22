#!/usr/bin/env python3
"""EXPLORATORY thyroid reality check: analysis script.

Protocol (read it first): notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md  (every number below comes from it).
Question: does CellGemma's predicted response (5 uM) for the drug that was really applied rank in the top 14 of 146
candidate drugs when matched against the MEASURED response of the same thyroid cell line (public GEO data)?

Two stages (nothing else is needed; no step asks a human for a decision):
  fetch  Download the public GEO files, hash them, check their format, and parse each pair into a canonical log2
         matrix kept in the cache. Prints STRUCTURE only (sizes, shapes, which columns were assigned); never prints
         expression values; never reads any CellGemma output. May be repeated after a parser fix (log it in
         DEVIATIONS.md).
  score  Data-quality gates, scoring, secondary endpoints and the verdict. Runs ONCE; a second run needs
         --allow-rerun "reason" and is logged.
Both stages refuse to run unless the locked files still match notes/EXPLORATORY_thyroid_reality_check_LOCK_SHA256.txt
(--no-lock-check "reason" overrides and is logged).

Run:  python3 -I scripts/EXPLORATORY_thyroid_reality_check.py fetch
      python3 -I scripts/EXPLORATORY_thyroid_reality_check.py score
"""
from __future__ import annotations

import argparse, gzip, hashlib, io, json, math, os, platform, re, shutil, subprocess, sys, time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import special, stats
from scipy.stats import rankdata

try:
    from zoneinfo import ZoneInfo
    WITA = ZoneInfo("Asia/Makassar")
except Exception:                                   # no tz database available
    WITA = timezone(timedelta(hours=8))

REPO = Path(__file__).resolve().parents[1]
RES = REPO / "results" / "EXPLORATORY_thyroid_reality_check"
MAPDIR = REPO / "data" / "EXPLORATORY_thyroid_reality_check"
CACHE = Path(os.environ.get("CELLGEMMA_CACHE_DIR", REPO / ".cache")) / "thyroid_reality_check"
LOCK_FILE = REPO / "notes" / "EXPLORATORY_thyroid_reality_check_LOCK_SHA256.txt"
PROTOCOL = "notes/EXPLORATORY_PROTOCOL_thyroid_reality_check.md"

RAW_OUTPUTS = ["results/tierA_runpod/cellgemma_raw_outputs.csv", "results/rest_gdsc2_runpod/cellgemma_raw_outputs.csv"]
PANEL_CSV = "drug_panel.csv"
TOP = 14                 # success = true drug at rank <= 14 of 146 (top 10%)
MIN_U = 5000             # gate G0
KEEP_FRAC = 0.60         # gene filter: keep the 60% most highly expressed genes of the pair's samples
R_SB_MIN = 0.50          # gate G1 (Spearman-Brown reliability of the measured contrast)
MPAS_MIN_PRESENT = 6     # gate G2
MPAS_FRAC_DOWN = 0.70
SEED = 20261222          # base seed for every random draw (S11 only; the primary endpoint uses no random numbers)
N_PERM = 10000           # S11: number of gene-order shuffles of z per pair
MPAS = ["PHLDA1", "SPRY2", "SPRY4", "DUSP4", "DUSP6", "CCND1", "EPHA2", "EPHA4", "ETV4", "ETV5"]  # Wagle 2018, Methods

GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"
GEO_CAT = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief"
DATASETS = {
    "GSE171483": dict(kind="series_matrix", scale="array",
                      url=GEO_FTP + "/GSE171nnn/GSE171483/matrix/GSE171483_series_matrix.txt.gz"),
    "GSE217620": dict(kind="xlsx", scale="auto",
                      url=GEO_FTP + "/GSE217nnn/GSE217620/suppl/GSE217620_Cal62_Niraparib_counts.xlsx"),
    "GSE114069": dict(kind="table", scale="auto",
                      url=GEO_FTP + "/GSE114nnn/GSE114069/suppl/GSE114069_FeatureCounts.txt.gz"),
    "GSE178267": dict(kind="table", scale="rpkm",
                      url=GEO_FTP + "/GSE178nnn/GSE178267/suppl/GSE178267_expression.8505C.xls.gz"),
}
# ctrl / trt: items that must ALL occur in a sample's label as whole runs of "fine tokens" (lower-case; split at every
# non-alphanumeric character and at every letter/digit boundary, so "24h" = "24","h" and "TT12h" = "tt","12","h").
# An item may be a tuple of alternative spellings. The replicate number is the last purely numeric token left once the
# matched items are removed. m = replicates per arm. If the columns cannot be assigned unambiguously the pair is
# "data not usable" (no guessing).
CTRL_WORDS = ("dmso", "control", "ctrl", "vehicle")
PAIRS = {
    "P1": dict(tier="primary", line="B-CPAP", drug="Dabrafenib", series="GSE171483", m=3, ctrl=[CTRL_WORDS],
               trt=["dabrafenib"], braf=True, note="dabrafenib 2 uM, 48 h, Clariom S array"),
    "P2": dict(tier="primary", line="CAL-62", drug="Niraparib", series="GSE217620", m=2, ctrl=[CTRL_WORDS],
               trt=[("niraparib", "nira", "zejula", "mk4827")], braf=False,
               note="niraparib; dose assumed 5 uM, time unknown"),
    "P3": dict(tier="primary", line="TT", drug="Dinaciclib", series="GSE114069", m=2,
               ctrl=["tt", ("24h", "24hr"), "0nm"], trt=["tt", ("24h", "24hr"), "10nm"], braf=False,
               note="dinaciclib 10 nM, 24 h"),
    "S-a": dict(tier="secondary", line="8505C", drug="PLX-4720", series="GSE178267", m=2,
                ctrl=["8505c", "par", ("ut", "dmso", "untreated", "control")], trt=["8505c", "par", "vem2um"],
                braf=True, note="vemurafenib 2 uM, 24 h, RPKM only; PLX-4720 stands in"),
    "S-b": dict(tier="secondary", line="B-CPAP", drug="PLX-4720", series="GSE171483", m=3, ctrl=[CTRL_WORDS],
                trt=["vemurafenib"], braf=True, note="vemurafenib 20 uM, 48 h; PLX-4720 stands in"),
    "S-c": dict(tier="secondary", line="TT", drug="Dinaciclib", series="GSE114069", m=2,
                ctrl=["tt", ("12h", "12hr"), "0nm"], trt=["tt", ("12h", "12hr"), "10nm"], braf=False,
                note="dinaciclib 10 nM, 12 h"),
}
# Same-target classes for S3 (protocol section 4; all members have CellGemma outputs; chance 0.263 / 0.335 / 0.183).
SAME_TARGET = {
    "Dabrafenib": ("Dabrafenib", "SB590885", "PLX-4720"),
    "PLX-4720": ("Dabrafenib", "SB590885", "PLX-4720"),
    "Niraparib": ("Niraparib", "Olaparib", "Veliparib", "Rucaparib"),
    "Dinaciclib": ("Dinaciclib", "RO-3306"),
}
PRIMARY = ["P1", "P2", "P3"]


class DataNotUsable(Exception):
    pass


# ----------------------------------------------------------------------------------------------------------------------
# small utilities
# ----------------------------------------------------------------------------------------------------------------------
def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def now_wita() -> str:
    return datetime.now(WITA).strftime("%Y-%m-%d %H:%M:%S WITA")


def fine_tokens(s) -> list[str]:
    """Lower-case; split at every non-alphanumeric character and at every letter/digit boundary."""
    return re.findall(r"[a-z]+|[0-9]+", str(s).lower())


class Hgnc:
    """Approved HGNC symbol (case-insensitive) first, else a UNIQUE previous symbol, else None. Aliases are never used.
    Also maps Entrez and Ensembl gene IDs (used only if a data file carries IDs instead of symbols)."""

    def __init__(self, path=None):
        path = Path(path) if path else MAPDIR / "hgnc_symbol_map.tsv"
        df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
        self.approved, self.prev = {}, {}
        for s in df.symbol:
            self.approved.setdefault(s.upper(), set()).add(s)
        for s, pv in zip(df.symbol, df.prev_symbols):
            for p in pv.split("|"):
                if p:
                    self.prev.setdefault(p.upper(), set()).add(s)
        self.entrez = {e: s for s, e in zip(df.symbol, df.entrez_id) if e}
        self.ensembl = {e: s for s, e in zip(df.symbol, df.ensembl_gene_id) if e}
        self.sha256 = sha256_file(path)

    def map_symbol(self, token):
        t = str(token).strip().upper()
        a = self.approved.get(t)
        if a is not None:
            return next(iter(a)) if len(a) == 1 else None
        p = self.prev.get(t)
        if p is not None and len(p) == 1:
            return next(iter(p))
        return None


# ----------------------------------------------------------------------------------------------------------------------
# statistics (protocol section 5.5, 6, 7, 8)
# ----------------------------------------------------------------------------------------------------------------------
def trigamma_inverse(x: float) -> float:
    """Solve trigamma(y) = x by Newton's method (same algorithm as limma::trigammaInverse)."""
    x = float(x)
    if x > 1e7:
        return 1.0 / math.sqrt(x)
    if x < 1e-6:
        return 1.0 / x
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = float(special.polygamma(1, y))
        dif = tri * (1.0 - tri / x) / float(special.polygamma(2, y))
        y += dif
        if -dif / y < 1e-8:
            break
    return y


def fit_f_dist(s2, df1: float):
    """Method-of-moments prior (s0^2, d0) for the gene variances s2 with df1 residual degrees of freedom (Smyth 2004)."""
    s2 = np.asarray(s2, float)
    s2 = s2[np.isfinite(s2)]
    med = float(np.median(s2))
    if med == 0:
        med = 1.0
    s2 = np.maximum(s2, 1e-5 * med)
    e = np.log(s2) - float(special.digamma(df1 / 2)) + math.log(df1 / 2)
    emean = float(e.mean())
    evar = float(((e - emean) ** 2).sum() / (len(e) - 1)) - float(special.polygamma(1, df1 / 2))
    if evar > 0:
        d0 = 2.0 * trigamma_inverse(evar)
        s02 = math.exp(emean + float(special.digamma(d0 / 2)) - math.log(d0 / 2))
    else:
        d0, s02 = math.inf, math.exp(emean)
    return s02, d0


def moderated_t(Y, tcols, ccols, prior=None):
    """Two-group empirical-Bayes moderated t of (treated - control) for every row of Y (genes x samples, log2 scale)."""
    Y = np.asarray(Y, float)
    Yt, Yc = Y[:, tcols], Y[:, ccols]
    nT, nC = Yt.shape[1], Yc.shape[1]
    d = Yt.mean(1) - Yc.mean(1)
    ss = ((Yt - Yt.mean(1, keepdims=True)) ** 2).sum(1) + ((Yc - Yc.mean(1, keepdims=True)) ** 2).sum(1)
    f = nT + nC - 2
    s2 = ss / f
    if prior is None:
        s02, d0 = fit_f_dist(s2, f)
    else:
        d0, s02 = prior
    s2p = np.full_like(s2, s02) if math.isinf(d0) else (d0 * s02 + f * s2) / (d0 + f)
    z = d / np.sqrt(s2p * (1.0 / nT + 1.0 / nC))
    return dict(z=z, d=d, s2=s2, s2_post=s2p, d0=d0, s02=s02, f=f)


def rank_vec_unit(v):
    r = rankdata(np.asarray(v, float), method="average")
    r = r - r.mean()
    return r / np.linalg.norm(r)


def rank_rows_unit(M):
    """Rows -> average ranks, centred, unit length. Dot product of two such vectors = Spearman correlation."""
    Rk = rankdata(np.asarray(M), axis=1, method="average")
    Rk = Rk - Rk.mean(axis=1, keepdims=True)
    n = np.linalg.norm(Rk, axis=1, keepdims=True)
    n[n == 0] = np.inf                       # constant row (no calls) -> correlation 0
    return Rk / n


def rank_pessimistic(rho, i) -> int:
    """Rank of element i (1 = best, highest rho); ties count against it."""
    return int((np.asarray(rho) >= rho[i]).sum())


def reliability(Yu, tcols, ccols):
    """Mean pairwise Spearman correlation between per-replicate contrasts and its Spearman-Brown full-design value."""
    m = len(tcols)
    con = [Yu[:, tcols[i]] - Yu[:, ccols[i]] for i in range(m)]
    rs = [float(stats.spearmanr(con[i], con[j]).statistic) for i in range(m) for j in range(i + 1, m)]
    r = float(np.mean(rs))
    return r, (0.0 if r <= 0 else m * r / (1 + (m - 1) * r))


def gate_mpas(z: pd.Series) -> dict:
    present = [g for g in MPAS if g in z.index]
    if len(present) < MPAS_MIN_PRESENT:
        return dict(ok=False, n_present=len(present), frac_down=None, reason="fewer than %d MPAS genes present" % MPAS_MIN_PRESENT)
    frac = float(np.mean([z[g] < 0 for g in present]))
    return dict(ok=bool(frac >= MPAS_FRAC_DOWN - 1e-12), n_present=len(present), frac_down=frac)


def binom_tail(k: int, m: int, p: float) -> float:
    return sum(math.comb(k, i) * p ** i * (1 - p) ** (k - i) for i in range(m, k + 1))


def verdict(k: int, successes: int) -> str:
    """Protocol section 8."""
    if k <= 1:
        return "NO VERDICT"
    if k == 3:
        return "PASS" if successes == 3 else ("SUGGESTIVE" if successes == 2 else "NOT SUPPORTED")
    if k == 2:
        return "PASS" if successes == 2 else "NOT SUPPORTED"
    raise ValueError("k must be 0..3")


def exact_sum_rank_p(ranks, N: int = 146) -> float:
    """P(sum of len(ranks) independent uniform ranks on 1..N <= observed sum) by exact convolution."""
    k = len(ranks)
    dist = np.ones(N) / N
    for _ in range(k - 1):
        dist = np.convolve(dist, np.ones(N) / N)
    return float(dist[: int(sum(ranks)) - k + 1].sum())


def poisson_binomial_tail(ps, m: int) -> float:
    """P(at least m successes) for independent trials with success probabilities ps (exact)."""
    dist = np.array([1.0])
    for p in ps:
        new = np.zeros(len(dist) + 1)
        new[:-1] += dist * (1.0 - p)
        new[1:] += dist * p
        dist = new
    return float(dist[m:].sum())


def permutation_null_ranks(Ru: np.ndarray, di: int, n: int, seed: int, n_perm: int = None, chunk: int = 400) -> np.ndarray:
    """S11. Shuffle the gene order of z (its ranks are then a random permutation of 1..n) n_perm times and return the
    pessimistic rank of the true drug each time. Ru: (drugs x n) rank-unit prediction matrix."""
    n_perm = N_PERM if n_perm is None else n_perm
    rng = np.random.default_rng(seed)
    c = np.arange(1, n + 1, dtype=float)
    c -= c.mean()
    c /= np.linalg.norm(c)
    out = np.empty(n_perm, dtype=np.int64)
    for s0 in range(0, n_perm, chunk):
        k = min(chunk, n_perm - s0)
        Z = c[rng.permuted(np.tile(np.arange(n), (k, 1)), axis=1)].T      # (n, k): each column a shuffled copy of c
        rho = Ru @ Z
        out[s0:s0 + k] = (rho >= rho[di]).sum(axis=0)
    return out


def class_chance(A: int, N: int = 146, top: int = TOP) -> float:
    return 1.0 - math.comb(N - A, top) / math.comb(N, top)


def same_target_class(drug: str, candidates) -> list[str]:
    have = set(candidates)
    members = [d for d in SAME_TARGET[drug] if d in have]
    assert drug in members, "true drug %s is not among the candidates" % drug
    return members


# ----------------------------------------------------------------------------------------------------------------------
# CellGemma side (protocol section 6)
# ----------------------------------------------------------------------------------------------------------------------
def ordered_votes(text, map_symbol) -> dict:
    """Frozen parse rules (upper-case; first occurrence of a raw symbol wins; stray tokens ignored), then HGNC mapping;
    if two raw symbols map to the same approved symbol, the first-listed one counts."""
    seen, out = set(), {}
    for t in str(text).split():
        if len(t) > 1 and t[0] in "+-":
            g = t[1:].upper()
            if g in seen:
                continue
            seen.add(g)
            m = map_symbol(g)
            if m is None or m in out:
                continue
            out[m] = 1.0 if t[0] == "+" else -1.0
    return out


def build_predictions(hg: Hgnc, repo: Path = REPO) -> dict:
    cols = ["cell_line", "drug_name", "conc_uM", "rep", "raw_text"]
    R = pd.concat([pd.read_csv(repo / p, usecols=cols) for p in RAW_OUTPUTS], ignore_index=True)
    assert R.conc_uM.nunique() == 1 and float(R.conc_uM.iloc[0]) == 5.0
    assert R.groupby(["cell_line", "drug_name"]).size().eq(3).all()
    panel = pd.read_csv(repo / PANEL_CSV).drop_duplicates("drug_name")
    is_cand = R.drug_name.isin(set(panel.drug_name)).to_numpy()
    is_dmso = (R.drug_name == "DMSO").to_numpy()
    memo: dict = {}

    def mp(g):
        if g not in memo:
            memo[g] = hg.map_symbol(g)
        return memo[g]

    votes = [ordered_votes(t, mp) for t in R.raw_text]
    vocab = sorted({g for v, c in zip(votes, is_cand) if c for g in v})
    vidx = {g: i for i, g in enumerate(vocab)}
    lines = sorted(R.cell_line.unique())
    drugs = sorted(R.drug_name[is_cand].unique())
    didx = {d: i for i, d in enumerate(drugs)}
    P = {l: np.zeros((len(drugs), len(vocab)), np.float32) for l in lines}
    DM = {l: np.zeros(len(vocab), np.float32) for l in lines}
    for i, (l, d, v) in enumerate(zip(R.cell_line, R.drug_name, votes)):
        if is_cand[i]:
            row = P[l][didx[d]]
        elif is_dmso[i]:
            row = DM[l]
        else:
            continue
        for g, s in v.items():
            j = vidx.get(g)
            if j is not None:
                row[j] += s / 3.0
    return dict(vocab=vocab, vidx=vidx, lines=lines, drugs=drugs, didx=didx, P=P, DMSO=DM, panel=panel,
                n_generations=int(len(R)), n_candidates=len(drugs))


# ----------------------------------------------------------------------------------------------------------------------
# measured side: fetch + parse (protocol section 5)
# ----------------------------------------------------------------------------------------------------------------------
def download(url: str, dest: Path, tries: int = 4) -> None:
    import requests
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for i in range(tries):
        try:
            with requests.get(url, stream=True, timeout=180) as r:
                r.raise_for_status()
                with open(dest, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            return
        except Exception as e:                      # network error: back off and retry
            last = e
            time.sleep(2 ** (i + 1))
    raise DataNotUsable("download failed: %r" % (last,))


def parse_catalogue(text: str) -> dict:
    titles, cur = {}, None
    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            cur = line.split(" = ", 1)[1].strip()
        elif line.startswith("!Sample_title = ") and cur:
            titles[cur] = line.split(" = ", 1)[1].strip()
    return titles


def read_series_matrix(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    meta, lines, grab = {}, [], False
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                grab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if grab:
                lines.append(line)
            elif line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession"):
                k, *vals = line.rstrip("\n").split("\t")
                meta[k] = [v.strip('"') for v in vals]
    if not lines:
        raise DataNotUsable("series matrix has no table")
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0, quotechar='"')
    df.index = df.index.astype(str)
    return df, dict(zip(meta.get("!Sample_geo_accession", []), meta.get("!Sample_title", [])))


def read_text_table(path) -> pd.DataFrame:
    raw = Path(path).read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    if raw[:4] == b"\xd0\xcf\x11\xe0":
        raise DataNotUsable("binary .xls (OLE2) file; the xlrd package is not part of the locked environment")
    if raw[:4] == b"PK\x03\x04":
        return pd.read_excel(io.BytesIO(raw), sheet_name=0, engine="openpyxl")
    lines = raw.decode("utf-8", errors="replace").split("\n")
    skip = 0
    while skip < len(lines) and lines[skip].startswith("#"):
        skip += 1
    return pd.read_csv(io.StringIO("\n".join(lines[skip:])), sep="\t", low_memory=False)


ID_PREF = ["symbol", "gene_symbol", "gene_short_name", "gene_name", "genesymbol", "gene", "geneid", "gene_id", "id", "tracking_id"]


def pick_id_column(df: pd.DataFrame):
    low = {c: str(c).strip().lower().replace(" ", "_") for c in df.columns}
    for pref in ID_PREF:
        for c, l in low.items():
            if l == pref:
                return c
    for c in df.columns:
        if not pd.api.types.is_numeric_dtype(df[c]):
            return c
    return df.columns[0]


def _find_seq(tk: list[str], seq: list[str]) -> int:
    n = len(seq)
    for i in range(len(tk) - n + 1):
        if tk[i:i + n] == seq:
            return i
    return -1


def assign_columns(labels: dict, req_ctrl, req_trt, m: int):
    """labels {column: label}. A label belongs to an arm if every required item occurs in it as a whole run of fine
    tokens (an item may be a tuple of alternative spellings). The replicate number is the last purely numeric token left
    once the matched items are removed. Returns (control columns, treated columns), each ordered by replicate 1..m, or
    raises DataNotUsable (no guessing)."""
    out = {}
    for arm, req in (("control", req_ctrl), ("treated", req_trt)):
        hits: dict = {}
        for col, lab in labels.items():
            tk = fine_tokens(lab)
            drop, ok = set(), True
            for item in req:
                alts = item if isinstance(item, (tuple, list)) else (item,)
                found = None
                for a in alts:
                    seq = fine_tokens(a)
                    i = _find_seq(tk, seq)
                    if i >= 0:
                        found = range(i, i + len(seq))
                        break
                if found is None:
                    ok = False
                    break
                drop.update(found)
            if not ok:
                continue
            rest = [t for j, t in enumerate(tk) if j not in drop and t.isdigit()]
            if rest:
                hits.setdefault(int(rest[-1]), []).append(col)
        if sorted(hits) != list(range(1, m + 1)) or any(len(v) != 1 for v in hits.values()):
            raise DataNotUsable("cannot assign %s columns unambiguously (replicates found: %s)" % (
                arm, {k: len(v) for k, v in sorted(hits.items())}))
        out[arm] = [hits[i][0] for i in range(1, m + 1)]
    if set(out["control"]) & set(out["treated"]):
        raise DataNotUsable("a column matches both arms")
    return out["control"], out["treated"]


def to_log2(X: pd.DataFrame, scale: str):
    """Returns (log2 matrix, branch name). counts -> log2((c+0.5)/(N+1)*1e6) with N = sample total; rpkm -> log2(x+1)."""
    vals = X.to_numpy(float)
    if scale == "array":
        med, mx = float(np.nanmedian(vals)), float(np.nanmax(vals))
        if not (2 <= med <= 16) or mx > 40:
            raise DataNotUsable("array values do not look like log2 RMA values (outside the expected range)")
        return X.astype(float), "array_log2"
    if np.nanmin(vals) < 0:
        raise DataNotUsable("negative values in a counts/RPKM table")
    finite = vals[np.isfinite(vals)]
    is_int = bool(np.all(np.abs(finite - np.round(finite)) < 1e-9)) and float(finite.max()) >= 100
    branch = "counts" if (scale == "counts" or (scale == "auto" and is_int)) else "rpkm"
    if branch == "counts":
        N = np.nansum(vals, axis=0)
        return pd.DataFrame(np.log2((vals + 0.5) / (N + 1.0) * 1e6), index=X.index, columns=X.columns), "counts_logcpm"
    return pd.DataFrame(np.log2(vals + 1.0), index=X.index, columns=X.columns), "rpkm_log2"


def collapse_by_symbol(sym: pd.Series, Y: pd.DataFrame) -> pd.DataFrame:
    """Drop unmapped rows; if several rows share a symbol keep the one with the highest mean (ties: first in file)."""
    d = Y.copy()
    d["__sym"] = sym.to_numpy()
    d["__mean"] = Y.mean(axis=1).to_numpy()
    d["__ord"] = np.arange(len(d))
    d = d[d["__sym"].notna()]
    d = d.sort_values(["__sym", "__mean", "__ord"], ascending=[True, False, True]).drop_duplicates("__sym")
    out = d.drop(columns=["__mean", "__ord"]).set_index("__sym")
    out.index.name = None
    return out


def parse_pair(pid: str, cfg: dict, raw: dict, hg: Hgnc, probe_map: dict | None, catalogue: dict | None):
    """raw = dict(df=DataFrame, titles={GSM: title}); returns (canonical DataFrame [C1..Cm,T1..Tm], meta)."""
    df, titles = raw["df"], dict(raw.get("titles") or {})
    if catalogue:
        titles.update({k: v for k, v in catalogue.items() if k not in titles})
    m, scale = cfg["m"], DATASETS[cfg["series"]]["scale"]
    kind = DATASETS[cfg["series"]]["kind"]
    if kind == "series_matrix":
        id_vals = pd.Series(df.index.astype(str), index=df.index)
        sample_cols = [c for c in df.columns]
        idcol = "(row names)"
    else:
        idcol = pick_id_column(df)
        id_vals = df[idcol].astype(str)
        sample_cols = [c for c in df.columns if c != idcol]
    labels = {c: (titles.get(str(c), str(c)) if re.fullmatch(r"GSM\d+", str(c)) else str(c)) for c in sample_cols}
    ccols, tcols = assign_columns(labels, cfg["ctrl"], cfg["trt"], m)
    used = ccols + tcols
    X = df[used].apply(pd.to_numeric, errors="coerce")
    if X.isna().to_numpy().mean() > 0.05:
        raise DataNotUsable("more than 5% non-numeric values in the assigned columns")
    X = X.fillna(0.0) if scale != "array" else X
    Ylog, branch = to_log2(X, scale)
    if branch == "array_log2":                       # rows with a missing value in any used sample are dropped
        keep = Ylog.notna().all(axis=1).to_numpy()
        Ylog, id_vals = Ylog[keep], id_vals[keep]
    # --- symbols
    if kind == "series_matrix":
        if probe_map is None:
            raise DataNotUsable("no probe map for this array")
        sym = id_vals.map(probe_map)
        idtype = "array probe -> symbol (GPL23159 map)"
    else:
        ids = id_vals.str.strip()
        if ids.str.match(r"ENSG\d+").mean() > 0.7:
            sym, idtype = ids.str.replace(r"\.\d+$", "", regex=True).map(hg.ensembl), "Ensembl gene ID"
        elif ids.str.fullmatch(r"\d+").mean() > 0.7:
            sym, idtype = ids.map(hg.entrez), "Entrez gene ID"
        else:
            sym, idtype = ids.map(hg.map_symbol), "gene symbol"
    cov = float(sym.notna().mean())
    if cov < 0.30:
        raise DataNotUsable("only %.1f%% of row IDs could be mapped to HGNC symbols (%s)" % (100 * cov, idtype))
    Yg = collapse_by_symbol(sym, Ylog)
    Yg.columns = ["C%d" % i for i in range(1, m + 1)] + ["T%d" % i for i in range(1, m + 1)]
    meta = dict(pair=pid, series=cfg["series"], id_column=str(idcol), id_type=idtype, scale_branch=branch,
                n_rows_in_file=int(len(df)), mapped_fraction=round(cov, 4), n_genes_after_collapse=int(len(Yg)),
                control_columns=[str(c) for c in ccols], treated_columns=[str(c) for c in tcols],
                control_labels=[labels[c] for c in ccols], treated_labels=[labels[c] for c in tcols])
    return Yg, meta


# ----------------------------------------------------------------------------------------------------------------------
# scoring (protocol sections 6-9)
# ----------------------------------------------------------------------------------------------------------------------
def analyse_pair(pid: str, cfg: dict, canon: pd.DataFrame, pred: dict) -> tuple[dict, dict | None]:
    """Gates first; scores only if every gate passes. Returns (result dict, scoring bundle or None)."""
    m = cfg["m"]
    C = ["C%d" % i for i in range(1, m + 1)]
    T = ["T%d" % i for i in range(1, m + 1)]
    res = dict(pair=pid, tier=cfg["tier"], line=cfg["line"], drug=cfg["drug"], series=cfg["series"], note=cfg["note"])
    genes = [g for g in canon.index if g in pred["vidx"]]
    Y = canon.loc[genes, C + T]
    mean = Y.mean(axis=1).to_numpy()
    order = sorted(range(len(genes)), key=lambda i: (-mean[i], genes[i]))
    n_keep = int(KEEP_FRAC * len(genes) + 0.5)
    U = sorted(genes[i] for i in order[:n_keep])
    Yu = Y.loc[U].to_numpy(float)
    cC, cT = list(range(m)), list(range(m, 2 * m))
    res.update(n_genes_in_model_vocabulary=len(genes), n_U=len(U))
    g0 = dict(ok=bool(len(U) >= MIN_U), n_U=len(U))
    if len(U) < 10:
        res.update(informative=False, gates=dict(G0=g0), status="uninformative: G0 (too few genes)")
        return res, None
    mt = moderated_t(Yu, cT, cC)
    z = pd.Series(mt["z"], index=U)
    r, rsb = reliability(Yu, cT, cC)
    g1 = dict(ok=bool(rsb >= R_SB_MIN), r_mean=r, r_SB=rsb)
    g2 = gate_mpas(z) if cfg["braf"] else None
    res.update(d0=None if math.isinf(mt["d0"]) else float(mt["d0"]), s02=float(mt["s02"]),
               gates=dict(G0=g0, G1=g1, G2=g2))
    failed = [n for n, g in (("G0", g0), ("G1", g1), ("G2", g2)) if g is not None and not g["ok"]]
    res["informative"] = not failed
    if failed:
        res["status"] = "uninformative: failed " + ", ".join(failed)
        return res, None
    res["status"] = "informative"
    P = pred["P"][cfg["line"]]
    cols = [pred["vidx"][g] for g in U]
    PU = P[:, cols].astype(np.float64)
    zr = rank_vec_unit(z.to_numpy())
    Ru = rank_rows_unit(PU)
    rho = Ru @ zr
    di = pred["didx"][cfg["drug"]]
    N = len(pred["drugs"])
    rank = rank_pessimistic(rho, di)
    res.update(rank=rank, percentile=rank / N, success=bool(rank <= TOP), rho_true=float(rho[di]),
               inverted_bottom14=bool(rank >= N - TOP + 1))
    # ---- secondary endpoints (descriptive only)
    sec = {}
    zw = np.clip(z.to_numpy(), *np.percentile(z.to_numpy(), [0.5, 99.5]))
    Pc = PU - PU.mean(axis=1, keepdims=True)
    zc = zw - zw.mean()
    den = np.linalg.norm(Pc, axis=1) * np.linalg.norm(zc)
    rho_p = np.where(den > 0, (Pc @ zc) / np.where(den > 0, den, 1), 0.0)
    s_mean = (PU @ z.to_numpy()) / np.maximum(np.abs(PU).sum(axis=1), 1e-12)
    sec["S2_pearson_winsorised_rank"] = rank_pessimistic(rho_p, di)
    sec["S2_vote_weighted_mean_z_rank"] = rank_pessimistic(s_mean, di)
    cls = same_target_class(cfg["drug"], pred["drugs"])
    best_in_class = min(rank_pessimistic(rho, pred["didx"][d]) for d in cls)
    sec["S3_class_members"] = cls
    sec["S3_best_class_rank"] = best_in_class
    sec["S3_success"] = bool(best_in_class <= TOP)
    sec["S3_chance"] = class_chance(len(cls), N)
    cand_rho = rho
    for name, vec in (("S5_DMSO", pred["DMSO"][cfg["line"]][cols].astype(np.float64)),
                      ("S5_mean_template", PU.mean(axis=0))):
        rv = float((rank_rows_unit(vec[None, :]) @ zr)[0])
        pos = 1 + int((cand_rho > rv).sum())
        sec[name + "_position"] = pos
        sec[name + "_flag_generic"] = bool(pos <= TOP)
    if cfg["tier"] == "secondary" and cfg["drug"] == "PLX-4720":
        sec["S6_rank_Dabrafenib"] = rank_pessimistic(rho, pred["didx"]["Dabrafenib"])
    # S11 pair-specific shuffled-z null (descriptive): how often would the true drug reach rank <= 14 if z were unrelated?
    seed = SEED + 17 * (list(PAIRS).index(pid) + 1)
    nr = permutation_null_ranks(Ru, di, len(U), seed)
    sec["S11_null_top14_rate"] = float((nr <= TOP).mean())
    sec["S11_null_mean_rank"] = float(nr.mean())
    sec["S11_perm_p_of_observed_rank"] = float((1 + (nr <= rank).sum()) / (len(nr) + 1))
    sec["S11_n_perm"], sec["S11_seed"] = int(len(nr)), int(seed)
    # S9 line retrieval: true drug's predictions in all lines against this line's measured response
    lines = pred["lines"]
    rows = np.vstack([pred["P"][l][di, cols].astype(np.float64) for l in lines])
    rho_lines = rank_rows_unit(rows) @ zr
    li = lines.index(cfg["line"])
    sec["S9_line_rank"] = rank_pessimistic(rho_lines, li)
    sec["S9_success_top2_of_13"] = bool(sec["S9_line_rank"] <= 2)
    # S10 MAPK genes (descriptive)
    if cfg["braf"]:
        sec["S10_mpas"] = {g: dict(mean_vote=float(P[di, pred["vidx"][g]]) if g in pred["vidx"] else None,
                                   z=float(z[g]) if g in z.index else None) for g in MPAS}
    res["secondary"] = sec
    bundle = dict(rho=rho, z=z, class_members=cls, di=di)
    return res, bundle


def run_scoring(canons: dict, pred: dict, fetch_status: dict | None = None):
    """canons: {pair_id: DataFrame or None}. Returns (results dict, primary summary, bundles)."""
    results, bundles = {}, {}
    for pid, cfg in PAIRS.items():
        c = canons.get(pid)
        if c is None:
            why = (fetch_status or {}).get(pid, {}).get("reason", "no parsed data")
            results[pid] = dict(pair=pid, tier=cfg["tier"], line=cfg["line"], drug=cfg["drug"], series=cfg["series"],
                                note=cfg["note"], informative=False, status="uninformative: data not usable (%s)" % why)
            continue
        results[pid], bundle = analyse_pair(pid, cfg, c, pred)
        if bundle is not None:                      # only pairs that passed their gates have scores
            bundles[pid] = bundle
    inf = [p for p in PRIMARY if results[p].get("informative")]
    succ = [p for p in inf if results[p]["success"]]
    k, s = len(inf), len(succ)
    N = len(pred["drugs"])
    p0 = TOP / N
    summ = dict(k=k, successes=s, informative_primary=inf, successful_primary=succ, verdict=verdict(k, s),
                per_pair_chance=p0, chance_of_this_or_better=(binom_tail(k, s, p0) if k >= 1 else None),
                S1_mean_rank_exact_p=(exact_sum_rank_p([results[p]["rank"] for p in inf], N) if k >= 1 else None))
    summ["S11_null_top14_rate_by_pair"] = {p: results[p]["secondary"]["S11_null_top14_rate"] for p in inf}
    summ["S11_exact_chance_shuffled_null"] = (
        poisson_binomial_tail([results[p]["secondary"]["S11_null_top14_rate"] for p in inf], s) if k >= 1 else None)
    # S8 confusion matrix (percentile of each true drug using each informative pair's own line and measured response)
    drugs_cols = ["Dabrafenib", "Niraparib", "Dinaciclib", "PLX-4720"]
    conf = {}
    for pid, b in bundles.items():
        conf[pid] = {d: rank_pessimistic(b["rho"], pred["didx"][d]) / N for d in drugs_cols}
    summ["S8_confusion_percentile"] = conf
    return results, summ, bundles


# ----------------------------------------------------------------------------------------------------------------------
# lock, logs, reports
# ----------------------------------------------------------------------------------------------------------------------
def verify_lock():
    """Returns (n_files, mismatches). Later lines for the same path override earlier ones (amendments)."""
    if not LOCK_FILE.exists():
        return 0, ["lock file missing: " + LOCK_FILE.name]
    want = {}
    for line in LOCK_FILE.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            h, _, p = line.partition("  ")
            want[p.strip()] = h.strip()
    bad = [p for p, h in want.items() if not (REPO / p).exists() or sha256_file(REPO / p) != h]
    return len(want), bad


def lock_state() -> dict:
    """Is the lock file committed (tracked and unmodified)? Reports its commit and the current HEAD (for the run record)."""
    rel = str(LOCK_FILE.relative_to(REPO))

    def git(*args):
        return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, timeout=60).stdout.strip()

    porcelain = git("status", "--porcelain", "--", rel)
    last = git("log", "-n1", "--format=%H %cI", "--", rel)
    return dict(file=rel, committed=bool(last) and not porcelain, porcelain=porcelain,
                commit=last.split(" ")[0] if last else None, commit_time=last.split(" ")[1] if last else None,
                head=git("rev-parse", "HEAD"))


def log_deviation(text: str) -> None:
    RES.mkdir(parents=True, exist_ok=True)
    f = RES / "DEVIATIONS.md"
    if not f.exists():
        f.write_text("# Deviations log: EXPLORATORY thyroid reality check\n\nOne entry per change after the lock commit "
                     "(time in WITA, what, why, and whether any CellGemma-vs-measured score existed at that time).\n\n")
    with open(f, "a") as fh:
        fh.write("- %s: %s\n" % (now_wita(), text))


def pkg_versions() -> dict:
    return dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__)


def fmt(x, nd=3):
    return "n/a" if x is None else (("%." + str(nd) + "f") % x)


def write_tables_md(results: dict, summ: dict, pred: dict, path: Path) -> None:
    L = ["# EXPLORATORY thyroid reality check: automatically generated result tables",
         "", "Generated %s by `scripts/EXPLORATORY_thyroid_reality_check.py score`. Verdict rule: protocol section 8. "
         "Numbers only; the narrative is written separately in `ANALYSIS.md`." % now_wita(), ""]
    L += ["## Verdict", "",
          "**%s** (k = %d informative primary pairs, %d successes at rank <= %d of %d)." % (
              summ["verdict"], summ["k"], summ["successes"], TOP, len(pred["drugs"])),
          "Chance of this many or more successes by luck (nominal per-pair chance %.4f): %s." % (
              summ["per_pair_chance"], fmt(summ["chance_of_this_or_better"], 5)),
          "S11 (descriptive): the same chance using each pair's own shuffled-z null rate: %s (rates: %s)." % (
              fmt(summ.get("S11_exact_chance_shuffled_null"), 5),
              ", ".join("%s %.3f" % (k_, v_) for k_, v_ in summ.get("S11_null_top14_rate_by_pair", {}).items()) or "n/a"), ""]
    L += ["## Pairs", "", "| ID | tier | line | drug scored | series | status | n genes (U) | G1 r_SB | G2 MAPK down | rank of 146 | success | rho |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for pid, r in results.items():
        g = r.get("gates") or {}
        g1 = (g.get("G1") or {})
        g2 = g.get("G2")
        L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            pid, r["tier"], r["line"], r["drug"], r["series"], r["status"], r.get("n_U", "n/a"),
            fmt(g1.get("r_SB")), ("%s of %s" % (round((g2["frac_down"] or 0) * g2["n_present"]), g2["n_present"]) if g2 and g2.get("frac_down") is not None else "n/a"),
            r.get("rank", "n/a"), r.get("success", "n/a"), fmt(r.get("rho_true"))))
    L += ["", "## Secondary endpoints (descriptive; none can change the verdict)", ""]
    L += ["S1 exact one-sided chance of a mean rank this good or better (informative primary pairs): %s" % fmt(summ["S1_mean_rank_exact_p"], 5), ""]
    L += ["| ID | S2 Pearson-winsorised rank | S2 vote-weighted mean-z rank | S3 class members | S3 best class rank | S3 success (chance) | S5 DMSO position | S5 mean-template position | S9 line rank of 13 | inverted (bottom 14) | S11 null P(rank<=14) | S11 shuffle p of observed rank |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for pid, r in results.items():
        s = r.get("secondary")
        if not s:
            continue
        L.append("| %s | %s | %s | %s | %s | %s (%.3f) | %s | %s | %s | %s | %s | %s |" % (
            pid, s["S2_pearson_winsorised_rank"], s["S2_vote_weighted_mean_z_rank"], ", ".join(s["S3_class_members"]),
            s["S3_best_class_rank"], s["S3_success"], s["S3_chance"], s["S5_DMSO_position"], s["S5_mean_template_position"],
            s["S9_line_rank"], r["inverted_bottom14"], fmt(s["S11_null_top14_rate"], 4), fmt(s["S11_perm_p_of_observed_rank"], 4)))
    L += ["", "S8 confusion matrix (percentile of each true drug, using the row's own line and measured response):", "",
          "| measured response | Dabrafenib | Niraparib | Dinaciclib | PLX-4720 |", "|---|---|---|---|---|"]
    for pid, row in summ["S8_confusion_percentile"].items():
        L.append("| %s | %s |" % (pid, " | ".join(fmt(row[d], 3) for d in ["Dabrafenib", "Niraparib", "Dinaciclib", "PLX-4720"])))
    for pid, r in results.items():
        s = r.get("secondary") or {}
        if "S10_mpas" in s:
            L += ["", "S10 MAPK genes, %s (mean vote of the model for the true drug; measured z):" % pid, "",
                  "| gene | mean vote | z |", "|---|---|---|"]
            for g, v in s["S10_mpas"].items():
                L.append("| %s | %s | %s |" % (g, fmt(v["mean_vote"], 2), fmt(v["z"], 2)))
    path.write_text("\n".join(L) + "\n")


# ----------------------------------------------------------------------------------------------------------------------
# stages
# ----------------------------------------------------------------------------------------------------------------------
def stage_fetch(hg: Hgnc, cache: Path = CACHE, res_dir: Path = RES, downloader=download, lock: dict | None = None) -> dict:
    cache.mkdir(parents=True, exist_ok=True)
    res_dir.mkdir(parents=True, exist_ok=True)
    probe_map = dict(pd.read_csv(MAPDIR / "gpl23159_probe_to_symbol.tsv", sep="\t", dtype=str).to_numpy())
    report = dict(fetched_at=now_wita(), lock=lock, files={}, pairs={})
    raws, cats = {}, {}
    for acc, ds in DATASETS.items():
        fpath = cache / Path(ds["url"]).name
        try:
            if not fpath.exists():
                downloader(ds["url"], fpath)
            report["files"][acc] = dict(url=ds["url"], file=fpath.name, bytes=fpath.stat().st_size, sha256=sha256_file(fpath))
            cpath = cache / (acc + "_catalogue.txt")
            if not cpath.exists():
                downloader(GEO_CAT.format(acc=acc), cpath)
            cats[acc] = parse_catalogue(cpath.read_text(errors="replace"))
            if ds["kind"] == "series_matrix":
                df, titles = read_series_matrix(fpath)
            elif ds["kind"] == "xlsx":
                df, titles = pd.read_excel(fpath, sheet_name=0, engine="openpyxl"), {}
            else:
                df, titles = read_text_table(fpath), {}
            raws[acc] = dict(df=df, titles=titles)
            print("%s: %s, %d bytes, table %d rows x %d columns; columns: %s" % (
                acc, fpath.name, fpath.stat().st_size, df.shape[0], df.shape[1], [str(c) for c in list(df.columns)[:24]]))
        except Exception as e:
            report["files"][acc] = dict(url=ds["url"], error=repr(e)[:300])
            print("%s: FAILED (%s)" % (acc, repr(e)[:200]))
    for pid, cfg in PAIRS.items():
        try:
            if cfg["series"] not in raws:
                raise DataNotUsable("file for %s unavailable" % cfg["series"])
            Yg, meta = parse_pair(pid, cfg, raws[cfg["series"]], hg, probe_map, cats.get(cfg["series"]))
            Yg.to_csv(cache / ("canon_%s.tsv.gz" % pid), sep="\t")
            report["pairs"][pid] = dict(status="parsed", **meta)
            print("%s: parsed. control=%s treated=%s | %s | branch=%s | %d genes (mapped %.1f%% of rows)" % (
                pid, meta["control_labels"], meta["treated_labels"], meta["id_type"], meta["scale_branch"],
                meta["n_genes_after_collapse"], 100 * meta["mapped_fraction"]))
        except Exception as e:
            report["pairs"][pid] = dict(status="data not usable", reason=str(e)[:300])
            print("%s: DATA NOT USABLE (%s)" % (pid, str(e)[:200]))
    (res_dir / "fetch_report.json").write_text(json.dumps(report, indent=2))
    return report


def stage_score(hg: Hgnc, cache: Path = CACHE, res_dir: Path = RES, allow_rerun: str | None = None) -> dict:
    res_dir.mkdir(parents=True, exist_ok=True)
    done = res_dir / "SCORING_DONE.json"
    if done.exists() and not allow_rerun:
        raise SystemExit("scoring already ran (%s). A second run needs --allow-rerun \"reason\"." % done.name)
    if allow_rerun:
        log_deviation("scoring re-run allowed: " + allow_rerun)
    if not (res_dir / "fetch_report.json").exists():
        raise SystemExit("no fetch_report.json: run the fetch stage first (scoring is allowed to run only once).")
    fr = json.loads((res_dir / "fetch_report.json").read_text())
    status = fr.get("pairs", {})
    canons = {}
    for pid in PAIRS:
        f = cache / ("canon_%s.tsv.gz" % pid)
        canons[pid] = pd.read_csv(f, sep="\t", index_col=0) if (f.exists() and status.get(pid, {}).get("status") == "parsed") else None
    pred = build_predictions(hg)
    results, summ, bundles = run_scoring(canons, pred, status)
    for pid, b in bundles.items():
        pd.DataFrame(dict(drug=pred["drugs"], rho=b["rho"], rank=[1 + int((b["rho"] > x).sum()) for x in b["rho"]],
                          is_true_drug=[d == PAIRS[pid]["drug"] for d in pred["drugs"]],
                          in_same_target_class=[d in b["class_members"] for d in pred["drugs"]])
                     ).sort_values("rank").to_csv(res_dir / ("rho_%s.csv" % pid.replace("-", "")), index=False)
    out = dict(pairs=results, primary_summary=summ)
    (res_dir / "pair_results.json").write_text(json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    write_tables_md(results, summ, pred, res_dir / "RESULTS_TABLES.md")
    rec = dict(scored_at=now_wita(), script_sha256=sha256_file(Path(__file__)), protocol_sha256=sha256_file(REPO / PROTOCOL),
               hgnc_map_sha256=hg.sha256, probe_map_sha256=sha256_file(MAPDIR / "gpl23159_probe_to_symbol.tsv"),
               cellgemma_inputs={p: sha256_file(REPO / p) for p in RAW_OUTPUTS + [PANEL_CSV]},
               raw_files=fr.get("files"), fetch_pairs=fr.get("pairs"), lock=fr.get("lock"), versions=pkg_versions(), n_generations=pred["n_generations"],
               n_candidates=pred["n_candidates"], vocabulary_size=len(pred["vocab"]), verdict=summ["verdict"])
    (res_dir / "run_record.json").write_text(json.dumps(rec, indent=2))
    done.write_text(json.dumps(dict(scored_at=rec["scored_at"], script_sha256=rec["script_sha256"], verdict=summ["verdict"])))
    print("\nVERDICT: %s  (k=%d informative primary pairs, %d successes)" % (summ["verdict"], summ["k"], summ["successes"]))
    for pid, r in results.items():
        print("  %-4s %-9s %-7s %-11s %s | rank %s" % (pid, r["tier"], r["line"], r["drug"], r["status"], r.get("rank", "n/a")))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="stage", required=True)
    for name in ("fetch", "score", "verify-lock"):
        p = sub.add_parser(name)
        if name != "verify-lock":
            p.add_argument("--no-lock-check", metavar="REASON")
        if name == "score":
            p.add_argument("--allow-rerun", metavar="REASON")
    a = ap.parse_args(argv)
    n, bad = verify_lock()
    if a.stage == "verify-lock":
        print("locked files: %d; mismatches: %s" % (n, bad or "none"))
        return 0 if not bad else 2
    if bad:
        if not a.no_lock_check:
            print("REFUSING: locked files changed or lock missing: %s\nUse --no-lock-check \"reason\" only for a logged deviation." % bad)
            return 2
        log_deviation("lock check skipped (%s); mismatches: %s" % (a.no_lock_check, bad))
    hg = Hgnc()
    if a.stage == "fetch":
        lk = lock_state()
        if not lk["committed"]:
            if not a.no_lock_check:
                print("REFUSING: the lock file is not committed (git: %r). Commit and push the lock first, then fetch." % lk["porcelain"])
                return 2
            log_deviation("fetch without a committed lock (%s)" % a.no_lock_check)
        stage_fetch(hg, lock=lk)
    else:
        stage_score(hg, allow_rerun=a.allow_rerun)
    return 0


if __name__ == "__main__":
    sys.exit(main())
