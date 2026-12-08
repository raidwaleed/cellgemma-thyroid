#!/usr/bin/env python3
"""EXPLORATORY - ATC patient-expression validation layer: preprocessing (pre-registered in
notes/PREREG_ATC_PATIENT_EXPRESSION.md, section 4).

Reads the raw public GEO files under --raw (default data/patient_expression), writes gene-level matrices
under --out (default data/patient_expression/processed). Nothing here depends on any candidate gene.
Run with:  python3 -I scripts/EXPLORATORY_atc_patient_expression_prepare.py

Fixed rules (all per cohort, none tuned):
  * Affymetrix GPL570 cohorts (GSE33630, GSE65144, GSE76039): probes mapped to a single HGNC symbol using the GPL570
    platform table from GEO (probes with '///' multi-symbol or empty symbol dropped); transform = values as deposited
    (RMA / gcRMA, already log2) except GSE65144 (MAS5 linear scale) = log2(max(value, 1)); one probe per gene = the
    probe with the highest mean over all samples of that cohort.
  * RNA-seq cohort GSE126698: deposited FPM (edgeR TMM) -> log2(FPM + 1). The deposited 'names' column holds legacy aliases and
    de-duplication suffixes (e.g. 'PTPRC.1', 'TTF1'), so genes are mapped by their Ensembl ID (column 'geneID') to the HGNC symbol
    of the pinned HPA v25 table; genes without an HPA Ensembl entry are dropped; duplicate symbols -> highest-mean row.
  * Single-cell: per sample and per lineage label: number of cells, number of cells with UMI >= 1 per gene, and
    summed UMI per gene. GSE193581 lineage = author label (GSE193581_celltype_annotation.txt.gz); cells without a
    label are ignored. GSE232237 has no author labels: lineage = PTPRC-positive (UMI>=1) vs PTPRC-negative.
"""
import argparse, gzip, io, os, re, sys, tarfile, json, hashlib
import numpy as np
import pandas as pd
from scipy import sparse


def read_series_matrix(path):
    """returns (sample meta DataFrame indexed by GSM, expression DataFrame probes x GSM)"""
    meta = {}
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!Sample_"):
                k, *v = line.rstrip("\n").split("\t")
                meta.setdefault(k, []).append([x.strip('"') for x in v])
            elif line.startswith("!series_matrix_table_begin"):
                break
        header = f.readline().rstrip("\n").split("\t")
        header = [h.strip('"') for h in header]
        for line in f:
            if line.startswith("!series_matrix_table_end"):
                break
            parts = line.rstrip("\n").split("\t")
            rows.append([parts[0].strip('"')] + [float(x) if x not in ("", "null", "NA") else np.nan for x in parts[1:]])
    expr = pd.DataFrame(rows, columns=["probe"] + header[1:]).set_index("probe")
    gsm = meta["!Sample_geo_accession"][0]
    m = pd.DataFrame({"gsm": gsm, "title": meta["!Sample_title"][0], "source": meta["!Sample_source_name_ch1"][0]}).set_index("gsm")
    chars = meta.get("!Sample_characteristics_ch1", [])
    m["chars"] = [" ; ".join(r[i] for r in chars) for i in range(len(gsm))]
    return m, expr


def group_label(cohort, row):
    txt = (row["source"] + " | " + row["chars"]).lower()
    if cohort == "GSE33630":
        if "anaplastic thyroid carcinoma (atc)" in txt: return "ATC"
        if "papillary thyroid carcinoma (ptc)" in txt: return "PTC"
        if "patient-matched non-tumor control" in txt: return "Normal"
    elif cohort == "GSE65144":
        if "anaplastic thyroid carcinoma (atc)" in txt: return "ATC"
        if "normal thyroid" in txt: return "Normal"
    elif cohort == "GSE76039":
        if "anaplastic thyroid tumor" in txt: return "ATC"
        if "poorly-differentiated thyroid tumor" in txt: return "PDTC"
    elif cohort == "GSE126698":
        if "tumor subtype: atc" in txt: return "ATC"
        if "tumor subtype: ptc" in txt: return "PTC"
        if "tumor subtype: ftc" in txt: return "FTC"
        if "tumor subtype: nt" in txt: return "Normal"
    return "Other"


def load_gpl570_map(path):
    mp = {}
    started = False
    with open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                started = True
                header = f.readline().rstrip("\n").split("\t")
                i_id, i_sym = header.index("ID"), header.index("Gene Symbol")
                continue
            if not started:
                continue
            if line.startswith("!platform_table_end"):
                break
            p = line.rstrip("\n").split("\t")
            sym = p[i_sym].strip() if len(p) > i_sym else ""
            if sym and sym != "---" and "///" not in sym:
                mp[p[i_id]] = sym
    return mp


def collapse_max_mean(df):
    """df: genes(with duplicates in index) x samples -> unique genes, keeping the highest-mean row"""
    mean = df.mean(axis=1)
    # stable: highest mean first, keep first occurrence of each symbol
    tmp = df.assign(_m=mean).sort_values("_m", ascending=False, kind="mergesort")
    tmp = tmp[~tmp.index.duplicated(keep="first")].drop(columns="_m")
    return tmp


def prep_array(cohort, raw, out, gpl):
    m, expr = read_series_matrix(os.path.join(raw, cohort, f"{cohort}_series_matrix.txt.gz"))
    m["group"] = [group_label(cohort, r) for _, r in m.iterrows()]
    if cohort == "GSE65144":
        expr = np.log2(expr.clip(lower=1.0))
    expr = expr[expr.index.isin(gpl)]
    expr.index = [gpl[p] for p in expr.index]
    expr = collapse_max_mean(expr)
    expr.index.name = "gene"
    m[["title", "group"]].to_csv(os.path.join(out, f"{cohort}_samples.tsv"), sep="\t")
    expr.astype("float32").to_csv(os.path.join(out, f"{cohort}_gene_log2.tsv.gz"), sep="\t", float_format="%.4f")
    return m["group"].value_counts().to_dict(), expr.shape


def load_ensg_map(raw):
    import zipfile
    z = zipfile.ZipFile(os.path.join(raw, "hpa_v25", "rna_tissue_consensus.tsv.zip"))
    df = pd.read_csv(z.open("rna_tissue_consensus.tsv"), sep="\t", usecols=["Gene", "Gene name"]).drop_duplicates()
    return dict(zip(df["Gene"], df["Gene name"]))


def prep_rnaseq_gse126698(raw, out):
    # sample labels: series matrix header holds subtype per GSM; the FPM table holds A#/F#/N#/P# column names
    meta = {}
    with gzip.open(os.path.join(raw, "GSE126698", "GSE126698_series_matrix.txt.gz"), "rt") as f:
        for line in f:
            if line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1"):
                k, *v = line.rstrip("\n").split("\t")
                meta.setdefault(k, []).append([x.strip('"') for x in v])
            if line.startswith("!series_matrix_table_begin"):
                break
    titles = [t.split(" ")[0] for t in meta["!Sample_title"][0]]  # 'A3 [RNA-Seq]' -> 'A3'
    sub = None
    for r in meta["!Sample_characteristics_ch1"]:
        if r[0].startswith("tumor subtype"):
            sub = [x.split(":")[1].strip() for x in r]
    lab = dict(zip(titles, sub))
    df = pd.read_csv(os.path.join(raw, "GSE126698", "GSE126698_DE_Thyroid_totalRNA_all.csv.gz"))
    fpm_cols = [c for c in df.columns if c.endswith(".FPM")]
    emap = load_ensg_map(raw)
    df["symbol"] = df["geneID"].map(emap)
    df = df[df["symbol"].notna()]
    X = df.set_index("symbol")[fpm_cols]
    X.columns = [c[:-4] for c in fpm_cols]
    X = np.log2(X + 1.0)
    X = collapse_max_mean(X)
    X.index.name = "gene"
    gmap = {"ATC": "ATC", "PTC": "PTC", "FTC": "FTC", "NT": "Normal"}
    sm = pd.DataFrame({"title": X.columns, "group": [gmap.get(lab.get(c), "Other") for c in X.columns]}).set_index("title")
    sm.to_csv(os.path.join(out, "GSE126698_samples.tsv"), sep="\t")
    X.astype("float32").to_csv(os.path.join(out, "GSE126698_gene_log2.tsv.gz"), sep="\t", float_format="%.4f")
    return sm["group"].value_counts().to_dict(), X.shape


def parse_dense_counts(fobj, first_col_is_header=True):
    """dense genes x cells text -> (genes list, cell ids, csr genes x cells int32). Header line may lack the gene-name field."""
    header = fobj.readline().rstrip("\n").split("\t")
    cells = header[1:] if header[0] in ("gene_name", "") else header
    genes = []
    ri, ci, vv = [], [], []
    ncell = len(cells)
    for line in fobj:
        tab = line.find("\t")
        name = line[:tab]
        arr = np.fromstring(line[tab + 1:], dtype=np.int32, sep="\t")
        if arr.size != ncell:
            raise ValueError(f"row {name}: {arr.size} values for {ncell} cells")
        nz = np.nonzero(arr)[0]
        r = len(genes)
        genes.append(name)
        if nz.size:
            ri.append(np.full(nz.size, r, dtype=np.int32)); ci.append(nz.astype(np.int32)); vv.append(arr[nz])
    if ri:
        M = sparse.csr_matrix((np.concatenate(vv), (np.concatenate(ri), np.concatenate(ci))), shape=(len(genes), ncell))
    else:
        M = sparse.csr_matrix((len(genes), ncell), dtype=np.int32)
    return genes, cells, M


def aggregate(M, labels, genes):
    """M genes x cells; labels per cell (None = skip). returns dict lineage -> (ncells, det[genes], umi[genes])"""
    out = {}
    labs = np.array([("" if l is None else l) for l in labels])
    Mc = M.tocsc()
    Mb = Mc.copy(); Mb.data = np.ones_like(Mb.data)
    for l in sorted(set(labs) - {""}):
        idx = np.nonzero(labs == l)[0]
        out[l] = (len(idx), np.asarray(Mb[:, idx].sum(axis=1)).ravel().astype(np.int32), np.asarray(Mc[:, idx].sum(axis=1)).ravel().astype(np.int64))
    return out


def dedup_genes(genes):
    seen = {}
    keep = []
    for i, g in enumerate(genes):
        if g not in seen:
            seen[g] = i
            keep.append(i)
    return keep


def prep_sc_gse193581(raw, out):
    d = os.path.join(raw, "GSE193581")
    ann = {}
    with gzip.open(os.path.join(d, "GSE193581_celltype_annotation.txt.gz"), "rt") as f:
        f.readline()
        for line in f:
            b, s, t = line.rstrip("\n").split("\t")
            ann[b] = t
    # disease group from the GEO sample table
    meta = read_series_matrix(os.path.join(d, "GSE193581_series_matrix.txt.gz"))[0]
    sgroup = {}
    for _, r in meta.iterrows():
        t = r["title"]
        if t.startswith("ATC"): sgroup[t.replace("ATC18", "ATC18T") if t == "ATC18" else t] = "ATC"
        elif t.startswith("PTC"): sgroup[t] = "PTC"
        elif t.startswith("NORM"): sgroup[t] = "Normal"
    rows = []
    genes_ref = None
    keys, ncells, det, umi = [], [], [], []
    with tarfile.open(os.path.join(d, "GSE193581_RAW.tar")) as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith("_UMI.txt.gz"):
                continue
            sample = mem.name.split("_")[1]
            with gzip.open(tf.extractfile(mem), "rt") as f:
                genes, cells, M = parse_dense_counts(f)
            keep = dedup_genes(genes)
            genes = [genes[i] for i in keep]; M = M[keep, :]
            if genes_ref is None:
                genes_ref = genes
            assert genes == genes_ref, f"gene order differs in {mem.name}"
            samp_key = sample if sample != "ATC18" else "ATC18T"
            labels = [ann.get(c) for c in cells]
            agg = aggregate(M, labels, genes)
            for lin, (n, dd, uu) in agg.items():
                keys.append((samp_key, sgroup.get(samp_key, sgroup.get(sample, "?")), lin)); ncells.append(n); det.append(dd); umi.append(uu)
            print("  GSE193581", mem.name, M.shape, "annotated cells", sum(l is not None for l in labels), flush=True)
    np.savez_compressed(os.path.join(out, "GSE193581_sc_aggregates.npz"), genes=np.array(genes_ref), keys=np.array([f"{a}|{b}|{c}" for a, b, c in keys]),
                        ncells=np.array(ncells), det=np.vstack(det), umi=np.vstack(umi))
    return len(keys)


def prep_sc_gse232237(raw, out):
    d = os.path.join(raw, "GSE232237")
    keys, ncells, det, umi = [], [], [], []
    genes_ref = None
    with tarfile.open(os.path.join(d, "GSE232237_RAW.tar")) as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith(".count.tsv.gz"):
                continue
            sample = mem.name.split("_")[1].split(".")[0]  # PT10 / AT9
            grp = "ATC" if sample.startswith("AT") else "PTC"
            with gzip.open(tf.extractfile(mem), "rt") as f:
                genes, cells, M = parse_dense_counts(f)
            keep = dedup_genes(genes)
            genes = [genes[i] for i in keep]; M = M[keep, :]
            if genes_ref is None:
                genes_ref = genes
            else:
                # align to the first sample's gene order
                pos = {g: i for i, g in enumerate(genes)}
                idx = [pos.get(g, -1) for g in genes_ref]
                M = M.tocsr()
                Mfull = sparse.vstack([M[i] if i >= 0 else sparse.csr_matrix((1, M.shape[1]), dtype=np.int32) for i in idx]).tocsr()
                M, genes = Mfull, genes_ref
            pt = genes.index("PTPRC")
            ptprc_pos = np.asarray(M[pt].todense()).ravel() > 0
            labels = ["PTPRC_pos" if p else "PTPRC_neg" for p in ptprc_pos]
            agg = aggregate(M, labels, genes)
            for lin, (n, dd, uu) in agg.items():
                keys.append((sample, grp, lin)); ncells.append(n); det.append(dd); umi.append(uu)
            print("  GSE232237", mem.name, M.shape, flush=True)
    np.savez_compressed(os.path.join(out, "GSE232237_sc_aggregates.npz"), genes=np.array(genes_ref), keys=np.array([f"{a}|{b}|{c}" for a, b, c in keys]),
                        ncells=np.array(ncells), det=np.vstack(det), umi=np.vstack(umi))
    return len(keys)


def prep_hpa(raw, out):
    import zipfile
    z = zipfile.ZipFile(os.path.join(raw, "hpa_v25", "rna_tissue_consensus.tsv.zip"))
    df = pd.read_csv(z.open("rna_tissue_consensus.tsv"), sep="\t")
    piv = df.pivot_table(index="Gene name", columns="Tissue", values="nTPM", aggfunc="max")
    piv.to_csv(os.path.join(out, "HPA_v25_rna_tissue_consensus_nTPM.tsv.gz"), sep="\t", float_format="%.2f")
    return piv.shape


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="data/patient_expression")
    ap.add_argument("--out", default="data/patient_expression/processed")
    ap.add_argument("--skip-sc", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    gpl = load_gpl570_map(os.path.join(a.raw, "gpl570", "GPL570.soft.txt"))
    print("GPL570 single-symbol probes:", len(gpl))
    summ = {}
    for c in ("GSE33630", "GSE65144", "GSE76039"):
        summ[c] = prep_array(c, a.raw, a.out, gpl)
        print(c, summ[c], flush=True)
    summ["GSE126698"] = prep_rnaseq_gse126698(a.raw, a.out)
    print("GSE126698", summ["GSE126698"], flush=True)
    print("HPA", prep_hpa(a.raw, a.out))
    if not a.skip_sc:
        print("GSE193581 aggregates:", prep_sc_gse193581(a.raw, a.out), flush=True)
        print("GSE232237 aggregates:", prep_sc_gse232237(a.raw, a.out), flush=True)
    with open(os.path.join(a.out, "prepare_summary.json"), "w") as f:
        json.dump({k: [dict(v[0]), list(v[1])] for k, v in summ.items()}, f, indent=1)


if __name__ == "__main__":
    main()
