#!/usr/bin/env python3
"""
Builds clean, publication-grade typeset PDFs using Headless Google Chrome
with embedded high-resolution figures, academic typography, running headers,
and strict PRIVATE DRAFT banners:
  1. notes/PAPER1_CELLGEMMA_THYROID_BENCHMARK.pdf
  2. notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.pdf
  3. notes/WETLAB_COLLABORATOR_PACK.pdf
"""
from __future__ import annotations

import html
import re
import subprocess
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

CSS = """
@page {
  size: letter;
  margin: 0.68in 0.68in 0.74in 0.68in;
  @top-left {
    content: "PRIVATE MANUSCRIPT DRAFT — NOT FOR DISTRIBUTION";
    font-family: "DejaVu Sans", Arial, sans-serif;
    font-size: 7.2pt;
    color: #991B1B;
    font-weight: 600;
    letter-spacing: 0.04em;
  }
  @top-right {
    content: "Raidh Shaaz Waleed  |  5 Dec 2026";
    font-family: "DejaVu Sans", Arial, sans-serif;
    font-size: 7.2pt;
    color: #64748B;
  }
  @bottom-left {
    content: "Strictly Non-Clinical Computational Biology Research";
    font-family: "DejaVu Sans", Arial, sans-serif;
    font-size: 7.2pt;
    color: #64748B;
  }
  @bottom-right {
    content: "Page " counter(page) " of " counter(pages);
    font-family: "DejaVu Sans", Arial, sans-serif;
    font-size: 7.5pt;
    color: #334155;
    font-weight: 600;
  }
}
@page :first {
  @top-left { content: none; }
  @top-right { content: none; }
}
* { box-sizing: border-box; }
body {
  font-family: "DejaVu Serif", Georgia, "Liberation Serif", serif;
  font-size: 9.4pt;
  line-height: 1.48;
  color: #111827;
  margin: 0;
  padding: 0;
}
.title-banner {
  border-top: 3.5px solid #1E3A8A;
  border-bottom: 1.2px solid #CBD5E1;
  padding: 12px 0 12px 0;
  margin-bottom: 14px;
}
.private-pill {
  display: inline-block;
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 7.3pt;
  font-weight: 700;
  letter-spacing: 0.06em;
  color: #991B1B;
  background: #FEF2F2;
  border: 1px solid #FECACA;
  padding: 2px 8px;
  border-radius: 3px;
  margin-bottom: 7px;
}
.doc-title {
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 14.5pt;
  font-weight: 700;
  line-height: 1.26;
  color: #0F172A;
  margin: 4px 0 8px 0;
}
.doc-meta {
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 8.3pt;
  color: #475569;
  line-height: 1.4;
}
h1 {
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 13pt;
  color: #0F172A;
  border-bottom: 1.5px solid #1E3A8A;
  padding-bottom: 3px;
  margin: 18px 0 8px 0;
  break-after: avoid;
}
h2 {
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 11.2pt;
  color: #1E3A8A;
  border-bottom: 0.8px solid #CBD5E1;
  padding-bottom: 2px;
  margin: 16px 0 7px 0;
  break-after: avoid;
}
h3 {
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 9.8pt;
  color: #0F172A;
  margin: 12px 0 5px 0;
  break-after: avoid;
}
p {
  margin: 0 0 7px 0;
  text-align: justify;
  hyphens: auto;
}
ul, ol {
  margin: 4px 0 8px 0;
  padding-left: 18px;
}
li {
  margin-bottom: 3.5px;
}
code {
  font-family: "DejaVu Sans Mono", monospace;
  font-size: 7.9pt;
  background: #F1F5F9;
  color: #0F172A;
  padding: 0.5px 3px;
  border-radius: 2.5px;
}
pre {
  font-family: "DejaVu Sans Mono", monospace;
  font-size: 7.8pt;
  background: #F8FAFC;
  border: 1px solid #E2E8F0;
  border-left: 3px solid #1E3A8A;
  padding: 7px 10px;
  border-radius: 3px;
  white-space: pre-wrap;
  break-inside: avoid;
  margin: 7px 0;
}
blockquote {
  margin: 8px 0;
  padding: 7px 11px;
  background: #F8FAFC;
  border-left: 3px solid #2563EB;
  color: #1E293B;
  font-size: 8.8pt;
  break-inside: avoid;
}
hr {
  border: none;
  border-top: 0.7px solid #E2E8F0;
  margin: 11px 0;
}
table {
  width: 100%;
  border-collapse: collapse;
  margin: 8px 0 11px 0;
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 7.3pt;
  line-height: 1.32;
  table-layout: auto;
}
thead { display: table-header-group; }
tr { break-inside: avoid; }
th {
  background: #1E3A8A;
  color: #FFFFFF;
  font-weight: 700;
  text-align: left;
  padding: 4.5px 5.5px;
  border: 0.5px solid #1E3A8A;
}
td {
  padding: 4px 5.5px;
  border: 0.5px solid #CBD5E1;
  vertical-align: top;
  word-break: break-word;
}
tbody tr:nth-child(even) {
  background: #F8FAFC;
}
.figure-page {
  page-break-before: always;
  break-before: page;
  padding-top: 4px;
}
.figure-card {
  border: 0.8px solid #CBD5E1;
  border-radius: 4px;
  padding: 8px;
  background: #FFFFFF;
}
.figure-card img {
  display: block;
  width: 100%;
  max-height: 7.7in;
  object-fit: contain;
  margin: 0 auto 8px auto;
}
.figure-caption {
  font-family: "DejaVu Sans", Arial, sans-serif;
  font-size: 8.1pt;
  line-height: 1.4;
  color: #1E293B;
  border-top: 0.7px solid #E2E8F0;
  padding-top: 6px;
}
.figure-caption strong {
  color: #1E3A8A;
}
"""


def inline_md(text: str) -> str:
    # Unescape literal \$ from markdown prose
    text = text.replace(r"\$", "$")
    # Protect inline code spans first
    code_slots: list[str] = []

    def _stash_code(m: re.Match) -> str:
        code_slots.append(f"<code>{html.escape(m.group(1))}</code>")
        return f"\x00CODE{len(code_slots) - 1}\x00"

    text = re.sub(r"`([^`]+)`", _stash_code, text)
    text = html.escape(text)
    # Links [label](url)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"\1", text)
    # Bold+italic, bold, italic
    text = re.sub(r"\*\*\*([^*]+)\*\*\*", r"<strong><em>\1</em></strong>", text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<!\w)\*([^*]+)\*(?!\w)", r"<em>\1</em>", text)
    # Restore code spans
    for i, c_html in enumerate(code_slots):
        text = text.replace(f"\x00CODE{i}\x00", c_html)
    return text


def md_to_html_body(md_text: str) -> str:
    lines = md_text.splitlines()
    out: list[str] = []
    i = 0
    n = len(lines)

    while i < n:
        line = lines[i]
        stripped = line.strip()

        # Skip leading H1 (rendered in banner)
        if i == 0 and stripped.startswith("# "):
            i += 1
            continue

        # Blank line
        if not stripped:
            i += 1
            continue

        # Horizontal rule
        if stripped in ("---", "***", "___"):
            out.append("<hr/>")
            i += 1
            continue

        # Fenced code block
        if stripped.startswith("```"):
            buf = []
            i += 1
            while i < n and not lines[i].strip().startswith("```"):
                buf.append(lines[i])
                i += 1
            i += 1
            out.append(f"<pre>{html.escape(chr(10).join(buf))}</pre>")
            continue

        # Indented 4-space code block (used for equations in Paper #1)
        if line.startswith("    ") and not stripped.startswith(("-", "*", "1.")):
            buf = []
            while i < n and (lines[i].startswith("    ") or not lines[i].strip()):
                if lines[i].strip():
                    buf.append(lines[i][4:])
                else:
                    buf.append("")
                i += 1
            while buf and not buf[-1]:
                buf.pop()
            out.append(f"<pre>{html.escape(chr(10).join(buf))}</pre>")
            continue

        # Headings
        m_h = re.match(r"^(#{1,4})\s+(.*)$", stripped)
        if m_h:
            lvl = len(m_h.group(1))
            out.append(f"<h{lvl}>{inline_md(m_h.group(2))}</h{lvl}>")
            i += 1
            continue

        # Blockquote
        if stripped.startswith(">"):
            buf = []
            while i < n and lines[i].strip().startswith(">"):
                buf.append(re.sub(r"^>\s?", "", lines[i].strip()))
                i += 1
            out.append(f"<blockquote>{'<br/>'.join(inline_md(x) for x in buf)}</blockquote>")
            continue

        # Markdown Table
        if "|" in stripped and i + 1 < n and re.match(r"^\s*\|?[\s:\-]+\|", lines[i + 1]):
            def split_row(r: str) -> list[str]:
                r = r.strip().strip("|")
                # protect escaped \|
                r = r.replace(r"\|", "\x01PIPE\x01")
                return [c.strip().replace("\x01PIPE\x01", "|") for c in r.split("|")]

            headers = split_row(lines[i])
            i += 2  # skip header + separator
            rows = []
            while i < n and "|" in lines[i] and lines[i].strip():
                rows.append(split_row(lines[i]))
                i += 1
            thtml = ["<table><thead><tr>"]
            for h in headers:
                thtml.append(f"<th>{inline_md(h)}</th>")
            thtml.append("</tr></thead><tbody>")
            for r in rows:
                thtml.append("<tr>")
                for c in r:
                    thtml.append(f"<td>{inline_md(c)}</td>")
                thtml.append("</tr>")
            thtml.append("</tbody></table>")
            out.append("".join(thtml))
            continue

        # Unordered list
        if re.match(r"^(\s*)[-*]\s+", line):
            out.append("<ul>")
            while i < n and (re.match(r"^\s*[-*]\s+", lines[i]) or (lines[i].startswith("  ") and lines[i].strip() and not re.match(r"^\s*\d+\.\s+", lines[i]))):
                raw = lines[i].strip()
                if raw.startswith(("- ", "* ")):
                    item = raw[2:]
                    item = item.replace("[ ] ", "☐ ").replace("[x] ", "☑ ")
                    out.append(f"<li>{inline_md(item)}</li>")
                else:
                    # continuation line
                    out[-1] = out[-1][:-5] + " " + inline_md(raw) + "</li>"
                i += 1
            out.append("</ul>")
            continue

        # Ordered list
        if re.match(r"^\s*\d+\.\s+", line):
            out.append("<ol>")
            while i < n and (re.match(r"^\s*\d+\.\s+", lines[i]) or (lines[i].startswith("   ") and lines[i].strip())):
                raw = lines[i].strip()
                m_ol = re.match(r"^\d+\.\s+(.*)$", raw)
                if m_ol:
                    out.append(f"<li>{inline_md(m_ol.group(1))}</li>")
                elif raw.startswith(("- ", "* ")):
                    out[-1] = out[-1][:-5] + "<br/>• " + inline_md(raw[2:]) + "</li>"
                else:
                    out[-1] = out[-1][:-5] + " " + inline_md(raw) + "</li>"
                i += 1
            out.append("</ol>")
            continue

        # Regular paragraph
        pbuf = [stripped]
        i += 1
        while i < n and lines[i].strip() and not (
            lines[i].strip().startswith(("#", ">", "```", "---"))
            or re.match(r"^\s*[-*]\s+", lines[i])
            or re.match(r"^\s*\d+\.\s+", lines[i])
            or ("|" in lines[i] and i + 1 < n and re.match(r"^\s*\|?[\s:\-]+\|", lines[i + 1]))
        ):
            pbuf.append(lines[i].strip())
            i += 1
        out.append(f"<p>{inline_md(' '.join(pbuf))}</p>")

    return "\n".join(out)


def render_pdf(
    title: str,
    subtitle: str,
    md_path: Path,
    figures: list[tuple[str, Path, str]],
    out_pdf: Path,
) -> None:
    md_text = md_path.read_text()
    # Strip the "**Working title:**" line from body since it's in the banner
    md_clean = re.sub(r"^\*\*Working [Tt]itle:\*\*.*\n+", "", md_text, count=1, flags=re.M)
    body_html = md_to_html_body(md_clean)

    fig_blocks = []
    for label, fpath, caption in figures:
        assert fpath.exists(), f"Missing figure: {fpath}"
        fig_blocks.append(
            f'<div class="figure-page">'
            f'<div class="figure-card">'
            f'<img src="file://{fpath.resolve()}" alt="{html.escape(label)}"/>'
            f'<div class="figure-caption"><strong>{html.escape(label)}.</strong> {inline_md(caption)}</div>'
            f"</div></div>"
        )

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8"/>
  <title>{html.escape(title)}</title>
  <style>{CSS}</style>
</head>
<body>
  <div class="title-banner">
    <div class="private-pill">PRIVATE DRAFT — NOT FOR RELEASE, POSTING, OR SUBMISSION WITHOUT OWNER APPROVAL</div>
    <div class="doc-title">{html.escape(title)}</div>
    <div class="doc-meta">{inline_md(subtitle)}</div>
  </div>
  {body_html}
  {"".join(fig_blocks)}
</body>
</html>
"""
    with tempfile.NamedTemporaryFile(suffix=".html", mode="w", encoding="utf-8", delete=False) as tf:
        tf.write(full_html)
        tmp_html = Path(tf.name)

    try:
        cmd = [
            "google-chrome",
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--allow-file-access-from-files",
            f"--print-to-pdf={out_pdf.resolve()}",
            "--no-pdf-header-footer",
            f"file://{tmp_html.resolve()}",
        ]
        # Note: omit --no-pdf-header-footer? Actually CSS @page margin boxes work ONLY when Chrome's default headers are disabled OR enabled properly.
        # In Chrome --headless=new, CSS @page @top-left/@bottom-right works cleanly WITH --no-pdf-header-footer!
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        print(f"Built {out_pdf.relative_to(REPO)} ({out_pdf.stat().st_size:,} bytes)")
    finally:
        tmp_html.unlink(missing_ok=True)


def main() -> None:
    # 1. PAPER #1
    render_pdf(
        title="Why accurate 24-hour transcriptional predictions do not predict 72-hour drug killing: a pre-registered external audit of CellGemma in 13 thyroid cancer cell lines and a 45-line Tahoe-100M × GDSC2 ceiling analysis",
        subtitle="**Author:** Raidh Shaaz Waleed (Bali, Indonesia; WITA / UTC+8)  |  **Status:** Private Manuscript Draft #1 (Updated 5 Dec 2026)  |  **Epistemic Scope:** Strictly non-clinical computational methods evaluation on established cell lines",
        md_path=REPO / "notes/PAPER_DRAFT.md",
        figures=[
            ("Figure 1", REPO / "results/EXPLORATORY_figures/fig1_thyroid142_primary_and_tanimoto.png",
             "Pre-registered 142-drug CellGemma external audit across 13 thyroid cancer cell lines (T = −0.013, p = 0.399 vs baseline B1 ρ = +0.79) and chemical-similarity Tanimoto diagnostics."),
            ("Figure 2", REPO / "results/EXPLORATORY_figures/fig2_a549_input_shift_and_mt_ribo.png",
             "PRE-REGISTRATION III bulk-vs-single-cell input-shift experiment on A549 (720 generations across Arms T, M, D, and Baseline G) and bulk TPM ribosomal/mitochondrial prompt composition audit."),
            ("Figure 3", REPO / "results/EXPLORATORY_figures/fig3_tahoe45_gdsc2_viability_ceiling.png",
             "Real wet-lab 45-line × 39-drug Tahoe-100M × GDSC2 viability ceiling: frozen S1 null, Epirubicin 5 µM Pol-II shutdown resolution, and nested LOLO / LDO / 2D CV collapse (ρ = +0.020, p = 0.444)."),
            ("Figure 4", REPO / "results/EXPLORATORY_cart_immune_bridge/fig_cart_immune_bridge.png",
             "EXPLORATORY CAR-T surfaceome & MHC-I induction bridge reconciling Study #1's single-agent viability null with targeted antigen priming (B2M ρ = +0.863, HLA-A ρ = +0.733, GPNMB ρ = +0.467; Palbociclib follicular selectivity)."),
            ("Figure 5", REPO / "results/EXPLORATORY_alphagenome2_gate0/fig_ag2_gate0_overview.png",
             "EXPLORATORY AlphaGenome 2 (v2.1.0) Gate-0 feasibility audit confirming the 6.35–7.37× bulk-vs-single-cell embedding cliff and zero-shot promoter chromatin tracking on drug-treated Tahoe single cells (SC_ATAC ρ = +0.597)."),
        ],
        out_pdf=REPO / "notes/PAPER1_CELLGEMMA_THYROID_BENCHMARK.pdf",
    )

    # 2. PAPER #2
    render_pdf(
        title="Exploratory zero-shot chromatin, surfaceome, and perturbation modeling of anaplastic thyroid cancer dedifferentiation, surface-antigen safety, and MHC-I priming hypotheses across public human cohorts",
        subtitle="**Author:** Raidh Shaaz Waleed (Bali, Indonesia; WITA / UTC+8)  |  **Status:** Private Exploratory Hypothesis-Generation Draft #2 (Updated 5 Dec 2026)  |  **Scope:** Locally hashed Study #2 (committed jointly with results in `e378163` — treat as exploratory) + EXPLORATORY Studies #2B–#5 across 6 Public Cohorts + TCGA + GATCI + PCAWG + HPA v25 + public Tahoe-100M (No new wet-lab experiments)",
        md_path=REPO / "notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.md",
        figures=[
            ("Figure 1", REPO / "results/STUDY2_alphagenome2_thyroid_patients/fig_study2_patient_progression.png",
             "Study #2 (Locally Hashed; Committed Jointly with Results — Treat as Exploratory; GSE193581, N = 19 profiles): encode_cells 100% LOO stage separation & bulk ATC shift (H1), strictly 13-gene-masked predicted TDS SC_ATAC decline (ρ = −0.924, p = 8.2×10⁻⁹; held-out RNA ρ = +0.895) (H2a), CAR-T/MHC-I predicted chromatin (H2b), and TERT C228T ATC magnitude & Atlas saturation (H3)."),
            ("Figure 2", REPO / "results/EXPLORATORY_study2b_enhancer_surfaceome_replication/fig_study2b_replication_enhancer_surfaceome.png",
             "EXPLORATORY Study #2B: Zero-refit MD Anderson external ATC replication (GSE148673, n = 5, cosine = 0.962, 5/5 TDS & TERT C228T), SLC5A5 distal scan (re-audited in Study #3C for RPL18A overlap), and 91,399-cell 9-compartment curated CAR-T screen."),
            ("Figure 3", REPO / "results/EXPLORATORY_study3_full_scope_multiomic/fig_study3a_ag2_multiomic_epigenetics.png",
             "EXPLORATORY Study #3A: 5-modality AlphaGenome 2 in-silico predictions across 31 states nominating the hypothesized PAX8 Triple Epigenetic Lock, PRC1+PRC2 loss at PLAUR/CD44, TERT C228T GABPA/MYC/H3K4me3 cascade, 3D Hi-C loop attenuation, and predicted CD44v6 T-cell splicing vs CD276 7.1× T-cell Polycomb ratio."),
            ("Figure 4", REPO / "results/EXPLORATORY_study3_full_scope_multiomic/fig_study3b_real_patient_cellgemma.png",
             "EXPLORATORY Study #3B: 4-modality Primary-Tumor-Profile CellGemma + Stage-2 ExpressionDecoder predictions (572 native bf16 generations across 13 public ATC profiles): predicted Palbociclib vs IFN-γ MHC-I/IDO1 decoupling, PAX8+FOXE1 dual CRISPRa TDS rise, Dabrafenib+Trametinib shifts, and cross-hospital agreement (r = 0.79–0.94)."),
            ("Figure 5", REPO / "results/EXPLORATORY_study3c_reviewer_proofing/fig_study3c_wetlab_and_reviewer_proofing.png",
             "EXPLORATORY Study #3C: Pre-existing public Tahoe-100M 3-dose CDK4/6i pan-cancer comparison, TCGA-THCA (n = 501) 450K methylation, 3 additional bulk ATC cohorts (Brussels/Mayo/MSKCC) & exploratory survival, 8-compartment AG2 predicted safety screen, and unbiased 50-Hallmark pathway profiling."),
            ("Figure 6", REPO / "results/EXPLORATORY_study3d_class_safety_combos/fig_study3d_class_safety_combos.png",
             "EXPLORATORY Study #3D: In-silico CDK4/6i class comparison across 13 ATC profiles (Palbociclib vs Abemaciclib & Ribociclib, p ≤ 0.00098), 5 Normal-Thyrocyte vs 13 ATC profile controls, combinatorial regimen predictions (Palbo+Dab+Tram, Taz+Decit+Vorin), and dual KO_CBX2_EZH2."),
            ("Figure 7", REPO / "results/EXPLORATORY_study4_bluesky_discovery/fig_study4a_unbiased_surfaceome.png",
             "EXPLORATORY Study #4A: High-multiplicity 2,770-protein UniProt plasma-membrane screen across 91,399 cells, HPA 50 organs, 5 cohorts, GATCI, and masked AG2 37 states (nominating TPBG/5T4 & LY6K hypotheses; AG2 rejecting LGR5/PTPRR) plus 1,455 2-antigen logic-gate scan."),
            ("Figure 8", REPO / "results/EXPLORATORY_study4_bluesky_discovery/fig_study4b_noncoding_regulatory.png",
             "EXPLORATORY Study #4B: 871-tumor somatic non-coding/splice scan (0/871 promoter null on PAX8/FOXE1/CD276/PLAUR/B2M; EIF1AX X113_splice #2 driver; GATCI passenger filtering) + 19,500-SNV AlphaGenome Atlas saturation and 24-profile masked AG2 check."),
            ("Figure 9", REPO / "results/EXPLORATORY_study5_deep_validation/fig_study5_deep_validation.png",
             "EXPLORATORY Study #5: 5-pillar public-atlas cross-checks — 6th-hospital 2D Visium ATC maps (GSE250521, 10,415 spots; LY6K 4.17× tumor core; spatial failure of LGR5/PTPRR), HPA v25 155-cell RNA vs antibody IHC (LY6K 0/63 clean vs TPBG 11H/37M safety flag), public Tahoe-100M + CellGemma drug-sequencing matrix, simulated dual TPBG OR CD276 coverage (10/13 ATCs 56–93%), MYC 8q24→LY6K (OR = 144.9), and in-silico TPBG rs2127869406 (−CBX2/+BATF)."),
        ],
        out_pdf=REPO / "notes/PAPER2_HUMAN_THYROID_FOUNDATION_MODELS.pdf",
    )

    # 3. WET-LAB COLLABORATOR PACK
    render_pdf(
        title="Wet-Lab Validation Pack: Falsifiable Bench Experiments Testing Exploratory ATC Surfaceome (TPBG/5T4, LY6K) & Drug-Sequencing Hypotheses",
        subtitle="**Prepared by:** Raidh Shaaz Waleed (5 Dec 2026, WITA)  |  **Status:** Private Collaborator Protocol Brief (4 Bench Experiments + Go/No-Go Criteria; Exploratory Computational Hypotheses — Zero New Wet-Lab Data Yet)",
        md_path=REPO / "notes/WETLAB_COLLABORATOR_PACK.md",
        figures=[
            ("Summary Figure", REPO / "results/EXPLORATORY_study5_deep_validation/fig_study5_deep_validation.png",
             "Multi-modal public-atlas and model-prediction summary motivating Experiments 1–4: 6th-hospital 2D Visium spatial maps (Panel A), HPA v25 155-cell RNA vs antibody IHC flagging TPBG's RNA-vs-IHC discrepancy and LY6K's 0/63 profile (Panel B), pre-existing public Tahoe-100M drug-sequencing matrix (Panel C), and simulated dual TPBG OR CD276 coverage + MYC 8q24 co-amplification association (Panel D)."),
        ],
        out_pdf=REPO / "notes/WETLAB_COLLABORATOR_PACK.pdf",
    )


if __name__ == "__main__":
    main()
