"""Compile PDGFRA_Verified_AI_Target_Triage_Preprint.md into a typeset preprint PDF."""

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "PDGFRA_Verified_AI_Target_Triage_Preprint.md"
PDF_PATH = BASE_DIR / "PDGFRA_Verified_AI_Target_Triage_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_Empirical_Audit_and_Synergy.png": (
        "Figure 1. Empirical Audit of CellGemma Predictions Across Broad DepMap and Perturbation Cohorts. "
        "(A) Broad DepMap CRISPR dependency rates (geneEffect < -0.5) and median scores across N = 75 "
        "PDGFRA-dependent cancer cell lines confirm CDK7, AURKA, MED8, BCL2L1, and MCL1 dependence versus "
        "non-essential BCL2 (1.3%). (B) Matched JE-batch GSE262775 in vivo PDGFRA+ single-cell log2FC "
        "(left) and GSE156680 24-hour human GIST cell-line RNA-seq log2FC (right) demonstrate orthogonal "
        "MCL1/EGFR/ETV1/MKI67 suppression and BBC3 induction by trametinib and PI3K/mTOR inhibition."
    ),
    "figures/Figure2_Stratified_FAERS_Forest_Plot.png": (
        "Figure 2. Global vs. Indication-Stratified OpenFDA FAERS Disproportionality Forest Plots. "
        "(A) Global Primary Suspect FAERS (N = 21,054,159 reports) showing extreme navitoclax thrombocytopenia "
        "(ROR 18.53) and AML-confounded venetoclax ICH (ROR 2.12). (B) Indication-stratified GIST-only "
        "(N = 20,613) and AML-only (N = 62,344) cohorts isolate avapritinib's drug-specific GIST cognitive "
        "signal (ROR 11.30 vs. ripretinib 0.56) and GIST ICH risk (ROR 1.77 vs. ripretinib 0.06), while "
        "venetoclax's ICH ROR drops to 0.60 within AML."
    ),
    "figures/Figure3_PDGFRA_PROTAC_Geometry_and_MPO.png": (
        "Figure 3. 3D PDGFRA Crystal Exit-Vector Geometry and RDKit BBB-Exclusion Map. "
        "(A) 160-point Shrake–Rupley side-chain SASA vs. distance from verified solvent-front exit atoms to "
        "surface lysine NZ amines in PDB 9TFB (PDGFRA-G680R + Cpd 44 C7-ether C39 and C6-ether C33) and "
        "PDB 8PQH (PDGFRA-T674I + avapritinib pyrazole N-Me carbon C), highlighting K623, K606, and K630 "
        "within the 8–22 Å linker-reach window. (B) RDKit exact TPSA vs. chemistry-specific Pfizer CNS-MPO "
        "separates CNS-penetrant avapritinib (MPO 3.80) from BBB-excluded ripretinib (2.17) and PROTAC leads "
        "(TPSA 175.5–227.1 Å²; MPO 1.07–3.00)."
    ),
    "figures/Figure4_PROTAC_2D_Structures.png": (
        "Figure 4. RDKit-Validated 2D Chemical Structures of Reference TKIs and Six Candidate PDGFRA PROTACs. "
        "Structures depict PubChem-verified Avapritinib (CID 118023034) and Ripretinib (CID 71584930) alongside "
        "Series 1 (PROTAC-1/2/3 anchored to the PDB 9TFB 6-methoxyquinazoline C7-ether -O-CH2-CH2- clearance stem), "
        "Series 2 (PROTAC-4/5 anchored to the 8PQH 1-methylpyrazole N), and Series 3 (PROTAC-6 lower-MW "
        "bioorthogonal norbornene glioma precursor)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    p = BASE_DIR / rel_path
    b64 = base64.b64encode(p.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float = 4.2) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    uri = img_to_data_uri(rel_path)
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{uri}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    # Replace inline figure callout paragraphs with embedded high-res figures
    replacements = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_Empirical_Audit_and_Synergy\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_Empirical_Audit_and_Synergy.png", 3.5),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_Stratified_FAERS_Forest_Plot\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_Stratified_FAERS_Forest_Plot.png", 3.6),
        ),
    ]
    for pat, rep in replacements:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"

    # Inject Figure 3 and Figure 4 cleanly stacked on one balanced page before Section 4 Discussion
    fig34 = (
        make_figure_html("figures/Figure3_PDGFRA_PROTAC_Geometry_and_MPO.png", 2.65)
        + "\n"
        + make_figure_html("figures/Figure4_PROTAC_2D_Structures.png", 4.95)
    )
    marker = "<h2>4. Discussion</h2>"
    assert marker in html, "Could not find Section 4 Discussion marker"
    html = html.replace(marker, fig34 + "\n" + marker, 1)
    return html


def tag_tables(html: str) -> str:
    # Keep Table N titles glued to their following tables
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    # Add classes to tables so Table 4 (SMILES) gets tailored column widths
    idx = [0]

    def repl(match):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    return re.sub(r"<table>", repl, html)


CSS = """
@page {
  size: letter;
  margin: 0.62in 0.62in 0.68in 0.62in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 9.2pt;
  line-height: 1.44;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 14.5pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8pt 0;
  padding-bottom: 6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 11.4pt;
  color: #0f172a;
  margin: 14pt 0 5pt 0;
  padding-bottom: 2.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.9pt;
  color: #1e3a8a;
  margin: 10pt 0 4pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p {
  margin: 0 0 6pt 0;
  text-align: justify;
  hyphens: auto;
}
hr {
  border: none;
  border-top: 0.75pt solid #e2e8f0;
  margin: 9pt 0;
}
ul, ol {
  margin: 3pt 0 7pt 0;
  padding-left: 16pt;
}
li {
  margin-bottom: 3pt;
  text-align: left;
}
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 7.7pt;
  background: #f1f5f9;
  padding: 0.5pt 2.5pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
}
a {
  color: #1d4ed8;
  text-decoration: none;
}
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 6pt 0 10pt 0;
  font-size: 7.4pt;
  line-height: 1.3;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 4pt 4.5pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
}
table.tbl td {
  padding: 3.5pt 4.5pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
}
table.tbl tr {
  break-inside: avoid;
  page-break-inside: avoid;
}
table.tbl tbody tr:nth-child(even) {
  background: #f8fafc;
}
/* Table 1: 5 columns */
table.tbl-1 th:nth-child(1) { width: 17%; }
table.tbl-1 th:nth-child(2) { width: 21%; }
table.tbl-1 th:nth-child(3) { width: 24%; }
table.tbl-1 th:nth-child(4) { width: 24%; }
table.tbl-1 th:nth-child(5) { width: 14%; }

/* Table 2: 7 columns */
table.tbl-2 th:nth-child(1) { width: 16%; }
table.tbl-2 th:nth-child(n+2) { width: 14%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 5 columns */
table.tbl-3 th:nth-child(1) { width: 22%; }
table.tbl-3 th:nth-child(2) { width: 21%; }
table.tbl-3 th:nth-child(3) { width: 19%; }
table.tbl-3 th:nth-child(4) { width: 20%; }
table.tbl-3 th:nth-child(5) { width: 18%; }

p.table-title {
  margin: 9pt 0 3pt 0;
  break-after: avoid;
  page-break-after: avoid;
  text-align: left;
}
/* Table 4: 10 columns with cleanly unwrapped numbers/formulas and wrapped SMILES */
table.tbl-4 {
  font-size: 6.3pt;
  line-height: 1.24;
}
table.tbl-4 th, table.tbl-4 td {
  padding: 3pt 3.2pt;
}
table.tbl-4 code {
  font-size: 5.6pt;
  padding: 0.4pt 1.2pt;
}
table.tbl-4 td:nth-child(3) code {
  word-break: break-all;
}
table.tbl-4 th:nth-child(1) { width: 13.0%; }
table.tbl-4 th:nth-child(2) { width: 11.2%; }
table.tbl-4 th:nth-child(3) { width: 23.3%; }
table.tbl-4 th:nth-child(4) { width: 7.4%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 6.0%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.8%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 5.8%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 4.5%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 6.8%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 15.2%; }
table.tbl-4 td:nth-child(2),
table.tbl-4 th:nth-child(n+4):nth-child(-n+9),
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) {
  white-space: nowrap;
}
table.tbl-4 td:nth-child(n+4):nth-child(-n+9) { text-align: right; }

figure.pub-fig {
  margin: 8pt 0 10pt 0;
  padding: 5pt 6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img {
  max-width: 100%;
  height: auto;
  display: block;
  margin: 0 auto 4pt auto;
}
figure.pub-fig figcaption {
  font-size: 7.7pt;
  line-height: 1.33;
  color: #334155;
  text-align: left;
}
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found for headless PDF rendering.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = tag_tables(body)

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>Empirical Auditing of Foundation Perturbation Models in Precision Oncology (PDGFRA)</title>
<style>{CSS}</style>
</head>
<body>
{body}
</body>
</html>
"""
    TMP_HTML.write_text(full_html, encoding="utf-8")

    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    print(f"Compiled PDF: {PDF_PATH} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
