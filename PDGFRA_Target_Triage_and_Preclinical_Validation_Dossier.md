# PDGFRA (`ENSG00000134853`) Target Triage & Preclinical Validation Dossier

**Date:** December 6, 2026  
**Target:** *PDGFRA* — Platelet-derived growth factor receptor alpha (`ENSG00000134853`, UniProt `P16234`, RefSeq `NM_006206.6`)  
**Primary Indication:** *PDGFRA*-mutant Gastrointestinal Stromal Tumor (GIST; `MONDO_0011719`), including exon 18 `D842V` and avapritinib-refractory / drug-tolerant persister (DTP) states  
**Secondary Translational Indications:** *PDGFRA*-driven glioma, lenvatinib-resistant hepatocellular carcinoma (HCC), and *KIT*/*PDGFRA*-altered myeloid neoplasms  

---

## 1. Executive Decision Summary

**Target Validity & Tractability:** *PDGFRA* is a clinically validated oncogenic driver with top-tier disease association in **GIST (`0.825`)** and **GIST-plus syndrome (`0.740`)**, strong loss-of-function constraint (`LoF o/e = 0.206`, score `1.000`), and proven tractability across **small molecules** (FDA-approved avapritinib and ripretinib), **antibodies** (historical precedent; olaratumab withdrawn), and **PROTAC degraders** (ubiquitination sites, half-life data, and high-affinity small-molecule binders).

**Unmet Clinical Bottleneck:** Although avapritinib delivers deep responses in imatinib-refractory *PDGFRA* `D842V` GIST, relapse occurs via **on-target secondary ATP-binding-pocket mutations (`V658A`, `N659K`, `Y676C`, `G680R`)** while tumors remain PDGFRA-dependent (`PMID 32972961`), and non-GIST contexts display `MED8–CDK7` super-enhancer resistance (`PMID 42157323`) or PTEN/AKT/β-catenin escape (`PMID 40336047`). Cross-checking CellGemma predictions against **Broad DepMap CRISPR (`N = 1,208`; 75 *PDGFRA*-dependent lines)** and **real in vivo `SU-DIPG-XVII` PDX scRNA-seq (`GSE262775`, *Nat Genet* 2026, `PMID 42020604`)** confirms that acute avapritinib exposure induces **RTK/MAPK reactivation (`KIT`, `EGFR`, `MET`, `ARAF`, `MAPK1/3`, `-SPRY2`), hypoxic `CA12` upregulation (+3.9×), and pro-apoptotic suppression (`-PMAIP1`, `-BAX`)** in tumors genetically dependent on **`BCL2L1` (86.7% DepMap), `MCL1` (78.7%), and `MED8–CDK7` (100%)—not `BCL2` (1.3%)**. *(CellGemma's earlier predictions of an avapritinib OXPHOS/IGF2/AURKA surge and venetoclax-driven `BCL2L1` collapse were refuted in vivo and removed as primary claims.)*

**Recommended Two-Track Strategy:**
1. **Track A — Near-Term Repurposing & Combination Benchmarking:**
   * **Track A1 — Avapritinib + Samuraciclib (`CDK7` inhibitor):** Targets the 100%-essential `MED8–CDK7` super-enhancer axis (`PMID 42157323`) and uniquely combined `#1` `-BCL2L1` collapse with `+BBC3` (PUMA) + `+GSDMD` in CellGemma.
   * **Track A2 — Avapritinib + DT2216 (VHL platelet-sparing BCL-XL PROTAC, `PMID 40163809`, `NCT04886622`/`NCT06964009`):** Directly targets the empirically validated `BCL2L1` dependency (86.7% DepMap) while avoiding navitoclax's severe thrombocytopenia/ICH collision (`FAERS Thrombocytopenia ROR = 18.53`).
   * **Track A3 — Avapritinib + reduced-dose Venetoclax (≥50% reduction per FDA P-gp Table 8) or MEK/SHP2 inhibition:** Venetoclax already has active human AML cohorts with avapritinib (`NCT07028073`, `NCT06783790`), but DepMap (`BCL2` 1.3% essential) and `GSE262775` show its solid-tumor utility depends strictly on non-canonical `MED8` activity; MEK/SHP2 co-blockade directly counters the empirically validated `MAPK1/3`/`ARAF`/`-SPRY2` escape.
   * **Disqualified / Deprioritized:** **Navitoclax** (FAERS thrombocytopenia `ROR 18.53` compounding avapritinib `ROR 4.23` and ICH risk) and **Alisertib** (`AURKA` actually drops `-0.99` log2FC in vivo under avapritinib).
2. **Track B — Best-in-Class Modality:** Prioritize **first-in-class mutant-*PDGFRA* PROTAC degradation** (6,7-quinazoline `PMID 42562826` or avapritinib `Gα-pocket` `8PQH` warheads × VHL/CRBN), benchmarked against **velzatinib (IDRX-42)** and **DCC-3009**. Catalytic degradation simultaneously targets secondary ATP-pocket mutants (`G680R`/`V658A`/`T674I`), ranked #1 in CellGemma (`-BCL2L1`, `-SHMT2`, `-PIK3CA`, `-ARAF`), and natively restricts BBB penetration to eliminate avapritinib's unique neuro-cognitive liability (`FAERS Cognitive ROR = 4.66` vs. ripretinib `1.04`).

---

## 2. Genetic, Disease & Tractability Foundation (Open Targets)

Queried live from Open Targets Platform GraphQL API v4 (`ENSG00000134853`; 4,251 total associated diseases; 33 drug/clinical candidates; 0 curated target-level safety liabilities).

### 2.1 Top 10 Associated Diseases

| Rank | Disease | Ontology ID | Overall Score | Strongest Evidence (Datatype Score) |
|---:|---|---|---:|---|
| 1 | gastrointestinal stromal tumor | `MONDO_0011719` | **0.825** | clinical (0.98), literature (0.97) |
| 2 | GIST-plus syndrome | `EFO_0010279` | **0.740** | genetic_association (0.84), genetic_literature (0.82) |
| 3 | neoplasm | `MONDO_0005070` | **0.638** | literature (0.98), clinical (0.95) |
| 4 | acute myeloid leukemia | `MONDO_0018874` | **0.632** | clinical (0.91), literature (0.73) |
| 5 | cancer | `MONDO_0004992` | **0.631** | affected_pathway (0.97), literature (0.83) |
| 6 | soft tissue sarcoma | `MONDO_0018078` | **0.612** | clinical (0.89), somatic_mutation (0.46) |
| 7 | sarcoma | `MONDO_0005089` | **0.610** | clinical (0.91), literature (0.69) |
| 8 | renal cell carcinoma | `MONDO_0005086` | **0.605** | clinical (0.98), literature (0.33) |
| 9 | idiopathic pulmonary fibrosis | `EFO_0000768` | **0.600** | clinical (0.97), animal_model (0.40) |
| 10 | non-small cell lung carcinoma | `MONDO_0005233` | **0.600** | clinical (0.86), literature (0.48) |

### 2.2 Tractability, Constraint & Competitive Drug Landscape

* **Tractability Flags (`value=True`):**
  * **Small Molecule (`SM`):** Approved Drug, Structure with Ligand, High-Quality Ligand, Druggable Family.
  * **PROTAC (`PR`):** UniProt Ubiquitination, Database Ubiquitination, Half-life Data, Small Molecule Binder.
  * **Antibody (`AB`):** Approved Drug (*note: olaratumab `CHEMBL1743049` withdrawn in STS; tovetumab `CHEMBL2364651` Phase 2*), UniProt/GO high-confidence cell-surface localization, SigP/TMHMM.
* **Genetic Constraint:** `LoF o/e = 0.206` (90% CI `0.150–0.287`, score `1.000`); `missense o/e = 0.749` (`0.712–0.789`, score `3.920`); `synonymous o/e = 0.936`.
* **Key Approved / Late-Stage Drugs:**
  * **Avapritinib** (`CHEMBL4204794` / `DB15233`, FDA approved Jan 9, 2020 — Ayvakit): Oral KIT/PDGFRA type-I inhibitor; FDA-labeled for *PDGFRA* exon 18-mutant unresectable/metastatic GIST, AdvSM, and ISM.
  * **Ripretinib** (`CHEMBL4216467` / `DB14840`, FDA approved May 15, 2020 — QINLOCK): Oral switch-control KIT/PDGFRA inhibitor for advanced GIST.
  * **Multi-kinase TKIs:** Sunitinib (`CHEMBL535`), regorafenib (`CHEMBL1946170`), pazopanib (`CHEMBL477772`), nintedanib (`CHEMBL502835`, IPF/SSc-ILD), crenolanib (`CHEMBL2105728`, Phase 3 GIST/AML), seralutinib (`CHEMBL4650333`, Phase 3 PAH).

---

## 3. Clinical, Variant & Resistance Landscape (`biomcp`)

### 3.1 Actionable & Resistance Variants (`NM_006206.6`)

| Variant | Coordinate (GRCh37) / IDs | CADD / REVEL | Domain & Therapeutic Impact |
|---|---|---|---|
| **p.Asp842Val (`D842V`)** | `chr4:g.55152093A>T` / `rs121908585` / `COSM736` | 31.0 / 0.861 | Exon 18 activation loop; primary imatinib/sunitinib resistance (CIViC EID15, EID16, EID4597); primary FDA indication for **avapritinib**. |
| **p.Thr674Ile (`T674I`)** | `chr4:g.55144547C>T` / `rs121908587` / `COSM743` | 33.0 / 0.790 | Exon 14 gatekeeper; imatinib resistance in *FIP1L1-PDGFRA* myeloid/eosinophilic neoplasms (CIViC EID1446, EID7020; preclinical ponatinib EID1779). |
| **p.Val561Asp (`V561D`)** | `chr4:g.55141036T>A` | — / 0.906 | Pathogenic juxtamembrane-domain activating mutation in GIST. |
| **p.Asp846Tyr/Val (`D846Y/V`)** | `chr4:g.55152104G>T`, `chr4:g.55152105A>T` | — / 0.823–0.861 | Pathogenic exon 18 activation-loop mutations (Reactome `R-HSA-9671958`, `R-HSA-9674306`). |
| **p.Tyr555Cys (`Y555C`)** | `chr4:g.55141018A>G` | — / 0.879 | Pathogenic germline/somatic GIST-associated variant. |
| **`V658A`, `N659K`, `Y676C`, `G680R`** | Secondary kinase-domain mutations (exons 13–15) | — | Recurrent acquired **avapritinib resistance** substitutions sterically blocking drug binding while retaining PDGFRA dependency (`PMID 32972961`). |

### 3.2 Literature-Verified Resistance & Repurposing Mechanisms

* **On-Target Avapritinib Resistance (`PMID 32972961`, *Cancer Discov* 2021):** 6 of 7 progressing *PDGFRA*-mutant GIST patients harbored secondary exons 13–15 kinase-domain substitutions (`V658A`, `N659K`, `Y676C`, `G680R`). Tumors remained PDGFRA-addicted, nominating **PDGFRA protein degradation / stability targeting** and next-gen ATP-pocket TKIs.
* **ctDNA Longitudinal Sequencing (`PMID 37105265`, *Ann Oncol* 2023, Phase III VOYAGER):** Baseline Guardant360 ctDNA detected *PDGFRA* mutations in 5.4% and *KIT* in 75.1% of TKI-resistant GIST. ATP-binding-pocket mutations negatively prognosticated avapritinib mPFS (`1.9` vs `5.6` mo on regorafenib), validating ctDNA for TKI sequencing and resistance tracking.
* **Epigenetic Super-Enhancer Resistance (`PMID 42157323`, *J Exp Clin Cancer Res* 2026):** Mediator subunit **`MED8`** cooperates with **`CDK7`** at *PDGFRA* super-enhancers to drive avapritinib resistance in glioma; repurposed **venetoclax** targeted MED8 and synergized with avapritinib across glioma organoids and xenografts.
* **HCC Lenvatinib-Resistance Repurposing (`PMID 40336047`, *J Exp Clin Cancer Res* 2025):** *PDGFRA* overexpression drives lenvatinib resistance via **PTEN/AKT/GSK-3β/β-catenin**; avapritinib + lenvatinib resensitized orthotopic HCC, PDO, and PDX models.
* **Core Pathways (KEGG / Reactome):** MAPK (`hsa04010`), Ras (`hsa04014`), PI3K-Akt (`hsa04151`), JAK-STAT (`hsa04630`), Glioma (`hsa05214`), Central carbon metabolism in cancer (`hsa05230`), Reactome PDGFRA (`R-HSA-186794`).

### 3.3 Active Clinical Trials Landscape

BioMCP returns **18 recruiting** and **13 active-not-recruiting** trials for `mutation=PDGFRA`, plus **4 recruiting AML trials** pairing avapritinib + venetoclax (**0 trials** for avapritinib + venetoclax in GIST; **0 trials** for avapritinib + navitoclax in any indication):

| NCT ID | Phase | Status | Intervention(s) | Indication / Relevance |
|---|---|---|---|---|
| `NCT07218926` | Phase 3 | Recruiting | **IDRX-42 (velzatinib)** vs. Sunitinib | Post-imatinib GIST (next-gen KIT/PDGFRA TKI) |
| `NCT07689201` | Phase 2 | Recruiting | **Velzatinib (GSK6042981)** | Post-imatinib/sunitinib/regorafenib/pimitespib GIST |
| `NCT06630234` | Phase 1/2 | Recruiting | **DCC-3009** (+ Rabeprazole) | Master protocol in GIST |
| `NCT04771520` | Phase 2 | Recruiting | **Avapritinib** | *KIT*/*PDGFRA*-mutant locally advanced/metastatic solid tumors |
| `NCT05461664` | Obs. | Recruiting | **Avapritinib** | Non-exon 18 *PDGFRA*-mutant unresectable/metastatic GIST |
| `NCT05009992` | Phase 2 | Recruiting | ONC201 + Paxalisib + RT / DNX-2401 | Diffuse midline glioma (PI3K/mTOR co-targeting context) |
| `NCT07028073` | Phase 1/2 | Recruiting | **Group B (UNFIT): Avapritinib + Venetoclax/Azacitidine** | Newly diagnosed *KIT*-mutant CBF-AML; defines **RP2D** of Ava + VA |
| `NCT06783790` | Phase 2 | Recruiting | **Avapritinib + Azacitidine + Venetoclax** | Post-allo-HSCT relapsed *KIT*-mutant CBF-AML (primary: 2-mo ORR) |
| `NCT07131059` | NA | Recruiting | Multi-agent MRD platform (incl. Avapritinib, Venetoclax) | Adult MRD-positive AML |
| `NCT06221683` | Phase 2 | Recruiting | Multi-agent induction platform (incl. Avapritinib, Venetoclax) | Pediatric/adolescent AML |

---

## 4. In-Silico Perturbation Synthesis (`CellGemma` 8-Run Matrix)

All simulations ran locally on Apple Silicon via `run_cellgemma.py` (`pratikgx/cellgemma-e4b-MLX-8bit`).

### 4.1 Baseline Stage — Avapritinib Inhibition vs. Genetic `PDGFRA` Loss
*Source gene set (9 genes): `PDGFRA KIT ETV1 PIK3CA AKT1 MAPK1 STAT3 MET MED8` (`--max-tokens 512`)*

* **Avapritinib:** Suppressed `-MET`, `-AURKB`, `-WRN`, `-HLA-DRA`, `-MICB`, but left `ETV1`/`PIK3CA`/`STAT3`/`MED8` uncollapsed and strongly induced a drug-tolerant persister signature: **`+BCL2L1` (#2 up)**, **`+HAX1`**, **`+IGF2`/`+IGF2BP1`**, **`+SHMT2`**, **OXPHOS (`+MT-ND3`, `+MT-CO1`, `+MT-ATP8`, `+MT-CYB`, `+OXA1L`)**, and Ras/Wnt/mitotic nodes (`+RASGRF2`, `+RGL2`, `+FZD5`, `+TACC3`, `+CDKN3`).
* **`PDGFRA` CRISPR KO:** Collapsed **`-ETV1`**, **`-STAT3`**, **`-PIK3CA`**, **`-MED8`**, **`-MET`**, `-MLST8`, and activated pro-apoptotic **`+BAK1`** and **`+BBC3` (PUMA)**, while still flagging residual adaptive nodes (`+ARAF`, `+RGL2`, `+IGF2BP1`, `+CA12`, `+TALDO1`, `+IDH3G`, `+NDUFA2`, `+UQCRQ`, `+MED25`/`+MED19`).

### 4.2 Persister-Escape Leaderboard (6 Arms)
*Source gene set (9 genes): `PDGFRA BCL2L1 MED8 ETV1 PIK3CA STAT3 ARAF SHMT2 CA12` (`--max-tokens 768`; 191–192 up and 191–192 down per run)*

| Rank | Perturbation | Source Genes Shifted (`-` good / `+` bad) | OXPHOS / Mito UP | MAPK / RTK / Cycle UP | Cell-Death & Resistance Notes |
|---:|---|---|---:|---:|---|
| **1** | **PDGFRA PROTAC Degrader** | **`-BCL2L1` (#1), `-SHMT2` (#2), `-PIK3CA` (#3), `-ARAF` (#5)** | **1** (`MRPL43`) | **4** (`MED17`, `RASSF4`, `MAP3K11`, `AURKAIP1`) | Cleanest overall collapse; no `+AURKA`; induces `+TP53INP1`/`+GADD45B`, mild `+BIRC6`/`+BCL2L2`/`+TNFRSF6B`/`+GSR` redox flags. |
| **2** | **Samuraciclib (CDK7i)** | **`-BCL2L1` (#1)**, `+CA12` (#47) | 9 (`NDUFA2`, `NDUFA4L2`, `COX14`, `OXA1L`, `UCP2`, `ETFB`, `MRPL41/47/50`) | **5** (`VEGFA`, `MYCBP`, `MYCL`, `PTK6`, `RASGEF1C`) | **Only arm combining `-BCL2L1` + `+BBC3` (PUMA) + `+GSDMD`**; suppresses `-MRAS`/`-RASD1`/`-FGF8`; no `+AURKA`; triggers hypoxia/glycolysis (`+CA12`, `+NDRG1`, `+GAPDH`, `+ALDOA`). |
| **3** | **Venetoclax (BCL2i)** | **`-BCL2L1` (#1)** | **3** (`UQCRFS1`, `COX15`, `MRPL47`; `-COQ4`) | 11 (`PKMYT1`, `AURKA`, `MAP3K6`, `FLT1`, `FGF10/6`, `PREX2`, `MED25`, etc.) | Suppresses `-EGFR`, `-EPHA2/10`, `-MAP2K6`, `-JUNB`, `-VEGFD`; induces **`+GSDME`**; misses `MED8` and `BAK1`/`BBC3`. |
| **4** | **Avapritinib + Venetoclax** *(combo prompt)* | 0 shifted | 4 (`ECHS1`, `UCP1`, `SDHAF3`, `TIMM8A`) | 9 (`FGFR4`, `FGF20`, `MAPK3` [ERK1], `PTK6`, `IGF2BP1`, `MYCL`, `CDKN3`) | Induces `+DAPK1` only; likely affected by free-text dual-drug prompt dilution in CellGemma, but flags `FGFR4`/ERK1 as a PD marker to monitor experimentally. |
| **5** | **Alisertib (AURKAi)** | **`+SHMT2` (#65), `+CA12` (#83)** | **13** (`IDH2`, `NDUFA2/8/AB1`, `UQCR10`, `COX5A`, `COQ7`, `OXA1L`, `ETFB`, `NADK`, etc.) | 7 (`AURKAIP1`, `IGF2BP1`, `CDKN1B`, `RGL2`, `MAPK13`, `MED19`) | Induces `+BBC3`/`+BNIP1` (offset by `+TNFRSF6B`), but worsens persister metabolism (`+SHMT2`, `+CA12`, heavy OXPHOS). **Deprioritize.** |
| **6** | **Navitoclax (BCL2/XL)** | **`-BCL2L1` (#1)**, **`+ARAF` (#74)** | **13** (`NDUFA2`, `UQCR10`, `UQCRQ`, `SURF1`, `ETFB`, `UCP2`, `ECHS1`, `TIMM9/10`, etc.) | **14** (`ARAF`, `MAP3K12`, `RGL2`, `PTK6`, `VEGFA`, `AURKA`, `IGF2BP1`, `CDK9`, `MED25`, etc.) | Downregulates MAPK brakes (`-SPRY2`, `-DUSP19/23`, `-RASSF2`), upregulates `+TNFRSF6B`, and carries severe clinical platelet toxicity. **Disqualify.** |

*Model Caveat:* CellGemma generates hypothesis-generating residual expression predictions from an 8-bit MLX generative model (`google/cellgemma-e4b` derivative); Section 4.3 below tests these predictions directly against public empirical CRISPR and in vivo scRNA-seq datasets.

### 4.3 Empirical Reality Check (Broad DepMap CRISPR + In Vivo `GSE262775` scRNA-seq)

To prevent in-silico artifacts from misdirecting wet-lab resources, all CellGemma claims were audited against two independent experimental datasets:

1. **Broad DepMap CRISPR Essentiality (`N = 1,208` cell lines via Open Targets `depMapEssentiality`):**
   * **75 cell lines** show *PDGFRA* dependency (`geneEffect < -0.5`; **14 strongly addicted lines** `< -1.0`, led by diffuse gliomas `DK-MG` `-2.08`, `42-MG-BA` `-1.94`, `U343` `-1.19`, osteosarcomas `HuO-3N1` `-1.22`, `NCC-OS1-X2-C1` `-1.19`, and esophagogastric adenocarcinomas; **0 GIST lines** exist in DepMap).
   * **Validated dependencies in *PDGFRA*-dependent lines:** **`CDK7`** (100%, median `-1.773`), **`AURKA`** (100%, median `-1.314`, highest correlation with `PDGFRA` `r = +0.108`), **`MED8`** (100%, median `-1.267`), **`BCL2L1`** (86.7%, median `-0.955`; **14/14** strong lines), **`MCL1`** (78.7%, median `-0.720`), and **`PIK3CA`** (38.7%, median `-0.426`).
   * **Non-essential at baseline:** **`BCL2` (1.3%, median `-0.005`; 0/14 strong lines)**, `SHMT2` (2.7%), `ETV1` (0%), `ARAF` (0%), and `CA12` (0%). Thus, **solid *PDGFRA*-driven tumors depend on `BCL2L1`/`MCL1` and `MED8–CDK7`, not canonical `BCL2`.**
2. **Real In Vivo Human Tumor scRNA-seq (`GSE262775`, *Nat Genet* 2026, `PMID 42020604` — `SU-DIPG-XVII` PDX Day 5, 34,044 cells across Vehicle `n=2`, Avapritinib `n=2`, Venetoclax `n=2`):**
   * **VALIDATED:**
     * **Hypoxic `CA12` induction under Avapritinib:** `CA12` jumped **`+1.91` log2FC** (`20.8 → 80.6` CPM; ~3.9× up).
     * **RTK/MAPK escape under Avapritinib:** **`KIT` (`+0.99`), `MAPK1` (`+0.71`), `MAPK3` (`+0.67`), `EGFR` (`+0.65`), `ARAF` (`+0.54`), `MET` (`+0.50`), `RGL2` (`+0.50`)** all increased while negative brake **`SPRY2` (`-0.84`)** dropped.
     * **Apoptotic suppression under Avapritinib:** **`PMAIP1` (`-0.96`)** and **`BAX` (`-0.60`)** declined; `BBC3` remained flat (`0.00`); `BCL2L1` remained persistent (`+0.17`).
     * **Venetoclax pyroptosis & intact `MED8`/`PDGFRA`:** Venetoclax induced `GSDME` (`+0.69`), `GSDMD` (`+0.86`), and `BBC3` (`+0.58`), but left `MED8` (`+0.47`) intact and enriched `PDGFRA` (`+1.01`), `ETV1` (`+1.31`), and `STAT3` (`+1.16`).
   * **REFUTED (removed from primary hypothesis):**
     * **Avapritinib OXPHOS surge:** Mitochondrial OXPHOS genes **dropped** in vivo (`MT-CYB -1.76`, `MT-ND3 -1.40`, `MT-ATP8 -0.99`, `MT-CO1 -0.73`).
     * **Avapritinib `IGF2`/`AURKA` spike:** `IGF2` (`-2.37`), `AURKA` (`-0.99`), and `MKI67` (`-0.82`) **dropped** in vivo (true cell-cycle slowdown).
     * **Venetoclax `BCL2L1` collapse:** Venetoclax lowered `BCL2` (`-0.56`) only; `BCL2L1` (`+0.18`) and `MCL1` (`+0.27`) stayed elevated.

---

## 5. Translational Safety & Clinical Pharmacology Blueprint (OpenFDA)

### 5.1 Formal OpenFDA FAERS Disproportionality Analysis (`N = 21,054,159` Reports)
Reproducible Primary Suspect (`drugcharacterization:1`) 2×2 disproportionality analysis generated via [faers_disproportionality.py](faers_disproportionality.py) and saved to [faers_disproportionality_results.csv](faers_disproportionality_results.csv). Strong signal threshold: `a ≥ 3`, `ROR lower 95% CI > 1.0`, `PRR ≥ 2.0`, and Bayesian `IC025 > 0`.

| Drug (Primary Suspect N) | Thrombocytopenia Cluster `ROR (95% CI)` / `IC025` | ICH Cluster `ROR (95% CI)` / `IC025` | Cognitive Cluster `ROR (95% CI)` / `IC025` | Neutropenia Cluster `ROR (95% CI)` / `IC025` |
|---|---|---|---|---|
| **Avapritinib** (`12,648`) | **4.23 (3.88–4.61)** / **`+1.88`** (`a=530`, 4.19%) | 1.34 (1.04–1.74) / `-0.02` (`a=58`, 0.46%) | **4.66 (4.35–5.00)** / **`+2.02`** (`a=850`, 6.72%) | 0.46 (0.35–0.60) / `-1.57` (`a=54`) |
| **Ripretinib** (`5,242`) | 0.39 (0.25–0.60) / `-2.07` (`a=21`, 0.40%) | 0.06 (0.01–0.39) / `-7.40` (`a=1`, 0.02%) | 1.04 (0.84–1.29) / `-0.31` (`a=83`, 1.58%) | 0.04 (0.01–0.16) / `-6.90` (`a=2`) |
| **Imatinib** (`45,781`) | **3.04 (2.88–3.21)** / **`+1.48`** (`a=1,394`, 3.04%) | 1.84 (1.63–2.06) / `+0.67` (`a=286`, 0.62%) | 0.74 (0.68–0.80) / `-0.58` (`a=517`, 1.13%) | **2.46 (2.31–2.61)** / **`+1.17`** (`a=1,030`) |
| **Venetoclax** (`62,856`) | **8.81 (8.56–9.07)** / **`+2.95`** (`a=5,158`, 8.21%) | **2.12 (1.94–2.33)** / **`+0.92`** (`a=453`, 0.72%) | 0.65 (0.60–0.70) / `-0.75` (`a=625`, 0.99%) | **11.55 (11.25–11.87)** / **`+3.31`** (`a=6,002`) |
| **Navitoclax** (`180`, IND) | **18.53 (12.45–27.58)** / **`+3.03`** (`a=29`, 16.11%) | 3.28 (0.81–13.20) / `-1.43` (`a=2`, 1.11%) | 1.09 (0.35–3.43) / `-1.96` (`a=3`, 1.67%) | **13.30 (8.36–21.17)** / **`+2.49`** (`a=20`) |

**Key Pharmacovigilance Conclusions:**
1. **Avapritinib's cognitive signal is unique among GIST TKIs (`ROR 4.66` vs. Ripretinib `1.04` and Imatinib `0.74`)**—directly validating the commercial/clinical value of a **BBB-excluded *PDGFRA* PROTAC** (`PMID 38167404`).
2. **Avapritinib vs. Ripretinib platelet/ICH divergence:** Avapritinib carries a **10.8× higher thrombocytopenia ROR** (`4.23` vs `0.39`) and **~22× higher ICH ROR** (`1.34` vs `0.06`) than ripretinib.
3. **Why Navitoclax is disqualified and Venetoclax still requires strict platelet guardrails:** Navitoclax exhibits extreme thrombocytopenia disproportionality (**`ROR 18.53`, 16.1% of reports**) and the highest ICH point estimate (`ROR 3.28`). Even **venetoclax** shows significant thrombocytopenia (`ROR 8.81`) and ICH (`ROR 2.12`, partly confounded by AML/CLL indication), making **platelet-sparing VHL BCL-XL degraders (`DT2216`, `PMID 40163809`)** and **mandatory ≥50% venetoclax P-gp dose reduction** critical safety strategies.
*(Caution: FAERS disproportionality reflects spontaneous/IND reporting odds, not true incidence or causality, and is subject to indication confounding in AML/CLL/AdvSM.)*

### 5.2 Exact FDA Prescribing Rules for Avapritinib + Venetoclax Adaptation

1. **Mandatory ≥50% Venetoclax Dose Reduction (Unidirectional P-gp + Weak CYP3A4 DDI):**
   * Avapritinib (`Ayvakit` Sec. 7.2 & 12.3) is a **P-gp / intestinal BCRP inhibitor** and a **weak CYP3A inhibitor** (oral midazolam AUC **1.51×** at 300 mg QD), and is **not** a P-gp/BCRP substrate.
   * Venetoclax (`Venclexta` Sec. 2.6 Table 8 & 7.1) is a CYP3A4 + P-gp substrate (not a CYP3A inhibitor/inducer). Table 8 mandates: with a **P-gp inhibitor**, **reduce the venetoclax dose by at least 50%** (e.g., **200 mg QD** target instead of 400 mg QD, with a proportionally halved ramp-up) and wait **2–3 days** after discontinuing avapritinib before restoring full venetoclax dosing.
2. **Third-Party CYP3A4 Prohibition:** Both agents are major CYP3A4 substrates (itraconazole increases avapritinib AUC **+600%**; ketoconazole increases venetoclax AUC **+540%**). Prohibit strong CYP3A inhibitors/inducers; if a moderate CYP3A inhibitor is unavoidable, reduce GIST avapritinib **300 mg → 100 mg QD** (Sec. 2.6) and venetoclax by ≥50%.
3. **Opposite Food-Effect Administration:** Administer **avapritinib fasting** (≥1 h before or ≥2 h after a meal; Sec. 2.1) and **venetoclax with a meal and water** (Sec. 2.8), separating luminal GI peak exposures.
4. **Platelet & CNS Safety Guardrails (Sec. 5.1 & `NCT07028073`):** Exclude patients with prior unresolved ICH, active CNS bleeding, or coagulation disorders. Require baseline platelets ≥75–100 × 10⁹/L for solid-tumor Phase 1 (FDA AdvSM floor: `<50 × 10⁹/L`), check CBC **every 2 weeks for the first 8 weeks**, hold/reduce avapritinib if platelets fall `<50 × 10⁹/L`, permanently discontinue for any-grade ICH, and monitor cognition (Sec. 5.2) and TLS during venetoclax ramp-up (Sec. 5.1).

---

## 6. Preclinical Experimental Validation Plan

### 6.1 Model Panel
1. **Primary *PDGFRA* `D842V` GIST:** Isogenic engineered GIST-T1-`PDGFRA^D842V` (or patient-derived *PDGFRA* `D842V` GIST cell line / PDO) + generated **avapritinib drug-tolerant persisters (DTPs)** (14–21 days at IC80–IC90 avapritinib).
2. **Secondary On-Target Resistance Panel (`PMID 32972961`):** Isogenic double-mutant lines harboring **`D842V/G680R`**, **`D842V/V658A`**, **`D842V/N659K`**, and **`D842V/T674I`**.
3. **Cross-Indication Epigenetic Control (`PMID 42157323`):** One *PDGFRA*-amplified / `MED8`-high glioma stem-cell or PDO line to benchmark `MED8–CDK7` super-enhancer sensitivity.

### 6.2 Experimental Arm Matrix

| Track | Arm | Purpose | Benchmark / Controls |
|---|---|---|---|
| **Baseline** | DMSO vehicle; Avapritinib mono; `PDGFRA` CRISPR KO | Define DTP induction (`CA12`, RTK/MAPK, `-PMAIP1/-BAX`) vs. genetic ablation benchmark | Positive/negative benchmarks |
| **Track A1** | **Avapritinib + Samuraciclib (CDK7i)** (6×6 dose matrix) | Target 100%-essential `MED8–CDK7` axis + **`BBC3` (PUMA) / `GSDMD`** cell death | Compare vs. Samuraciclib mono; monitor `CA12`/hypoxia |
| **Track A2** | **Avapritinib + DT2216 (VHL BCL-XL PROTAC)** (`PMID 40163809`, `NCT06964009`) | Target empirically validated 86.7% `BCL2L1` dependency while **sparing platelets** (unlike navitoclax) | Compare vs. DT2216 mono; monitor `MCL1` compensation |
| **Track A3** | **Avapritinib + Venetoclax** *and* **Avapritinib + Trametinib/SHP2i** | Test non-canonical `MED8` venetoclax activity (`PMID 42157323`) vs. direct blockade of empirically validated `MAPK1/3`/`ARAF`/`-SPRY2` escape (`GSE262775`) | Compare vs. single agents; monitor p-ERK1/2, `MED8`, `GSDME` |
| **Track B** | **PDGFRA PROTAC Degrader** (6,7-quinazoline `PMID 42562826` or avapritinib `8PQH` × VHL/CRBN) | Validate #1 CellGemma hit & pan-mutant degradation across `D842V`, `G680R`, `V658A`, `N659K`, `T674I` with BBB exclusion | Benchmark vs. **Velzatinib (IDRX-42)** / **DCC-3009** + CRISPR KO |
| **Comparator** *(in vitro only)* | Navitoclax | Mechanistic BCL-XL benchmark only (excluded from in vivo translation due to FAERS thrombocytopenia `ROR 18.53` / ICH risk) | — |

### 6.3 Pharmacodynamic, Cell-Death & Metabolic Readout Panel (24 h, 72 h, Day 14 DTP)

* **Empirically Prioritized Escape Signaling (Western / RPPA + Bulk/scRNA-seq):**
  * On-target & lineage: Total/p-PDGFRA (Y754/Y849), `ETV1`, `MED8`, `CDK7`.
  * **Validated RTK/MAPK bypass (`GSE262775`):** `KIT`, `EGFR`, `MET`, `ARAF`, p-ERK1/2 (`MAPK1`/`MAPK3`), and negative brake `SPRY2`.
  * **Validated survival & hypoxia (`DepMap` + `GSE262775`):** `BCL2L1` (BCL-XL), `MCL1`, `PIK3CA` / p-AKT (S473), and **`CA12`** (carbonic anhydrase XII / acidosis-hypoxia marker).
* **Cell Death Mechanism:**
  * Intrinsic apoptosis: `BAK1`, `BBC3` (PUMA), **`PMAIP1` (NOXA)**, `BAX`, BH3 profiling (HRK/MS1/BAD peptides for BCL-XL vs. MCL-1 priming), cleaved Caspase-3/PARP, Annexin V/PI.
  * Pyroptosis / secondary necrosis: Cleaved **`GSDME`** (Venetoclax arm), cleaved **`GSDMD`** (CDK7i arm), extracellular LDH release.
* **Metabolic & Durability Readouts:**
  * Extracellular acidification / hypoxia buffering (Seahorse ECAR + intracellular pH for `CA12` axis) and 28–42 day **persister regrowth / colony-formation washout assay** after 14-day drug exposure.

### 6.4 In Vivo Validation & Quantitative Go/No-Go Gates

* **In Vivo Design (PDX / Cell-Line Xenograft in NSG mice):**
  * Cohorts (n = 8–10/arm): Vehicle, Avapritinib (clinically relevant steady-state exposure), Track A1 (Avapritinib + Venetoclax with PK-matched exposure & fasting/fed separation), Track A2 (Avapritinib + Samuraciclib), and Track B (lead PDGFRA PROTAC or Velzatinib).
  * **Safety & Biomarkers:** Biweekly CBC (platelets, ANC, Hb), body weight, neuro-behavioral/bleeding observation, tumor PD at Day 7 (IHC/WB for p-PDGFRA, total PDGFRA, BCL-XL, PUMA, Ki-67, cleaved caspase-3), and longitudinal plasma ctDNA sequencing (`PMID 37105265`).

| Gate | Metric | **GO Criteria** | **NO-GO / Pivot Trigger** |
|---|---|---|---|
| **Gate 1 (In Vitro DTP)** | Bliss synergy & Day 28 regrowth | Bliss > +15 **and** ≥80% reduction in DTP regrowth vs. avapritinib mono; ≥50% drop in `BCL2L1` protein + apoptotic/pyroptotic induction (`BBC3`/c-PARP or c-`GSDME`/`GSDMD`). | Regrowth ≥50% of avapritinib mono or ≥2-fold p-ERK1/2 (`FGFR4`/`ARAF`) or OCR surge blocking cell death → add MEK/FGFR4i or pivot exclusively to Track B. |
| **Gate 2 (Secondary Mutants)** | IC50 / DC50 across `G680R`, `V658A`, `N659K`, `T674I` | Track B PROTAC achieves DC50 <100 nM & ≥75% PDGFRA degradation across ≥3/4 avapritinib-resistant mutants with concurrent `-PIK3CA`/`-SHMT2`/`-ARAF` drop. | Hook effect or loss of binding on `G680R`/`V658A` → swap warhead to type-II / allosteric switch-pocket binder (e.g., ripretinib/velzatinib scaffold). |
| **Gate 3 (In Vivo Efficacy & Safety)** | Tumor regression & platelet safety | ≥50% tumor regression (or ≥2× TGD over avapritinib mono) with **no Grade ≥3 thrombocytopenia (<50 × 10⁹/L)**, no CNS hemorrhage, and <15% body-weight loss. | Severe thrombocytopenia/bleeding or unacceptable myelosuppression → drop combination or re-schedule intermittent venetoclax/CDK7i dosing (e.g., 7–14 days on / 14 days off). |

---

## 7. Track B Medicinal Chemistry Deep Dive — *PDGFRA* PROTAC Design Strategy

### 7.1 Literature Precedent & White-Space Opportunity
A targeted PubMed/PubTator audit reveals **clear Class-III RTK degradation precedent—yet an open, first-in-class white space for mutant-active *PDGFRA* degraders**:

* **Published PDGFR-β degraders (membrane-RTK proof-of-concept):**
  * **Sorafenib-based PDGFR-β PROTACs** (`PMID 36508995`, *Bioorg Med Chem* 2023): First demonstration that heterobifunctional small molecules can selectively degrade a transmembrane PDGFR family receptor in cancer cells.
  * **Bioorthogonal intracellular self-assembling PDGFR-β PROTACs** (`PMID 37003135` & `PMID 36842319`, *Bioorg Chem* 2023): Tetrazine (`E3L-Tz`) + norbornene (`TPL-Nb`, e.g., `S4N-1`, `LN-1`) precursors self-assembled inside live U87 glioma cells to bypass large-MW permeability barriers and degrade PDGFR-β / VEGFR-2.
* **Published c-KIT / FLT3 degraders (paralog kinase proof-of-concept):**
  * **Dovitinib–CRBN PROTACs** (`PMID 34694800`, *J Med Chem* 2021): Induced UPS-dependent degradation of **c-KIT and FLT3-ITD** with superior in vitro and in vivo efficacy over the parent inhibitor.
  * **Sunitinib–VHL PROTACs** (`PMID 36332882`, *Bioorg Med Chem Lett* 2022): `PROTAC 5` degraded **c-KIT and FLT3** via the ubiquitin-proteasome system (`IC50 = 2.9 ± 1.5 μM` in HL-60).
* **Key White Space:** No selective *PDGFRA* (`D842V` / `G680R` / `V658A` / `T674I`) PROTAC is yet published in PubMed, despite `PMID 32972961` explicitly nominating PDGFRA protein-stability/degradation strategies to overcome avapritinib relapse and Open Targets flagging full PROTAC tractability (ubiquitination sites, half-life data, high-affinity binders).

### 7.2 Structural Enablement (PDGFRA Crystal Structure Library)

High-resolution X-ray co-crystal structures of WT and mutant PDGFRA (UniProt `P16234`, kinase domain `IPR000719`) directly enable structure-based warhead and exit-vector design:

| PDB ID | Resolution | Construct & Bound Ligand | Medicinal Chemistry Takeaway |
|---|---:|---|---|
| **`8PQH`** | 2.50 Å | **PDGFRA `T674I` + Avapritinib** (`PMID 38167404`, *Nat Commun* 2024) | Defines the **`Gα-pocket`** DFG-in binding mode; identifies solvent-exposed modifications that improve resistance profiles **and restrict BBB penetration** (mitigating neuro-cognitive toxicity). |
| **`9TF9` / `9TFA` / `9TFB`** (`PMID 42562826`) | 2.20 / 2.20 / 2.00 Å | **PDGFRA `G680R` + Avapritinib (`9TF9`) / 6,7-quinazolines Cpd 43 (`9TFA`) & Cpd 44 (`9TFB`)** (*Nat Commun* 2026) | First co-crystal structures of the **`G680R` avapritinib-resistance mutation**; directly prove `Arg680` occludes avapritinib's methylpyrazole (`-22.5%` SASA) while `9TFB`'s C7 2-methoxyethoxy stem snakes past `Arg680` via an `O38···Arg597` (`3.01 Å`) H-bond (`20×` SASA gain over `9TFA`). |
| **`6JOJ`** | 2.60 Å | **PDGFRA + Crenolanib** *(deposited with `Thr674` coordinates)* | Alternative DFG-in type-I warhead template; exit `C27` (`36.23 Å²`) faces `K623` (`8.0 Å`), `K688` (`8.7 Å`), and `K606` (`16.9 Å`). |
| **`9GZH`** | 2.20 Å | **PDGFRA `T674I` + covalent ponatinib derivative 19 (`A1IRC`)** (`PMID 39841084`, *J Med Chem* 2025) | First covalent PDGFRA kinase structure; informative for vector geometry (note: PROTACs should use **reversible** or **reversible-covalent** warheads to preserve catalytic turnover). |
| **`6JOL`** | 1.90 Å | **PDGFRA WT + Imatinib** | DFG-out type-II reference; explains why classical type-II warheads lose potency on activation-loop `D842V` (which locks DFG-in). |
| **`8PQJ` / `8PQK`** | 1.82 / 2.00 Å | **PDGFRA WT & APO `T674I`** | High-resolution apo structural benchmarks for ternary-complex modeling and linker-angle docking. |

### 7.3 Warhead Selection Matrix Against `D842V` + Secondary Mutants

Because primary `D842V` locks PDGFRA into the active **DFG-in** conformation, classical type-II DFG-out warheads (imatinib, sorafenib) are ineffective as primary `D842V` binders. Three warhead families should be prioritized in a parallel medicinal-chemistry library:

| Warhead Series | Binding Mode | Mutant Coverage (`D842V`, `T674I`, `G680R`, `V658A`/`N659K`) | Exit Vector & Design Rationale | Priority |
|---|---|---|---|---|
| **1. 6,7-Quinazoline scaffold** (`PMID 42562826`) | Mutant-selective ATP-pocket / solvent-front-tolerant hinge binder | Designed directly from the **`PDGFRA-G680R` structure** to tolerate solvent-front `G680R` and ATP-pocket mutations alongside `D842V`. | **6- or 7-position alkoxy/piperazine solvent-channel vector** provides an unobstructed, modular linker exit pointing directly into solvent away from Arg680. | **Primary (Pan-Mutant Lead)** |
| **2. Avapritinib / Crenolanib type-I (`Gα-pocket`)** (`8PQH`, `6JOJ`; `PMID 38167404`) | Potent DFG-in type-I + `Gα-pocket` engagement | Ultra-potent on `D842V` and `T674I`; reduced intrinsic affinity on `G680R` and `V658A`/`N659K` (potential rescue via positive ternary-complex cooperativity `α > 1`). | **Solvent-exposed piperazine / distal aryl exit vector** (`PMID 38167404`); conversion to a higher-MW/TPSA PROTAC natively restricts BBB entry, addressing avapritinib's FDA Warning 5.2 CNS toxicity. | **Primary (`D842V` / Benchmark Lead)** |
| **3. Switch-pocket / Type-II hybrid** (Ripretinib / Velzatinib class) | Switch-control / broad conformation coverage | Broad activity across primary & secondary KIT/PDGFRA mutants; lower intrinsic `D842V` potency for ripretinib than avapritinib. | Requires careful linker-angle modeling so the linker does not perturb switch-loop engagement; best deployed as a backup warhead if `G680R`/`V658A` evades Series 1–2. | **Backup / Rescue Series** |

### 7.4 E3 Ligase Selection (CRBN vs. VHL) & Linker Engineering

| Dimension | **CRBN Recruiting** (Lenalidomide / Phenyl-Glutarimide) | **VHL Recruiting** (VH032 / Hydroxyproline) |
|---|---|---|
| **Class-III RTK Precedent** | Dovitinib–CRBN degraded c-KIT & FLT3-ITD in vitro and in vivo (`PMID 34694800`). | Sunitinib–VHL (`PROTAC 5`) degraded c-KIT & FLT3 via UPS (`PMID 36332882`). |
| **Oral DMPK & Permeability** | **Superior:** smaller E3 ligand (~260 Da), lower TPSA, higher probability of oral bioavailability at ~750–850 Da. | **Challenging:** larger ligand (~430 Da) and higher HBD/TPSA; typically requires rigidified piperazine/spirocyclic linkers or parenteral/prodrug strategies. |
| **Selectivity & Safety Profile** | Risk of IMiD neosubstrate degradation (**GSPT1**, **IKZF1/3**, **SALL4**) causing cytopenias/teratogenicity; mitigate using **C5-linked / phenyl-glutarimide** CRBN binders + mandatory global proteomics counterscreen. | **Superior selectivity:** zero IMiD neosubstrate degradation; VHL ternary complexes often provide sharper **mutant-PDGFRA vs. WT-KIT** selectivity (critical to spare hematopoietic stem cells and avoid myelosuppression). |
| **CNS / BBB Exclusion (Advantage)** | High MW/TPSA naturally lowers brain-to-plasma ratio (`Kp,uu`), directly solving avapritinib's neuro-cognitive adverse event burden (`PMID 38167404`). | Even stronger peripheral restriction (`Kp,uu << 0.05`)—ideal for GIST (note: if targeting *PDGFRA*-driven glioma, a CRBN-based or bioorthogonal self-assembling precursor per `PMID 36842319` is required instead). |

**Recommended Synthesis & Biophysical Screening Funnel:**
1. **Mini-Library Matrix (24–36 compounds):** Cross **2 warheads** (6,7-quinazoline + avapritinib `Gα-pocket` core) × **2 E3 ligases** (phenyl-glutarimide CRBN + VH032 VHL) × **6 linkers** (3 flexible PEG/alkyl lengths spanning 6–12 atoms + 3 rigid piperazine/azetidine/alkyne linkers to optimize ternary cooperativity and oral properties).
2. **Biophysical Ternary-Complex Gate (`PMID 38284532`, *J Vis Exp* 2024):** Quantify binary `KD` (warhead vs. PDGFRA `D842V` & `D842V/G680R`), ternary cooperativity factor **`α`**, and **hook-effect window** by SPR/BLI before cellular scale-up.
3. **Cellular Mechanism & Selectivity Gate:**
   * Verify **HiBiT / Western `DC50` (<50 nM) and `Dmax` (>85%)** across `D842V`, `D842V/G680R`, `D842V/V658A`, and `D842V/T674I` with **>10-fold window over WT-KIT** (and WT-PDGFRB).
   * Confirm degradation pathway with **MG132 / MLN4924** (proteasome/neddylation rescue) **and bafilomycin A1** (to distinguish true UPS degradation from transmembrane RTK lysosomal internalization, `PMID 36508995`).
   * Run **TMT whole-proteome profiling** (24 h) to confirm clearance of `PDGFRA` and absence of `GSPT1`/`IKZF1`/`IKZF3` neosubstrate degradation, while checking our CellGemma PD panel (`-BCL2L1`, `-SHMT2`, `-PIK3CA`, `-ARAF`, and no OXPHOS/MAPK rebound).

---

## 8. Multi-Layer Empirical Upgrades (Stratified FAERS, Human GIST Biopsies, Single-Cell Inversion & 3D PDB PROTAC Geometry)

### 8.1 Indication-Stratified OpenFDA FAERS & Real-World Co-Administration Audit
Generated reproducibly via [faers_stratified_analysis.py](faers_stratified_analysis.py) → [faers_stratified_results.csv](faers_stratified_results.csv):

* **Strictly GIST-Only FAERS (`N = 20,613` reports — eliminates AML confounding):**
  * **Cognitive toxicity:** **Avapritinib** (`N = 3,647`) drives **404 cases (11.1%), `ROR = 11.30`** — **20× to 42× higher** than **Ripretinib** (`N = 4,022`, 1.8%, `ROR = 0.56`), **Imatinib** (`N = 4,838`, 1.0%, `ROR = 0.27`), **Sunitinib** (`N = 3,556`, 1.3%, `ROR = 0.40`), and **Regorafenib** (`N = 651`, 1.2%, `ROR = 0.42`).
  * **Intracranial hemorrhage (ICH):** **Avapritinib** leads all GIST TKIs (`19` cases, 0.5%, **`ROR = 1.77`**, 2 fatal) vs. **Ripretinib** (`1` case, `ROR = 0.06` — ~30× lower), Regorafenib (`0.45`), Imatinib (`1.24`), and Sunitinib (`1.33`).
  * **Thrombocytopenia:** Sunitinib leads (`5.6%`, `ROR = 5.41`), Avapritinib is `1.6%` (`ROR = 0.80`), and Ripretinib is lowest (`0.4%`, `ROR = 0.18`).
* **Strictly AML-Only FAERS (`N = 62,344` reports — proves global indication confounding):**
  * Inside AML, **Venetoclax (`N = 25,370`)** drops from global `ICH ROR 2.12` → **`0.60`** (below AML background) and `Neutropenia ROR 11.55` → **`0.72`**, while retaining mild thrombocytopenia disproportionality (`9.2%`, `ROR = 1.22`). Meanwhile **Avapritinib (`N = 138` AML reports)** already shows **`13.0%` thrombocytopenia (`ROR = 1.65`)**.
* **Real-World Co-Reported Avapritinib Interactions (Any Role, `N = 12,651`; 58 ICH reports with 27.6% fatality [16 deaths] and 55.2% hospitalization [32 cases]):**
  * **`Avapritinib + Venetoclax` (`N = 23` real-world reports):** `0` ICH, `0` cognitive, **but `5/23 (21.7%)` thrombocytopenia** (5.2× baseline avapritinib).
  * **`Avapritinib + Azoles/CYP3A4 Inhibitors` (`N = 47`):** **`7/47 (14.9%)` thrombocytopenia** (3.5× baseline).
  * **`Avapritinib + Anticoagulants` (`N = 166`):** **`2/166 (1.20%)` ICH** (2.6× baseline) and `9.0%` cognitive.

### 8.2 Primary Human GIST Patient Biopsy Validation (`GSE136755`, `PMID 31553483`)
Analyzed via [gist_patient_validation.py](gist_patient_validation.py) across **65 primary human GIST tumors** (**6 *PDGFRA*-mutant**: 3 `p.D842V`, 1 `p.D842_M844del`, 1 `p.V561D`, 1 `p.K646N/p.N659Y`; **57 *KIT*-mutant**; 2 WT):

* **Significant *PDGFRA*-mutant vs. *KIT*-mutant differences (Mann-Whitney U):** `PDGFRA` (`+1.56`, `p = 0.0135`, 98.5th pct), `KIT` (`-3.08`, `p = 0.00027`), **`MET` (`+1.89`, ~3.7× higher, `p = 0.0104`)**, **`CA12` (`+0.75`, `p = 0.0322`)**, `ETV1` (`-1.10`, `p = 0.0051`, still 92.7th pct), and trending lower `SPRY2` (`-1.32`, `p = 0.085`, priming MAPK escape).
* **Conserved top-quintile expression in *PDGFRA*-mutant human GIST:** `SHMT2` (`90.9th` pct), `MCL1` (`86.1st` pct), `MED8` (`80.1st` pct), and `CDK7` (`79.0th` pct), while `BCL2` trends lower (`-0.83`, `p = 0.29`) than in *KIT*-mutant GIST.

### 8.3 Matched `JE`-Batch Single-Cell `PDGFRA+` Drug Inversion (`GSE262775`, 67,448 Valid Cells)
Computed via [gse262775_sc_inversion.py](gse262775_sc_inversion.py) → [gse262775_inversion_results.csv](gse262775_inversion_results.csv) strictly within the matched `JE` batch (10 in vivo `SU-DIPG-XVII` PDX tumors):

* **Trametinib (MEKi) — Strongest Orthogonal Partner for Avapritinib:** Cuts `PDGFRA+` cell fraction from `33.2% → 17.7%`, crushes **`MCL1` (`-1.31`), `MKI67` (`-0.98`), `EGFR` (`-0.64`), `STAT3` (`-0.60`), `AURKA` (`-0.55`), `ETV1` (`-0.50`), and `PDGFRA` (`-0.34`)**, and restores `PMAIP1`/NOXA (`+0.38`)—leaving **`+KIT` (`+1.28`)** as its primary escape RTK, which Avapritinib directly inhibits.
* **Venetoclax (BCL2i):** Inverts **5/8** Avapritinib escape/block markers (`CA12` `-0.83`, `NDRG1` `-0.49`, `VEGFA` `-0.33`, `PMAIP1` `+0.40`, `BBC3` `+0.49`, `BAX` `+0.31`, `GSDME` `+0.64`), while enriching `PDGFRA+` cells (`+PDGFRA +0.62`, `+ETV1 +1.12`)—pointing to complementary subpopulation eradication rather than monotherapy activity.
* **Dinaciclib (CDKi):** Only tested agent lowering `MED8` (`-0.09`), `CDK7` (`-0.14`), `PIK3CA` (`-0.23`), `CA12` (`-0.37`), and `AURKA` (`-0.95`) while inducing `BBC3` (`+0.57`) and `GSDME`/`GSDMD`.

### 8.4 Quantitative 3D Structural PROTAC Geometry (`PDB 8PQH`, `6JOJ`, `9TF9`, `9TFA`, `9TFB`) and CNS-MPO Scoring
Generated via [pdb_structure_sasa_analysis.py](pdb_structure_sasa_analysis.py) & [validate_smiles_rdkit.py](validate_smiles_rdkit.py) → [protac_candidates.csv](protac_candidates.csv):

* **Exact Atomic Contacts & `G680R` Steric Clash (`8PQH` vs. `9TF9`):** In `8PQH` (`PDGFRA-T674I` + avapritinib `9JI`), `CYS677` hinge `3.06 Å`, **`GLY680` solvent front `3.34 Å`**, `TYR676` `3.59 Å`, `ASP836` `3.80 Å`, `ILE674` gatekeeper `4.25 Å`, `VAL658` `5.39 Å`; the #1 solvent-exposed atom is the **1-methylpyrazole `N-Me` carbon `C` (`53.59 Å²`, `76.3%` free SASA)** (whereas `N6` is the pharmacophoric `Gα`-pocket `-NH2`). In **`9TF9`** (`PDGFRA-G680R` + avapritinib), `ARG680` packs at `3.33 Å` (`C2–CG`), cutting `C` SASA by **22.5%** to `41.51 Å²` (`58.5%`).
* **Direct 2.0 Å Crystallographic Proof of the C7-Ether Clearance Stem (`9TFA` vs. `9TFB`, `PMC13448667`):** In `9TFA` (`6,7-dimethoxyquinazoline`), short C7-methoxy `C35` is sterically buried behind `ARG680` (`1.51 Å²`, `2.3%` exposed; `O34–ARG680 3.18 Å`), whereas extending C7 to a 2-methoxyethoxy chain (`O35–C36–C37–O38–C39`) in **`9TFB`** threads cleanly past `ARG680` (`3.68 Å`) via a `3.01 Å` `O38···ARG597` H-bond, expanding terminal **`C39` SASA 20.0× to `30.19 Å²` (`42.1%`, #1 exposed atom)** alongside backup C6 `C33` (`26.42 Å²`, `38.5%`).
* **Verified Solvent-Front Exit Vectors & Shrake–Rupley Surface Lysines (160-pt sphere, `SC SASA ≥ 40 Å²`):**
  * **`9TFB` (`A1JVS`, `G680R`) C7-ether Exit `C39`:** faces **`K623` (`10.1 Å`, `80.6 Å²`)**, **`K606` (`17.2 Å`, `67.7 Å²`)**, **`K630` (`18.5 Å`, `53.6 Å²`)**, `K638` (`29.2 Å`, `93.8 Å²`), and `K812` (`30.6 Å`, `69.6 Å²`); backup C6 exit `C33` sits `12.7–13.4 Å` from `K630`/`K606`/`K623`.
  * **`8PQH` (`9JI`, `T674I`) Pyrazole `N-Me` Exit `C`:** faces **`K623` (`13.3 Å`, `77.8 Å²`)**, **`K606` (`16.1 Å`, `53.4 Å²`)**, **`K630` (`16.2 Å`, `56.0 Å²`)**, `K812` (`29.8 Å`, `72.2 Å²`), and `K917` (`30.4 Å`, `70.9 Å²`).
  * **`6JOJ` (`6T2`, *PDGFRA* + crenolanib, `Thr674` coordinates) Exit `C27` (`36.23 Å²`):** faces `K623` (`8.0 Å`, `78.8 Å²`), `K688` (`8.7 Å`, `132.0 Å²`), `K606` (`16.9 Å`, `66.3 Å²`), and `K630` (`18.9 Å`, `53.7 Å²`).
* **Quantitative RDKit CNS-MPO Desirability Score (chemistry-specific `pKa`, max 6.0) & Passive BBB Ceiling (`TPSA > 140 Å²`):**
  * **Avapritinib (`CID 118023034`):** `MW 498.57`, `TPSA 106.3 Å²`, `HBD 1`, `pKa 9.0` → **`CNS-MPO = 3.80`** *(CNS-penetrant; directly predicts GIST FAERS Cognitive `ROR = 11.30` [9.46–13.50])*.
  * **Ripretinib (`CID 71584930`):** `MW 510.37`, `TPSA 88.0 Å²`, `HBD 3`, `pKa 5.0` → **`CNS-MPO = 2.17`** *(Peripherally restricted; GIST Cognitive `ROR = 0.56` [0.43–0.72])*.
  * **Lead GIST PROTACs (anchored directly to `9TFB` `C7`-ether `-O-CH2-CH2-` clearance stem on 6-methoxyquinazoline + `(S)-1-(4-fluorophenyl)-1-(2-(piperazin-1-yl)pyrimidin-5-yl)ethan-1-amine` tail, or `8PQH` pyrazole-`N`):** `PROTAC-1` (`Q67-C7-PEG2-CRBN`, `TPSA 184.7 Å²`, `MPO 2.96`), **`PROTAC-2` (`Q67-C7-Rigid-CRBN`, `MW 884.03`, `TPSA 175.5 Å²`, `MPO 2.49`)**, **`PROTAC-3` (`Q67-C7-Rigid-VHL`, `TPSA 220.6 Å²`, `MPO 1.07`)**, and **`PROTAC-5` (`Ava-PyrN-PEG2-VHL`, `TPSA 227.1 Å²`, `MPO 1.48`)** cleanly achieve high-TPSA BBB exclusion for GIST, whereas **`PROTAC-6` (`Q67-C7-Nb` bioorthogonal glioma precursor, `MW 638.75`, `TPSA 131.6 Å²`, `MPO 2.49`)** reduces MW by 230–430 Da for glioma intracellular self-assembly (`PMID 36842319`). See [Figure4_PROTAC_2D_Structures.png](figures/Figure4_PROTAC_2D_Structures.png).

---

## 9. Provenance & Verification Log

* **Stage 1 (Open Targets):** Live queries against Open Targets Platform GraphQL API v4 (`https://api.platform.opentargets.org/api/v4/graphql` and native `opentargets` MCP server) for `PDGFRA` (`ENSG00000134853`), including disease associations, tractability, genetic constraint, drug candidates, and chemical probes.
* **Stage 2 (BioMCP + OpenFDA + RCSB PDB + NCBI PubMed):** Live queries via local `biomcp` (v0.9.3) for ClinicalTrials.gov, MyVariant/ClinVar/CIViC, KEGG/Reactome, UniProt `P16234` domains/structures, PubTator3/PubMed/Europe PMC, DrugCentral/ChEMBL, and OpenFDA FAERS; direct OpenFDA Drug Label JSON (`https://api.fda.gov/drug/label.json`) for Sections 2, 5, 7, and 12.3 of `Ayvakit` and `Venclexta`; RCSB PDB mmCIF/REST data (`5GRN`, `8PQJ`, `6A32`, `6JOL`, `8PQK`, `5K5X`, `9GZH`, `8PQH`, `6JOJ`, `9TF9`, `9TFA`, `9TFB`); and NCBI E-utilities for verified medicinal-chemistry abstracts (`PMID 38167404`, `42562826`, `39841084`, `36332882`, `34694800`, `37003135`, `36842319`, `36508995`, `38284532`). *(Semantic Scholar returned transient internal errors; local DDInter was unavailable.)*
* **Stage 3 (CellGemma):** 8 live local inference runs via `run_cellgemma.py` (`pratikgx/cellgemma-e4b-MLX-8bit`).
* **Empirical Validation & Pharmacovigilance Audit:**
  * **Broad DepMap CRISPR (`N = 1,208` cell lines):** Queried via Open Targets GraphQL `depMapEssentiality` across 12 genes (`PDGFRA`, `BCL2L1`, `BCL2`, `MCL1`, `MED8`, `CDK7`, `SHMT2`, `AURKA`, `ETV1`, `PIK3CA`, `ARAF`, `CA12`).
  * **In Vivo scRNA-seq (`GSE262775`, *Nat Genet* 2026, `PMID 42020604`):** Downloaded and computed pseudobulk CPM and log2FC across 67,448 valid cells from 10 matched `JE`-batch NSG `SU-DIPG-XVII` PDX tumors (`gse262775_sc_inversion.py`).
  * **OpenFDA FAERS Disproportionality (`N = 21,054,159` reports):** Computed exact 2×2 Primary Suspect ROR (95% CI), PRR, Yates χ², and Bayesian `IC025` across 5 drugs × 5 MedDRA clusters via [faers_disproportionality.py](faers_disproportionality.py) → [faers_disproportionality_results.csv](faers_disproportionality_results.csv); verified `DT2216` (`PMID 40163809`, `NCT04886622`, `NCT06964009`) via BioMCP/PubMed.
