# Verified AI Target-Triage: *PDGFRA* (`ENSG00000134853`)

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24907882.svg)](https://doi.org/10.5281/zenodo.24907882)

Reproducible analysis scripts, datasets, 300-DPI figures, preclinical dossier, and preprint manuscript accompanying:

> **Empirical Auditing of Foundation Perturbation Models in Precision Oncology: Multi-Modal Target Triage, Stratified Pharmacovigilance, and Structure-Guided PROTAC Design for *PDGFRA*-Driven Malignancies**  
> Jacob M. Bailey ([ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772) | `jacob.michael.bailey@gmail.com` | DOI: [10.5281/zenodo.24907882](https://doi.org/10.5281/zenodo.24907882))

## Key Documents
* **Preprint Manuscript (Markdown & Typeset PDF):** [PDGFRA_Verified_AI_Target_Triage_Preprint.md](PDGFRA_Verified_AI_Target_Triage_Preprint.md) | [PDGFRA_Verified_AI_Target_Triage_Preprint.pdf](PDGFRA_Verified_AI_Target_Triage_Preprint.pdf)
* **Preclinical Validation & Med-Chem Dossier:** [PDGFRA_Target_Triage_and_Preclinical_Validation_Dossier.md](PDGFRA_Target_Triage_and_Preclinical_Validation_Dossier.md)

## Figures (300 DPI)
* `figures/Figure1_Empirical_Audit_and_Synergy.png` — Broad DepMap essentiality (`N = 75` *PDGFRA*-dependent lines) + `GSE262775` single-cell `PDGFRA+` & `GSE156680` human GIST `log2FC` heatmap.
* `figures/Figure2_Stratified_FAERS_Forest_Plot.png` — Global (`N = 21.05M`) vs. indication-stratified GIST (`N = 20,613`) & AML (`N = 62,344`) OpenFDA FAERS forest plots.
* `figures/Figure3_PDGFRA_PROTAC_Geometry_and_MPO.png` — `PDB 9TFB` (`G680R` Cpd 44 C7/C6 exit vectors) & `8PQH` (`T674I` avapritinib pyrazole `C`) 160-point Shrake–Rupley surface lysine SASA vs. linker reach + RDKit TPSA vs. Pfizer CNS-MPO map.
* `figures/Figure4_PROTAC_2D_Structures.png` — RDKit 2D chemical structures of Avapritinib, Ripretinib, and 6 candidate *PDGFRA* PROTACs anchored to the `PMC13448667` (`PDB 9TFB`) C7-ether `-O-CH2-CH2-` clearance stem and `8PQH` pyrazole-`N` exit vector.

## Reproducing All Analyses

Requires Python 3.9+ and [`uv`](https://github.com/astral-sh/uv) (for `rdkit`, `scipy`, `matplotlib`, `numpy`).

```bash
# 1. Global & indication-stratified OpenFDA FAERS disproportionality + Time-to-Onset
python3 faers_disproportionality.py
python3 faers_stratified_analysis.py
python3 faers_tto_and_sm.py

# 2. In vivo single-cell PDGFRA+ drug inversion (GSE262775) + cell-level FDR q-values
python3 gse262775_sc_inversion.py
uv run --with scipy python gse262775_cell_pvals.py

# 3. Primary human GIST biopsies (GSE136755) & human GIST cell-line RNA-seq (GSE156680)
python3 gist_patient_validation.py
python3 gist_gse156680_analysis.py
python3 compute_stats_tables.py

# 4. 3D PDB 8PQH/6JOJ/9TF9/9TFA/9TFB geometry, Shrake-Rupley SASA & RDKit PROTAC validation
python3 pdb_structure_sasa_analysis.py
uv run --with rdkit --with pillow python3 validate_smiles_rdkit.py

# 5. Regenerate all 300-DPI figures and compile the typeset PDF manuscript
uv run --with matplotlib --with numpy python3 make_publication_figures.py
uv run --with markdown python3 build_pdf.py
```

## Generated Datasets (CSV)
* `faers_disproportionality_results.csv` — Global Primary Suspect FAERS 2×2 tables (`N = 21,054,159`).
* `faers_stratified_results.csv` — GIST-only (`N = 20,613`), AML-only (`N = 62,344`), and real-world co-administration signals.
* `gse262775_inversion_results.csv` — Matched `JE`-batch `PDGFRA+` subpopulation `log2FC` across 29 markers.
* `protac_candidates.csv` — RDKit-validated canonical SMILES, formulas, MW, cLogP, TPSA, HBD/HBA, and Pfizer CNS-MPO scores.
