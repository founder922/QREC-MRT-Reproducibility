# QREC-MRT supplementary reproducibility package

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25601400.svg)](https://doi.org/10.5281/zenodo.25601400)

Accompanies the manuscript by Dr Reji Kurien Thomas, **Multiscale Quantum–Classical Investigation of Geographically Remote Material Conditioning Using QREC-MRT: Spatial Coupling, Collective Dynamics, Metastability and Experimental Characterisation**.

The package distinguishes the conventional electromagnetic reference model from the geographically remote, non-contact QREC-MRT application described in the manuscript. Model predictions concern the selected conventional coupling channel; the illustrative distances in Figure 6 are not limits on the operational range of QREC-MRT. The reported QREC-MRT configuration identifies targets by photographs and geographical coordinates (latitude and longitude), without contact, treatment equipment or added substances at the target site. Laboratory measurements and author-derived analyses are identified separately.

## Contents

| File | Purpose |
|---|---|
| `reproduce_paperA.py` | Recomputes the principal numerical results of the conventional reference model; writes `output/key_results.json` and the entanglement map. |
| `entanglement_threshold.py` | Fine-grid entanglement thresholds across linewidth ratios and thermal occupations (Table 6); writes `output/entanglement_threshold.json`. |
| `retarded_coherence.py` | Retarded coupling, coherence and entanglement radii, radiative linewidth and source-independent bounds (Sections 3, 5 and 6; Figures 2 and 6); writes `output/retarded_results.json`. |
| `export_workbook.py` | Regenerates numerical series, formula checks and measured XRD summaries in the workbook. |
| `output/PaperA_Simulation_Data.xlsx` | Reference workbook (20 sheets); the README and Data_Dictionary identify measured and simulated values. Legacy sheet names are retained for compatibility. |
| `output/entanglement_map.csv` | Peak logarithmic negativity versus coupling and thermal occupation (Figure 2a, Table 6). |
| `figures/` | Figures 1–8 (PDF), plus PNG versions of Figures 6–8. Figure 6 uses the revised manuscript labels. |
| `analysis_notebook.ipynb` | Read-only inspection of final supplied files, followed by the historical analysis notebook with recorded numerical outputs, figure code and earlier renderings. |
| `environment.lock.json` | Recorded Python and QuTiP environment information; not a complete dependency lock. |

## Running the numerical scripts

Use a separate extracted working copy: the scripts write or replace files in `output/`.

```sh
python -m pip install "qutip==5.3.1" numpy scipy openpyxl
python reproduce_paperA.py
python entanglement_threshold.py
python retarded_coherence.py
python export_workbook.py
```

The recorded interpreter is Python 3.13.18. The optional `--quick` flag on `reproduce_paperA.py` reduces Monte Carlo sampling and is intended for exploratory runs, not verification of the full reference results. Seeds are fixed; numerical agreement can depend on dependency versions and solver tolerances. The included notebook provides a portable read-only inspection of the supplied reference files, followed by the earlier AI-assisted exploratory analysis (Claude Science). Numerical outputs and earlier figure renderings are retained as historical records. Internal machine directory listings and legacy helper-loading details are omitted or marked unavailable; the complete original notebook is retained separately for provenance. The historical section is not a self-contained final figure-generation pipeline and should not be run end to end. The standalone scripts and supplied final figures remain the reference versions.

## Numerical results and manuscript cross-references

| Output key or file | Manuscript location |
|---|---|
| `eps_correlation_700_1800`, `dispersive_pull_at_1700_cm-1` | Resonance and material specificity; Figure 1 |
| `eps_correlation_montecarlo_median_95` | Appendix C |
| `EN_threshold_g_over_gamma` | Simulated survival of entanglement; Figure 2a; Table 6 |
| `retarded_results.json` | Conventional electromagnetic reference model; Decoherence at ambient temperature; Energy redistribution; Figures 2 and 6; Appendices A and C |
| `quasistatic_*` keys | Quasi-static comparison in Decoherence at ambient temperature |
| `eta_lindblad_vs_C_over_1pC`, `heat_current` | Energy redistribution; Figure 3 |
| `cusp`, `bistable_window_D2`, `kerr_scaled_occupation_y0.5` | Nonlinear dynamics, metastability and persistence; Figure 4 |
| `liouvillian_gap` | Metastability and the Liouvillian gap; Figure 5b |
| `g2_zero_delay`, `collective_kerr_over_gamma` | Collective nonlinearity of a macroscopic sample; Antibunching as a test case; Figure 4c |

Units: wavenumbers in cm⁻¹, rates in units of the relevant linewidth where specified, and distances in µm unless the key specifies otherwise. The coherence-radius calculation uses the stated quality factor Q = 30, whereas the energy-reaching-a-sample calculation uses a target linewidth of 60 cm⁻¹ and an intrinsic source linewidth of 60 cm⁻¹ plus its radiative contribution. These are distinct parameter choices, not conflicting results.

## Experimental characterisation (Section 9)

X-ray diffraction characterisation was undertaken by DST SAIF Cochin (Department of Science and Technology, Sophisticated Analytical Instruments Facility), operating within the Sophisticated Test and Instrumentation Centre (STIC) at Cochin University of Science and Technology (CUSAT), Kochi, India. The following data are based on the laboratory report dated 4 December 2026.

- `data/XRD_reported_values.csv`: measured quantitative XRD values for the seven specimens (Table 8), transcribed from the laboratory report. No additional measurement uncertainties are assigned.
- `data/XRD_reported_peaks.csv`, `data/XRD_reported_peak_ratios.csv`: reported peak quantities and derived peak-area ratios and widths.
- `output/xrd_summary.json`: author-derived control range, control spread, treated deviations and d-spacing equivalent of the reported angular step.
- `data/XRD_displacement_correction.csv`: secondary author-derived displacement correction using quartz 101 as an assumed invariant reference (d = 3.3446 Å, goniometer radius 280 mm); not a laboratory-issued corrected report.
- `data/digitised_profiles.csv`: seven profiles digitised from report images and scaled to equal integrated intensity.
- `data/digitised_reflections.csv` and `output/xrd_profile_summary.json`: derived reflection and whole-pattern comparisons supporting Figures 7 and 8.

The measured data and control comparisons are included in the workbook tabs `Table7_XRD_measured` and `Table7_XRD_summary` (legacy names referring to current Table 8). The derived parameters and comparisons are discussed in Tables 9 and 10. The `PaperB_Design` and `PaperB_Template` tabs are retained as historical illustrative design templates, not measured data or the proposed geographical validation framework in Tables 11 and 12.

## Licence and release

No additional public-reuse licence is specified in this package. Public release and reuse remain subject to the relevant rights holders’ authorisation and the journal’s requirements.
