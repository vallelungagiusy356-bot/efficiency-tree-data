# The Efficiency Tree — Datasets and Analysis Scripts

Data and code accompanying the Perspective paper:

**G. Vallelunga, M. G. Insinga, F. Fernandez — "The Efficiency Tree: a framework for ordering photovoltaic loss channels"** (submitted to *Applied Energy*).

## Contents

| File | Description |
|------|-------------|
| `dataset_A_gaas_16_records.csv` | 16 one-sun certified GaAs record cells (1977–2018) |
| `dataset_C_csi_19_envelope_points.csv` | 19 c-Si record-envelope points (1977–2026) |
| `gaas_decomposition.py` | rebuilds Dataset A from the NREL/PIP chart and computes the four-factor decomposition |
| `csi_envelope.py` | rebuilds Dataset C (exclusion ledger, per-year envelope, decomposition) |
| `perovskite_filter.py` | reproduces the 42,443 → 27,982 filtering ledger of the Perovskite Database (v1.0.1) |

## Decomposition

η/ηSQ = F_SC × (V_OC/V_OC,SQ) × (FF₀(V_OC)/FF₀(V_OC,SQ)) × FF/FF₀, following Eq. (5) of
Guillemoles et al., *Nature Photonics* 13, 501–505 (2019), with Green's empirical ideal fill factor
(*Solid-State Electronics* 24, 788–789 (1981)) at n_id = 1, T = 298.15 K.

Reference values: GaAs — ηSQ = 33.2 %, J_SC,SQ = 32.1 mA/cm², V_OC,SQ = 1.157 V (E_g = 1.42 eV);
c-Si — ηSQ = 33.6 %, J_SC,SQ = 43.5 mA/cm², V_OC,SQ = 0.886 V (E_g = 1.12 eV).

## Provenance rules

- **Dataset A (GaAs):** from the NREL Best Research-Cell Efficiency Chart (PIP & NREL data sheet), 37 "Single-Junction GaAs" rows → 16 after documented exclusions (13 concentrator rows; 2 InP; 3 GaInP; 2 GaInP/GaAs heterojunctions; 1 multicrystalline). V_OC and FF are the certified chart values; J_SC is recovered from the identity PCE = V_OC·J_SC·FF on all 16 records (residual ≤ 0.13 pp). The 1977 IBM entry was measured at 93.9 mW/cm² and enters with the chart-normalized one-sun efficiency.
- **Dataset C (c-Si):** 127 "Crystalline Si Cells" rows → 118 one-sun, non-concentrator rows → per-year maximum → 17-point running-maximum envelope (1977–2023), plus the two ISFH-certified LONGi HIBC records of 2025 (27.9 %) and 2026 (28.1 %) from refs [30, 31] of the paper. J_SC from the PCE identity where not charted.
- **Dataset B (perovskites):** The Perovskite Database Project, v1.0.1, Zenodo (doi:10.5281/zenodo.5834698, CC BY 4.0), 42,443 raw devices → 27,982 after the seven documented filters (see `perovskite_filter.py`; the independent reproduction including the borderline 2016 entry ref. 28404 yields 27,983).

## Requirements

Python ≥ 3.10, pandas, NumPy, SciPy (for the trend statistics). No version-sensitive features.

## License

Data and code released under CC BY 4.0. Please cite the paper and this archive (DOI to be added upon Zenodo release).
