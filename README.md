# The Efficiency Tree — Datasets and Analysis Scripts

Data and code accompanying the manuscript:

**G. Vallelunga, M. G. Insinga, F. Fernandez — "The Efficiency Tree: A Hierarchical Reading of Photovoltaic Loss Channels"**.

## Contents

| File | Description |
|------|-------------|
| `dataset_A_gaas_16_records.csv` | 16 one-sun certified GaAs record cells (1977–2018) |
| `dataset_C_csi_19_envelope_points.csv` | 19 c-Si record-envelope points (1977–2026) |
| `gaas_decomposition.py` | rebuilds Dataset A from the NREL/PIP chart and computes the four-factor decomposition |
| `csi_envelope.py` | rebuilds Dataset C (exclusion ledger, per-year envelope, decomposition) |
| `null_test.py` | permutation null test of the voltage-dominance trend (Supplementary Table XII); needs the Perovskite Database CSV |
| `bandgap_sensitivity.py` | effect of bandgap offsets on the classification (Supplementary Tables XIII and XIV); needs the Perovskite Database CSV and `null_test.py` |
| `trend_statistics.py` | Kendall τ, first 95% crossings and Chow tests from the two CSV files |
| `closure_order.py` | closure year (factor stays above threshold) on the record envelope (Supplementary Tables XV, XVI) |
| `record_devices.py` | six record devices: factors, gains, ideality and bandgap sensitivity (article Tables II, III; Supplementary Tables VII, XIV) |
| `perovskite_within_publication.py` | within-publication test (Supplementary S-V.E); needs the Perovskite Database CSV |
| `perovskite_filter.py` | reproduces the 42,443 → 27,982 filtering ledger of the Perovskite Database (v1.0.1) |
| `perovskite_statistics.py` | tier shares (article Table IV) and linked statistics (Supplementary Tables X, XI); needs the Perovskite Database CSV and `null_test.py` |

## Decomposition

η/ηSQ = F_SC × (V_OC/V_OC,SQ) × (FF₀(V_OC)/FF₀(V_OC,SQ)) × FF/FF₀, following Eq. (5) of
Guillemoles et al., *Nature Photonics* 13, 501–505 (2019), with Green's empirical ideal fill factor
(*Solid-State Electronics* 24, 788–789 (1981)) at n_id = 1, T = 298.15 K.

Reference values: GaAs — ηSQ = 33.25 %, J_SC,SQ = 32.1 mA/cm², V_OC,SQ = 1.157 V (E_g = 1.42 eV);
c-Si — ηSQ = 33.59 %, J_SC,SQ = 43.5 mA/cm², V_OC,SQ = 0.886 V (E_g = 1.12 eV).

## Chart release

Datasets A and C were built from the release of `cell-efficiency-data-table.xlsx` with 546 rows (127 crystalline-silicon rows). Later releases add a 1988 Stanford record (22.3 %) to the silicon envelope; its effect is reported in Supplementary S-VI.

## Provenance rules

- **Dataset A (GaAs):** from the NREL Best Research-Cell Efficiency Chart (PIP & NREL data sheet), 37 "Single-Junction GaAs" rows → 16 after documented exclusions (13 concentrator rows; 2 InP; 3 GaInP; 2 GaInP/GaAs heterojunctions; 1 multicrystalline). V_OC and FF are the certified chart values; J_SC is recovered from the identity PCE = V_OC·J_SC·FF on all 16 records (closure of the decomposition ≤ 0.02 pp). The 1977 IBM entry was measured at 93.9 mW/cm² and enters with the chart-normalized one-sun efficiency.
- **Dataset C (c-Si):** 127 "Crystalline Si Cells" rows → 118 one-sun, non-concentrator rows → per-year maximum → 17-point running-maximum envelope (1977–2023), plus the two ISFH-certified LONGi back-contact records of 2025 (27.9 %) and 2026 (28.3 %, efficiency tables Version 69). J_SC from the PCE identity where not charted.
- **Dataset B (perovskites):** The Perovskite Database Project, v1.0.1, Zenodo (doi:10.5281/zenodo.5834698, CC BY 4.0), 42,443 raw devices → 27,982 after the seven documented filters (see `perovskite_filter.py`; the independent reproduction including the borderline 2016 entry ref. 28404 yields 27,983).

## Requirements

Python ≥ 3.10, pandas, NumPy, SciPy (for the trend statistics), pvlib (ASTM G-173 spectrum for `null_test.py`, `record_devices.py` and `perovskite_within_publication.py`). No version-sensitive features.

## License

Data and code released under CC BY 4.0. Please cite the paper and this archive.
