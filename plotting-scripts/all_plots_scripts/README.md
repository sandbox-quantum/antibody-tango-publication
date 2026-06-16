# 1BJ1, 1DQJ, and 3HFM Structural Modeling Evaluation

This directory contains the final datasets, processing scripts, and plotting code used to generate the figures for the co-folding modeling evaluation (1BJ1, 1DQJ, and 3HFM systems).

## Directory Structure

```text
all_plots_scripts/
├── README.md                           # This document
├── data/                               # Aggregated JSON and CSV metrics used for plotting
│   ├── 1bj1_metrics_results.json
│   ├── 1bj1_metrics_results_intra.json
│   ├── 1dqj_3hfm_docking_metrics.json
│   ├── b_1000_metrics.json
│   ├── data_charge_by_system.json
│   ├── sprint2_absolute_fingerprints.csv
│   └── sprint2_bsa_psa_deltas.csv
├── metric_generation_scripts/          # Original Python scripts used to calculate the RMSD/DockQ values
│   ├── recalculate_all_rmsd.py
│   ├── compute_1000_metrics_master.py
│   └── compute_1dqj_ensemble_metrics.py
├── figures/                            # Directory where the generated plots are saved (.png and .pdf)
├── plot_2x2_1bj1_optimal.py            # Generates the 1BJ1 2x2 essential plot (Protocol 1-5)
├── plot_2x2_1dqj_optimal.py            # Generates the 1DQJ 2x2 multi-strategy comparison
├── plot_1x2_1dqj_optimal.py            # Generates the 1DQJ 1x2 essential comparison
├── plot_3x3_extended_b1000.py          # Generates the 1BJ1 3x3 supplementary master plot
├── generate_heatmap.py                 # Generates the structural decomposition heatmap
└── fig_structural_descriptors_3x3.py   # Generates the structural descriptors (Dominic's plot)
```

## How to Run

All scripts are standalone and expect to be executed from this root directory (`all_plots_scripts/`). They will automatically load data from the `data/` folder and output high-resolution (600 DPI) vector `.pdf` and raster `.png` files into the `figures/` folder.

```bash
# Example: Generate the 1BJ1 2x2 Plot
python3 plot_2x2_1bj1_optimal.py

# Example: Generate the Heatmap
python3 generate_heatmap.py
```

## Methodology Note
To prevent artificial deflations in structural error caused by PyMOL's outlier-rejection cycles, all RMSD metrics in `data/` were calculated exactly over all matched C-alpha atoms using the `Bio.PDB.Superimposer` (Kabsch algorithm). Fab-anchored antigen displacements were computed by strictly superposing only the Fv regions prior to measuring the antigen's displacement.