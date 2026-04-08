# Antibody-Tango Publication

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Data, scripts, and structural models accompanying the publication on predicting antibody binding affinity changes upon mutation using **Tango**.

---

## Overview

This repository provides the complete set of resources used in our study of antigen–antibody (Ag–Ab) binding affinity prediction. It includes:

- **ColabFold / AlphaFold-Multimer (AF-M)** scripts for structure generation
- **Analysis and plotting** scripts for reproducing the figures in the paper
- **PDB structures** (both homology-modelled and AF-M-predicted) for three well-characterised Ag–Ab complexes

### Systems Studied

| PDB ID | Description |
|--------|-------------|
| **1BJ1** | Anti-hen egg-white lysozyme antibody complex |
| **3HFM** | Anti-lysozyme Fv fragment complex |
| **1DQJ** | Anti-hen egg-white lysozyme antibody complex |

---

## Repository Structure

```
antibody-tango-publication/
├── afm-scripts/            # Structure generation scripts (ColabFold / AF-M)
├── plotting-scripts/       # Data analysis & figure generation scripts
├── pdb_structures/
│   ├── homology-modelled-structures/
│   │   ├── 1BJ1/          # Crystal & homology-modelled mutant structures
│   │   ├── 3HFM/
│   │   └── 1DQJ/
│   └── AF-M-structures/
│       ├── 1BJ1/          # AF-M wild-type & mutant predictions
│       ├── 3HFM/
│       └── 1DQJ/
└── README.md
```

### `afm-scripts/`

Scripts used to generate predicted 3D structures with [ColabFold](https://github.com/sokrypton/ColabFold) and AlphaFold-Multimer. These scripts handle sequence preparation, model inference, and post-processing of the resulting PDB files.

### `plotting-scripts/`

Python/R scripts for:

- Parsing and aggregating binding affinity data
- Comparing predicted ΔΔG values against experimental benchmarks
- Generating all plots and figures presented in the paper

### `pdb_structures/`

Pre-computed structural models used as input for Tango binding affinity calculations.

- **`homology-modelled-structures/`** — Wild-type crystal structures obtained from the [RCSB PDB](https://www.rcsb.org/) along with homology-modelled mutant variants for each of the three Ag–Ab systems (1BJ1, 3HFM, 1DQJ).
- **`AF-M-structures/`** — AlphaFold-Multimer predictions for both wild-type and mutant complexes across all three systems.

---

## Getting Started

### Prerequisites

- Python ≥ 3.8
- [ColabFold](https://github.com/sokrypton/ColabFold) (for structure generation)
- Common scientific Python packages: `numpy`, `pandas`, `matplotlib`, `biopython`

### Reproducing the Analysis

```bash
# Clone the repository
git clone https://github.com/punit-jha123/antibody-tango-publication.git
cd antibody-tango-publication

# Run analysis / plotting scripts
cd plotting-scripts
python <script_name>.py
```

---

## Citation

If you use this data or code in your work, please cite:

> *[Author(s)], "Title of the Paper," Journal Name, Year. DOI: [link]*

---

## License

This project is licensed under the [MIT License](LICENSE) — see the LICENSE file for details.

---

## Contact

For questions or issues, please [open an issue](https://github.com/punit-jha123/antibody-tango-publication/issues) or contact the corresponding author at mary.pitman@sandboxquantum.com
