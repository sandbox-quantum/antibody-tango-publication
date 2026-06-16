# Antibody-Tango Publication

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Code (structure-generation, analysis, and figure scripts) accompanying:

> **The Good, The Bad, and The Ugly of Antibody Design: A Roadmap for Integrating Co-folding with Absolute Binding Free Energy Calculations**
> Amogh Sood\*, Punit K. Jha\*, Sheenam Khuttan, Dominic Rufa, Benjamin Shields, Alex Brueckner, Zane Beckwith, Andrea Bortolato, Mary Pitman — SandboxAQ, Palo Alto, CA, USA. *(\*equal contribution)*
> Correspondence: mary.pitman@sandboxquantum.com

This repository hosts **code and figures only**. The structural models and large
prediction ensembles are **not** stored here — they are deposited on Zenodo
(see [Structures & Data](#structures--data) below).

---

## Overview

The study evaluates antibody–antigen binding-affinity prediction with **Tango**
(an implicit-solvent absolute binding free energy framework) on three benchmark
complexes, using both crystallographic and AI co-folded structures.

### Systems studied

| PDB ID | Complex |
|--------|---------|
| **1BJ1** | Anti-VEGF Fab (bevacizumab) + VEGF-A |
| **3HFM** | HyHEL-10 Fab + hen egg-white lysozyme |
| **1DQJ** | HyHEL-63 Fab + hen egg-white lysozyme |

---

## Repository Structure

```
antibody-tango-publication/
├── afm-scripts/                       # ColabFold / AlphaFold-Multimer run scripts
│   └── 1dqj.sh
├── plotting-scripts/
│   ├── all_plots_scripts/             # ★ canonical figure + metric pipeline (Protocol 1–4)
│   │   ├── plot_2x2_1bj1_optimal.py
│   │   ├── plot_3x3_extended_b1000.py
│   │   ├── plot_2x2_1dqj_optimal.py
│   │   ├── plot_1x2_1dqj_optimal.py
│   │   ├── generate_heatmap.py
│   │   ├── fig_structural_descriptors_3x3.py
│   │   ├── metric_generation_scripts/ # rebuild metric JSONs from raw PDB ensembles
│   │   ├── data/                      # small metric tables (JSON/CSV) consumed by the plots
│   │   ├── figures/                   # generated figures (PDF/PNG)
│   │   └── README.md
│   ├── cofolding-scripts/
│   │   └── confidence-score-dist.py   # AF-M confidence-score distribution plot
│   └── tango-scripts/
│       └── plot.py                    # binding-affinity (ΔG) plots
├── README.md
└── .github/CODEOWNERS
```

`all_plots_scripts/` is the authoritative, self-contained figure pipeline
(it carries its own `data/` and `figures/`). The `cofolding-scripts/` and
`tango-scripts/` helpers are retained for the confidence-score and
binding-affinity panels respectively.

---

## Getting Started

### Prerequisites

- Python ≥ 3.9
- `numpy`, `pandas`, `matplotlib`, `seaborn`, `biopython`

```bash
pip install numpy pandas matplotlib seaborn biopython
```

### Reproducing the figures

```bash
git clone https://github.com/sandbox-quantum/antibody-tango-publication.git
cd antibody-tango-publication/plotting-scripts/all_plots_scripts

python plot_2x2_1bj1_optimal.py        # 1BJ1 2×2 essential (Protocols 1,2,3,4′,4)
python plot_3x3_extended_b1000.py      # 1BJ1 SI 3×3, 9-metric grid (Protocols 1,2,2′,3,4)
python plot_2x2_1dqj_optimal.py        # 1DQJ/3HFM docking 2×2
python plot_1x2_1dqj_optimal.py        # 1DQJ/3HFM docking 1×2
python generate_heatmap.py             # 5-metric summary heatmap
python fig_structural_descriptors_3x3.py --output figures/fig_structural_descriptors_3x3.png
```

Outputs are written to `all_plots_scripts/figures/`. Most scripts read only the
small tables in `all_plots_scripts/data/` and run out of the box.

> **One exception:** `plot_2x2_1bj1_optimal.py` recomputes the Protocol 4′
> distribution directly from PDBs and expects the Protocol 4′ ensemble plus a
> cropped native reference (relative paths near the top of the script). Those
> structures are on Zenodo, not in this repo — download them and adjust the two
> paths, or comment out the Protocol 4′ block to plot the other four protocols
> from the JSON alone.

### Protocol naming

The 1BJ1 co-folding protocols are **Protocol 1–4** (with `2′` and `4′`
variants). See the manuscript / Zenodo `README` for the full definitions:
Protocol 1 (full homodimer), 2 (single-chain), 2′ (1000-sample), 3 (interface
crop), 4 (crop + templates, adopted for FEP), 4′ (crop + prospective template
exclusion).

---

## Structures & Data

Structural models, AF-Multimer / Boltz-2 / Chai-1 ensembles, and the SKEMPI
mutant structures are **not** in this repository. They are archived on Zenodo:

> Zenodo DOI: `TBD` (add once minted)

Crystal references can also be downloaded from the [RCSB PDB](https://www.rcsb.org/)
(1BJ1, 3HFM, 1DQJ).

---

## Citation

If you use this code, please cite the paper (above) and the dataset (Zenodo DOI `TBD`).

Primary tools: ColabFold (Mirdita et al., *Nat. Methods* 2022), AlphaFold-Multimer
(Evans et al., *bioRxiv* 2021), Boltz-2 (Wohlwend et al., 2024), Chai-1 (Chai
Discovery, 2024), DLPacker, and DockQ (Basu & Wallner, *PLOS ONE* 2016).

---

## License

Code in this repository is licensed under the [MIT License](LICENSE). Data and
structures on Zenodo are released under CC-BY-4.0.

---

## Contact

Open an [issue](https://github.com/sandbox-quantum/antibody-tango-publication/issues)
or contact the corresponding author at mary.pitman@sandboxquantum.com
