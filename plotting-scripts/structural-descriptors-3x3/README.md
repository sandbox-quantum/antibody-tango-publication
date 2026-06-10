# Structural Descriptors 3×3 Figure

A 3×3 publication figure summarising the structural and physico-chemical
context of the antibody-antigen benchmark systems **1BJ1**, **1DQJ**, **3HFM**.

- **Row 0** — Per-system prediction error stratified by formal charge change
  `|ΔQ|`; Spearman ρ between predicted and experimental ΔΔG annotated per bin.
- **Row 1** — Total Buried Surface Area (BSA) | Buried Polar Surface Area
  (PSA) | Hydrophobic contact counts.
- **Row 2** — Total hydrogen bonds | Total ionic interactions | Total π
  interactions.

Each violin shows the distribution across mutants; the red dashed segment
marks the wild-type baseline.

## Inputs

All three files are co-located with the script:

| File | Contents |
|---|---|
| `data_charge_by_system.json` | Pairwise records `{pdb_id, mutation_label, ddg_pred, ddg_exp, absolute_error, delta_q}` — drives row 0. |
| `sprint2_absolute_fingerprints.csv` | Per-mutant ProLIF interaction counts (`HBDonor`, `HBAcceptor`, `Anionic`, `Cationic`, `PiStacking`, `CationPi`, `PiCation`, `Hydrophobic`) — drives the hydrophobic / H-bond / ionic / π panels. |
| `sprint2_bsa_psa_deltas.csv` | Per-mutant `mut_BSA`, `wt_BSA`, `mut_Buried_PSA`, `wt_Buried_PSA` — drives the BSA / PSA panels. |

## Reproduce

```bash
cd plotting-scripts/structural-descriptors-3x3
python fig_structural_descriptors_3x3.py
# → fig_structural_descriptors_3x3.png  (default 150 dpi)

# Optional overrides
python fig_structural_descriptors_3x3.py --output out.png --dpi 300
```

## Dependencies

- Python ≥ 3.10
- `matplotlib`, `numpy`, `pandas`, `scipy`

No internal/private packages are required.

## Upstream provenance

The committed CSV/JSON inputs are snapshots; the scripts that produced them
live in the upstream analysis pipeline (not part of this public repository):

- `sprint2_absolute_fingerprints.csv` ← ProLIF run over equilibrated PDBs
  (`sprint2_populate_equilibrated.py`).
- `sprint2_bsa_psa_deltas.csv` ← `calculate_sasa_deltas.py`
  (`mdtraj.shrake_rupley` + `MDAnalysis` bond guessing for polar-atom
  classification).
- `data_charge_by_system.json` ← `fig_charge_by_system_propka.py` (PROPKA
  formal-charge annotation).
