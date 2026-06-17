# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.

"""
figures/five_metric_heatmap.py

Generate a publication-quality heatmap of the five-metric structural
decomposition across all co-folded predictions. Outputs vector PDF for
LaTeX inclusion plus a high-resolution PNG preview.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

# ---------------------------------------------------------------------------
# Data: rows = protocols, columns = metrics (all values in Angstroms)
# ---------------------------------------------------------------------------
protocols = [
    "1BJ1 Protocol 1",
    "1BJ1 Protocol 2",
    "1BJ1 Protocol 2'",
    "1BJ1 Protocol 3",
    "1BJ1 Protocol 4'",
    "1BJ1 Protocol 4",
    "3HFM naive",
    "1DQJ naive",
    "1DQJ template",
    "1DQJ MSA 16:32",
    "1DQJ MSA 64:128",
    "1DQJ MSA 512:1024",
    "1DQJ two-step epitope",
]

metrics = [
    "Antigen Cα\nRMSD (Å)",
    "Fab Cα\nRMSD (Å)",
    "Global Cα\nRMSD (Å)",
    "All-atom\nRMSD (Å)",
    "Fab-anchored\nAg disp. (Å)",
]

# Order matches the protocols list above
data = np.array([
    [1.03, 1.19, 23.61, 24.37, 38.47],   # 1BJ1 Protocol 1
    [1.49, 1.62, 16.91, 17.59, 31.97],   # 1BJ1 Protocol 2
    [1.44, 1.61, 17.11, 17.76, 32.50],   # 1BJ1 Protocol 2 (1000)
    [6.07, 1.26,  3.38,  3.80, 12.01],   # 1BJ1 Protocol 3
    [3.53, 1.17,  3.27,  3.72, 11.91],   # 1BJ1 Protocol 4'
    [0.84, 0.74,  0.97,  1.42,  2.44],   # 1BJ1 Protocol 4
    [0.54, 1.59,  1.49,  2.07,  1.61],   # 3HFM
    [0.55, 0.71,  4.73,  4.90, 10.30],   # 1DQJ naive
    [0.50, 0.63,  2.01,  2.18,  4.82],   # 1DQJ template
    [0.64, 0.59,  6.45,  6.54, 12.29],   # MSA 16
    [0.62, 0.63,  5.51,  5.64, 11.69],   # MSA 64
    [0.53, 0.60,  4.84,  5.01, 10.45],   # MSA 512
    [0.50, 0.54,  0.63,  1.10,  0.97],   # two-step
])

# Row indices where horizontal separators should appear (between systems)
system_breaks = [6, 7]

# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
# Bold/Thick Formatting matching previous master plots (ACS/JCTC standards)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "font.weight": "bold",
    "axes.labelweight": "bold",
    "axes.titleweight": "bold",
    "axes.linewidth": 0.75,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# 7.0 inches is standard ACS double-column width
fig, ax = plt.subplots(figsize=(7.0, 5.0))

# Log-normalized green-yellow-red colormap (RdYlGn reversed: green = low/good)
cmap = plt.get_cmap("RdYlGn_r")
norm = LogNorm(vmin=0.3, vmax=40.0)

im = ax.imshow(data, aspect="auto", cmap=cmap, norm=norm)

# Tick labels
ax.set_xticks(np.arange(len(metrics)))
ax.set_xticklabels(metrics, rotation=45, ha="right", fontweight='bold', fontsize=8)
ax.set_yticks(np.arange(len(protocols)))
ax.set_yticklabels(protocols, fontweight='bold', fontsize=8)

# Annotate each cell with its numerical value
# All numbers in the matrix are now black as requested
for i in range(data.shape[0]):
    for j in range(data.shape[1]):
        val = data[i, j]
        ax.text(j, i, f"{val:.2f}",
                ha="center", va="center",
                color="black", fontsize=8, fontweight='bold')

# Horizontal separators between systems - slightly thicker for visual grouping
for b in system_breaks:
    ax.axhline(b - 0.5, color="black", linewidth=1.25)

# Colorbar
cbar = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.04)
cbar.set_label("RMSD / displacement (Å)", fontweight='bold', fontsize=8)
# Log scale ticks for better coverage
cbar.set_ticks([0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0])
cbar.set_ticklabels(["0.5", "1", "2", "5", "10", "20", "40"])
# Ensure legend numbers are NOT bold for cleaner look
for label in cbar.ax.get_yticklabels():
    label.set_fontweight('normal')
    label.set_fontsize(7)

# Remove the grid lines and matrix outlines (spines)
ax.set_xticks(np.arange(data.shape[1] + 1) - 0.5, minor=True)
ax.set_yticks(np.arange(data.shape[0] + 1) - 0.5, minor=True)
ax.grid(False, which="minor")
ax.grid(False, which="major")
for spine in ax.spines.values():
    spine.set_visible(False)
ax.tick_params(which="both", length=0)

plt.tight_layout()

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
fig.savefig("figures/five_metric_heatmap.pdf", format="pdf",
            bbox_inches="tight", dpi=600)
fig.savefig("figures/five_metric_heatmap.png", format="png",
            bbox_inches="tight", dpi=600)

print("Wrote figures/five_metric_heatmap.pdf and figures/five_metric_heatmap.png")
