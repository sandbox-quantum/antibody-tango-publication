# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.

import json
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
import pandas as pd
import os

def _safe_arr(arr):
    arr = np.array(arr)
    if len(arr) < 2 or np.all(arr == arr[0]):
        eps = 1e-4
        return np.array([arr[0] - eps, arr[0], arr[0] + eps])
    return arr

def plot_3x3_extended():
    # Load original data
    with open('data/1bj1_metrics_results.json', 'r') as f:
        data_inter = json.load(f)
    with open('data/1bj1_metrics_results_intra.json', 'r') as f:
        data_intra = json.load(f)
    with open('data/b_1000_metrics.json', 'r') as f:
        data_b1000 = json.load(f)

    # 9 Metrics for 3x3: (Key, Source, Y-Axis Label, Subplot Title)
    metrics = [
        ('DockQ', 'Docking Quality', 'DockQ'),
        ('L-RMSD', 'Ligand Displacement', r'L-RMSD ($\AA$)'),
        ('Fnat', 'Contact Recovery', 'Fnat'),
        ('COM_disp', 'COM Translation', r'COM displacement ($\AA$)'),
        ('Rotation', 'Epitope Orientation', r'Rotation ($^\circ$)'),
        ('WeightedConfidence', 'Model Confidence', 'Weighted Score'),
        ('Antigen_RMSD', 'Internal Folding', r'Antigen C$\alpha$ RMSD ($\AA$)'),
        ('Q_sheet', 'Secondary Structure', 'Q-sheet (%)'),
        ('Mean_pLDDT', 'Local Confidence', 'Mean antigen pLDDT')
    ]
    
    # Note: user mapping is 1=a, 2=b, 3=c, 4'=d', 4=d. This script does not plot d'.
    strategies = ['a', 'b', 'b1000', 'c', 'd']
    strat_labels = ['1', '2', "2'", '3', '4']
    
    # ACS Double-Column Style (7 inches wide)
    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.weight": "bold",
        "axes.titleweight": "bold",
        "axes.labelweight": "bold",
        "font.family": "sans-serif",
        "font.size": 13,
        "axes.linewidth": 0.75,
        "pdf.fonttype": 42
    })
    
    fig, axes = plt.subplots(3, 3, figsize=(10, 10), sharex=True)
    axes = axes.flatten()

    # Custom Dominic palette extended for 5 strategies
    # 1(Green), 2(Orange), 2_1000(Lighter Orange), 3(Blue), 4(Yellow)
    colors = ['#5D9D6F', '#D9663A', '#F4A261', '#2AA1BC', '#E5C454'] 

    for i, (key, title, label) in enumerate(metrics):
        ax = axes[i]
        
        plot_data = []
        top_points = []
        all_vals = []
        
        for j, strat in enumerate(strategies):
            if strat == 'b1000':
                s_data = data_b1000
            else:
                # Merge inter and intra for this strat
                # This is a bit complex since they might have different lengths if not careful, 
                # but standard ones are matched.
                s_data = []
                for d_inter in data_inter[strat]:
                    # Find matching rank in intra
                    d_intra = next(d for d in data_intra[strat] if d['rank'] == d_inter['rank'])
                    combined = {**d_inter, **d_intra}
                    s_data.append(combined)
            
            vals = np.array([d[key] for d in s_data])
            plot_data.append(_safe_arr(vals))
            all_vals.extend(vals)
            
            # Top-ranked by WeightedConfidence
            top_sample = max(s_data, key=lambda x: x['WeightedConfidence'])
            top_points.append(top_sample[key])
            
        parts = ax.violinplot(plot_data, showmeans=True, showmedians=False, showextrema=True)
        for j, pc in enumerate(parts['bodies']):
            pc.set_facecolor(colors[j]); pc.set_edgecolor("black"); pc.set_linewidth(0.5); pc.set_alpha(0.7)
        for k in ("cmeans", "cbars", "cmaxes", "cmins"):
            parts[k].set_color("black"); parts[k].set_linewidth(0.75)

        for j, val in enumerate(top_points):
            # Legend goes to leftmost column: indices 0, 3, 6
            legend_label = "Top Ranked" if (j == 0 and i in [0, 3, 6]) else None
            # Increase linewidth for Top Ranked by 1 (1.5 -> 2.5)
            ax.plot([j + 1 - 0.25, j + 1 + 0.25], [val, val], color='red', linestyle='--', linewidth=2.5, zorder=10, label=legend_label)

        if i in [0, 3, 6]:
            # Increase font by 5 (7 -> 12)
            ax.legend(loc='upper right', frameon=False, fontsize=12, prop={'weight': 'bold', 'size': 12})

        # Increase fonts by 5 (9->14, 8->13)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.set_ylabel(label, fontsize=13, fontweight='bold')
        ax.set_xticks(np.arange(1, len(strategies) + 1))
        
        # Share X axis: only print labels and overarching 'Protocol' on bottom row (indices 6, 7, 8)
        if i >= 6:
            # Set all labels to 13pt bold, no rotation needed for these short labels
            ax.set_xticklabels(strat_labels, fontsize=13, fontweight='bold')
            ax.set_xlabel("Protocol", fontsize=13, fontweight='bold', labelpad=5)
        else:
            ax.tick_params(labelbottom=False)

        # Increase labelsize by 5 (8 -> 13)
        ax.tick_params(axis='both', which='major', labelsize=13, length=4, width=1.5)

        if key == 'DockQ':
            ax.set_ylim(0, 1.05)
        elif key == 'WeightedConfidence': ax.set_ylim(0.4, 0.9)
        elif key == 'Q_sheet': ax.set_ylim(-5, 105)
        elif key == 'Mean_pLDDT': ax.set_ylim(20, 105)
        elif key == 'Fnat': ax.set_ylim(0, 1.05)
        else: ax.set_ylim(0, max(np.percentile(all_vals, 98), max(top_points)) * 1.3)

    plt.tight_layout()
    plt.savefig('figures/fig_1bj1_master_extended_si.png', dpi=600)
    plt.savefig('figures/fig_1bj1_master_extended_si.pdf', format='pdf', bbox_inches='tight')
    print("Saved figures/fig_1bj1_master_extended_si.png and .pdf")

if __name__ == "__main__":
    plot_3x3_extended()
