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

def plot_1dqj_docking_2x2():
    with open('data/1dqj_3hfm_docking_metrics.json', 'r') as f:
        data = json.load(f)

    # 4 metrics for 2x2 grid
    metrics = [
        ('DockQ', 'Docking Quality', 'DockQ'),
        ('L-RMSD', 'Fab-anchored Ag displacement', r'L-RMSD ($\AA$)'),
        ('Fnat', 'Contact Recovery', r'$F_{nat}$'),
        ('Weighted Score', 'Model Confidence', 'Weighted Score')
    ]
    
    strategy_mapping = {
        '3HFM': '3HFM',
        '1DQJ Naive': 'Naive',
        'Template': 'Template',
        'MSA 16:32': 'MSA 16:32',
        'MSA 64:128': 'MSA 64:128',
        'MSA 512:1024': 'MSA 512:1024',
        'Two-step': 'Two-step'
    }
    display_strategies = list(strategy_mapping.keys())
    
    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.weight": "bold",
        "axes.titleweight": "bold",
        "axes.labelweight": "bold",
        "font.family": "sans-serif",
        "font.size": 43,
        "axes.linewidth": 4.0
    })
    
    fig, axes = plt.subplots(2, 2, figsize=(30, 30), sharex=True)
    axes = axes.flatten()
    
    # Custom Dominic palette extended for 7 strategies
    colors = ['#5D9D6F', '#D9663A', '#2AA1BC', '#E5C454', '#9B59B6', '#8C564B', '#E377C2']
    
    for i, (key, title, label) in enumerate(metrics):
        ax = axes[i]
        plot_data = []
        top_points = []
        all_vals = []
        
        for j, display_strat in enumerate(display_strategies):
            json_key = strategy_mapping[display_strat]
            vals = np.array([d[key] for d in data[json_key]])
            plot_data.append(_safe_arr(vals))
            all_vals.extend(vals)
            top_sample = max(data[json_key], key=lambda x: x['Weighted Score'])
            top_points.append(top_sample[key])
            
        parts = ax.violinplot(plot_data, showmeans=True, showmedians=False, showextrema=True)
        for j, pc in enumerate(parts['bodies']):
            pc.set_facecolor(colors[j]); pc.set_edgecolor("black"); pc.set_linewidth(3.0); pc.set_alpha(0.7)
        for k in ("cmeans", "cbars", "cmaxes", "cmins"):
            parts[k].set_color("black"); parts[k].set_linewidth(3.0)

        for j, val in enumerate(top_points):
            # i=0 is DockQ, i=2 is Fnat. Add legend to Fnat (i==2) as requested.
            legend_label = "Top Ranked" if (j == 0 and (i == 0 or i == 2)) else None
            ax.plot([j + 1 - 0.25, j + 1 + 0.25], [val, val], color='red', linestyle='--', linewidth=5.0, zorder=10, label=legend_label)

        if i == 0 or i == 2:
            ax.legend(loc='upper right', frameon=False, fontsize=43, prop={'weight': 'bold', 'size': 43})

        ax.set_title(title, fontsize=47, fontweight='bold', pad=25)
        ylabel_fontsize = 48 if key == 'Fnat' else 47
        ax.set_ylabel(label, fontsize=ylabel_fontsize, fontweight='bold', labelpad=25)
        ax.set_xticks(np.arange(1, len(display_strategies) + 1))
        
        if i >= 2:
            ax.set_xticklabels(display_strategies, fontsize=38, fontweight='bold', rotation=30, ha='right')
            # Removed overarching 'Protocol' label to reduce clutter
        else:
            ax.tick_params(labelbottom=False)

        ax.tick_params(axis='both', which='major', labelsize=43, length=20, width=4.0)
        
        if key == 'DockQ':
            ax.set_ylim(0, 1.05)
        elif key == 'Fnat':
            ax.set_ylim(0, 1.05)
        elif key == 'Weighted Score':
            ax.set_ylim(0.4, 1.0)
        else:
            if all_vals:
                ax.set_ylim(0, max(np.percentile(all_vals, 98), max(top_points)) * 1.3)

    plt.tight_layout(pad=2.0, h_pad=1.0, w_pad=1.0)
    plt.savefig('figures/fig_1dqj_docking_metrics_2x2_optimal.png', dpi=300)
    plt.savefig('figures/fig_1dqj_docking_metrics_2x2_optimal.pdf', format='pdf', bbox_inches='tight')
    print("Saved figures/fig_1dqj_docking_metrics_2x2_optimal.png and .pdf")

if __name__ == "__main__":
    plot_1dqj_docking_2x2()
