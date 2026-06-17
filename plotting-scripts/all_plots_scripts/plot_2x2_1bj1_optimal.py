# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.

import os
import json
import glob
import numpy as np
import Bio.PDB
from Bio.PDB import PDBParser, Superimposer, PPBuilder
from Bio.PDB.NeighborSearch import NeighborSearch
import matplotlib.pyplot as plt

# --- 1. Compute Strategy D' Metrics (50 samples) ---
def get_mean_plddt(json_path, indices):
    with open(json_path, 'r') as f:
        data = json.load(f)
    plddt = data.get('plddt', [])
    if not plddt: return 0
    vals = [plddt[i] for i in indices if i < len(plddt)]
    return np.mean(vals) if vals else 0

def get_weighted_score(json_path):
    with open(json_path, 'r') as f:
        data = json.load(f)
    iptm = data.get('iptm', 0)
    ptm = data.get('ptm', 0)
    return 0.8 * iptm + 0.2 * ptm

def get_beta_residues_simple(structure, chain_id, res_range):
    ppb = PPBuilder()
    if chain_id not in structure: return set()
    chain = structure[chain_id]
    beta_indices = set()
    for pp in ppb.build_peptides(chain):
        phi_psi = pp.get_phi_psi_list()
        for i, (phi, psi) in enumerate(phi_psi):
            res = pp[i]
            res_id = res.get_id()[1]
            if res_range[0] <= res_id <= res_range[1]:
                if phi is not None and psi is not None:
                    phi_deg = np.degrees(phi)
                    psi_deg = np.degrees(psi)
                    if (-180 <= phi_deg <= -30) and (70 <= psi_deg <= 180 or -180 <= psi_deg <= -150):
                        beta_indices.add(res_id)
    return beta_indices

def calculate_inter_metrics(native_pdb, model_pdb, mapping):
    parser = PDBParser(QUIET=True)
    s_n = parser.get_structure('n', native_pdb)[0]
    s_m = parser.get_structure('m', model_pdb)[0]
    n_fab_ca = []
    m_fab_ca = []
    for m_cid, n_info in mapping['fab'].items():
        n_cid, offset = n_info
        for res in s_m[m_cid]:
            if Bio.PDB.is_aa(res) and 'CA' in res:
                m_rid = res.get_id()[1]
                n_rid = m_rid + offset
                if n_cid in s_n and (' ', n_rid, ' ') in s_n[n_cid]:
                    n_res = s_n[n_cid][(' ', n_rid, ' ')]
                    if 'CA' in n_res:
                        n_fab_ca.append(n_res['CA'])
                        m_fab_ca.append(res['CA'])
    if not n_fab_ca: return None
    sup = Superimposer()
    sup.set_atoms(n_fab_ca, m_fab_ca)
    sup.apply(s_m.get_atoms())
    n_ag_ca_coords = []
    m_ag_ca_coords = []
    for m_cid, n_info in mapping['antigen'].items():
        n_cid, offset = n_info
        for res in s_m[m_cid]:
            if Bio.PDB.is_aa(res) and 'CA' in res:
                m_rid = res.get_id()[1]
                n_rid = m_rid + offset
                if n_cid in s_n and (' ', n_rid, ' ') in s_n[n_cid]:
                    n_res = s_n[n_cid][(' ', n_rid, ' ')]
                    if 'CA' in n_res:
                        n_ag_ca_coords.append(n_res['CA'].coord)
                        m_ag_ca_coords.append(res['CA'].coord)
    if not n_ag_ca_coords: return None
    m_ag_ca = np.array(m_ag_ca_coords)
    n_ag_ca = np.array(n_ag_ca_coords)
    l_rmsd = np.sqrt(np.mean(np.sum((m_ag_ca - n_ag_ca)**2, axis=1)))
    def rmsd_score(rmsd, d): return 1.0 / (1.0 + (rmsd / d)**2)
    dockq = (0.0 + rmsd_score(l_rmsd/2, 1.5) + rmsd_score(l_rmsd, 8.5)) / 3.0 # Fnat=0 as proxy
    return {'DockQ': float(dockq)}

def calculate_intra_metrics(native_pdb, model_pdb, mapping):
    parser = PDBParser(QUIET=True)
    s_n = parser.get_structure('n', native_pdb)[0]
    s_m = parser.get_structure('m', model_pdb)[0]
    n_ca = []
    m_ca = []
    for m_cid, n_info in mapping['antigen'].items():
        n_cid, offset = n_info
        for res in s_m[m_cid]:
            if Bio.PDB.is_aa(res) and 'CA' in res:
                m_rid = res.get_id()[1]
                n_rid = m_rid + offset
                if n_cid in s_n and (' ', n_rid, ' ') in s_n[n_cid]:
                    n_res = s_n[n_cid][(' ', n_rid, ' ')]
                    if 'CA' in n_res:
                        n_ca.append(n_res['CA'])
                        m_ca.append(res['CA'])
    if not n_ca: return None
    sup = Superimposer()
    sup.set_atoms(n_ca, m_ca)
    ag_rmsd = sup.rms
    native_beta = set()
    for m_cid, n_info in mapping['antigen'].items():
        n_cid, offset = n_info
        native_beta.update(get_beta_residues_simple(s_n, n_cid, (1+offset, 21+offset)))
    model_beta = set()
    for m_cid, n_info in mapping['antigen'].items():
        n_cid, offset = n_info
        beta = get_beta_residues_simple(s_m, m_cid, (1, 21))
        model_beta.update({r + offset for r in beta})
    q_sheet = (len(native_beta.intersection(model_beta)) / len(native_beta)) * 100 if native_beta else 0
    return {'Antigen_RMSD': float(ag_rmsd), 'Q_sheet': float(q_sheet)}

strat_d_prime = {
    'id': 'd_prime',
    'dir': '../D_excluded_out_package/D_excluded_out',
    'native': '../native_xtal/1bj1-natives/fv_with_cropped_antigen.pdb',
    'mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('W', 62)}, 'ag_indices': list(range(235, 256))}
}

inter_d_prime = []
intra_d_prime = []
pdb_files = [f for f in glob.glob(os.path.join(strat_d_prime['dir'], '*unrelaxed_rank_*.pdb')) if not any(f.endswith(f'.r{i}.pdb') for i in range(100))]
for pdb_path in pdb_files:
    rank_str = os.path.basename(pdb_path).split('rank_')[1].split('_')[0]
    rank_num = int(rank_str)
    if rank_num > 50: continue
    json_path = glob.glob(os.path.join(strat_d_prime['dir'], f"*scores_rank_{rank_str}*.json"))[0]
    score = get_weighted_score(json_path)
    inter = calculate_inter_metrics(strat_d_prime['native'], pdb_path, strat_d_prime['mapping'])
    intra = calculate_intra_metrics(strat_d_prime['native'], pdb_path, strat_d_prime['mapping'])
    if inter and intra:
        inter.update({'WeightedConfidence': float(score), 'rank': rank_num})
        intra.update({'WeightedConfidence': float(score), 'rank': rank_num})
        inter_d_prime.append(inter)
        intra_d_prime.append(intra)

# --- 2. Plot 2x2 grid ---
def _safe_arr(arr):
    arr = np.array(arr)
    if len(arr) < 2 or np.all(arr == arr[0]):
        eps = 1e-4
        return np.array([arr[0] - eps, arr[0], arr[0] + eps])
    return arr

with open('data/1bj1_metrics_results.json', 'r') as f: data_inter = json.load(f)
with open('data/1bj1_metrics_results_intra.json', 'r') as f: data_intra = json.load(f)
data_inter['d_prime'] = inter_d_prime
data_intra['d_prime'] = intra_d_prime

metrics = [
    ('DockQ', 'inter', 'DockQ', 'Docking Quality'),
    ('WeightedConfidence', 'inter', 'Weighted Score', 'Model Confidence'),
    ('Antigen_RMSD', 'intra', r'Antigen C$\alpha$ RMSD ($\AA$)', 'Antigen Folding Quality'),
    ('Q_sheet', 'intra', 'Q-sheet (%)', 'Secondary Structure')
]
strategies = ['a', 'b', 'c', 'd_prime', 'd']
strat_labels = ['1', '2', '3', "4'", '4']

plt.rcParams.update({
    "font.weight": "bold", 
    "axes.titleweight": "bold", 
    "axes.labelweight": "bold", 
    "font.family": "sans-serif", 
    "font.size": 43, 
    "axes.linewidth": 4.0
})

# Make the 2x2 grid width 24 and share x-axes
fig, axes = plt.subplots(2, 2, figsize=(24, 30), sharex=True)
axes = axes.flatten()
colors = ['#5D9D6F', '#D9663A', '#2AA1BC', '#E5C454', '#9B59B6']

for i, (key, source, label, title) in enumerate(metrics):
    ax = axes[i]
    src_data = data_inter if source == 'inter' else data_intra
    plot_data = []
    top_points = []
    all_vals = []
    for j, strat in enumerate(strategies):
        vals = np.array([d[key] for d in src_data[strat]])
        plot_data.append(_safe_arr(vals))
        all_vals.extend(vals)
        top_inter_sample = max(data_inter[strat], key=lambda x: x['WeightedConfidence'])
        top_rank = top_inter_sample['rank']
        top_val_dict = next(d for d in src_data[strat] if d['rank'] == top_rank)
        top_points.append(top_val_dict[key])
    
    parts = ax.violinplot(plot_data, showmeans=True, showmedians=False, showextrema=True)
    for j, pc in enumerate(parts['bodies']):
        pc.set_facecolor(colors[j]); pc.set_edgecolor("black"); pc.set_linewidth(3.0); pc.set_alpha(0.75)
    for k in ("cmeans", "cbars", "cmaxes", "cmins"):
        parts[k].set_color("black"); parts[k].set_linewidth(3.0)
    for j, val in enumerate(top_points):
        # i=0 is DockQ, i=2 is Antigen C-alpha RMSD. Add legend to both.
        legend_label = "Top Ranked" if (j == 0 and (i == 0 or i == 2)) else None
        ax.plot([j + 1 - 0.25, j + 1 + 0.25], [val, val], color='red', linestyle='--', linewidth=5.0, zorder=10, label=legend_label)
    
    if i == 0 or i == 2:
        ax.legend(loc='upper right', frameon=False, fontsize=43, prop={'weight': 'bold', 'size': 43})
    
    ax.set_title(title, fontsize=47, fontweight='bold', pad=25)
    ax.set_ylabel(label, fontsize=47, fontweight='bold', labelpad=25)
    ax.set_xticks(np.arange(1, len(strategies) + 1))
    
    # Only label the x-axis on the bottom row (indices 2 and 3)
    if i >= 2:
        ax.set_xticklabels(strat_labels, fontsize=43, fontweight='bold')
        ax.set_xlabel('Protocol', fontsize=47, fontweight='bold', labelpad=20)
    else:
        ax.tick_params(labelbottom=False)
        
    ax.tick_params(axis='both', which='major', labelsize=43, length=20, width=4.0)
    if key == 'DockQ':
        ax.set_ylim(0, 1.05)
    elif key == 'WeightedConfidence': 
        ax.set_ylim(0.45, 0.9)
    elif key == 'Q_sheet': 
        ax.set_ylim(-5, 105)
    else: 
        ax.set_ylim(0, max(np.percentile(all_vals, 98), max(top_points)) * 1.3)

plt.tight_layout(pad=2.0, h_pad=1.5, w_pad=1.5)
plt.savefig('figures/fig_1bj1_2x2_optimal.png', dpi=600)
plt.savefig('figures/fig_1bj1_2x2_optimal.pdf', format='pdf', bbox_inches='tight')
print("Saved figures/fig_1bj1_2x2_optimal.png and .pdf")
