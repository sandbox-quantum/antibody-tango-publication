# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.


import Bio.PDB
import numpy as np
import os
import json
import glob

def calculate_metrics(native_pdb, model_pdb, mapping):
    parser = Bio.PDB.PDBParser(QUIET=True)
    s_n = parser.get_structure('n', native_pdb)[0]
    s_m = parser.get_structure('m', model_pdb)[0]
    
    def get_ca_atoms(structure, chain_map):
        ca_list = []
        for m_cid, n_cid in chain_map.items():
            if m_cid not in structure or n_cid not in s_n: continue
            m_chain, n_chain = structure[m_cid], s_n[n_cid]
            for m_res in m_chain:
                if Bio.PDB.is_aa(m_res) and 'CA' in m_res:
                    rid = m_res.get_id()
                    if rid in n_chain and 'CA' in n_chain[rid]:
                        ca_list.append((n_chain[rid]['CA'], m_res['CA']))
        return ca_list

    # 1. Antigen CA RMSD
    ag_pairs = get_ca_atoms(s_m, mapping['antigen'])
    if not ag_pairs: return None
    sup = Bio.PDB.Superimposer()
    sup.set_atoms([p[0] for p in ag_pairs], [p[1] for p in ag_pairs])
    ag_rmsd = sup.rms

    # 2. Fab CA RMSD
    fab_pairs = get_ca_atoms(s_m, mapping['fab'])
    if not fab_pairs: return None
    sup = Bio.PDB.Superimposer()
    sup.set_atoms([p[0] for p in fab_pairs], [p[1] for p in fab_pairs])
    fab_rmsd = sup.rms

    # 3. Global CA RMSD
    all_pairs = ag_pairs + fab_pairs
    sup = Bio.PDB.Superimposer()
    sup.set_atoms([p[0] for p in all_pairs], [p[1] for p in all_pairs])
    global_ca_rmsd = sup.rms

    # 4. All-atom RMSD
    all_n_at, all_m_at = [], []
    for m_cid, n_cid in {**mapping['fab'], **mapping['antigen']}.items():
        if m_cid not in s_m or n_cid not in s_n: continue
        m_chain, n_chain = s_m[m_cid], s_n[n_cid]
        for m_res in m_chain:
            rid = m_res.get_id()
            if rid in n_chain:
                n_res = n_chain[rid]
                for atom in m_res:
                    if atom.get_name() in n_res:
                        all_n_at.append(n_res[atom.get_name()])
                        all_m_at.append(atom)
    sup = Bio.PDB.Superimposer()
    sup.set_atoms(all_n_at, all_m_at)
    all_atom_rmsd = sup.rms

    # 5. Fab-anchored antigen CA RMSD
    sup = Bio.PDB.Superimposer()
    sup.set_atoms([p[0] for p in fab_pairs], [p[1] for p in fab_pairs])
    sup.apply(s_m.get_atoms())
    
    anchored_ag_sq_dist = []
    for n_ca, m_ca in ag_pairs:
        diff = m_ca.coord - n_ca.coord
        anchored_ag_sq_dist.append(np.sum(diff**2))
    fab_anchored_ag_rmsd = np.sqrt(np.mean(anchored_ag_sq_dist))

    return {
        'Ag CA RMSD': float(ag_rmsd),
        'Fab CA RMSD': float(fab_rmsd),
        'Global CA RMSD': float(global_ca_rmsd),
        'All-atom RMSD': float(all_atom_rmsd),
        'Fab-anchored Ag CA': float(fab_anchored_ag_rmsd)
    }

def get_weighted_score(json_path):
    with open(json_path, 'r') as f:
        data = json.load(f)
    return 0.8 * data.get('iptm', 0) + 0.2 * data.get('ptm', 0)

native_pdb = '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb'
mapping = {'fab': {'A': 'H', 'B': 'L'}, 'antigen': {'C': 'C'}}

strategies = [
    ('Naive', '1DQJ_3HFM_analysis/1DQJ/naive-1dqj/1DQJ/'),
    ('Template', '1DQJ_3HFM_analysis/1DQJ/20260424-template-from-server/1DQJ/'),
    ('Best', '1DQJ_3HFM_analysis/1DQJ/best-1dqj/1DQJ/'),
    ('MSA-16', '1DQJ_3HFM_analysis/1DQJ/1DQJ_msa_16_32/'),
    ('MSA-64', '1DQJ_3HFM_analysis/1DQJ/1DQJ_msa_64_128/'),
    ('MSA-512', '1DQJ_3HFM_analysis/1DQJ/1DQJ_msa_512_1024/')
]

all_results = {}

for name, sdir in strategies:
    print(f"Processing {name}...")
    s_results = []
    pdbs = sorted(glob.glob(os.path.join(sdir, '*unrelaxed_rank_*.pdb')))
    # Filter intermediate recycles
    pdbs = [p for p in pdbs if not any(p.endswith(f'.r{i}.pdb') for i in range(100))]
    
    for p in pdbs:
        rank = os.path.basename(p).split('rank_')[1].split('_')[0]
        json_file = p.replace('.pdb', '.json').replace('_unrelaxed_', '_scores_')
        score = get_weighted_score(json_file) if os.path.exists(json_file) else 0
        
        m = calculate_metrics(native_pdb, p, mapping)
        if m:
            m['Weighted Score'] = float(score)
            m['rank'] = int(rank)
            s_results.append(m)
    all_results[name] = s_results

with open('1DQJ_3HFM_analysis/1dqj_ensemble_metrics.json', 'w') as f:
    json.dump(all_results, f, indent=4)
print("Saved 1DQJ_3HFM_analysis/1dqj_ensemble_metrics.json")
