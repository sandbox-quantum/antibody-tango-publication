# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.


import Bio.PDB
import numpy as np
import os

def calculate_metrics(native_pdb, model_pdb, mapping):
    parser = Bio.PDB.PDBParser(QUIET=True)
    s_n = parser.get_structure('n', native_pdb)[0]
    s_m = parser.get_structure('m', model_pdb)[0]
    
    def get_ca_atoms(structure, chain_map):
        ca_list = []
        for m_cid, n_info in chain_map.items():
            if isinstance(n_info, str):
                n_cid, offset = n_info, 0
            else:
                n_cid, offset = n_info
            
            m_chain = structure[m_cid]
            # Since native and model residues might not align perfectly by ID,
            # we'll map them using the offset.
            for m_res in m_chain:
                if Bio.PDB.is_aa(m_res) and 'CA' in m_res:
                    m_rid = m_res.get_id()[1]
                    n_rid = m_rid + offset
                    n_res_id = (' ', n_rid, ' ')
                    if n_cid in s_n and n_res_id in s_n[n_cid]:
                        n_res = s_n[n_cid][n_res_id]
                        if 'CA' in n_res:
                            ca_list.append((n_res['CA'], m_res['CA']))
        return ca_list

    # 1. Antigen CA RMSD
    ag_pairs = get_ca_atoms(s_m, mapping['antigen'])
    ag_n_ca = [p[0] for p in ag_pairs]
    ag_m_ca = [p[1] for p in ag_pairs]
    sup = Bio.PDB.Superimposer()
    sup.set_atoms(ag_n_ca, ag_m_ca)
    ag_rmsd = sup.rms

    # 2. Fab CA RMSD
    fab_pairs = get_ca_atoms(s_m, mapping['fab'])
    fab_n_ca = [p[0] for p in fab_pairs]
    fab_m_ca = [p[1] for p in fab_pairs]
    sup = Bio.PDB.Superimposer()
    sup.set_atoms(fab_n_ca, fab_m_ca)
    fab_rmsd = sup.rms

    # 3. Global CA RMSD
    all_pairs = ag_pairs + fab_pairs
    all_n_ca = [p[0] for p in all_pairs]
    all_m_ca = [p[1] for p in all_pairs]
    sup = Bio.PDB.Superimposer()
    sup.set_atoms(all_n_ca, all_m_ca)
    global_ca_rmsd = sup.rms

    # 4. All-atom RMSD
    all_n_at, all_m_at = [], []
    for m_cid, n_info in {**mapping['fab'], **mapping['antigen']}.items():
        if isinstance(n_info, str):
            n_cid, offset = n_info, 0
        else:
            n_cid, offset = n_info
            
        m_chain = s_m[m_cid]
        for m_res in m_chain:
            m_rid = m_res.get_id()[1]
            n_rid = m_rid + offset
            n_res_id = (' ', n_rid, ' ')
            if n_cid in s_n and n_res_id in s_n[n_cid]:
                n_res = s_n[n_cid][n_res_id]
                for atom in m_res:
                    if atom.get_name() in n_res:
                        all_n_at.append(n_res[atom.get_name()])
                        all_m_at.append(atom)
    
    sup = Bio.PDB.Superimposer()
    sup.set_atoms(all_n_at, all_m_at)
    all_atom_rmsd = sup.rms

    # 5. Fab-anchored antigen CA RMSD
    sup = Bio.PDB.Superimposer()
    sup.set_atoms(fab_n_ca, fab_m_ca)
    sup.apply(s_m.get_atoms())
    
    anchored_ag_sq_dist = []
    for n_ca, m_ca in ag_pairs:
        diff = m_ca.coord - n_ca.coord
        anchored_ag_sq_dist.append(np.sum(diff**2))
    
    fab_anchored_ag_rmsd = np.sqrt(np.mean(anchored_ag_sq_dist))

    return {
        'Ag CA RMSD': ag_rmsd,
        'Fab CA RMSD': fab_rmsd,
        'Global CA RMSD': global_ca_rmsd,
        'All-atom RMSD': all_atom_rmsd,
        'Fab-anchored Ag CA': fab_anchored_ag_rmsd
    }

tasks = [
    {
        'System': '1BJ1-A',
        'Native': 'native_xtal/1bj1-natives/1bj1_both_antigen_chain.pdb',
        'Model': 'A-2-antigen-chains/without-template/1bj1_full_antigen_afm/ibj1-wt-full-antigen_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_199.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('V', 13), 'D': ('W', 13)}}
    },
    {
        'System': '1BJ1-B',
        'Native': 'native_xtal/1bj1-natives/fv_with_whole_antigen.pdb',
        'Model': 'B-1-antigen-chai/1bj1_full_antigen_afm/ibj1-wt-full-antigen_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_190.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('W', 0)}}
    },
    {
        'System': '1BJ1-C',
        'Native': 'native_xtal/1bj1-natives/fv_with_cropped_antigen.pdb',
        'Model': 'C-incorrect-secondary-structure/1bj1_afm/ibj1-wt_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_193.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('W', 62)}}
    },
    {
        'System': '1BJ1-D',
        'Native': 'native_xtal/1bj1-natives/fv_with_cropped_antigen.pdb',
        'Model': 'D-best-fig-4/native/native_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_103.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('W', 62)}}
    },
    {
        'System': '1BJ1-B1000',
        'Native': 'native_xtal/1bj1-natives/fv_with_whole_antigen.pdb',
        'Model': '1000-samples-20260214_1bj1_one_chain_antibody_large_run/one_chain_full_antigen/ibj1-wt-full-antigen_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_2065.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('W', 0)}}
    },
    {
        'System': '1BJ1-D_prime',
        'Native': 'native_xtal/1bj1-natives/fv_with_cropped_antigen.pdb',
        'Model': 'D_excluded_out_package/D_excluded_out/input_D_excluded_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_109.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('W', 62)}}
    },
    {
        'System': '3HFM-WT',
        'Native': '1DQJ_3HFM_analysis/3hfm_no_trim_full_use_this.pdb',
        'Model': '1DQJ_3HFM_analysis/3HFM/3HFM_analyis/3HFM_WT/3HFM_WT_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_196.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('Y', 0)}}
    },
    {
        'System': '1DQJ-Naive',
        'Native': '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb',
        'Model': '1DQJ_3HFM_analysis/1DQJ/naive-1dqj/1DQJ/1DQJ_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_199.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('C', 0)}}
    },
    {
        'System': '1DQJ-Template',
        'Native': '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb',
        'Model': '1DQJ_3HFM_analysis/1DQJ/20260424-template-from-server/1DQJ/1DQJ_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_199.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('C', 0)}}
    },
    {
        'System': '1DQJ-Best',
        'Native': '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb',
        'Model': '1DQJ_3HFM_analysis/1DQJ/best-1dqj/1DQJ/1DQJ_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_192.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('C', 0)}}
    },
    {
        'System': '1DQJ-MSA-16',
        'Native': '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb',
        'Model': '1DQJ_3HFM_analysis/1DQJ/1DQJ_msa_16_32/1DQJ_unrelaxed_rank_001_alphafold2_multimer_v3_model_3_seed_198.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('C', 0)}}
    },
    {
        'System': '1DQJ-MSA-64',
        'Native': '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb',
        'Model': '1DQJ_3HFM_analysis/1DQJ/1DQJ_msa_64_128/1DQJ_unrelaxed_rank_001_alphafold2_multimer_v3_model_3_seed_196.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('C', 0)}}
    },
    {
        'System': '1DQJ-MSA-512',
        'Native': '1DQJ_3HFM_analysis/1DQJ_trimmer_native.pdb',
        'Model': '1DQJ_3HFM_analysis/1DQJ/1DQJ_msa_512_1024/1DQJ_unrelaxed_rank_001_alphafold2_multimer_v3_model_1_seed_199.pdb',
        'Mapping': {'fab': {'A': ('H', 0), 'B': ('L', 0)}, 'antigen': {'C': ('C', 0)}}
    }
]

print(f"{'System':<12} | {'Ag CA':<8} | {'Fab CA':<8} | {'Global CA':<10} | {'All-atom':<10} | {'Anchored Ag':<12}")
print("-" * 75)

for t in tasks:
    m = calculate_metrics(t['Native'], t['Model'], t['Mapping'])
    print(f"{t['System']:<12} | {m['Ag CA RMSD']:<8.2f} | {m['Fab CA RMSD']:<8.2f} | {m['Global CA RMSD']:<10.2f} | {m['All-atom RMSD']:<10.2f} | {m['Fab-anchored Ag CA']:<12.2f}")

print("\nPaths Used:")
for t in tasks:
    print(f"System: {t['System']}")
    print(f"  Native: {t['Native']}")
    print(f"  Model:  {t['Model']}")
