# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.

import os
import glob
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.NeighborSearch import NeighborSearch

def calculate_dockq_fast(native_pdb, model_pdb, mapping):
    parser = PDBParser(QUIET=True)
    native_struct = parser.get_structure('native', native_pdb)[0]
    model_struct = parser.get_structure('model', model_pdb)[0]

    native_atoms = []
    model_atoms = []
    
    # Antibody (Fv) residues for superposition
    for m_chain_id, n_chain_id, m_range, n_offset in mapping['antibody']:
        if m_chain_id not in model_struct or n_chain_id not in native_struct: continue
        m_chain = model_struct[m_chain_id]
        n_chain = native_struct[n_chain_id]
        for m_res_id in range(m_range[0], m_range[1] + 1):
            n_res_id = m_res_id + n_offset
            if m_res_id in m_chain and n_res_id in n_chain:
                if 'CA' in m_chain[m_res_id] and 'CA' in n_chain[n_res_id]:
                    model_atoms.append(m_chain[m_res_id]['CA'])
                    native_atoms.append(n_chain[n_res_id]['CA'])

    if not model_atoms:
        return 0

    # Superpose on Antibody Fv
    sup = Superimposer()
    sup.set_atoms(native_atoms, model_atoms)
    sup.apply(model_struct.get_atoms())

    # L-RMSD: Antigen CA RMSD after Fv superposition
    antigen_native_ca = []
    antigen_model_ca = []
    for m_chain_id, n_chain_id, m_range, n_offset in mapping['antigen']:
        if m_chain_id not in model_struct or n_chain_id not in native_struct: continue
        m_chain = model_struct[m_chain_id]
        n_chain = native_struct[n_chain_id]
        for m_res_id in range(m_range[0], m_range[1] + 1):
            n_res_id = m_res_id + n_offset
            if m_res_id in m_chain and n_res_id in n_chain:
                if 'CA' in m_chain[m_res_id] and 'CA' in n_chain[n_res_id]:
                    antigen_model_ca.append(m_chain[m_res_id]['CA'].coord)
                    antigen_native_ca.append(n_chain[n_res_id]['CA'].coord)

    if not antigen_model_ca:
        l_rmsd = 0
    else:
        l_rmsd = np.sqrt(np.mean(np.sum((np.array(antigen_model_ca) - np.array(antigen_native_ca))**2, axis=1)))

    # Fnat calculation
    def get_contacts(struct, ab_chains, ag_chains):
        ab_atoms = [a for c in ab_chains if c in struct for a in struct[c].get_atoms() if a.element != 'H']
        ag_atoms = [a for c in ag_chains if c in struct for a in struct[c].get_atoms() if a.element != 'H']
        ns = NeighborSearch(ag_atoms)
        contacts = set()
        for ab_atom in ab_atoms:
            near_atoms = ns.search(ab_atom.coord, 5.0)
            for ag_atom in near_atoms:
                contacts.add((ab_atom.get_parent().get_id(), ag_atom.get_parent().get_id(), ab_atom.get_parent().get_parent().id, ag_atom.get_parent().get_parent().id))
        return contacts

    native_contacts = get_contacts(native_struct, [m[1] for m in mapping['antibody']], [m[1] for m in mapping['antigen']])
    model_contacts = get_contacts(model_struct, [m[0] for m in mapping['antibody']], [m[0] for m in mapping['antigen']])
    
    mapped_model_contacts = set()
    res_map = {}
    for m_c, n_c, m_r, n_o in mapping['antibody'] + mapping['antigen']:
        for m_res_id in range(m_r[0], m_r[1] + 1):
            res_map[(m_c, (' ', m_res_id, ' '))] = (n_c, (' ', m_res_id + n_o, ' '))

    for mc in model_contacts:
        ab_key = (mc[2], mc[0])
        ag_key = (mc[3], mc[1])
        if ab_key in res_map and ag_key in res_map:
            mapped_model_contacts.add((res_map[ab_key][1], res_map[ag_key][1], res_map[ab_key][0], res_map[ag_key][0]))

    if not native_contacts:
        fnat = 0
    else:
        fnat = len(native_contacts.intersection(mapped_model_contacts)) / len(native_contacts)

    interface_native_ca = []
    interface_model_ca = []
    native_iface_residues = set()
    for mc in native_contacts:
        native_iface_residues.add((mc[2], mc[0]))
        native_iface_residues.add((mc[3], mc[1]))
    
    inv_res_map = {v: k for k, v in res_map.items()}
    for n_chain_id, n_res_id in native_iface_residues:
        if (n_chain_id, n_res_id) in inv_res_map:
            m_chain_id, m_res_id = inv_res_map[(n_chain_id, n_res_id)]
            if m_chain_id in model_struct and m_res_id[1] in model_struct[m_chain_id] and n_chain_id in native_struct and n_res_id[1] in native_struct[n_chain_id]:
                if 'CA' in model_struct[m_chain_id][m_res_id[1]] and 'CA' in native_struct[n_chain_id][n_res_id[1]]:
                    interface_model_ca.append(model_struct[m_chain_id][m_res_id[1]]['CA'].coord)
                    interface_native_ca.append(native_struct[n_chain_id][n_res_id[1]]['CA'].coord)

    if not interface_model_ca:
        i_rmsd = 0
    else:
        i_rmsd = np.sqrt(np.mean(np.sum((np.array(interface_model_ca) - np.array(interface_native_ca))**2, axis=1)))

    def rmsd_score(rmsd, d):
        return 1.0 / (1.0 + (rmsd / d)**2)
    
    dockq = (fnat + rmsd_score(i_rmsd, 1.5) + rmsd_score(l_rmsd, 8.5)) / 3.0
    return dockq

def check_1000_run():
    native_pdb = 'native_xtal/1bj1-natives/fv_with_whole_antigen.pdb'
    mapping = {
        'antibody': [('A', 'H', (1, 125), 0), ('B', 'L', (1, 110), 0)],
        'antigen': [('C', 'W', (1, 94), 0)]
    }
    
    run_dir = '1000-samples-20260214_1bj1_one_chain_antibody_large_run/one_chain_full_antigen'
    all_pdbs = glob.glob(os.path.join(run_dir, '*unrelaxed_rank_*.pdb'))
    # Exclude intermediate recycle stages (.rN.pdb)
    pdb_files = [f for f in all_pdbs if not any(f.endswith(f'.r{i}.pdb') for i in range(100))]
    
    total = len(pdb_files)
    print(f"Found {total} final unrelaxed PDBs.")
    
    incorrect_count = 0
    acceptable_or_better = 0
    max_dockq = 0.0
    
    for i, pdb_path in enumerate(pdb_files):
        dockq = calculate_dockq_fast(native_pdb, pdb_path, mapping)
        
        if dockq < 0.23:
            incorrect_count += 1
        else:
            acceptable_or_better += 1
            
        if dockq > max_dockq:
            max_dockq = dockq
            
        if (i+1) % 100 == 0:
            print(f"Processed {i+1}/{total} samples... (Current max DockQ: {max_dockq:.3f})")
            
    print(f"\nFinal Summary for 1000 samples:")
    print(f"Total processed: {total}")
    print(f"Incorrect (DockQ < 0.23): {incorrect_count}")
    print(f"Acceptable or better (DockQ >= 0.23): {acceptable_or_better}")
    print(f"Max DockQ observed: {max_dockq:.3f}")

if __name__ == "__main__":
    check_1000_run()
