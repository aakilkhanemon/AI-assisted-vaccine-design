"""Constructs PAE-weighted C-alpha residue contact graphs with automatic chain identification."""

from pathlib import Path
import numpy as np
import torch
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from torch_geometric.data import Data

AA_LIST = [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"
]
AA_TO_IDX = {aa: i for i, aa in enumerate(AA_LIST)}


def parse_complex_chains(pdb_path: str | Path, target_peptide: str = "FLADKKMTL", cdr3_motif: str = "CASSLGLAGGYEQYF"):
    """Parses C-alpha coordinates and dynamically locates the epitope chain and TCR CDR3 window."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("synapse", str(pdb_path))

    residues, coords, chain_ids, res_nums = [], [], [], []
    chain_sequences = {}

    for model in structure:
        for chain in model:
            seq_chars = []
            for res in chain:
                if "CA" in res and res.id[0] == " ":
                    resname = res.get_resname()
                    residues.append(resname)
                    coords.append(res["CA"].get_coord())
                    chain_ids.append(chain.id)
                    res_nums.append(res.id[1])
                    seq_chars.append(seq1(resname))
            chain_sequences[chain.id] = "".join(seq_chars)
        break  # First model only

    coords = np.asarray(coords, dtype=np.float32)
    chain_ids_arr = np.array(chain_ids)

    # Locate peptide indices by sequence match
    pep_indices = []
    for cid, seq in chain_sequences.items():
        if target_peptide in seq:
            chain_idx = np.where(chain_ids_arr == cid)[0]
            start = seq.index(target_peptide)
            pep_indices = chain_idx[start:start + len(target_peptide)].tolist()
            break

    # Locate TCR CDR3 loop indices by sequence match
    cdr3_indices = []
    for cid, seq in chain_sequences.items():
        if cdr3_motif in seq:
            chain_idx = np.where(chain_ids_arr == cid)[0]
            start = seq.index(cdr3_motif)
            cdr3_indices = chain_idx[start:start + len(cdr3_motif)].tolist()
            break

    return {
        "residues": residues,
        "coords": coords,
        "chain_ids": chain_ids,
        "res_nums": res_nums,
        "chain_sequences": chain_sequences,
        "pep_indices": pep_indices,
        "cdr3_indices": cdr3_indices,
    }


def build_pae_contact_graph(coords: np.ndarray, residues: list[str], pae_matrix: np.ndarray, cutoff: float = 10.0) -> Data:
    """Builds a PyTorch Geometric graph with inverse-PAE edge confidence weights."""
    num_nodes = len(residues)
    dist_matrix = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    pae_dim = pae_matrix.shape[0]

    edge_indices, edge_weights = [], []
    for i in range(num_nodes):
        for j in range(num_nodes):
            if i != j and dist_matrix[i, j] < cutoff:
                edge_indices.append([i, j])
                if i < pae_dim and j < pae_dim:
                    pae_val = float(pae_matrix[i, j])
                    weight = 1.0 / (1.0 + (pae_val / 5.0))
                else:
                    weight = 1.0 / (1.0 + float(dist_matrix[i, j]))
                edge_weights.append(weight)

    node_feat = np.zeros((num_nodes, len(AA_LIST)), dtype=np.float32)
    for idx, resname in enumerate(residues):
        if resname in AA_TO_IDX:
            node_feat[idx, AA_TO_IDX[resname]] = 1.0

    return Data(
        x=torch.tensor(node_feat, dtype=torch.float32),
        edge_index=torch.tensor(edge_indices, dtype=torch.long).t().contiguous(),
        edge_attr=torch.tensor(edge_weights, dtype=torch.float32).unsqueeze(1),
    )
