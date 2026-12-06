"""Computes deterministic PAE-modulated biophysical graph attention across the TCR-pMHC interface."""

import numpy as np


def compute_interface_attention(
    coords: np.ndarray,
    pae_matrix: np.ndarray,
    pep_indices: list[int],
    cdr3_indices: list[int],
    temperature: float = 4.0,
) -> tuple[np.ndarray, dict]:
    """
    Computes PAE-confidence-weighted spatial softmax attention (alpha_ij)
    between TCR CDR3 loop residues (i) and epitope residues (j).
    """
    if not pep_indices or not cdr3_indices:
        raise ValueError("Peptide or CDR3 residue indices could not be resolved in the PDB structure.")

    coords_pep = coords[pep_indices]
    coords_cdr = coords[cdr3_indices]

    dist_matrix = np.linalg.norm(coords_cdr[:, None, :] - coords_pep[None, :, :], axis=-1)
    pae_sub = pae_matrix[np.ix_(cdr3_indices, pep_indices)]
    pae_confidence = 1.0 / (1.0 + (pae_sub / 5.0))

    # PAE-modulated Boltzmann spatial attention
    raw_logits = (-dist_matrix / temperature) * pae_confidence
    exp_scores = np.exp(raw_logits - np.max(raw_logits, axis=0, keepdims=True))
    attention_matrix = exp_scores / np.sum(exp_scores, axis=0, keepdims=True)

    # Summary interface metrics
    min_dist = float(np.min(dist_matrix))
    mean_interface_pae = float(np.mean(pae_sub))
    contacts_under_10A = int(np.sum(dist_matrix < 10.0))
    interface_score = float(np.mean(pae_confidence * np.exp(-dist_matrix / 8.0)))

    metrics = {
        "min_cdr3_peptide_dist_A": round(min_dist, 2),
        "mean_interface_pae_A": round(mean_interface_pae, 2),
        "interface_contacts_10A": contacts_under_10A,
        "pae_weighted_interface_score": round(interface_score, 4),
    }
    return attention_matrix, metrics
