#!/usr/bin/env python3
"""CLI runner executing structural conversion, graph construction, and interface attention analysis."""

import argparse
from pathlib import Path
import pandas as pd
from src.preprocess_structure import convert_cif_to_pdb, convert_pae_json_to_npy
from src.graph_builder import parse_complex_chains, build_pae_contact_graph
from src.synapse_attention import compute_interface_attention
from src.visualize_synapse import plot_attention_heatmap


def main():
    parser = argparse.ArgumentParser(description="Run MPXV-3 TCR-pMHC Synaptic Graph Analysis")
    parser.add_argument("--cif", type=str, default="data/raw/candidate_3.cif")
    parser.add_argument("--pae-json", type=str, default="data/raw/candidate_3_pae.json")
    parser.add_argument("--peptide", type=str, default="FLADKKMTL")
    parser.add_argument("--cdr3", type=str, default="CASSLGLAGGYEQYF")
    parser.add_argument("--allele", type=str, default="HLA-A*11:01")
    parser.add_argument("--outdir", type=str, default="results")
    args = parser.parse_args()

    pdb_path = convert_cif_to_pdb(args.cif, "data/processed/candidate_3.pdb")
    pae_matrix = convert_pae_json_to_npy(args.pae_json, "data/processed/candidate_3_pae.npy")

    parsed = parse_complex_chains(pdb_path, target_peptide=args.peptide, cdr3_motif=args.cdr3)
    graph = build_pae_contact_graph(parsed["coords"], parsed["residues"], pae_matrix, cutoff=10.0)

    attn_matrix, metrics = compute_interface_attention(
        coords=parsed["coords"],
        pae_matrix=pae_matrix,
        pep_indices=parsed["pep_indices"],
        cdr3_indices=parsed["cdr3_indices"],
    )

    out_table = Path(args.outdir) / "tables" / "final_predictions.tsv"
    out_table.parent.mkdir(parents=True, exist_ok=True)
    summary = {
        "sample_id": "candidate_3",
        "peptide": args.peptide,
        "mhc_allele": args.allele,
        "synapse_nodes": graph.num_nodes,
        "contact_edges": graph.num_edges,
        **metrics,
    }
    pd.DataFrame([summary]).to_csv(out_table, sep="\t", index=False)

    fig_path = plot_attention_heatmap(
        attn_matrix,
        peptide_seq=args.peptide,
        cdr3_seq=args.cdr3,
        output_path=Path(args.outdir) / "figures" / "Figure_4_Synapse_Attention.png",
    )
    print(f"[SUCCESS] Results saved to {out_table} and {fig_path}")


if __name__ == "__main__":
    main()
