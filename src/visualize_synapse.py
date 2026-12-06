"""Publication-grade 300-DPI visualization of TCR-pMHC interface attention."""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


def plot_attention_heatmap(
    attention_matrix: np.ndarray,
    peptide_seq: str,
    cdr3_seq: str,
    output_path: str | Path,
) -> Path:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    plt.figure(figsize=(10, 7), dpi=300)
    sns.set_theme(style="white")

    ax = sns.heatmap(
        attention_matrix,
        annot=True,
        fmt=".2f",
        cmap="mako",
        cbar_kws={"label": r"Normalized Attention Weight ($\alpha_{ij}$)"},
        xticklabels=[f"{aa}{i+1}" for i, aa in enumerate(peptide_seq)],
        yticklabels=[f"{aa}{i+1}" for i, aa in enumerate(cdr3_seq)],
        linewidths=0.5,
        linecolor="white",
    )

    ax.set_title("Synaptic Interface Attention: Mpox Epitope vs. TCR CDR3 Loop", fontsize=13, weight="bold", pad=15)
    ax.set_xlabel(f"Mpox Epitope Residues ({peptide_seq})", fontsize=11, weight="bold", labelpad=10)
    ax.set_ylabel("TCR CDR3 Contact Residues", fontsize=11, weight="bold", labelpad=10)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()
    return output_path
