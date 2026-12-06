"""Standardizes AlphaFold3 mmCIF and PAE JSON files into PDB and NumPy formats."""

import json
from pathlib import Path
import numpy as np
import gemmi


def convert_cif_to_pdb(cif_path: str | Path, pdb_path: str | Path) -> Path:
    cif_path, pdb_path = Path(cif_path), Path(pdb_path)
    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    doc = gemmi.cif.read_file(str(cif_path))
    structure = gemmi.make_structure_from_block(doc.sole_block())
    structure.write_pdb(str(pdb_path))
    return pdb_path


def convert_pae_json_to_npy(json_path: str | Path, npy_path: str | Path) -> np.ndarray:
    json_path, npy_path = Path(json_path), Path(npy_path)
    npy_path.parent.mkdir(parents=True, exist_ok=True)
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    for key in ("pae", "predicted_aligned_error", "distance_error", "pae_matrix"):
        if key in data:
            pae_matrix = np.asarray(data[key], dtype=np.float32)
            np.save(npy_path, pae_matrix)
            return pae_matrix

    raise KeyError(f"No recognized PAE key found in {json_path}. Keys present: {list(data.keys())}")
