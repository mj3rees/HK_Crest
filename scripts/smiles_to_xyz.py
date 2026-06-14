#!/usr/bin/env python3
"""
Convert a SMILES string to a 3D XYZ file

Examples
--------
python smiles_to_xyz.py "CCO" ethanol.xyz
python smiles_to_xyz.py "C[NH3+]" methylammonium.xyz --name methylammonium
python smiles_to_xyz.py "[O-][N+](=O)c1ccccc1" nitrobenzene.xyz --forcefield uff
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    sys.stderr.write(
        "ERROR: RDKit is not installed. Install it with:\n"
        "  conda activate crest-analysis\n"
        "  conda install -c conda-forge rdkit\n"
    )
    raise SystemExit(1)


def smiles_to_mol(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Could not parse SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    return mol


def embed_and_optimize(mol, seed: int, forcefield: str, max_iters: int):
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        raise RuntimeError("RDKit 3D embedding failed. Check the SMILES or try a different structure.")

    if forcefield.lower() == "none":
        return mol

    if forcefield.lower() == "mmff":
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=max_iters)
        else:
            sys.stderr.write("WARNING: MMFF parameters unavailable; falling back to UFF.\n")
            AllChem.UFFOptimizeMolecule(mol, maxIters=max_iters)
    elif forcefield.lower() == "uff":
        AllChem.UFFOptimizeMolecule(mol, maxIters=max_iters)
    else:
        raise ValueError("forcefield must be one of: mmff, uff, none")

    return mol


def write_xyz(mol, output: Path, comment: str):
    conf = mol.GetConformer()
    atoms = mol.GetAtoms()

    with output.open("w", encoding="utf-8") as handle:
        handle.write(f"{len(atoms)}\n")
        handle.write(comment.strip() + "\n")
        for atom in atoms:
            pos = conf.GetAtomPosition(atom.GetIdx())
            handle.write(
                f"{atom.GetSymbol():<2s} "
                f"{pos.x:15.8f} {pos.y:15.8f} {pos.z:15.8f}\n"
            )


def build_parser():
    parser = argparse.ArgumentParser(
        description="Generate a 3D XYZ file from a SMILES string using RDKit."
    )
    parser.add_argument("smiles", help="SMILES string. Quote it on the terminal.")
    parser.add_argument(
        "output",
        nargs="?",
        default="struc.xyz",
        help="Output XYZ file. Default: struc.xyz",
    )
    parser.add_argument(
        "--name",
        default="generated from SMILES",
        help="Comment/name written on the second line of the XYZ file.",
    )
    parser.add_argument(
        "--forcefield",
        choices=["mmff", "uff", "none"],
        default="mmff",
        help="Initial cleanup force field. Default: mmff; falls back to uff if needed.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        help="Random seed for 3D embedding. Default: 1",
    )
    parser.add_argument(
        "--max-iters",
        type=int,
        default=500,
        help="Maximum force-field optimization iterations. Default: 500",
    )
    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    output = Path(args.output)
    mol = smiles_to_mol(args.smiles)
    mol = embed_and_optimize(mol, args.seed, args.forcefield, args.max_iters)

    comment = f"{args.name}; smiles={args.smiles}; forcefield={args.forcefield}; seed={args.seed}"
    write_xyz(mol, output, comment)
    print(f"Wrote {output}")
    print("Check the structure in a viewer before running xTB/CREST.")


if __name__ == "__main__":
    main()
