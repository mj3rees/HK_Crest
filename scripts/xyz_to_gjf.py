#!/usr/bin/env python3
"""
Convert XYZ or multi-XYZ files to Gaussian input files (.gjf) for GaussView.

Examples
--------
# Single XYZ to Gaussian input
python xyz_to_gjf.py struc.xyz --charge 0 --multiplicity 1

# Multi-XYZ from CREST to separate Gaussian input files
python xyz_to_gjf.py crest_conformers.xyz --charge 0 --multiplicity 1 --multi

# Put output files in a directory
python xyz_to_gjf.py crest_conformers.xyz --charge 1 --multiplicity 2 --multi --outdir gjf_files
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import List, Tuple


def read_xyz_frames(path: Path) -> List[Tuple[int, str, List[str]]]:
    frames = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        while True:
            line = handle.readline()
            if not line:
                break
            if not line.strip():
                continue
            try:
                natoms = int(line.strip().split()[0])
            except ValueError as exc:
                raise ValueError(f"Expected atom count line in {path}, got: {line!r}") from exc

            xyzment = handle.readline()
            if not xyzment:
                raise ValueError(f"Missing XYZ xyzment line after atom count in {path}")
            xyzment = xyzment.strip()

            atoms = []
            for _ in range(natoms):
                atom_line = handle.readline()
                if not atom_line:
                    raise ValueError(f"Unexpected end of file while reading {path}")
                parts = atom_line.split()
                if len(parts) < 4:
                    raise ValueError(f"Bad XYZ atom line: {atom_line!r}")
                element = parts[0]
                x, y, z = parts[1], parts[2], parts[3]
                atoms.append(f"{element:<2s} {float(x):16.8f} {float(y):16.8f} {float(z):16.8f}")

            frames.append((natoms, xyzment, atoms))
    return frames


def write_gjf(
    output: Path,
    atoms: List[str],
    title: str,
    charge: int,
    multiplicity: int,
    route: str,
    nproc: int | None,
    mem: str | None,
):
    with output.open("w", encoding="utf-8") as handle:
        if nproc is not None:
            handle.write(f"%nprocshared={nproc}\n")
        if mem is not None:
            handle.write(f"%mem={mem}\n")
        handle.write(f"# {route}\n\n")
        handle.write(f"{title}\n\n")
        handle.write(f"{charge} {multiplicity}\n")
        for atom in atoms:
            handle.write(atom + "\n")
        handle.write("\n")


def main():
    parser = argparse.ArgumentParser(description="Convert XYZ or CREST multi-XYZ files to Gaussian .xyz files.")
    parser.add_argument("xyz", help="Input XYZ or multi-XYZ file.")
    parser.add_argument("--charge", type=int, default=0, help="Gaussian charge. Default: 0")
    parser.add_argument("--multiplicity", type=int, default=1, help="Gaussian spin multiplicity. Default: 1")
    parser.add_argument("--multi", action="store_true", help="Treat input as multi-XYZ and write one .xyz per frame.")
    parser.add_argument("--outdir", default="g16_files", help="Output directory for --multi mode. Default: g16_files")
    parser.add_argument("--output", default=None, help="Output .xyz file for single-structure mode.")
    parser.add_argument("--route", default="HF/3-21G", help="Gaussian route line without leading #. Default: HF/3-21G")
    parser.add_argument("--nproc", type=int, default=4, help="Optional nprocshared value.")
    parser.add_argument("--mem", default=None, help="Optional Gaussian memory, e.g. 8GB.")
    args = parser.parse_args()

    xyz_path = Path(args.xyz)
    frames = read_xyz_frames(xyz_path)
    if not frames:
        raise SystemExit(f"No XYZ frames found in {xyz_path}")

    if args.multi:
        outdir = Path(args.outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        for i, (_, xyzment, atoms) in enumerate(frames, start=1):
            output = outdir / f"{xyz_path.stem}_{i:03d}.xyz"
            title = xyzment if xyzment else f"{xyz_path.stem} conformer {i}"
            write_gjf(output, atoms, title, args.charge, args.multiplicity, args.route, args.nproc, args.mem)
        print(f"Wrote {len(frames)} Gaussian input files to {outdir}")
    else:
        if len(frames) > 1:
            print("WARNING: input contains multiple XYZ frames; writing only the first. Use --multi to write all frames.")
        _, xyzment, atoms = frames[0]
        output = Path(args.output) if args.output else xyz_path.with_suffix(".xyz")
        title = xyzment if xyzment else xyz_path.stem
        write_gjf(output, atoms, title, args.charge, args.multiplicity, args.route, args.nproc, args.mem)
        print(f"Wrote {output}")


if __name__ == "__main__":
    main()
