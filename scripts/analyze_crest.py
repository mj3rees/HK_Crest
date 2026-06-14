#!/usr/bin/env python3
"""
Analyze CREST conformer ensembles.

-------------------------------------------------------------------------------
Make sure to set your conda env with the included environment.yml before using:

module load anaconda  # Necessary for executing conda commands
conda env create -f environment.yml  # Only necessary for first-time setup
conda activate crest-analysis  # Necessary every time you login to the cluster
-------------------------------------------------------------------------------

The script reads CREST multi-XYZ output files, usually crest_conformers.xyz
and optionally crest_rotamers.xyz, extracts conformer energies, calculates
relative energies and Boltzmann weights, and writes CSV summaries plus simple
plots.

Arguments:
--paths
One or more CREST run directories to analyze. Each directory should contain crest_conformers.xyz unless a different ensemble file is specified.

--ensemble FILENAME
Name of the CREST multi-XYZ ensemble file to read. Default is crest_conformers.xyz. Use crest_rotamers.xyz if you want to analyze the rotamer ensemble instead.

--recursive
Search below the supplied path or paths for matching ensemble files. Useful when analyzing many CREST runs stored in subdirectories.

--outdir DIRECTORY
Directory where analysis output files will be written. Default is crest_analysis.

--temperature K
Temperature in Kelvin used to calculate Boltzmann weights. Default is 298.15.

--energy-unit {auto,hartree,kcal}
Unit used for parsed energies. auto tries to infer the unit, hartree is appropriate for most CREST/xTB absolute energies, and kcal can be used if the file already contains kcal/mol energies.

--top N
Write the lowest-energy N conformers to a multi-XYZ file. Default is 10. Use --top 0 to disable this output.

--no-plots
Skip generation of PNG plots. This is useful on systems without matplotlib or when only CSV output is needed.

Examples
--------
python analyze_crest.py .
python analyze_crest.py run1 run2 --recursive
python analyze_crest.py . --ensemble crest_rotamers.xyz --top 20 --temperature 298.15
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

HARTREE_TO_KCAL = 627.5094740631
R_KCAL = 0.00198720425864083

FLOAT_RE = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?")


@dataclass
class XYZFrame:
    natoms: int
    comment: str
    atoms: List[str]
    energy: Optional[float] = None
    energy_source: str = "not_found"


@dataclass
class ConformerRecord:
    run: str
    run_dir: Path
    ensemble_file: Path
    local_index: int
    global_index: int
    natoms: int
    energy: Optional[float]
    energy_unit: str
    rel_kcal_mol: Optional[float]
    boltzmann_weight: Optional[float]
    comment: str


def parse_float_tokens(text: str) -> List[float]:
    vals = []
    for match in FLOAT_RE.findall(text.replace("D", "E").replace("d", "e")):
        try:
            vals.append(float(match))
        except ValueError:
            pass
    return vals


def parse_energy_from_comment(comment: str) -> Optional[float]:
    """Extract an energy from an XYZ comment line.

    CREST/xTB ensemble files commonly place the energy in the comment line.
    This routine first looks for explicit energy-like labels, then falls back
    to a conservative first-number heuristic.
    """
    patterns = [
        r"(?:^|\s)(?:energy|etot|total\s+energy|E)\s*[=:]\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?)",
        r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?)\s*(?:Eh|Hartree|a\.u\.)\b",
    ]
    for pat in patterns:
        m = re.search(pat, comment, flags=re.IGNORECASE)
        if m:
            return float(m.group(1).replace("D", "E").replace("d", "e"))

    vals = parse_float_tokens(comment)
    if not vals:
        return None

    # If there is a negative value, it is usually the absolute electronic
    # energy in Hartree. Prefer that over rank/index numbers.
    for v in vals:
        if v < 0:
            return v

    # Otherwise return the first value. This is useful for ensemble files that
    # store relative energies only.
    return vals[0]


def read_multi_xyz(path: Path) -> List[XYZFrame]:
    frames: List[XYZFrame] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        line_number = 0
        while True:
            line = handle.readline()
            line_number += 1
            if not line:
                break
            if not line.strip():
                continue
            try:
                natoms = int(line.strip().split()[0])
            except Exception as exc:
                raise ValueError(f"{path}: expected atom count near line {line_number}, got {line!r}") from exc

            comment = handle.readline()
            line_number += 1
            if not comment:
                raise ValueError(f"{path}: missing comment line after atom count near line {line_number}")
            comment = comment.rstrip("\n")

            atoms = []
            for _ in range(natoms):
                atom_line = handle.readline()
                line_number += 1
                if not atom_line:
                    raise ValueError(f"{path}: unexpected end of file while reading atoms")
                atoms.append(atom_line.rstrip("\n"))

            frames.append(
                XYZFrame(
                    natoms=natoms,
                    comment=comment,
                    atoms=atoms,
                    energy=parse_energy_from_comment(comment),
                    energy_source="xyz_comment",
                )
            )
    return frames


def read_crest_energies(path: Path, expected_count: Optional[int] = None) -> List[float]:
    """Read a CREST energy table if present.

    CREST energy files differ a bit between versions and workflows. This parser
    is intentionally permissive. It prefers negative values, which are normally
    absolute energies in Hartree. If there are no negative values, it keeps the
    last number on each data line, which is often a relative energy column.
    """
    energies = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            vals = parse_float_tokens(stripped)
            if not vals:
                continue
            negative_vals = [v for v in vals if v < 0]
            if negative_vals:
                energies.append(negative_vals[0])
            else:
                energies.append(vals[-1])
    if expected_count is not None and len(energies) > expected_count:
        energies = energies[:expected_count]
    return energies


def find_run_dirs(paths: Sequence[Path], ensemble_name: str, recursive: bool) -> List[Path]:
    run_dirs = []
    for p in paths:
        p = p.resolve()
        if p.is_file() and p.name == ensemble_name:
            run_dirs.append(p.parent)
        elif p.is_dir():
            if (p / ensemble_name).exists():
                run_dirs.append(p)
            if recursive:
                for match in p.rglob(ensemble_name):
                    run_dirs.append(match.parent)
    # Preserve order while removing duplicates.
    seen = set()
    unique = []
    for d in run_dirs:
        if d not in seen:
            unique.append(d)
            seen.add(d)
    return unique


def infer_unit(energies: List[float], requested: str) -> str:
    if requested != "auto":
        return requested
    if not energies:
        return "unknown"
    span = max(energies) - min(energies)
    # Absolute xTB energies in Hartree are normally negative, often with spans
    # much less than 1 Eh for conformers. Relative kcal/mol tables are commonly
    # non-negative and often span a few kcal/mol.
    if any(e < -1.0 for e in energies):
        return "hartree"
    if span <= 50.0 and all(e >= -1.0 for e in energies):
        return "kcal"
    return "hartree"


def relative_kcal(energies: List[Optional[float]], unit: str) -> List[Optional[float]]:
    valid = [e for e in energies if e is not None]
    if not valid:
        return [None for _ in energies]
    emin = min(valid)
    rel = []
    for e in energies:
        if e is None:
            rel.append(None)
        elif unit == "hartree":
            rel.append((e - emin) * HARTREE_TO_KCAL)
        elif unit == "kcal":
            rel.append(e - emin)
        else:
            rel.append(None)
    return rel


def boltzmann_weights(rel: List[Optional[float]], temperature: float) -> List[Optional[float]]:
    vals = []
    for x in rel:
        if x is None:
            vals.append(None)
        else:
            vals.append(math.exp(-x / (R_KCAL * temperature)))
    total = sum(v for v in vals if v is not None)
    if total <= 0:
        return vals
    return [None if v is None else v / total for v in vals]


def write_csv(path: Path, fieldnames: Sequence[str], rows: Iterable[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def write_top_xyz(path: Path, records: List[ConformerRecord], frames_by_key: dict, top: int) -> None:
    selected = [r for r in records if r.rel_kcal_mol is not None]
    selected.sort(key=lambda r: (r.rel_kcal_mol, r.global_index))
    selected = selected[:top]
    with path.open("w", encoding="utf-8") as handle:
        for r in selected:
            frame = frames_by_key[(str(r.run_dir), r.local_index)]
            handle.write(f"{frame.natoms}\n")
            handle.write(
                f"run={r.run} local_index={r.local_index} global_index={r.global_index} "
                f"energy={r.energy} unit={r.energy_unit} rel_kcal_mol={r.rel_kcal_mol:.6f}\n"
            )
            for atom_line in frame.atoms:
                handle.write(atom_line + "\n")


def make_plots(outdir: Path, records: List[ConformerRecord]) -> None:
    try:
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"WARNING: matplotlib is not available; skipping plots ({exc})", file=sys.stderr)
        return

    data = [r for r in records if r.rel_kcal_mol is not None]
    if not data:
        return
    data.sort(key=lambda r: (r.rel_kcal_mol, r.global_index))
    ranks = list(range(1, len(data) + 1))
    rel = [r.rel_kcal_mol for r in data]
    weights = [r.boltzmann_weight for r in data]

    plt.figure()
    plt.plot(ranks, rel, marker="o", linewidth=1)
    plt.xlabel("Conformer rank")
    plt.ylabel("Relative energy (kcal/mol)")
    plt.title("CREST conformer energy ranking")
    plt.tight_layout()
    plt.savefig(outdir / "crest_energy_ranking.png", dpi=200)
    plt.close()

    plt.figure()
    plt.bar(ranks, weights)
    plt.xlabel("Conformer rank")
    plt.ylabel("Boltzmann weight")
    plt.title("Boltzmann populations")
    plt.tight_layout()
    plt.savefig(outdir / "crest_boltzmann_weights.png", dpi=200)
    plt.close()


def analyze(args: argparse.Namespace) -> int:
    input_paths = [Path(p) for p in args.paths]
    run_dirs = find_run_dirs(input_paths, args.ensemble, args.recursive)
    if not run_dirs:
        print(f"ERROR: no {args.ensemble} files found in the supplied path(s).", file=sys.stderr)
        return 2

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    records: List[ConformerRecord] = []
    summary_rows = []
    frames_by_key = {}
    global_index = 0

    for run_dir in run_dirs:
        ensemble_path = run_dir / args.ensemble
        frames = read_multi_xyz(ensemble_path)
        frames_by_key.update({(str(run_dir), i): frame for i, frame in enumerate(frames, start=1)})

        # If energies were missing in comments, try crest.energies.
        missing = any(frame.energy is None for frame in frames)
        energy_table = run_dir / "crest.energies"
        if missing and energy_table.exists():
            table_energies = read_crest_energies(energy_table, expected_count=len(frames))
            for frame, e in zip(frames, table_energies):
                if frame.energy is None:
                    frame.energy = e
                    frame.energy_source = "crest.energies"

        energies = [frame.energy for frame in frames]
        valid_energies = [e for e in energies if e is not None]
        unit = infer_unit(valid_energies, args.energy_unit)
        rel = relative_kcal(energies, unit)
        weights = boltzmann_weights(rel, args.temperature)

        run_name = run_dir.name or str(run_dir)
        rotamer_count = None
        rotamer_file = run_dir / "crest_rotamers.xyz"
        if rotamer_file.exists():
            try:
                rotamer_count = len(read_multi_xyz(rotamer_file))
            except Exception:
                rotamer_count = None

        summary_rows.append({
            "run": run_name,
            "run_dir": str(run_dir),
            "ensemble_file": str(ensemble_path),
            "n_conformers": len(frames),
            "n_rotamers": "" if rotamer_count is None else rotamer_count,
            "energy_unit": unit,
            "lowest_energy": "" if not valid_energies else min(valid_energies),
            "highest_rel_kcal_mol": "" if not any(x is not None for x in rel) else max(x for x in rel if x is not None),
        })

        for i, frame in enumerate(frames, start=1):
            global_index += 1
            records.append(
                ConformerRecord(
                    run=run_name,
                    run_dir=run_dir,
                    ensemble_file=ensemble_path,
                    local_index=i,
                    global_index=global_index,
                    natoms=frame.natoms,
                    energy=frame.energy,
                    energy_unit=unit,
                    rel_kcal_mol=rel[i - 1],
                    boltzmann_weight=weights[i - 1],
                    comment=frame.comment,
                )
            )

    # Sort records by run then relative energy for output readability.
    records_for_csv = sorted(records, key=lambda r: (r.run, float("inf") if r.rel_kcal_mol is None else r.rel_kcal_mol, r.local_index))

    write_csv(
        outdir / "crest_analysis_summary.csv",
        ["run", "run_dir", "ensemble_file", "n_conformers", "n_rotamers", "energy_unit", "lowest_energy", "highest_rel_kcal_mol"],
        summary_rows,
    )

    write_csv(
        outdir / "crest_conformer_energies.csv",
        [
            "run", "run_dir", "ensemble_file", "local_index", "global_index", "natoms",
            "energy", "energy_unit", "relative_energy_kcal_mol", "boltzmann_weight", "comment",
        ],
        (
            {
                "run": r.run,
                "run_dir": str(r.run_dir),
                "ensemble_file": str(r.ensemble_file),
                "local_index": r.local_index,
                "global_index": r.global_index,
                "natoms": r.natoms,
                "energy": "" if r.energy is None else f"{r.energy:.12g}",
                "energy_unit": r.energy_unit,
                "relative_energy_kcal_mol": "" if r.rel_kcal_mol is None else f"{r.rel_kcal_mol:.6f}",
                "boltzmann_weight": "" if r.boltzmann_weight is None else f"{r.boltzmann_weight:.8f}",
                "comment": r.comment,
            }
            for r in records_for_csv
        ),
    )

    if args.top > 0:
        write_top_xyz(outdir / f"top_{args.top}_conformers.xyz", records, frames_by_key, args.top)

    if not args.no_plots:
        make_plots(outdir, records)

    print(f"Analyzed {len(run_dirs)} run(s), {len(records)} conformer(s).")
    print(f"Wrote: {outdir / 'crest_analysis_summary.csv'}")
    print(f"Wrote: {outdir / 'crest_conformer_energies.csv'}")
    if args.top > 0:
        print(f"Wrote: {outdir / f'top_{args.top}_conformers.xyz'}")
    if not args.no_plots:
        print(f"Wrote plots to: {outdir}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Analyze CREST conformer ensembles and summarize energies/populations."
    )
    parser.add_argument(
        "paths",
        nargs="+",
        help="CREST run directories or paths containing CREST run directories.",
    )
    parser.add_argument(
        "--ensemble",
        default="crest_conformers.xyz",
        help="Name of the multi-XYZ ensemble file to analyze. Default: crest_conformers.xyz",
    )
    parser.add_argument(
        "--recursive",
        action="store_true",
        help="Search recursively for ensemble files below the supplied path(s).",
    )
    parser.add_argument(
        "--outdir",
        default="crest_analysis",
        help="Output directory. Default: crest_analysis",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=298.15,
        help="Temperature in K for Boltzmann weights. Default: 298.15",
    )
    parser.add_argument(
        "--energy-unit",
        choices=["auto", "hartree", "kcal"],
        default="auto",
        help="Unit for parsed energies. Use hartree for xTB/CREST absolute energies. Default: auto",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=10,
        help="Write the top N conformers to an XYZ file. Use 0 to disable. Default: 10",
    )
    parser.add_argument(
        "--no-plots",
        action="store_true",
        help="Do not create PNG plots.",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return analyze(args)


if __name__ == "__main__":
    raise SystemExit(main())
