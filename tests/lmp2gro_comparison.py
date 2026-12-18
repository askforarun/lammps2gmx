"""Compare lmp2gro topologies with LAMMPS on the MOF-5 and silica fixtures.

Download lmp2gro separately; results in the manuscript used commit
94629d679b343909da30e08a8193109f83d7af59.  It needs numpy, scipy and pandas, so a
different Python interpreter can be named for it:

    LAMMPS_EXE=/path/to/lmp python3 tests/lmp2gro_comparison.py /path/to/lmp2gro \\
        --python /path/to/python

``--halve-angles`` divides the Fourier-angle constants by two before the run, to
isolate their effect.  The silica conversion can take over 20 minutes.

lmp2gro writes coordinates to 0.01 Angstrom, so its topology is evaluated at the
coordinates written by lammps2gmx.  It writes no [ pairs ] section, so each fixture
is compared with LAMMPS both with the shipped 1-4 factor of one and with zero.
"""

import argparse
import logging
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import engine_validation as ev
import lammps_to_gro

# Case name -> index of the [ defaults ] line that lmp2gro documents for it.
DEFAULTS_LINE = {"mof5": 0, "mof5-distorted": 0, "silica": 1}


def run_lmp2gro(source, python, case, root, halve_angles):
    """Run lmp2gro on the prepared data file and return its output directory."""
    work = root / "lmp2gro"
    work.mkdir()
    for path in [*source.glob("*.py"), source / "element_data.csv"]:
        shutil.copy(path, work)
    shutil.copy(root / case.data, work / "in.data")
    ev._run([python, "lmp2gro.py", "in.data", "-r", case.residues[2], "--folder", "out"], work)
    out = work / "out"

    # Keep one [ defaults ] line, as the lmp2gro tutorials instruct.
    keep = DEFAULTS_LINE[case.name]
    lines, seen = (out / "topol.top").read_text().splitlines(), 0
    for i, line in enumerate(lines):
        if re.match(r"\s*1\s+3\s+yes", line):
            if seen != keep:
                lines[i] = ";" + line
            seen += 1
    if seen != 2:
        raise RuntimeError("unexpected [ defaults ] block in the lmp2gro topology")
    (out / "topol.top").write_text("\n".join(lines) + "\n")

    if halve_angles:
        section, lines = "", (out / "ffbonded.itp").read_text().splitlines()
        for i, line in enumerate(lines):
            fields = line.split()
            if line.strip().startswith("["):
                section = line
            elif "angletypes" in section and len(fields) == 6 and fields[3] == "2":
                lines[i] = " ".join(fields[:5] + [str(float(fields[5]) / 2)])
        (out / "ffbonded.itp").write_text("\n".join(lines) + "\n")
    return out


def compare(name, source, python, halve_angles, lammps, gmx):
    case = ev.CASES[name]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        ev.prepare_case(case, root, rounded=True)
        input_path = root / case.lammps_input
        shipped = input_path.read_text()
        print(f"Running lmp2gro on {name}...", file=sys.stderr, flush=True)
        out = run_lmp2gro(source, python, case, root, halve_angles)
        shutil.copy(ev.convert_case(case, root) / "system.gro", out / "reference.gro")
        energies, forces = ev.run_gromacs(gmx, root / case.mdp, out, "reference.gro")

        no_pairs = re.sub(r"(?m)^special_bonds.*$", "special_bonds lj/coul 0 0 0", shipped)
        variants = {"1-4 factor 1": shipped, "1-4 factor 0": no_pairs}
        if "mix arithmetic" in shipped:
            variants["1-4 factor 0, geometric mixing"] = no_pairs.replace(
                "mix arithmetic", "mix geometric")
        for label, script in variants.items():
            input_path.write_text(script)
            reference, reference_forces = ev._run_lammps(lammps, input_path)
            result = ev.Result(reference, energies, reference_forces, forces)
            rms, error, largest = result.force_error()
            print(f"### {name}, LAMMPS {label} (kJ/mol)\n")
            print("| Term | LAMMPS | lmp2gro | Difference |\n|---|---:|---:|---:|")
            for term, a in reference.items():
                print(f"| {term} | {a:.4f} | {energies[term]:.4f} | {energies[term] - a:+.4f} |")
            print(f"\nForces (kJ/mol/nm): LAMMPS RMS {rms:.4f}, RMS difference {error:.4f} "
                  f"({100 * error / rms:.2f}%), largest component difference {largest:.4f}\n",
                  flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path, help="lmp2gro source directory")
    parser.add_argument("--python", default=sys.executable, help="interpreter for lmp2gro")
    parser.add_argument("--halve-angles", action="store_true")
    parser.add_argument("--cases", nargs="+", choices=DEFAULTS_LINE, default=list(DEFAULTS_LINE))
    args = parser.parse_args()
    lammps, gmx = ev.find_engines()
    if not (lammps and gmx):
        sys.exit("LAMMPS (LAMMPS_EXE) and GROMACS (GMX_EXE) are required")
    lammps_to_gro.logger.setLevel(logging.ERROR)
    for name in args.cases:
        compare(name, args.source.resolve(), args.python, args.halve_angles, lammps, gmx)


if __name__ == "__main__":
    main()
