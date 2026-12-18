"""Compare read_lammps_input with LAMMPS itself on random scripts.

    LAMMPS_EXE=/path/to/lmp python3 tests/lammps_input_comparison.py --count 1000 --seed 4

Each script combines random special_bonds, pair_modify and pair_style commands, some of
them malformed.  The mixing rule and special_bonds weights that LAMMPS reports must equal
those read by the converter, and the converter must not accept a script that LAMMPS
rejects.  It may refuse valid scripts whose settings it does not support.
"""

import argparse
import collections
import logging
import random
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import engine_validation
import lammps_to_gro

HEAD = """units real
atom_style full
region b block 0 9 0 9 0 9
create_box 2 b bond/types 1 extra/bond/per/atom 1
create_atoms 1 single 1 1 1
mass * 1
pair_style lj/cut 9
"""
TAIL = "pair_coeff 1 1 1 1\npair_coeff 2 2 1 2\nwrite_restart r\nrun 0\n"
COMMANDS = (
    "special_bonds amber", 'special_bonds "amber"', "special_bonds dreiding",
    "special_bonds charmm", "special_bonds fene", "special_bonds lj 0 0 1",
    "special_bonds coul 0 0 .5 lj 0 0 0.125", "special_bonds lj/coul 0 0 '0.5'",
    "special_bonds lj 0 0 &\n 1.0 coul 0.0 0.0 0.8333 # x", "special_bonds amber lj 0 0 1",
    "special_bonds lj 0 0", "special_bonds amber dihedral no",
    "pair_modify mix arithmetic", "pair_modify mix geometric", "pair_modify mix sixthpower",
    "pair_modify tail no mix arith&\nmetic", "pair_modify shift yes", "pair_modify mix",
    "pair_modify mix foo", "pair_style lj/cut 9", "pair_style lj/cut 10",
    "pair_style lj/cut/coul/cut 9", "# special_bonds amber", 'print "special_bonds amber"',
    'print """\nspecial_bonds amber\n"""', "variable q equal 1",
)


def lammps_settings(executable, script, cwd):
    """Return (mix, lj, coul) as reported by LAMMPS, or None if it rejects the script."""
    (cwd / "in.full").write_text(script + TAIL)
    result = subprocess.run([executable, "-in", "in.full", "-log", "none"], cwd=cwd,
                            capture_output=True, text=True)
    if result.returncode != 0:
        return None
    info = subprocess.run([executable, "-restart2info", "r", "-log", "none"], cwd=cwd,
                          capture_output=True, text=True).stdout
    mix = re.search(r"mixed pair_coeff terms from (\w+) mixing", result.stdout).group(1)
    weights = [
        [float(v) for v in re.search(rf"Special bond factors {name} *= *(.*)", info).group(1).split()]
        for name in ("lj", "coul")
    ]
    return (mix, *weights)


def same(a, b):
    return a[0] == b[0] and all(
        abs(x - y) < 1e-4 for u, v in zip(a[1:], b[1:]) for x, y in zip(u, v))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--count", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=4)
    args = parser.parse_args()
    executable, _ = engine_validation.find_engines()
    if not executable:
        sys.exit("LAMMPS is required; set LAMMPS_EXE.")
    lammps_to_gro.logger.setLevel(logging.ERROR)
    rng = random.Random(args.seed)
    totals, failures = collections.Counter(), 0
    for _ in range(args.count):
        body = [rng.choice(COMMANDS) for _ in range(rng.randint(1, 5))]
        script = HEAD + "\n".join(body) + "\n"
        with tempfile.TemporaryDirectory() as tmp:
            cwd = Path(tmp).resolve()
            (cwd / "in.test").write_text(script)
            expected = lammps_settings(executable, script, cwd)
            try:
                found = lammps_to_gro.read_lammps_input(cwd / "in.test")
            except ValueError:
                totals["both reject" if expected is None else "valid but unsupported"] += 1
                continue
        found = (found["mix"], found["special_lj"], found["special_coul"])
        if expected is not None and same(expected, found):
            totals["same settings"] += 1
        else:
            failures += 1
            print(f"MISMATCH {body}\n  LAMMPS {expected}\n  converter {found}")
    for name, value in totals.items():
        print(f"{name}: {value}")
    print(f"mismatches: {failures}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
