#!/usr/bin/env python3
"""Compare LAMMPS and GROMACS for a 347,550-atom PVA-GLU network.

The data file is not part of this repository. Download it from
https://github.com/askforarun/PVA-GLU-network-validation (commit f5da24b):
energy_equivalence/pilot_artifacts_n21_r2/data.same_gro_coordinates.gz

    LAMMPS_EXE=/path/to/lmp GMX_EXE=/path/to/gmx \\
        python3 tests/pva_glu_comparison.py data.same_gro_coordinates.gz

Set GMX_EXE to a double-precision build (gmx_d) to remove the summation error of
mixed precision, which dominates the energy differences for a system of this size.
"""

import gzip
import shutil
import sys
import tempfile
from pathlib import Path

import engine_validation as ev

LAMMPS_INPUT = """units real
atom_style full
boundary p p p
pair_style lj/cut/coul/long 10.0 10.0
pair_modify mix arithmetic tail no
special_bonds amber
bond_style harmonic
angle_style harmonic
dihedral_style fourier
read_data network.data
kspace_style pppm 1.0e-6
thermo 1
thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong
run 0
"""
MDP = ev.REPO_ROOT / "examples/upstream_lmp2gro/case2_silica_q4/silica_single_point.mdp"


def main():
    lammps, gmx = ev.find_engines()
    if len(sys.argv) != 2 or not (lammps and gmx):
        sys.exit(__doc__)
    ev.lammps2gmx.logger.setLevel("ERROR")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        with gzip.open(sys.argv[1], "rb") as source, open(root / "network.data", "wb") as target:
            shutil.copyfileobj(source, target)
        ev._edit_data(root / "network.data", 0.0, None, True)  # .gro precision
        (root / "in.pva").write_text(LAMMPS_INPUT)
        out = root / "gromacs"
        out.mkdir()
        ev.lammps2gmx.build_gromacs_itps_and_gro_from_lammps(
            infile=str(root / "network.data"),
            forcefield_outfile=str(out / "forcefield.itp"),
            itp_outfile=str(out / "molecule.itp"),
            topol_outfile=str(out / "topol.top"),
            gro_outfile=str(out / "system.gro"),
            defaults=ev.lammps2gmx.forcefield_profile_defaults("amber"),
            residue_block_sizes=(150, 31), residue_block_counts=(2100, 1050),
            residue_block_names=("PVA", "GLU"),
            lammps_input=str(root / "in.pva"), write_sorted_infile_copy=False,
        )
        reference, reference_forces = ev._run_lammps(lammps, root / "in.pva")
        converted, converted_forces = ev.run_gromacs(gmx, MDP, out)
    result = ev.Result(reference, converted, reference_forces, converted_forces)
    print("| Term | LAMMPS | GROMACS | Difference | Relative |")
    print("|------|-------:|--------:|-----------:|---------:|")
    for term in ev.COMPONENTS:
        a, b = reference[term], converted[term]
        relative = f"{100 * (b - a) / abs(a):+.4f}%" if a else "n/a"
        print(f"| {term} | {a:.2f} | {b:.2f} | {b - a:+.2f} | {relative} |")
    rms, error, largest = result.force_error()
    print(f"\nForces (kJ/mol/nm): LAMMPS RMS {rms:.4f}, RMS difference {error:.4f} "
          f"({100 * error / rms:.4f}%), largest component difference {largest:.4f}")


if __name__ == "__main__":
    main()
