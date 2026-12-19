"""Run the repository's LAMMPS/GROMACS single-point comparisons.

Energies use the converter's normal output.  Forces are compared in a second run
whose LAMMPS coordinates are first rounded to 0.001 Angstrom, the precision of the
.gro file, so that both engines evaluate identical positions.

Every case uses the input files shipped in the repository, copied to a
temporary directory so that no generated files are left behind.

    LAMMPS_EXE=/path/to/lmp GMX_EXE=/path/to/gmx python3 tests/engine_validation.py

The GROMACS energy is also evaluated without coordinate rounding, which shows how
much of each difference comes from the .gro file.

``LAMMPS_EXE`` and ``GMX_EXE`` override the executables; otherwise ``lmp`` and
``gmx`` are looked up on PATH.  LAMMPS needs the MOLECULE, EXTRA-MOLECULE and
KSPACE packages.
"""

import math
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

import lammps2gmx  # noqa: E402

KCAL_TO_KJ = lammps2gmx.KCAL_TO_KJ
FORCE_TO_GROMACS = KCAL_TO_KJ * 10.0  # kcal/mol/Angstrom -> kJ/mol/nm
COMPONENTS = ("Bond", "Angle", "Dihedral", "Improper", "LJ", "Coulomb", "Potential")

LAMMPS_TERMS = {
    "E_bond": "Bond", "E_angle": "Angle", "E_dihed": "Dihedral", "E_impro": "Improper",
    "E_vdwl": "LJ", "E_coul": "Coulomb", "E_long": "Coulomb", "PotEng": "Potential",
}
GROMACS_TERMS = {
    "Bond": "Bond", "Angle": "Angle", "G96Angle": "Angle",
    "Proper Dih.": "Dihedral", "Ryckaert-Bell.": "Dihedral",
    "Improper Dih.": "Improper", "Per. Imp. Dih.": "Improper",
    "LJ-14": "LJ", "LJ (SR)": "LJ",
    "Coulomb-14": "Coulomb", "Coulomb (SR)": "Coulomb", "Coul. recip.": "Coulomb",
    "Potential": "Potential",
}


@dataclass(frozen=True)
class Case:
    name: str
    data: str
    lammps_input: str
    mdp: str
    profile: str
    residues: Tuple[int, int, str]  # size, count, name
    dihedral_funct: int = 1
    pairs_funct: int = 1
    pairs_fudge_qq: Optional[float] = None
    pairs_fudge_lj: Optional[float] = None
    special_bonds: Optional[str] = None  # override the LAMMPS setting
    distort: float = 0.0  # maximum random displacement per axis, Angstrom
    improper_all: Optional[int] = None  # override the LAMMPS improper "all" flag
    # Replacement coefficients: (section, LAMMPS style, rows without the type ID).
    # The rows are assigned to the types in turn.
    coeffs: tuple = ()
    # Round the LAMMPS coordinates for the energies too.  Otherwise a charged pair can
    # cross the plain cutoff in one engine only, which changes the Coulomb energy.
    rounded: bool = False


ETHANOL = dict(data="multi_ethanol_data.lammps", mdp="md.mdp", residues=(9, 10, "ETH"))
PROFILES = "examples/forcefield_profiles/"
MOF = "examples/upstream_lmp2gro/case1_mof5/"
SILICA = "examples/upstream_lmp2gro/case2_silica_q4/"
CELLULOSE = "examples/upstream_celluloseforge/glycam_ibeta_periodic/"

MOF5 = Case("mof5", MOF + "data.MOF_5_opt_2x2x2", MOF + "mof5_single_point.in",
            MOF + "mof5_single_point.mdp", "uff", (3392, 1, "MOF"))

# Arbitrary coefficients with mixed signs and phases.  The shipped files use only a
# few of these terms, so errors in the others would not show up.
OPLS_ROWS = ("1.3 -2.1 0.7 0.9", "-0.8 1.7 -1.9 -0.6", "2.2 0.4 1.1 -1.5")
CVFF_ROWS = ("8.5 1 2", "6.2 -1 2", "9.1 1 3", "7.4 -1 1")
FOURIER_ROWS = ("3 1.2 1 35.0 -0.9 2 180.0 1.6 3 -50.0", "2 -1.4 2 70.0 0.8 4 120.0")
CHARMM_ROWS = ("1.7 2 180 0.0", "-1.1 3 60 0.0", "0.9 1 -35 0.0")
HARMONIC_ROWS = ("1.5 1 2", "-0.7 -1 3", "2.1 1 1", "1.2 -1 4")
ETHANOL_AMBER = Case("ethanol-amber", lammps_input="example_lammps_input.lmp",
                     profile="amber", **ETHANOL)
BENZENE = Case("benzene-opls", "data.benzene", "in.benzene", "md.mdp", "opls",
               (12, 1, "BEN"), dihedral_funct=3)

CASES = {case.name: case for case in (
    ETHANOL_AMBER,
    Case("ethanol-uff", lammps_input=PROFILES + "uff_lammps.in", profile="uff", **ETHANOL),
    # cif2lammps writes these weights for charged UFF models.
    Case("ethanol-uff-no-coulomb14", lammps_input=PROFILES + "uff_lammps.in", profile="uff",
         pairs_funct=2, pairs_fudge_qq=0.0,
         special_bonds="lj 0.0 0.0 1.0 coul 0.0 0.0 0.0", **ETHANOL),
    Case("ethanol-amber-custom-pairs", lammps_input="example_lammps_input.lmp",
         profile="amber", pairs_funct=2, pairs_fudge_lj=0.25, pairs_fudge_qq=0.6,
         special_bonds="lj 0.0 0.0 0.25 coul 0.0 0.0 0.6", **ETHANOL),
    Case("ethanol-amber-zero-pairs", lammps_input="example_lammps_input.lmp",
         profile="amber", pairs_funct=2, pairs_fudge_lj=0.0, pairs_fudge_qq=0.0,
         special_bonds="lj 0.0 0.0 0.0 coul 0.0 0.0 0.0", **ETHANOL),
    Case("ethanol-uff-custom-pairs", lammps_input=PROFILES + "uff_lammps.in", profile="uff",
         pairs_funct=2, pairs_fudge_lj=0.25, pairs_fudge_qq=0.6,
         special_bonds="lj 0.0 0.0 0.25 coul 0.0 0.0 0.6", **ETHANOL),
    Case("ethanol-uff-zero-pairs", lammps_input=PROFILES + "uff_lammps.in", profile="uff",
         pairs_funct=2, pairs_fudge_lj=0.0, pairs_fudge_qq=0.0,
         special_bonds="lj 0.0 0.0 0.0 coul 0.0 0.0 0.0", **ETHANOL),
    Case("ethanol-interface", lammps_input=PROFILES + "interface_lammps.in",
         profile="interface", **ETHANOL),
    Case("ethanol-interface-cvff", lammps_input=PROFILES + "interface_cvff_lammps.in",
         profile="interface-cvff", **ETHANOL),
    Case("ethanol-oplsua", lammps_input=PROFILES + "oplsua_lammps.in",
         profile="oplsua", **ETHANOL),
    Case("ethanol-oplsua-pairs2", lammps_input=PROFILES + "oplsua_lammps.in",
         profile="oplsua", pairs_funct=2, **ETHANOL),
    BENZENE,
    replace(BENZENE, name="benzene-opls-cvff-terms", distort=0.15, rounded=True,
            coeffs=(("Dihedral Coeffs", "opls", OPLS_ROWS),
                    ("Improper Coeffs", "cvff", CVFF_ROWS))),
    replace(ETHANOL_AMBER, name="ethanol-fourier-terms", distort=0.15, rounded=True,
            coeffs=(("Dihedral Coeffs", "fourier", FOURIER_ROWS),)),
    replace(ETHANOL_AMBER, name="ethanol-charmm-terms", distort=0.15, rounded=True,
            coeffs=(("Dihedral Coeffs", "charmm", CHARMM_ROWS),)),
    replace(ETHANOL_AMBER, name="ethanol-harmonic-terms", distort=0.15, rounded=True,
            coeffs=(("Dihedral Coeffs", "harmonic", HARMONIC_ROWS),)),
    MOF5,
    replace(MOF5, name="mof5-distorted", distort=0.05),
    replace(MOF5, name="mof5-distorted-all0", distort=0.05, improper_all=0),
    Case("silica", SILICA + "replicated_Q4.data", SILICA + "silica_single_point.in",
         SILICA + "silica_single_point.mdp", "interface-cvff", (14112, 1, "SIL")),
    Case("cellulose", CELLULOSE + "system.data", CELLULOSE + "in.cellulose",
         CELLULOSE + "cellulose_single_point.mdp", "glycam", (2016, 1, "CEL")),
)}


@dataclass(frozen=True)
class Result:
    reference: dict  # LAMMPS energy terms, kJ/mol
    converted: dict  # GROMACS energy terms, kJ/mol
    reference_forces: list  # LAMMPS force components, kJ/mol/nm
    converted_forces: list  # GROMACS force components, kJ/mol/nm

    def force_error(self):
        """Return (RMS LAMMPS force, RMS difference, largest difference)."""
        pairs = list(zip(self.reference_forces, self.converted_forces))
        return (
            math.sqrt(sum(a * a for a, _ in pairs) / len(pairs)),
            math.sqrt(sum((a - b) ** 2 for a, b in pairs) / len(pairs)),
            max(abs(a - b) for a, b in pairs),
        )


def find_engines():
    """Return (lammps, gmx) executables, with None for any that is missing."""
    lammps = shutil.which(os.path.expanduser(os.environ.get("LAMMPS_EXE", "lmp")))
    gmx = shutil.which(os.path.expanduser(os.environ.get("GMX_EXE", "gmx")))
    return lammps, gmx


def _run(command, cwd, stdin=None):
    result = subprocess.run(
        [str(part) for part in command], cwd=cwd, input=stdin, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    )
    if result.returncode != 0:
        raise RuntimeError(f"{command[0]} failed:\n{(result.stdout + result.stderr)[-3000:]}")
    return result.stdout


def _edit_data(path, distort, improper_all, rounded):
    """Displace or round atoms and/or override the Fourier improper ``all`` flag."""
    rng = random.Random(1)
    section = None
    output = []
    for line in path.read_text().splitlines():
        fields = line.split("#", 1)[0].split()
        if fields and fields[0][0].isalpha():
            section = " ".join(fields)
        elif fields and section == "Atoms" and (distort or rounded):
            moved = [f"{float(v) + rng.uniform(-distort, distort):.{3 if rounded else 8}f}" for v in fields[4:7]]
            line = " ".join(fields[:4] + moved + fields[7:])
        elif fields and section == "Improper Coeffs" and improper_all is not None:
            line = " ".join(fields[:5] + [str(improper_all)])
        output.append(line)
    path.write_text("\n".join(output) + "\n")


def _collect(pairs, mapping, scale=1.0):
    energies = dict.fromkeys(COMPONENTS, 0.0)
    for name, value in pairs:
        if name in mapping:
            energies[mapping[name]] += float(value) * scale
    return energies


def _replace_coeffs(data_path, input_path, section, style, rows):
    """Give every type in ``section`` one of ``rows`` and select ``style`` in LAMMPS."""
    output, inside, count = [], False, 0
    for line in data_path.read_text().splitlines():
        fields = line.split("#", 1)[0].split()
        if fields and not fields[0].lstrip("+-").isdigit():
            inside = " ".join(fields) == section
            if inside:
                line = f"{section} # {style}"
        elif fields and inside:
            line = f"{fields[0]} {rows[count % len(rows)]}"
            count += 1
        output.append(line)
    if count < len(rows):
        raise RuntimeError(f"{data_path.name} has too few types to use every row")
    data_path.write_text("\n".join(output) + "\n")

    keyword = section.split()[0].lower() + "_style"
    script, changed = re.subn(rf"(?m)^{keyword}\s+\S+", f"{keyword} {style}",
                              input_path.read_text())
    if changed != 1:
        raise RuntimeError(f"{input_path.name} must contain exactly one {keyword}")
    input_path.write_text(script)


def _run_lammps(executable, input_path):
    """Return LAMMPS energies and forces in GROMACS units."""
    script = input_path.read_text()
    dump = "run 0\nwrite_dump all custom forces.dump id fx fy fz modify sort id format float %.10g"
    script, count = re.subn(r"^run 0$", dump, script, flags=re.MULTILINE)
    if count != 1:
        raise RuntimeError(f"{input_path.name} must contain exactly one 'run 0'")
    input_path.write_text(script)
    lines = _run([executable, "-in", input_path.name, "-log", "none"],
                 input_path.parent).splitlines()
    row = next(i for i, line in enumerate(lines) if "PotEng" in line.split())
    energies = _collect(zip(lines[row].split(), lines[row + 1].split()),
                        LAMMPS_TERMS, KCAL_TO_KJ)
    rows = (input_path.parent / "forces.dump").read_text().splitlines()[9:]
    forces = [float(v) * FORCE_TO_GROMACS for line in rows for v in line.split()[1:4]]
    return energies, forces


def run_gromacs(executable, mdp, cwd, coordinates="system.gro"):
    """Return GROMACS energies and forces for ``topol.top`` in ``cwd``."""
    # One CPU thread keeps results repeatable.  Mixed-precision GROMACS sums the
    # large, cancelling Coulomb terms of the silica case differently for each
    # thread count, which moves its total by about 0.01%.
    settings = [line for line in mdp.read_text().splitlines() if not line.startswith("nstfout")]
    (cwd / "sp.mdp").write_text("\n".join(settings + ["nstfout = 1"]) + "\n")
    _run([executable, "grompp", "-f", "sp.mdp", "-c", coordinates, "-p", "topol.top",
          "-o", "sp.tpr", "-maxwarn", "5"], cwd)
    _run([executable, "mdrun", "-s", "sp.tpr", "-deffnm", "sp", "-nsteps", "0",
          "-ntmpi", "1", "-ntomp", "1", "-nb", "cpu"], cwd)
    _run([executable, "energy", "-f", "sp.edr", "-o", "sp.xvg", "-dp"], cwd,
         stdin=" ".join(str(i) for i in range(1, 21)) + "\n\n")
    text = (cwd / "sp.xvg").read_text()
    names = re.findall(r'^@ s\d+ legend "(.*)"', text, re.MULTILINE)
    values = [line for line in text.splitlines() if line and line[0] not in "#@"][0].split()[1:]
    dump = _run([executable, "dump", "-f", "sp.trr"], cwd)
    forces = [float(v) for row in re.findall(r"^\s+f\[\s*\d+\]=\{(.*)\}", dump, re.MULTILINE)
              for v in row.split(",")]
    return _collect(zip(names, values), GROMACS_TERMS), forces


def prepare_case(case, root, rounded=False):
    """Copy the files of ``case`` below ``root`` and apply its data edits."""
    rounded = rounded or case.rounded
    for name in (case.data, case.lammps_input, case.mdp):
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(REPO_ROOT / name, root / name)
    if case.distort or rounded or case.improper_all is not None:
        _edit_data(root / case.data, case.distort, case.improper_all, rounded)
    if case.special_bonds is not None:
        path = root / case.lammps_input
        script, changed = re.subn(r"(?m)^special_bonds .*$",
                                  f"special_bonds {case.special_bonds}", path.read_text())
        if changed != 1:
            raise RuntimeError(f"{path.name} must contain exactly one special_bonds")
        path.write_text(script)
    for section, style, rows in case.coeffs:
        _replace_coeffs(root / case.data, root / case.lammps_input, section, style, rows)


def convert_case(case, root):
    """Convert the prepared data file and return the output directory."""
    out = root / "gromacs"
    out.mkdir()
    size, count, name = case.residues
    lammps2gmx.build_gromacs_itps_and_gro_from_lammps(
        infile=str(root / case.data),
        forcefield_outfile=str(out / "forcefield.itp"),
        itp_outfile=str(out / "molecule.itp"),
        topol_outfile=str(out / "topol.top"),
        gro_outfile=str(out / "system.gro"),
        defaults=lammps2gmx.forcefield_profile_defaults(case.profile),
        residue_block_sizes=(size,), residue_block_counts=(count,),
        residue_block_names=(name,),
        dihedral_funct=case.dihedral_funct, pairs_funct=case.pairs_funct,
        pairs_fudge_qq=case.pairs_fudge_qq,
        pairs_fudge_lj=case.pairs_fudge_lj,
        write_sorted_infile_copy=False,
    )
    return out


def _restore_coordinates(gro_path, data_path):
    """Rewrite the .gro positions with the full precision of the data file."""
    atoms = lammps2gmx.read_section(data_path.read_text().splitlines(True), "Atoms")
    rows = [line.split() for line in lammps2gmx.iter_data_lines(atoms)]
    positions = {int(row[0]): [float(v) / 10.0 for v in row[4:7]] for row in rows}
    lines = gro_path.read_text().splitlines()
    for atom_id in range(1, len(positions) + 1):
        # GROMACS takes the column width from the spacing of the decimal points.
        lines[atom_id + 1] = lines[atom_id + 1][:20] + "".join(
            f"{v:13.8f}" for v in positions[atom_id])
    gro_path.write_text("\n".join(lines) + "\n")


def run_case(case, lammps, gmx, rounded=False, unrounded=False):
    """Evaluate one case in both engines and return a ``Result``.

    ``rounded`` rounds the LAMMPS coordinates to the .gro precision.  ``unrounded``
    instead gives GROMACS the coordinates of the data file.
    """
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        prepare_case(case, root, rounded)
        reference, reference_forces = _run_lammps(lammps, root / case.lammps_input)
        out = convert_case(case, root)
        if unrounded:
            _restore_coordinates(out / "system.gro", root / case.data)
        converted, converted_forces = run_gromacs(gmx, root / case.mdp, out)
    if len(reference_forces) != len(converted_forces):
        raise RuntimeError("LAMMPS and GROMACS returned different numbers of forces")
    return Result(reference, converted, reference_forces, converted_forces)


def main():
    lammps, gmx = find_engines()
    if not (lammps and gmx):
        sys.exit("LAMMPS and GROMACS are both required; set LAMMPS_EXE and GMX_EXE.")
    lammps2gmx.logger.setLevel("ERROR")
    for name in sys.argv[1:] or CASES:
        result = run_case(CASES[name], lammps, gmx)
        print(f"\n### {name} (kJ/mol)\n")
        print("| Term | LAMMPS | GROMACS | Difference | Relative |")
        print("|------|-------:|--------:|-----------:|---------:|")
        for term in COMPONENTS:
            a, b = result.reference[term], result.converted[term]
            relative = f"{100 * (b - a) / abs(a):+.4f}%" if a else "n/a"
            print(f"| {term} | {a:.4f} | {b:.4f} | {b - a:+.4f} | {relative} |")
        if not CASES[name].rounded:
            exact = run_case(CASES[name], lammps, gmx, unrounded=True).converted["Potential"]
            print(f"\nGROMACS potential with unrounded coordinates: {exact:.4f}")
        rms, error, largest = run_case(CASES[name], lammps, gmx, rounded=True).force_error()
        print(f"\nForces (kJ/mol/nm): LAMMPS RMS {rms:.4f}, RMS difference {error:.4f} "
              f"({100 * error / rms:.4f}%), largest component difference {largest:.4f}")


if __name__ == "__main__":
    main()
