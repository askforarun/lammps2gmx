# lammps2gmx

**lammps2gmx: convert LAMMPS data files to GROMACS format** - A Python tool for molecular dynamics simulation workflow integration. Transform LAMMPS data files with force field parameters into GROMACS topology (.itp/.top) and coordinate (.gro) files for seamless cross-platform MD simulations.

**Preprint draft:** [`preprint/lammps2gmx_preprint.tex`](https://github.com/askforarun/lammps2gmx/blob/main/preprint/lammps2gmx_preprint.tex)

**Title:** *lammps2gmx: A Validated Tool for Converting LAMMPS Force-Field Data into GROMACS Topologies and Coordinates*

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)

**Keywords:** molecular dynamics, LAMMPS, GROMACS, file conversion, force field, topology, coordinates, simulation, computational chemistry, MD workflow

Convert a LAMMPS data file (with force field parameters in the `* Coeffs` sections) into GROMACS topology (`.itp`/`.top`) and coordinate (`.gro`) files.

## Why lammps2gmx

- Writes bond-graph-derived 1-4 pairs with the selected scaling factors. In the tested `lmp2gro` commit `94629d6` (30 October 2026), no `[ pairs ]` section is written; these interactions supply about half of the MOF-5 total energy.
- `--lammps-input` checks units, styles, Lennard-Jones mixing, and 1-4 factors against the LAMMPS script.
- The validation workflow compares total and component energies, including Lennard-Jones and Coulomb terms, and Cartesian forces against LAMMPS.
- UFF impropers are within 2% on distorted MOF-5; the tested `lmp2gro` topology is 41% low for that case.
- The converter uses only the Python standard library and stops on labelled unsupported styles. See [Validation](#validation) and the documented [limitations](#limitations).

## 🚀 Quick Start

```bash
# Clone the repository
git clone https://github.com/askforarun/lammps2gmx.git
cd lammps2gmx

# Convert LAMMPS data to GROMACS format
# (Example: 10 ethanol residues × 9 atoms each)
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --lammps-input example_lammps_input.lmp \
  --forcefield-profile amber \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH

# Evaluate in GROMACS (md.mdp has nsteps = 0; raise it to run dynamics)
gmx grompp -f md.mdp -c system.gro -p topol.top -o md.tpr
gmx mdrun -v -deffnm md
```

`--lammps-input` is optional. It stops the conversion if the LAMMPS script does not match the
selected profile.

## Using with AI Agents and Scripts

Inspect a file first. This prints JSON and writes no files:

```bash
python lammps2gmx.py --infile multi_ethanol_data.lammps \
  --lammps-input example_lammps_input.lmp --inspect
```

The output says whether the file converts and why not, which exact profiles and mixing-rule
candidates match the LAMMPS script, any suggested 1-4 overrides, and which residue sizes and counts follow the molecule
IDs. It also reports warnings, including a missing or reset `special_bonds` command that
requires user confirmation. Add `--json` to a conversion to get its result or error as one
JSON object.

[AGENTS.md](https://github.com/askforarun/lammps2gmx/blob/main/AGENTS.md) gives an agent the
full procedure, including when to stop and ask. Without a LAMMPS script the profile cannot be
determined, so an agent should ask rather than guess. These options need version 0.3.0 or later.

---

## Table of Contents
- [Using with AI Agents and Scripts](#using-with-ai-agents-and-scripts)
- [What This Tool Does](#what-this-tool-does)
- [Force Field Mapping & Compatibility](#force-field-mapping--compatibility)
- [Related Converter Comparison](#related-converter-comparison)
- [Platform Compatibility](#platform-compatibility)
- [What You Need](#what-you-need)
- [Command Reference & Options](#command-reference--options)
  - [All CLI Options](#all-cli-options)
  - [Core Options](#core-options)
  - [Output Control](#output-control)
  - [Residue Assignment](#residue-assignment)
  - [What It Generates](#what-it-generates)
  - [Unit Conversions](#unit-conversions)
- [Requirements & Installation](#requirements--installation)
  - [System Requirements](#system-requirements)
  - [Installation](#installation)
- [How It Works](#how-it-works)
- [Tutorial](#tutorial)
  - [CLI with GROMACS Execution](#cli-with-gromacs-execution)
  - [Python API Usage](#python-api-usage)
- [Validation](#validation)
- [Preprint](#preprint)
- [Troubleshooting](#troubleshooting)
  - [Common Issues and Solutions](#common-issues-and-solutions)
  - [Exit Codes Reference](#exit-codes-reference)
- [Open Source](#open-source)
- [Citation](#citation)
- [License](#license)

---

## What This Tool Does
Run molecular dynamics simulations in GROMACS using systems prepared in LAMMPS.

**Typical workflow**
1) Prepare a LAMMPS data file (with force field parameters).  
2) Convert it to GROMACS format with this tool.  
3) Run simulation/analysis in GROMACS.

**Input → Output**
- LAMMPS data file → GROMACS topology and coordinate files.

**Generated files**
- `sorted_<input>` — sorted copy of LAMMPS data file (always generated)  
- `forcefield.itp` — `[defaults]`, `[atomtypes]` (LJ parameters)  
- `<molecule>.itp` — `[moleculetype]`, `[atoms]`, `[bonds]`, `[pairs]`, `[angles]`, `[dihedrals]`  
- `topol.top` — `#include`s + `[system]` + `[molecules]`  
- `system.gro` — coordinates + box vectors  

**Atom naming in outputs**
- Atom names written to `.itp` and `.gro` are generated from the detected element symbol and numbered uniquely within each residue: `C1`, `C2`, `O1`, `H1`, `H2`, ...
- Numbering restarts for each residue, so repeated residues keep the same atom-name pattern.
- Residue names themselves are not renamed.

## Preprint

The working manuscript is maintained in [`preprint/`](https://github.com/askforarun/lammps2gmx/tree/main/preprint). It explains
the validation-first design, the comparison with existing converters, and the
current limitations around complete force-field databases and molecule-ID-based
topology decomposition.
---

## What You Need

**Input file format**
- LAMMPS data file with force field parameters; assumes `atom_style full` (see data file format given below).  
- Recommended reading: <https://docs.lammps.org/atom_style.html>

**Required sections**
- Box dimensions (`xlo xhi`, `ylo yhi`, `zlo zhi`)
- `Masses`, `Atoms`, `Bonds`, `Angles`, `Dihedrals`, `Impropers` (if present)
- `* Coeffs` sections (`Pair`, `Bond`, `Angle`, `Dihedral`, `Improper`)
- Missing any required section aborts conversion (CLI exit code 4). `Bonds`, `Angles`, and
  `Dihedrals` must all have entries, so a system of only water cannot be converted.
- The net charge must be zero within 1e-6 e. Use `--charge-tolerance` if the charges in the
  data file are rounded or the system is charged.
- Atom IDs in `Atoms` must be contiguous and 1-based (`1..N`).

**Atoms section format**
```
atom-ID  molecule-ID  atom-type  charge  x  y  z
```

**Inputs that stop the conversion**
- A triclinic box with non-zero `xy xz yz` tilt.
- A header that names units other than `real`.
- A section label that names an unsupported style, such as `Angle Coeffs # cosine/squared`.
- `Pair Coeffs` or `Bond Coeffs` rows that do not have exactly three columns.
- Sections whose number of entries differs from the header, for example in a truncated file.
- Sections that cannot be converted, such as `PairIJ Coeffs` or class 2 cross terms.
- Fourier angles that do not match GROMACS function 2 within 1e-4 in `C0`, and CHARMM
  dihedrals with a non-zero weight. A smaller mismatch in `C0` shifts the energy by a
  constant and leaves forces unchanged; the converter warns if the total shift is at least
  0.01 kJ/mol.
- Unlabelled dihedral rows such as `1 1 3 180 0` that fit both `charmm` and `fourier`. Add a
  label, for example `Dihedral Coeffs # charmm`.

`Velocities` are not converted; the converter prints a warning.

LAMMPS `write_data` adds these section labels. If a section has no label, the converter
prints a warning with the style it assumes. Use `--lammps-input` to check the styles and the
profile against the LAMMPS input script, or check them yourself.

**Example LAMMPS data file**
```
# LAMMPS data file for crosslinked polymer network
12.0 48.0 xlo xhi
12.0 48.0 ylo yhi
12.0 48.0 zlo zhi

Masses
1 12.0107
2 1.00794
3 15.9994

Atoms
1 1 1 -0.120 15.234 22.456 18.123
2 1 2  0.060 15.345 22.567 18.234
...

Bonds
1 1 1 2
2 1 2 3
...

Bond Coeffs
1 340.0 1.529
...

Pair Coeffs
1 0.0628 3.981
...
```

---

## Force Field Mapping & Compatibility

### Supported LAMMPS Force Field Styles
```bash
pair_style      lj/cut/coul/cut 9 9   # or lj/cut/coul/long 9 9 (any cutoff value)
bond_style      harmonic
angle_style      harmonic
angle_style      fourier      # UFF4MOF-style K C0 C1 C2 angles
dihedral_style  fourier     # periodic dihedrals
dihedral_style  opls        # OPLS dihedrals 
dihedral_style  harmonic    # UFF4MOF-style K d n dihedrals
dihedral_style  charmm      # GLYCAM/CHARMM-style K n d weight dihedrals
improper_style  cvff        # CVFF impropers 
improper_style  fourier      # UFF4MOF-style K C0 C1 C2 all impropers
```

### LAMMPS to GROMACS Mapping
Suggested reading: https://manual.gromacs.org/documentation/current/reference-manual/topologies/topology-file-formats.html
| LAMMPS Style | GROMACS Function | Description | Default |
|--------------|------------------|-------------|---------|
| `pair_style lj/cut/coul/cut` | `nb-func 1` | Lennard-Jones + Coulomb cutoff | Yes |
| `bond_style harmonic` | `bond-funct 1` | Harmonic bonds: E = k(r - r₀)² | Yes |
| `angle_style harmonic` | `angle-funct 1` | Harmonic angles: E = k(θ - θ₀)² | Yes |
| `angle_style fourier` | exact `angle-funct 2` when representable | Fourier angles mapped analytically when `C0 = C2 + C1^2/(8 C2)` within 1e-4; otherwise conversion stops | Yes |
| `dihedral_style fourier` | `dihedral-funct 1` | Fourier dihedrals | Yes |
| `dihedral_style opls` | `dihedral-funct 3` | OPLS dihedrals converted to Ryckaert-Bellemans form | No |
| `dihedral_style charmm` | `dihedral-funct 1` | CHARMM periodic dihedrals (`K n d weight`) | Yes, weight 0 only |
| `improper_style cvff` | `improper-funct 4` | CVFF impropers mapped to periodic improper form (`phi_s`, `k`, `n`) | Yes |
| `improper_style fourier` | function 2, set automatically | UFF form `C0=1, C1=-1, C2=0` uses a small-angle harmonic constant (`2.25 K`) and writes three cyclically permuted impropers, or one when the LAMMPS `all` flag is 0; other forms stop | Yes |


### Combination Rules & 1-4 Scaling
Choose a compatibility profile with `--forcefield-profile`. It is required: a LAMMPS
data file does not store the mixing rule or 1-4 scaling, so pick the profile that
matches `pair_modify mix` and `special_bonds` in your LAMMPS input script:

| Preset | `comb-rule` | `fudgeLJ` | `fudgeQQ` | Typical match |
|--------|-------------|-----------|-----------|---------------|
| `amber` | `2` | `0.5` | `0.8333333` | LAMMPS `pair_modify mix arithmetic` + `special_bonds amber` (5/6 for Coulomb; 0.8333 is also accepted) |
| `glycam` | `2` | `1.0` | `1.0` | GLYCAM unscaled 1-4 interactions |
| `opls` | `3` | `0.5` | `0.5` | LAMMPS geometric mixing + `special_bonds ... coul 0.5` |
| `oplsua` | `3` | `0.125` | `0.5` | OPLS-UA peptide convention (Tinker `oplsua.prm`): geometric mixing + `special_bonds lj 0 0 0.125 coul 0 0 0.5` |
| `uff` | `3` | `1.0` | `1.0` | UFF-style nonbonded scaling profile |
| `interface` | `2` | `1.0` | `1.0` | CHARMM-INTERFACE convention: arithmetic mixing and full 1-4 interactions |
| `interface-cvff` | `3` | `1.0` | `1.0` | CVFF-INTERFACE silica fixture: geometric mixing and full 1-4 interactions |

The INTERFACE-FF distinctions follow the v1.5 release files
`cvff_interface_v1_5.frc` and `charmm27_interface_v1_5.prm`; those files are
not bundled with this project. The CVFF file specifies geometric mixing; its
1-4 setting is not documented. Full 1-4 interactions are used as a
CVFF/Discover-compatible convention and checked against the silica force
comparison. The silica validation deliberately follows the CVFF
source file's geometric rule, not the arithmetic `pair_modify mix arithmetic`
line in the upstream `in.replicate` script, which only replicates the cell.

`uff` and `interface-cvff` currently write identical GROMACS `[ defaults ]` values.
Either profile therefore gives the same topology for those settings; the names record
the origin of the parameters.

Add `--lammps-input in.lammps` to check the choice. The conversion then stops if the
mixing rule, 1-4 factors, units or styles in the script do not match, and names the profile
that does. It also uses the script's styles for unlabelled sections. It stops if
it cannot determine the settings, for example when `special_bonds` uses a variable or changes
between runs. A script with plain `lj/cut` is refused if the atoms are charged, because
LAMMPS then ignores the charges. Included files are looked up from the directory of the script,
then the current directory. Coefficients set in the script are not read; they produce a warning.

The converter writes every graph-derived 1-4 interaction explicitly in the
GROMACS `[ pairs ]` section with function 1 (`LJ-14`). The profile's
`fudgeLJ` and `fudgeQQ` values then apply the selected LAMMPS `special_bonds`
1-4 scaling to those pairs. For example, `oplsua` uses explicit 1-4 pairs with
`fudgeLJ = 0.125` and `fudgeQQ = 0.5`, while `uff` uses full 1-4 interactions.

GROMACS also supports per-pair parameters: `[ pairs ]` function 2 accepts a
per-pair Coulomb scaling factor and explicit pair parameters, while
`[ pairs_nb ]` replaces the normal nonbonded interaction using unscaled
parameters. The latter is primarily intended for free-energy topologies and
must be accompanied by exclusions for the listed pairs. With
`--pairs-funct 2`, the converter writes explicit pair sigma/epsilon values and
uses the profile factors unless they are overridden. `--pairs-fudge-lj` and
`--pairs-fudge-qq` replace those factors for all
explicit pairs; both require `--pairs-funct 2` and accept finite values from 0 through 1.
Explicit `[ pairs ]` records are still written when either factor is zero, so the
choice remains visible. The current CLI does not accept a per-pair scale map, so mixed
AMBER/GLYCAM scaling is not yet supported by this mode. `[ pairs_nb ]` is not
emitted. LAMMPS `special_bonds` values for 1-2 and 1-3 interactions remain
exclusions in the generated topology.

| 1-4 rule | Supported |
|----------|-----------|
| Standard AMBER, GLYCAM, OPLS, OPLS-UA, UFF or INTERFACE-FF rule | Yes, by profile |
| Any other single pair of factors from 0 to 1, including 0 and 0 | Yes, with `--pairs-funct 2`, `--pairs-fudge-lj` and `--pairs-fudge-qq` |
| Different factors within one system, such as AMBER with GLYCAM | No |
| CHARMM dihedrals with a nonzero 1-4 weight | No; the conversion stops |

GLYCAM is intentionally separate from the general AMBER profile: its
parameterization uses unscaled 1-4 Lennard-Jones and Coulomb interactions
(`fudgeLJ = 1.0`, `fudgeQQ = 1.0`). A mixed AMBER-plus-GLYCAM system needs
different scaling for different parts of the topology; one global `[ defaults ]`
line cannot express that. This converter cannot write a mixed per-pair scale map,
so the topology must be edited and validated separately.

Notes:
- `amber`, `glycam`, and `interface` use arithmetic LJ mixing (`comb-rule 2`): `σ_ij = (σ_i + σ_j)/2`, `ε_ij = sqrt(ε_i * ε_j)`.
- `opls`, `oplsua`, `uff`, and `interface-cvff` use geometric LJ mixing (`comb-rule 3`): `σ_ij = sqrt(σ_i * σ_j)`, `ε_ij = sqrt(ε_i * ε_j)`.
- `fudgeLJ` is `0.5` for `amber` and `opls`, `0.125` for `oplsua`, and `1.0` for `glycam`, `uff`, `interface`, and `interface-cvff`.
- `uff` keeps full 1-4 Lennard-Jones and Coulomb interactions. The Lennard-Jones factor matches `cif2lammps`, which generated the MOF-5 file. For charged models, however, `cif2lammps` writes `special_bonds lj 0.0 0.0 1.0 coul 0.0 0.0 0.0`. Convert those with `--forcefield-profile uff --pairs-funct 2 --pairs-fudge-qq 0`.
- `interface-cvff` is used for the INTERFACE-FF CVFF silica fixture. Its CVFF source file specifies geometric mixing. [Discover forcefield documentation](https://www.uoxray.uoregon.edu/local/manuals/biosym/discovery/Btcl/Commands/forcefield.html) describes 1-4 scaling as an AMBER-specific control, while the CVFF source does not document a `special_bonds` setting. Full 1-4 interactions are therefore used as the CVFF/Discover-compatible convention and checked against the RMS force on the structure (24.6 kJ/mol/nm with them versus 508 kJ/mol/nm without them).
- `oplsua` used `fudgeLJ = 0.5` in earlier versions. If your united-atom model scales both 1-4 terms by 0.5, use the `opls` profile.
- `interface` matches the arithmetic-mixing CHARMM-INTERFACE convention. Users should check the mixing rule of the selected INTERFACE-FF variant before use.
- `uff`, `interface`, and `interface-cvff` select GROMACS `[ defaults ]` settings only. They do not provide bundled parameter tables; masses, pair coefficients, and bonded coefficients must still come from the LAMMPS data file.
- The older `--comb-rule amber|opls` option remains supported as a compatibility alias, but it cannot be combined with `--forcefield-profile`. `opls` now uses geometric mixing (`comb-rule 3`); earlier versions wrote `comb-rule 2`.

---

## Platform Compatibility
Tested on macOS with Python 3.13. The converter uses only the Python standard library, but other platforms and Python versions have not been tested.

## Limitations

The converter supports orthogonal boxes and `real` units, and UFF improper conversion uses a small-angle approximation. Profiles define mixing and 1-4 conventions; they are not bundled force-field parameter databases. See the [Validation](#validation) section for measured energy and force comparisons.

## Related Converter Comparison

The comparison below distinguishes conversion direction, force-field handling,
and whether a project supplies a parameter database. A converter that accepts a
force field is not necessarily distributing or assigning a complete force-field
database; in many cases it translates parameters already present in the input.

| Converter | Conversion scope | Force-field coverage reported by project | Functional-form treatment | Parameter database bundled? |
|-----------|------------------|--------------------------------------------|----------------------------|-----------------------------|
| InterMol | Multi-engine: GROMACS, LAMMPS, Desmond, AMBER, CHARMM | General engine-format interoperability; AMBER conversions can use GROMACS/ParmEd pathways | Engine-specific mappings and conversion checks; broad framework rather than a materials-specific LAMMPS-to-GROMACS workflow | No general UFF, INTERFACE-FF, GLYCAM, or OPLS-UA database claimed |
| GRO2LAM | GROMACS to LAMMPS | Common GROMACS topology/force-field inputs; demonstrated for nanotube, iron-oxide, and solvated-protein systems | Translates GROMACS functional forms into LAMMPS inputs through a GUI-centered workflow | No; it consumes GROMACS parameters |
| `lmp2gro` | LAMMPS to GROMACS, especially periodic systems | UFF MOF-5 and CVFF-INTERFACE silica are demonstrated; other styles depend on input coefficients and supported mappings | Supports direct mappings and fitted forms, including Fourier-angle fitting to a GROMACS-compatible form | No; it consumes the LAMMPS data-file coefficients |
| `lammps2gmx` | LAMMPS to GROMACS, including molecular, materials, and periodic fixtures | Explicit profiles for AMBER, GLYCAM, OPLS, OPLS-UA, UFF, and INTERFACE-FF; coefficients remain sourced from LAMMPS data | Direct mappings for supported styles; exact Fourier-angle mapping where representable and a small-angle harmonic mapping for UFF impropers | No complete bundled parameter databases; profile defaults define mixing/scaling only |

The distinctive scope of `lammps2gmx` is therefore validation and explicit
provenance rather than claiming the largest force-field database. It is
CLI/API-first rather than GUI-first: batch conversion, cluster execution,
deterministic logs, declarative inputs, and machine-readable validation can be
automated without a display or interactive state. A graphical front end could
be layered over the same API later, but it should not be required for the
primary workflow. It fails on
ambiguous mass inference, records external fixture provenance, supports
residue-local atom naming, provides an energy-validation API, and compares
converted systems against LAMMPS and GROMACS single-point energies. Exact
Fourier angle mapping is used for the UFF4MOF coefficient identity; the
UFF Fourier improper mapping is a small-angle harmonic approximation.

### InterMol Comparative Run

InterMol commit `7125764d42f6e6c589dc2d1df71e3e812b3a7b27` was tested under
Python 3.13.7 with NumPy 2.5.5, ParmEd 4.3.1, and `six` 1.17.0. The results
apply to that commit and these inputs:

| Fixture | Observed InterMol result |
|---------|--------------------------|
| GLYCAM cellulose | Converted; GROMACS bond energy is 6633.8 kJ/mol, half the LAMMPS value (13267.6) |
| UFF ethanol | `KeyError: 'fourier'` while reading dihedral coefficients |
| INTERFACE-FF ethanol | `KeyError: 'fourier'` while reading dihedral coefficients |
| OPLS-UA ethanol | `KeyError: 'fourier'` while reading dihedral coefficients |
| UFF MOF-5 | `KeyError: 'fourier'` while reading angle coefficients |
| CVFF-INTERFACE silica | `KeyError: 'harmonic'` while reading dihedral coefficients |
| OPLS benzene | `IndexError: list index out of range` while reading dihedral coefficients |

The other cellulose energy terms match LAMMPS. The written bond constants equal
`K` after unit conversion, but GROMACS needs `2K` because its harmonic bond
includes a factor of 1/2. InterMol reads the LAMMPS input script, so it can obtain
the mixing rule and `special_bonds` directly; `lammps2gmx` needs a profile for this.

### lmp2gro Comparative Run

lmp2gro commit `94629d679b343909da30e08a8193109f83d7af59` was run on the MOF-5 and
silica fixtures, and its topologies were evaluated at the same coordinates as
`lammps2gmx`. It writes no `[ pairs ]` section, so 1-4 interactions are omitted.
For the CVFF-INTERFACE silica fixture, the geometric-mixing comparison gives a
2046% RMS force difference with LAMMPS factor 1 and 0.02% with factor 0. The
published lmp2gro paper and supporting information validate bonded energy components
over trajectories with `mdrun -rerun`; they do not report force, LJ, or Coulomb
comparisons or discuss 1-4 interactions.

| Fixture | lmp2gro result with 1-4 interactions also omitted in LAMMPS |
|---------|-------------------------------------------------------------|
| Silica | RMS force difference 0.02% (geometric mixing) |
| MOF-5 | Bond, dihedral, and LJ energies match; angle energy is 18745.4 kJ/mol against 9372.6 in LAMMPS |

The MOF-5 Fourier-angle constants are twice the required value in the tested
public code since commit `98f9e02` (15 June 2026); the published constants are
not doubled. Halving the doubled constants reduces the RMS force difference from
83.7% to 0.13%. The supporting information's Figure S8 already shows improper
energies about 40% below LAMMPS; the distorted-structure result is 41% low.
Reproduce these results with
a separate lmp2gro checkout (it needs numpy, scipy, and pandas; silica can take over
20 minutes):

```bash
LAMMPS_EXE=/path/to/lmp GMX_EXE=/path/to/gmx python3 tests/lmp2gro_comparison.py /path/to/lmp2gro \
  --python /path/to/python
```

---

## Command Reference & Options

### All CLI Options
```bash
python lammps2gmx.py --help
```

### Core Options
| Option | Description | Default |
|--------|-------------|---------|
| `--infile` | Input LAMMPS data file | Required |
| `--molecule` | Molecule name for `.itp` | `MOL` |
| `--system` | System name for topology | `SYSTEM` |
| `--forcefield-profile` | Nonbonded profile: `amber`, `glycam`, `opls`, `oplsua`, `uff`, `interface`, or `interface-cvff` | Required (or `--comb-rule`) |
| `--lammps-input` | LAMMPS input script of the source simulation; the conversion stops if it does not match the selected options | Not set |
| `--comb-rule` | Deprecated compatibility alias for the `amber` or `opls` profile | Not set |
| `--gro-out` | Output coordinate file | `system.gro` |
| `--forcefield-out` | Output forcefield file | `forcefield.itp` |
| `--itp-out` | Output molecule topology | `<molecule>.itp` |
| `--topol-out` | Output topology file | `topol.top` |
| `--charge-tolerance` | Largest accepted net charge (e) | `1e-6` |
| `--pairs-funct` | GROMACS 1-4 pair function: 1=global scaling, 2=explicit per-pair parameters | `1` |
| `--pairs-fudge-lj` | LJ factor for explicit function-2 pairs; requires `--pairs-funct 2`, range 0 to 1 | Profile `fudgeLJ` |
| `--pairs-fudge-qq` | Coulomb factor for explicit function-2 pairs; requires `--pairs-funct 2`, range 0 to 1 | Profile `fudgeQQ` |

### Output Control
| Option | Description | Default |
|--------|-------------|---------|
| `--quiet` | Suppress info messages | `False` |
| `--json` | Print the result or error as one JSON object on stdout | `False` |
| `--inspect` | Describe the data file as JSON, including whether it converts; needs only `--infile` and writes no files | `False` |

Scripts and AI agents should start with `--inspect`; see [AGENTS.md](https://github.com/askforarun/lammps2gmx/blob/main/AGENTS.md).

### Residue Assignment (Required)
| Option | Description | Example |
|--------|-------------|---------|
| `--residue-sizes` | Number of atoms in each residue | `73 73 31` |
| `--residue-names` | Residue names for blocks | `RES1 RES2 RES3` |
| `--residue-counts` | Repeat count for each size/name block | `1 2 5` |
| `--repeat` | Repeat the full residue block pattern; requires an exact multiple of the pattern size | Flag (no value) |

**Residue Assignment Modes**
- **Non-repeat mode (default)**: Expanded residue blocks are consumed once; `sum(size_i * count_i)` must equal `n_atoms`
- **Repeat mode (`--repeat`)**: Pattern repeats only in full cycles; `n_atoms` must be an exact multiple of the full pattern size

Each value in `--residue-sizes` is the atom count for one residue instance. It is not the total atom count across all residues of that type.

**Examples**
- `--residue-sizes 73 73 31 --residue-counts 1 1 1 --residue-names ASP BEN ETH` → Atoms 1-73 → ASP, 74-146 → BEN, 147-177 → ETH (non-repeat)
- `--residue-sizes 21 12 9 --residue-counts 1 2 5 --residue-names ASP BEN ETH` → 1 ASP residue, 2 BEN residues, 5 ETH residues (non-repeat)
- `--residue-sizes 50 --residue-counts 1 --residue-names MON --repeat` → Pattern (50 atoms per MON residue) repeats for all atoms when `n_atoms` is a multiple of 50

### What It Generates
- `sorted_<input>` — sorted copy of LAMMPS data file (always generated)
- `forcefield.itp` — `[defaults]`, `[atomtypes]` (LJ parameters)
- `<molecule>.itp` — `[moleculetype]`, `[atoms]`, `[bonds]`, `[pairs]`, `[angles]`, `[dihedrals]`
- `topol.top` — `#include`s + `[system]` + `[molecules]`
- `system.gro` — coordinates + box vectors

### Unit Conversions
Lengths and energies are converted from LAMMPS (real units) to GROMACS SI-based units:
- **Length**: Å → nm (× 0.1)
- **Energy**: kcal/mol → kJ/mol (× 4.184)
- **Bond force constant**: kcal/mol/Å² → kJ/mol/nm² (× 4.184 × 100 × 2)
- **Angle force constant**: kcal/mol/rad² → kJ/mol/rad² (× 4.184 × 2)

---

## Requirements & Installation

### System Requirements
- Python 3.8+
- Optional: `networkx` (for `--pairs-method networkx`)
- Optional: GROMACS (running converted files) and LAMMPS (creating inputs)

### Installation
Install the published package with pip:
```bash
python -m pip install lammps2gmx
lammps2gmx --help
```

For development from a checkout:
```bash
git clone <repository-url>
cd lammps2gmx
python -m pip install -e ".[networkx]"
lammps2gmx --help
```

Since version 0.3.0 the command and the Python module are both called `lammps2gmx`. The older
names `lammps-to-gro` and `lammps_to_gro` were removed; change `import lammps_to_gro` to
`import lammps2gmx`.

The optional `networkx` extra enables `--pairs-method networkx`; the default BFS
implementation has no runtime dependencies beyond Python.

To run the script directly without installation:
```bash
python lammps2gmx.py --help
```

---

## How It Works

1) **File Reading & Validation** — parse header box dimensions; validate section formats (Masses, Atoms, etc.); check coefficient consistency and atom type coverage; ensure every interaction type has corresponding parameters; creates `sorted_<input>` copy with key sections sorted by numeric IDs (always generated). Section parsing is header-based (so internal blank lines do not truncate sections), and comment lines (`# ...`) are ignored during data parsing.

2) **Data Parsing** — parse masses (type ID → mass), atoms (ID, mol ID, type, charge, coordinates), and all bonded interactions; convert units (Å→nm, kcal/mol→kJ/mol); validate total charge neutrality; scale force constants appropriately. Atom IDs are validated as contiguous and 1-based (`1..N`) before topology generation. Atom names for `.itp` and `.gro` are built from the detected element symbol (e.g., `C`, `H`, `O`, `N`, `CL`) and then numbered uniquely within each residue in encounter order: `C1`, `C2`, `O1`, `H1`, `H2`, ... . Numbering restarts for each residue, so repeated residues keep the same atom-name pattern while residue names remain unchanged. If element/type mapping is missing, the atom-name prefix falls back to the first character of the residue name, or `X` if unavailable. Names are kept within the GRO 5-character atom-name field.

3) **Residue Assignment** — assign atoms to residues using block-based patterns from required `--residue-sizes`, `--residue-counts`, and `--residue-names`; generate residue numbers and local atom indices; validate residue sizes/names/counts arrays match in length; ensure total residue atoms equals system atoms (non-repeat mode) or that repeat mode uses a whole number of full pattern cycles. Each `residue-size` value is the number of atoms in one residue, not a combined total for all residues of that name.  
   *Example*: `--residue-sizes 73 73 31 --residue-counts 1 1 1 --residue-names ASP BEN ETH` → Atoms 1-73 → ASP, 74-146 → BEN, 147-177 → ETH (non-repeat).  
   *Example with counts*: `--residue-sizes 21 12 9 --residue-counts 1 2 5 --residue-names ASP BEN ETH` → 1 ASP residue, 2 BEN residues, 5 ETH residues.  
   *Example with repeat*: `--residue-sizes 50 --residue-counts 1 --residue-names MON --repeat` → Pattern (50 atoms per MON residue) repeats for all atoms when the system size is a multiple of 50.  

4) **Force Field Conversion** — convert LAMMPS coefficients to GROMACS format; map atom types to GROMACS atomtype names; validate all atoms reference defined atom types; detect orphaned coefficient sections; warn about unused atom type definitions.

5) **1–4 Pair Generation** — generate 1-4 pairs using BFS (default) or NetworkX algorithms; identify atoms separated by exactly 3 bonds; validate all bond/angle/dihedral/improper references exist in atoms; check correct column counts for each bonded section.

6) **Output Generation** — write `forcefield.itp` with `[defaults]` and `[atomtypes]`; write `<molecule>.itp` with `[moleculetype]`, `[atoms]`, `[bonds]`, `[pairs]`, `[angles]`, `[dihedrals]`; write `topol.top` with include statements and system info; write `system.gro` with coordinates and box vectors.



---

## Tutorial

This tutorial demonstrates converting three LAMMPS data files to GROMACS format using `lammps2gmx.py`:

1. **`multi_ethanol_data.lammps`** — 10 ethanol molecules
2. **`mixed_data.lammps`** — 1 aspirin, 2 benzene, and 5 ethanol molecules
3. **`mixed_abc_data_replicate.lammps`** — 1 aspirin, 1 benzene, and 1 ethanol replicated 8 times (illustrates the `--repeat` functionality, useful for large molecules with repeating residue patterns)

### CLI with GROMACS Execution

### First Example
```bash
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --forcefield-profile amber \
  --molecule ETHANOL \
  --system POLYMER \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH
```

### Second Example
Mixed system: 1 aspirin (21 atoms), 2 benzene residues (12 atoms each), 5 ethanol residues (9 atoms each).

```bash
python lammps2gmx.py \
  --infile mixed_data.lammps \
  --forcefield-profile amber \
  --molecule MIXED \
  --system SIMULATION \
  --residue-sizes 21 12 9 \
  --residue-counts 1 2 5 \
  --residue-names ASP BEN ETH
```

This box is 17.1 Å wide, so GROMACS rejects it with the 9 Å cutoffs in `md.mdp`. Use shorter
cutoffs (below 8.5 Å) to run it.

### Third Example
```bash
python lammps2gmx.py \
  --infile mixed_abc_data_replicate.lammps \
  --forcefield-profile amber \
  --molecule COMPLEX \
  --system SIMULATION \
  --residue-sizes 21 12 9 \
  --residue-counts 1 1 1 \
  --residue-names ASP BEN ETH \
  --repeat
```

**Run GROMACS**
```bash
# prepare
gmx grompp -f md.mdp -c system.gro -p topol.top -o md.tpr -maxwarn 4
# run
gmx mdrun -v -deffnm md
# analyze
gmx energy -f md.edr -o energy.xvg
```

Additional CLI examples:
```bash
# minimal conversion (multi_ethanol_data.lammps)
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --forcefield-profile amber \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH

# custom output filenames (mixed_data.lammps)
python lammps2gmx.py \
  --infile mixed_data.lammps \
  --forcefield-profile amber \
  --gro-out coords.gro \
  --forcefield-out ff.itp \
  --topol-out system.top \
  --molecule MIXED \
  --residue-sizes 21 12 9 \
  --residue-counts 1 2 5 \
  --residue-names ASP BEN ETH

# single residue type system (multi_ethanol_data.lammps)
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --forcefield-profile amber \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH

# with explicit GROMACS function types (all defaults shown)
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --forcefield-profile amber \
  --molecule ETHANOL \
  --system POLYMER \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH \
  --bond-funct 1 \
  --angle-funct 1 \
  --dihedral-funct 1 \
  --improper-funct 4 \
  --pairs-funct 1

# OPLS dihedrals with RB conversion (for OPLS-style dihedral coeffs: type k1 k2 k3 k4)
python lammps2gmx.py \
  --infile data.benzene \
  --molecule benzene \
  --system benzene_system \
  --residue-sizes 12 \
  --residue-counts 1 \
  --residue-names BEN \
  --comb-rule opls \
  --dihedral-funct 3 \
  --improper-funct 4

# multiple identical residue blocks (mixed_data.lammps)
python lammps2gmx.py \
  --infile mixed_data.lammps \
  --forcefield-profile amber \
  --residue-sizes 21 12 9 \
  --residue-counts 1 2 5 \
  --residue-names ASP BEN ETH

# periodic polymer with repeat pattern (mixed_abc_data_replicate.lammps)
python lammps2gmx.py \
  --infile mixed_abc_data_replicate.lammps \
  --forcefield-profile amber \
  --residue-sizes 21 12 9 \
  --residue-counts 1 1 1 \
  --residue-names ASP BEN ETH \
  --repeat \
  --molecule COMPLEX

# mixed residue types with repeat (mixed_abc_data_replicate.lammps)
python lammps2gmx.py \
  --infile mixed_abc_data_replicate.lammps \
  --forcefield-profile amber \
  --residue-sizes 21 12 9 \
  --residue-counts 1 1 1 \
  --residue-names ASP BEN ETH \
  --repeat \
  --system COMPLEX

# using absolute paths (mixed_data.lammps)
python lammps2gmx.py \
  --infile /path/to/mixed_data.lammps \
  --forcefield-profile amber \
  --molecule MIXED \
  --system SIMULATION \
  --residue-sizes 21 12 9 \
  --residue-counts 1 2 5 \
  --residue-names ASP BEN ETH \
  --gro-out /path/to/output/coords.gro

# quiet mode (multi_ethanol_data.lammps)
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --forcefield-profile amber \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH \
  --quiet
```

### Python API Usage
```python
from lammps2gmx import (
    build_gromacs_itps_and_gro_from_lammps,
    forcefield_profile_defaults,
)

# First example: multi_ethanol_data.lammps
build_gromacs_itps_and_gro_from_lammps(
    infile="multi_ethanol_data.lammps",
    defaults=forcefield_profile_defaults("amber"),
    molecule_name="ETHANOL",
    system_name="POLYMER",
    residue_block_sizes=(9,),
    residue_block_counts=(10,),
    residue_block_names=("ETH",),
)
```

For a non-profile 1-4 rule, use explicit function-2 pairs and supply both factors:

```python
build_gromacs_itps_and_gro_from_lammps(
    infile="multi_ethanol_data.lammps",
    defaults=forcefield_profile_defaults("amber"),
    residue_block_sizes=(9,), residue_block_counts=(10,), residue_block_names=("ETH",),
    pairs_funct=2, pairs_fudge_lj=0.25, pairs_fudge_qq=0.6,
)
```

### Energy Validation API

The engine-specific commands remain separate from the comparison logic. Parse
the LAMMPS and GROMACS energy reports into dictionaries with matching units,
then compare them with the dependency-free validation API:

```python
from energy_validation import compare_energy_components

report = compare_energy_components(
    {"Bond": 13267.638, "Angle": 2182.299, "Potential": 56618.348},
    {"Bond": 13267.8, "Angle": 2182.3, "Potential": 56616.2},
    absolute_tolerance=10.0,
    relative_tolerance=0.01,  # 1 percent
    required_components=("Bond", "Angle", "Potential"),
)

if not report.passed:
    raise RuntimeError("Energy validation failed")

report.to_json("energy-validation.json")
```

The report records each component's signed difference, relative difference, and
pass/fail status. A component passes when either the absolute or relative
tolerance is satisfied; missing required components always fail. The API does
not parse interactive `gmx energy` output, so callers can retain their local
LAMMPS/GROMACS parsing commands and use one consistent comparison layer.
Example with repeat pattern:
```python
from lammps2gmx import (
    build_gromacs_itps_and_gro_from_lammps,
    forcefield_profile_defaults,
)

# Third example: mixed_abc_data_replicate.lammps with repeat
build_gromacs_itps_and_gro_from_lammps(
    infile="mixed_abc_data_replicate.lammps",
    defaults=forcefield_profile_defaults("amber"),
    molecule_name="COMPLEX",
    system_name="SIMULATION",
    residue_block_sizes=(21, 12, 9),
    residue_block_counts=(1, 1, 1),
    residue_block_names=("ASP", "BEN", "ETH"),
    repeat_residue_blocks=True,
)
```
Additional API examples:
```python
# custom output paths (mixed_data.lammps)
build_gromacs_itps_and_gro_from_lammps(
    infile="mixed_data.lammps",
    defaults=forcefield_profile_defaults("amber"),
    molecule_name="MIXED",
    system_name="SIMULATION",
    residue_block_sizes=(21, 12, 9),
    residue_block_counts=(1, 2, 5),
    residue_block_names=("ASP", "BEN", "ETH"),
    gro_outfile="/path/to/output/coordinates.gro",
    forcefield_outfile="/path/to/output/forcefield.itp",
    itp_outfile="/path/to/output/molecule.itp",
    topol_outfile="/path/to/output/topology.top",
)

# multi-term dihedral function and NetworkX pair search (mixed_data.lammps)
build_gromacs_itps_and_gro_from_lammps(
    infile="mixed_data.lammps",
    defaults=forcefield_profile_defaults("amber"),
    molecule_name="MIXED",
    system_name="SIMULATION",
    residue_block_sizes=(21, 12, 9),
    residue_block_counts=(1, 2, 5),
    residue_block_names=("ASP", "BEN", "ETH"),
    dihedral_funct=9,
    pairs_method="networkx",
)

# batch processing multiple systems
systems = [
    ("multi_ethanol_data.lammps", "ETHANOL", "POLYMER"),
    ("mixed_data.lammps", "MIXED", "SIMULATION"),
    ("mixed_abc_data_replicate.lammps", "COMPLEX", "SIMULATION"),
]

for data_file, mol_name, sys_name in systems:
    if data_file == "multi_ethanol_data.lammps":
        residue_sizes = (9,)
        residue_counts = (10,)
        residue_names = ("ETH",)
    elif data_file == "mixed_data.lammps":
        residue_sizes = (21, 12, 9)
        residue_counts = (1, 2, 5)
        residue_names = ("ASP", "BEN", "ETH")
    else:  # mixed_abc_data_replicate.lammps
        residue_sizes = (21, 12, 9)
        residue_counts = (1, 1, 1)
        residue_names = ("ASP", "BEN", "ETH")

    build_gromacs_itps_and_gro_from_lammps(
        infile=data_file,
        defaults=forcefield_profile_defaults("amber"),
        molecule_name=mol_name,
        system_name=sys_name,
        residue_block_sizes=residue_sizes,
        residue_block_counts=residue_counts,
        residue_block_names=residue_names,
        repeat_residue_blocks=data_file == "mixed_abc_data_replicate.lammps",
    )
    print(f"Converted {data_file} to GROMACS format")

# batch processing with repeat patterns
polymers = [
    ("mixed_abc_data_replicate.lammps", "COMPLEX", "SIMULATION_A"),
    ("mixed_abc_data_replicate.lammps", "COMPLEX", "SIMULATION_B"),
]

for data_file, mol_name, sys_name in polymers:
    build_gromacs_itps_and_gro_from_lammps(
        infile=data_file,
        defaults=forcefield_profile_defaults("amber"),
        molecule_name=mol_name,
        system_name=sys_name,
        residue_block_sizes=(21, 12, 9),
        residue_block_counts=(1, 1, 1),
        residue_block_names=("ASP", "BEN", "ETH"),
        repeat_residue_blocks=True,
    )
    print(f"Converted {data_file} with repeat pattern")
```

---

## Validation

The following validation uses the **multi-ethanol example** (`multi_ethanol_data.lammps`) from Example 1 above.

Energy comparison between LAMMPS (real units, kcal/mol) and GROMACS (kJ/mol converted to kcal/mol) for `multi_ethanol_data.lammps`.

**Commands used:**

```bash
# Convert LAMMPS data to GROMACS topology/coordinates
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --forcefield-profile amber \
  --molecule ETHANOL \
  --system POLYMER \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH

# LAMMPS single-point energy (input: example_lammps_input.lmp)
lmp < example_lammps_input.lmp

# GROMACS single-point energy decomposition
gmx grompp -f md.mdp -c system.gro -p topol.top -o md.tpr -maxwarn 5
gmx mdrun -v -deffnm md
echo "1 2 3 4 5 6 7 8" | gmx energy -f md.edr -o energy.xvg
```

| Interaction | LAMMPS (kcal/mol) | GROMACS (kJ/mol) | GROMACS (kcal/mol) | Match |
|-------------|-------------------|------------------|-------------------|-------|
| Bond | 1.113 | 4.656 | 1.113 | ✅ |
| Angle | 2.475 | 10.356 | 2.475 | ✅ |
| Dihedral | 0.015 | 0.064 | 0.015 | ✅ |
| LJ | -2.656 | -11.111 | -2.656 | ✅ |
| Coulomb | -55.167 | -230.82 | -55.17 | ✅ |
| **Total** | -54.22 | -226.85 | -54.22 | ✅ |

Note: This comparison assumes `pair_modify mix arithmetic` in LAMMPS (GROMACS `comb-rule 2`) and matching 9 Å cutoffs in both `example_lammps_input.lmp` and `md.mdp`. Small differences are expected due to numerical precision and floating-point handling; the total potential energy matches within ~0.1%.

---

### OPLS/Ryckaert-Bellemans Validation

Energy comparison for `data.benzene` with OPLS dihedrals converted to Ryckaert-Bellemans (`--dihedral-funct 3`, `--comb-rule opls`; see additional CLI examples).

**Commands used:**

```bash
# Convert LAMMPS data to GROMACS topology/coordinates
python lammps2gmx.py \
  --infile data.benzene \
  --molecule benzene \
  --system benzene_system \
  --residue-sizes 12 \
  --residue-counts 1 \
  --residue-names BEN \
  --comb-rule opls \
  --dihedral-funct 3 \
  --improper-funct 4

# Keep generated system.gro for GROMACS validation.
# LAMMPS single-point energy (input: in.benzene, geometric mixing, special_bonds ... coul 0.5)
lmp < in.benzene

# GROMACS single-point energy decomposition
gmx grompp -f md.mdp -c system.gro -p topol.top -o md.tpr -maxwarn 5
gmx mdrun -v -deffnm md
echo "1 2 3 4 5 6 7 8 9" | gmx energy -f md.edr -o energy_benzene_opls_exact.xvg
```

| Interaction | LAMMPS (kcal/mol) | GROMACS (kJ/mol) | GROMACS (kcal/mol) | Match |
|-------------|-------------------|------------------|-------------------|-------|
| Bond | 0.2255 | 0.9753 | 0.2331 | minor drift |
| Angle | 0.001318 | 0.005856 | 0.001400 | minor drift |
| RB Dihedral | 0.0003246 | 0.0009438 | 0.0002256 | minor drift |
| Improper | 1.61e-05 | 4.86e-05 | 1.16e-05 | minor drift |
| LJ (14+SR) | 5.3495 | 22.3922 | 5.3519 | ✅ |
| Coulomb (14+SR) | 2.7207 | 11.3818 | 2.7203 | ✅ |
| **Total** | 8.2974 | 34.7562 | 8.3069 | ≈ 0.12% |

Note: The small bonded terms drift because the generated `system.gro` stores coordinates to 4 decimal places in nm.

Note: This comparison assumes `pair_modify mix geometric` and `special_bonds ... coul 0.5` in LAMMPS, matching `--comb-rule opls`.

### UFF, Interface FF, and OPLS-UA Profile Validation

These profiles were validated as nonbonded scaling translations using the
shared `multi_ethanol_data.lammps` coefficient set. The LAMMPS inputs are in
`examples/forcefield_profiles/`; each uses the mixing rule and 1-4 weights of
its profile. Energies are single-point values, with GROMACS
values converted from kJ/mol to kcal/mol.

| Profile | LAMMPS total (kcal/mol) | GROMACS total (kcal/mol) | Difference |
|---------|-------------------------:|--------------------------:|-----------:|
| UFF-style | -69.5577 | -69.5575 | 0.0002 |
| CVFF-INTERFACE-style | -69.5577 | -69.5575 | 0.0002 |
| CHARMM-INTERFACE-style | -69.1948 | -69.1946 | 0.0002 |
| OPLS-UA-style | -22.2020 | -22.2018 | 0.0002 |

The bonded terms matched within the displayed precision. The profile inputs
were run with `lmp_png -in <profile>_lammps.in`; GROMACS was run with
`gmx grompp -maxwarn 1`, followed by `gmx mdrun -nsteps 0` and `gmx energy`.
The single warning is the existing timestep-versus-bond-period warning in the
zero-step validation setup. These results validate conversion consistency and
scaling rules, not that the ethanol parameters constitute a UFF, Interface FF,
or OPLS-UA parameterization.

### External MOF Validation Fixtures

The repository includes selected fixtures from the MIT-licensed upstream
`lmp2gro` project in `examples/upstream_lmp2gro/`. They cover MOF-5 / IRMOF-1
with UFF-based parameters and a silica Q4 surface with CVFF-INTERFACE parameters.
See `examples/upstream_lmp2gro/NOTICE.md` for the source revision,
attribution, and provenance boundaries. The original case tutorials are kept
with each fixture set; generated outputs should be written outside the fixture
directories.

The repository also includes a generated GLYCAM cellulose I-beta periodic-chain
fixture in `examples/upstream_celluloseforge/`. It contains eight covalently
periodic chains at DP 12 and is intended for testing conversion of a real
carbohydrate crystal data file. See its README and NOTICE for the exact
CelluloseForge command, revision, and licensing boundaries.

### Single-Point Energy Comparison

The imported fixtures were evaluated without relaxation at the input
coordinates. LAMMPS energies were obtained with LAMMPS 22Jul2025 in `real`
units and converted from kcal/mol to kJ/mol. GROMACS energies were obtained
with GROMACS 2024.2 using the generated topology and `mdrun -nsteps 0`.
Both runs used 1-2 and 1-3 exclusions and full 1-4 interactions.

| Fixture | LAMMPS potential | GROMACS potential | Difference | Relative difference |
|---------|-----------------:|------------------:|-----------:|--------------------:|
| MOF-5 / UFF | 25741.5 kJ/mol | 25736.7 kJ/mol | -4.9 kJ/mol | -0.019% |
| MOF-5 / UFF, distorted | 44204.9 kJ/mol | 44217.0 kJ/mol | +12.0 kJ/mol | +0.027% |
| Silica Q4 / CVFF-INTERFACE | -4937723.8 kJ/mol | -4937203.5 kJ/mol | +520.3 kJ/mol | +0.011% |
| Cellulose I-beta / GLYCAM06j-1 | 56618.3 kJ/mol | 56616.2 kJ/mol | -2.1 kJ/mol | -0.004% |

A much larger system is covered in [Large Polymer Network](#large-polymer-network-pva-glu).

The silica fixture uses geometric LJ mixing and full 1-4 interactions. The
CVFF-INTERFACE source file specifies geometric mixing, but does not document a
`special_bonds` 1-4 factor. The [Discover forcefield documentation](https://www.uoxray.uoregon.edu/local/manuals/biosym/discovery/Btcl/Commands/forcefield.html)
describes 1-4 scaling as an AMBER-specific control, so full 1-4 interactions are used as the
CVFF/Discover-compatible convention and checked against the force comparison. Both engines use the same cutoffs, unshifted potentials, and matched
long-range Coulomb settings (PPPM in LAMMPS and PME in GROMACS). GROMACS values
use the generated `.gro` file, mixed precision, and one CPU thread. Reproduce
every table in this section, term by term, with:

```bash
LAMMPS_EXE=/path/to/lmp GMX_EXE=/path/to/gmx python3 tests/engine_validation.py
```

The script also compares every force component, at identical coordinates. RMS
differences relative to the RMS LAMMPS force are 0.01% (MOF-5), 0.10% (distorted
MOF-5), 0.40% (silica), and 0.01% (cellulose). The distorted MOF-5 error comes
from the harmonic improper approximation; its largest component error is
34 kJ/mol/nm.

- **MOF-5:** the remaining difference comes mainly from `.gro` coordinate
  rounding; unrounded coordinates, also evaluated by the script, give 25741.7 kJ/mol.
- **Distorted MOF-5:** the relaxed structure is almost flat, so its improper
  energy is near zero. Displacing each atom by up to 0.05 Å per axis tests that
  term: 328.6 kJ/mol in LAMMPS and 334.3 kJ/mol in GROMACS (+1.8%), the error of
  the small-angle improper mapping.
- **Silica:** the difference is mixed-precision summation, not the topology.
  The 1-4 (-1.2e7 kJ/mol) and short-range (+6.7e6 kJ/mol) Coulomb sums largely
  cancel, and the GROMACS total changes with thread count. Coordinate rounding changes it by
  less than 40 kJ/mol. The LJ terms agree to 0.002%. With double-precision GROMACS
  and identical coordinates, the totals agree to 0.01 kJ/mol.

### Large Polymer Network (PVA-GLU)

This test uses a crosslinked poly(vinyl alcohol)-glutaraldehyde network with 347,550
atoms, from a [published study](https://doi.org/10.1021/acs.macromol.6c02082) that used an
earlier version of this converter. The data file is in the
[PVA-GLU repository](https://github.com/askforarun/PVA-GLU-network-validation). It was
converted with the `amber` profile and evaluated at identical coordinates and matched
settings (energies in kJ/mol):

| Term | LAMMPS | GROMACS, mixed precision | GROMACS, double precision |
|------|-------:|-------------------------:|--------------------------:|
| Bond | 958475.7 | 958387.3 | 958477.5 |
| Angle | 1406609.0 | 1406221.1 | 1406609.1 |
| Dihedral | 765843.1 | 765213.1 | 765843.1 |
| LJ | -200079.9 | -200256.3 | -200081.3 |
| Coulomb | -3346305.0 | -3340661.5 | -3346304.8 |
| **Total** | **-415457.0** | **-411096.5 (1.05%)** | **-415456.6 (0.0001%)** |
| RMS force difference | | 0.05% | 0.004% |

The two engines evaluate the same model. Energy differences can still come from:

- **Mixed precision (the 1.05%).** The default GROMACS build sums up to 1.5 million
  terms per energy type in single precision. Large terms of opposite sign also nearly
  cancel, so the relative difference of the total looks large. Forces are much less affected.
- **The AMBER 1-4 factor.** LAMMPS `special_bonds amber` uses exactly 5/6, and since version
  0.3.0 the `amber` profile writes 0.8333333. The customary GROMACS value 0.8333, written by
  earlier versions, gives a 0.08% (331 kJ/mol) difference for this network. If your script
  sets `coul 0.0 0.0 0.8333` explicitly, use `--pairs-funct 2 --pairs-fudge-qq 0.8333` to
  reproduce it exactly; the difference is otherwise 0.004% of the 1-4 Coulomb energy.
- **Run settings.** The PVA-GLU repository also reports a 2.8% difference. In that comparison
  the engines used different potential modifiers, dispersion-correction conventions and
  long-range settings.

Compare energies only at matched settings, and use double precision for large systems.
To reproduce, download `energy_equivalence/pilot_artifacts_n21_r2/data.same_gro_coordinates.gz`
from that repository (commit `f5da24b`) and run the following, with `gmx_d` for double precision:

```bash
LAMMPS_EXE=/path/to/lmp GMX_EXE=/path/to/gmx python3 tests/pva_glu_comparison.py data.same_gro_coordinates.gz
```

**OPLS → RB conversion formulas used:**
```
C0 = K2 + (K1 + K3)/2
C1 = (-K1 + 3*K3)/2
C2 = -K2 + 4*K4
C3 = -2*K3
C4 = -4*K4
C5 = 0
```

Where K1-K4 are the LAMMPS OPLS coefficients (converted to kJ/mol).

## Troubleshooting

**Charge neutrality error** — ensure charges sum to zero.  
**Missing required sections** — add any absent `Masses`/`Atoms`/`Bonds`/`Angles`/`Dihedrals` and all `* Coeffs`.  
**Missing coefficient coverage** — provide coeffs for every type referenced.  
**Atom ID validation error** — ensure `Atoms` IDs are contiguous and 1-based (`1..N`) with no gaps.  
**Residue assignment mismatch** — sizes, counts, and names must have matching lengths; expanded sizes must match the atom count in non-repeat mode; repeat mode requires a whole number of full pattern cycles.  
**CLI argument errors** — re-run with `--help`.  
**File not found** — verify `--infile` path.

### Exit Codes Reference
| Exit | Meaning | Common cause |
|------|---------|--------------|
| 0 | Success | Normal completion |
| 1 | Unexpected error | Internal exception |
| 2 | File not found | Missing input |
| 3 | Invalid input | CLI/format/validation error |
| 4 | Conversion failed | Runtime errors; missing sections |

---

## Open Source

MIT-licensed project. Repo: <https://github.com/askforarun/lammps2gmx>  
Contributions welcome via issues/PRs.

## Contributing

Contributions are welcome. The following practices support project development:

- **Report Bugs**: Open an issue with detailed description and error messages
- **Request Features**: Suggest enhancements or new force field support
- **Submit Pull Requests**: 
  - Fork the repository
  - Create a feature branch
  - Make changes with tests
  - Submit a pull request
- **Improve Documentation**: Improve the README and code comments
- **Share Use Cases**: Share representative uses of the tool in research

### Development Setup

```bash
git clone https://github.com/askforarun/lammps2gmx.git
cd lammps2gmx
# Test with example files
python lammps2gmx.py --infile multi_ethanol_data.lammps --forcefield-profile amber --residue-sizes 9 --residue-counts 10 --residue-names ETH
# Run regression tests (cross-engine tests are skipped without LAMMPS and GROMACS)
LAMMPS_EXE=/path/to/lmp GMX_EXE=/path/to/gmx python3 -m unittest discover -s tests -v
```

---

## Citation

**BibTeX**
```bibtex
@software{lammps2gmx,
  title = {lammps2gmx},
  author = {Sridhar, Arun Srikanth},
  type = {software},
  url = {https://github.com/askforarun/lammps2gmx}
}
```
**Plain text** — Sridhar, Arun Srikanth. *lammps2gmx*. Version 0.3.0, 2026. https://github.com/askforarun/lammps2gmx

---

## License
MIT License (see `LICENSE`).
