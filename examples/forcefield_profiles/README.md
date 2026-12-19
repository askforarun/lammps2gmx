# Force-Field Profile Examples

These examples exercise the named GROMACS nonbonded profiles supported by
`lammps2gmx`:

```bash
# From the repository root
python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --molecule ETHANOL \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH \
  --forcefield-profile uff \
  --forcefield-out examples/forcefield_profiles/uff_forcefield.itp \
  --itp-out examples/forcefield_profiles/uff_ethanol.itp \
  --topol-out examples/forcefield_profiles/uff_topol.top \
  --gro-out examples/forcefield_profiles/uff_system.gro

python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --molecule ETHANOL \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH \
  --forcefield-profile interface \
  --forcefield-out examples/forcefield_profiles/interface_forcefield.itp \
  --itp-out examples/forcefield_profiles/interface_ethanol.itp \
  --topol-out examples/forcefield_profiles/interface_topol.top \
  --gro-out examples/forcefield_profiles/interface_system.gro

python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --molecule ETHANOL \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH \
  --forcefield-profile interface-cvff \
  --forcefield-out examples/forcefield_profiles/interface_cvff_forcefield.itp \
  --itp-out examples/forcefield_profiles/interface_cvff_ethanol.itp \
  --topol-out examples/forcefield_profiles/interface_cvff_topol.top \
  --gro-out examples/forcefield_profiles/interface_cvff_system.gro

python lammps2gmx.py \
  --infile multi_ethanol_data.lammps \
  --molecule ETHANOL \
  --residue-sizes 9 \
  --residue-counts 10 \
  --residue-names ETH \
  --forcefield-profile oplsua \
  --forcefield-out examples/forcefield_profiles/oplsua_forcefield.itp \
  --itp-out examples/forcefield_profiles/oplsua_ethanol.itp \
  --topol-out examples/forcefield_profiles/oplsua_topol.top \
  --gro-out examples/forcefield_profiles/oplsua_system.gro
```

The generated `[ defaults ]` lines are:

```text
UFF-style:       1 3 yes 1.0 1.0
CHARMM-Interface-style: 1 2 yes 1.0 1.0
CVFF-Interface-style: 1 3 yes 1.0 1.0
OPLS-UA-style:   1 3 yes 0.125 0.5
```

The accompanying `*_lammps.in` files reproduce the scaling rules used for the
single-point comparisons documented in the root README. These validate profile
translation and GROMACS parsing. `multi_ethanol_data.lammps` supplies the
actual masses, pair coefficients, and bonded coefficients, so this is not an
independent chemical validation of UFF, Interface FF, or OPLS-UA parameters.

The profile names control GROMACS `[ defaults ]` settings only; they do not
silently replace parameters or infer a force field from atom masses.
