# Guide for AI agents

lammps2gmx converts one LAMMPS data file that contains force-field coefficients into
GROMACS files. From a clone, replace `lammps2gmx` below with `python3 lammps2gmx.py`.

## Converting a file

1. Inspect the file. This writes nothing and prints JSON.

   ```bash
   lammps2gmx --infile system.data --lammps-input in.lammps --inspect
   ```

   Leave out `--lammps-input` only if there is no LAMMPS input script.

   - `convertible` and `error` come from a trial conversion. Stop if `convertible` is false.
   - `warnings` lists assumptions to check, such as sections without a style label, a missing
     or reset `special_bonds` command, or suggested custom 1-4 factors.
   - `suggested` gives values for `--residue-sizes`, `--residue-counts`, `--repeat` (a flag),
     `--dihedral-funct`, and, when needed, `--pairs-funct`, `--pairs-fudge-lj` and
     `--pairs-fudge-qq`. The residues follow the LAMMPS molecule IDs. They are null if a
     molecule's atoms are not consecutive or the list is long; a single residue with all
     atoms then works.
   - `dihedral_funct` is 3 if the section is labelled `opls`, or has no label and fits only
     `opls`. Confirm an unlabelled one against `dihedral_style` in the LAMMPS input script.

2. Choose the profile. The data file does not contain it. With `--lammps-input`,
   `exact_profiles` lists profiles whose mixing rule and 1-4 factors match the script.
   `matching_profiles` is broader: it lists profiles compatible with the known mixing rule
   when custom or missing 1-4 factors require explicit overrides. If `suggested` contains
   pair options, pass `--pairs-funct 2` and the suggested `--pairs-fudge-lj`/`--pairs-fudge-qq`
   values only after confirming the source settings.

   **Do not guess the profile.** A wrong one still converts and runs, with wrong energies. If
   there is no input script, or inspection warns that `special_bonds` is missing or reset,
   ask the user before using the suggested zero factors. Ask the user whenever the input
   settings cannot be confirmed. When inspection suggests `--pairs-fudge-lj` or
   `--pairs-fudge-qq`, pass those overrides only after confirming the source settings.

3. Convert. Ask the user for residue names if they matter.

   ```bash
   lammps2gmx --infile system.data --lammps-input in.lammps --forcefield-profile amber \
     --residue-sizes 9 --residue-counts 10 --residue-names ETH --json
   ```

   Stdout is one JSON object. `status` is `ok` or `error`; messages go to stderr. The
   converter also writes `sorted_<infile>` next to the input file and overwrites existing
   output files.

4. Check the result with `gmx grompp`. If LAMMPS is available, compare single-point energies
   at the same cutoffs; a successful `grompp` does not show that the physics is right.

Exit codes: 0 success, 1 unexpected error, 2 input file not found, 3 invalid input or not
convertible, 4 conversion failed.

## Do not work around errors

The converter stops when it would otherwise change the model silently. Do not delete
sections, edit coefficients, relabel styles, drop `--lammps-input` or raise
`--charge-tolerance` just to make a file convert. Report the message to the user. Adding a
missing style label is fine when the LAMMPS input script confirms the style.

## Working on the code

- `lammps2gmx.py` is the whole converter and uses only the standard library.
- Run the tests with `python3 -m unittest discover -s tests`. Set `LAMMPS_EXE` and `GMX_EXE` to
  include the energy and force comparisons; without both engines those tests are skipped.
- Changes to formulas, units or function types need a case in `tests/engine_validation.py`.
- Inputs that cannot be converted exactly must raise an error or a warning.
