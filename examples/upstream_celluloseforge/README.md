# CelluloseForge GLYCAM Fixture

This fixture is generated from the open-source `cellulose-forge` project:

`https://github.com/askforarun/cellulose-forge`

It is a cellulose I-beta slab with eight covalently periodic chains, degree of
polymerization 12, and GLYCAM06j-1 parameters. The LAMMPS data file is the
input fixture for `lammps2gmx`; `build_report.json` records the construction
and force-field provenance.

The fixture was generated with:

```bash
cellulose-forge build \
  --allomorph I-beta --shape slab --face 1 1 0 \
  --layers 2 --chains-per-layer 4 --degree-polymerization 12 \
  --chain-boundary periodic --vacuum 30 \
  --force-field glycam --md-engine lammps
```

Generated outputs should be written outside this fixture directory. The
GLYCAM/AmberTools parameter source is not bundled here; the data file contains
the generated LAMMPS coefficients needed for conversion.
