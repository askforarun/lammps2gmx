# Upstream Validation Fixtures

This directory contains selected validation fixtures from:

`https://github.com/AlexandreMoniPereira/lmp2gro`

Source revision: `94629d679b343909da30e08a8193109f83d7af59`

The upstream repository is MIT-licensed. Its license text is preserved in
`LICENSE`. The original case tutorials are retained with each fixture set.
Any third-party force-field sources referenced by those tutorials retain their
own licensing and attribution requirements.

Included fixtures:

- `case1_mof5`: MOF-5 / IRMOF-1 data files and the original UFF-based tutorial settings.
- `case2_silica_q4`: silica Q4 data files and the original INTERFACE-FF tutorial settings.

These files are used as external validation fixtures for `lammps2gmx`. The
force-field parameters and scientific provenance remain attributable to the
upstream authors and the sources cited in the original tutorials. The
INTERFACE-FF source distribution is not bundled here; obtain it from the
official source referenced by the case tutorial when regeneration is needed.

The MOF-5 Fourier angle and improper coefficients are translated by a
deterministic local fit to GROMACS function 2 (the GROMOS cosine form). This
supports topology generation and GROMACS parser validation, but is not an
exact symbolic equivalence to the original Fourier potentials; compare
energies before production use.
