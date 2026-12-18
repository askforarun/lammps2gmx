# Preprint Draft

`lammps2gmx_preprint.tex` is the working LaTeX manuscript for:

> lammps2gmx: A Validated Workflow for Converting LAMMPS Force-Field Data into GROMACS Topologies and Coordinates

The manuscript is a draft. Claims are intentionally limited to capabilities and validation results currently present in this repository. Compile with a LaTeX installation that includes `achemso`, `mciteplus`, and `natmove`:

```bash
pdflatex lammps2gmx_preprint.tex
bibtex lammps2gmx_preprint
pdflatex lammps2gmx_preprint.tex
pdflatex lammps2gmx_preprint.tex
```
