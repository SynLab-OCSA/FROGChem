# FROG — Find, Refine, Organize and Graph

**FROG** is a quality-of-life toolbox for computational chemists. It turns the output of
quantum-chemistry programs (**ORCA** 4–6, **Gaussian** 09/16) into the numbers and pictures you need
for a paper or a thesis, with one command per task. The name says what it does:

| | | |
|---|---|---|
| **F** | **Find** | read energies, geometries, frequencies, orbitals, charges, NMR and TD-DFT data from the output files |
| **R** | **Refine** | recompute and improve them: quasi-RRHO free energies, Boltzmann averages, simulated spectra, %V_bur |
| **O** | **Organize** | sort, split, compare and align structures and conformer ensembles |
| **G** | **Graph** | draw the results: UV/ECD and NMR spectra, steric maps, reaction profiles, CIE diagrams |

In Python the package is imported as `frogchem`; the command-line tools are called `frog-<tool>`
(e.g. `frog-rrho`, `frog-nmr`, `frog-tddft`), and `frog` alone lists them all.

## Installation

```bash
conda create -n frog python=3.11 -y && conda activate frog
pip install -e .          # from the root of this repository
frog                      # lists all tools
```

Details and optional dependencies: [docs/getting-started/installation.md](docs/getting-started/installation.md).

## Quick start

```bash
frog-rrho files/opt.out                  # G, H, S with quasi-RRHO, imaginary frequencies
frog-tddft files/1_p8_orca.out --uv      # excited states and UV spectrum (PNG)
frog-steric files/opt.out --center 36 -z 37 -x 3 -m   # %V_bur and steric map
```

Every tool can also be run through the launcher (`frog rrho …`), and `frog-<tool> --help` lists its
options, outputs and examples.

## Commands

34 documented tools; each page explains what the command does, how it works, its input and
output, and shows a real example run on the files in `files/`.

| Topic | Commands |
|---|---|
| Parsing | [`frog-cdft`](docs/cli/frog-cdft.md), [`frog-charges`](docs/cli/frog-charges.md), [`frog-hessian`](docs/cli/frog-hessian.md), [`frog-mo`](docs/cli/frog-mo.md), [`frog-nbo`](docs/cli/frog-nbo.md), [`frog-si`](docs/cli/frog-si.md), [`frog-spin`](docs/cli/frog-spin.md), [`frog-xyz`](docs/cli/frog-xyz.md) |
| Thermochemistry | [`frog-er`](docs/cli/frog-er.md), [`frog-profile`](docs/cli/frog-profile.md), [`frog-rrho`](docs/cli/frog-rrho.md) |
| Geometry | [`frog-crest`](docs/cli/frog-crest.md), [`frog-fragments`](docs/cli/frog-fragments.md), [`frog-internals`](docs/cli/frog-internals.md), [`frog-mirror`](docs/cli/frog-mirror.md), [`frog-rmsd`](docs/cli/frog-rmsd.md), [`frog-sort`](docs/cli/frog-sort.md), [`frog-sort-ez`](docs/cli/frog-sort-ez.md), [`frog-split`](docs/cli/frog-split.md), [`frog-stereocenters`](docs/cli/frog-stereocenters.md), [`frog-steric`](docs/cli/frog-steric.md), [`frog-sym`](docs/cli/frog-sym.md) |
| NMR | [`frog-nics`](docs/cli/frog-nics.md), [`frog-nmr`](docs/cli/frog-nmr.md), [`frog-nmr-equiv`](docs/cli/frog-nmr-equiv.md) |
| Spectroscopy & grids | [`frog-cie`](docs/cli/frog-cie.md), [`frog-cube`](docs/cli/frog-cube.md), [`frog-density`](docs/cli/frog-density.md), [`frog-plot`](docs/cli/frog-plot.md), [`frog-solvent`](docs/cli/frog-solvent.md), [`frog-tddft`](docs/cli/frog-tddft.md), [`frog-vib`](docs/cli/frog-vib.md) |

## Conventions

* Atom numbers are **0-based** (the first atom of the file is atom 0).
* Tables go to stdout (`--format table|json|csv`, `--table-file PATH`); messages to stderr (`-q` hides them).
* New files are written next to each input as `<stem>_<tag>.<ext>` (`--out-dir` redirects them); inputs are never overwritten.
* Plots are saved, not shown (`--show` opens them; `--fig-format`, `--dpi`).

Full rules: [docs/cli/conventions.md](docs/cli/conventions.md).

## Documentation

Start from [docs/index.md](docs/index.md). To build the HTML site locally:

```bash
pip install -r docs/requirements.txt
make docs                 # -> docs/_build/html/index.html
```
