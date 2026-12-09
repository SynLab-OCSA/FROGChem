# All commands at a glance

FROG provides **34 documented command-line tools**. Each one can be run directly or through
the launcher:

```bash
frog-rrho files/opt.out
frog rrho files/opt.out
frog            # list all tools
```

Every page has the same sections: **What it does**, **How it works**, **Input**, **Output**,
**Real example** (run on the files shipped in the `files/` folder of the repository) and **Full reference**.

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} frog-cdft
:link: frog-cdft
:link-type: ref

Compute Conceptual DFT global indices (μ, η, ω, S) from HOMO/LUMO energies.
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-charges
:link: frog-charges
:link-type: ref

Extract Mulliken and Löwdin atomic charges for selected atoms.
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-cie
:link: frog-cie
:link-type: ref

Place emission/absorption spectra on the CIE 1931 chromaticity diagram.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-crest
:link: frog-crest
:link-type: ref

Write a CREST constraint input that fixes selected atoms to a reference geometry.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-cube
:link: frog-cube
:link-type: ref

Add, subtract or scale Gaussian cube files.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-density
:link: frog-density
:link-type: ref

Build electron density, spin density and molecular orbital cube files.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-er
:link: frog-er
:link-type: ref

Convert a free-energy difference ΔG into e.r./ee, or a ratio into ΔG.
+++
{bdg-danger}`Thermochemistry`
:::

:::{grid-item-card} frog-fragments
:link: frog-fragments
:link-type: ref

Detect the separate molecules (fragments) of a multimolecular system.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-hessian
:link: frog-hessian
:link-type: ref

Localize vibrational normal modes on atoms and fragments.
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-internals
:link: frog-internals
:link-type: ref

Measure distances, angles and dihedrals from geometries.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-mirror
:link: frog-mirror
:link-type: ref

Write the mirror image (enantiomer) of every structure in an ensemble.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-mo
:link: frog-mo
:link-type: ref

Analyse the atomic-orbital composition of molecular orbitals (ORCA and Gaussian outputs).
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-nbo
:link: frog-nbo
:link-type: ref

Extract Natural Bond Orbital (NBO) data from ORCA output (! NBO).
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-nics
:link: frog-nics
:link-type: ref

Add a NICS ghost atom at the centroid of selected atoms, ready for an ORCA input.
+++
{bdg-info}`NMR`
:::

:::{grid-item-card} frog-nmr
:link: frog-nmr
:link-type: ref

NMR shifts, J couplings and NOE distances from ORCA outputs, with spectrum simulation.
+++
{bdg-info}`NMR`
:::

:::{grid-item-card} frog-nmr-equiv
:link: frog-nmr-equiv
:link-type: ref

Detect NMR-equivalent atoms from point-group symmetry and topology (methyl rotors).
+++
{bdg-info}`NMR`
:::

:::{grid-item-card} frog-plot
:link: frog-plot
:link-type: ref

Plot x-y data files (experimental spectra, CSV tables) with the FROG plot style.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-profile
:link: frog-profile
:link-type: ref

Plot reaction energy profiles from YAML input files.
+++
{bdg-danger}`Thermochemistry`
:::

:::{grid-item-card} frog-rmsd
:link: frog-rmsd
:link-type: ref

Compare structures with a reference via the RMSD of their distance-matrix eigenvalues.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-rrho
:link: frog-rrho
:link-type: ref

Recompute mRRHO thermochemistry (G, H, S) of ORCA/Gaussian frequency calculations.
+++
{bdg-danger}`Thermochemistry`
:::

:::{grid-item-card} frog-si
:link: frog-si
:link-type: ref

Write a Supporting Information (SI) Markdown report from ORCA/Gaussian outputs.
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-solvent
:link: frog-solvent
:link-type: ref

Compute solvent accessible (SAS) and solvent excluded (SES) surfaces as cube files.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-sort
:link: frog-sort
:link-type: ref

Sort conformers into categories by the signs of one or more dihedral angles.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-sort-ez
:link: frog-sort-ez
:link-type: ref

Sort conformers into E/Z (cis/trans, s-cis/s-trans) classes by a dihedral angle.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-spin
:link: frog-spin
:link-type: ref

Integrate a spin density cube on atoms and fragments (Voronoi partition).
+++
{bdg-primary}`Parsing`
:::

:::{grid-item-card} frog-split
:link: frog-split
:link-type: ref

Split a multi-XYZ file into one folder per structure, or merge several files into one.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-stereocenters
:link: frog-stereocenters
:link-type: ref

Find stereocenters and their CIP absolute configuration (R/S) from 3D geometries.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-steric
:link: frog-steric
:link-type: ref

Compute the buried volume (%V_bur) around a center and draw steric maps.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-sym
:link: frog-sym
:link-type: ref

Detect the point group of molecules and align them to their principal axes.
+++
{bdg-success}`Geometry`
:::

:::{grid-item-card} frog-tddft
:link: frog-tddft
:link-type: ref

Summarise TD-DFT excited states, SOC and charge transfer, and plot UV/ECD spectra.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-vib
:link: frog-vib
:link-type: ref

Plot IR and VCD spectra from frequency calculations and compare them with experiment.
+++
{bdg-warning}`Spectroscopy & grids`
:::

:::{grid-item-card} frog-xyz
:link: frog-xyz
:link-type: ref

Write the final geometry of ORCA/Gaussian calculations to XYZ files.
+++
{bdg-primary}`Parsing`
:::

::::

## By topic

| Topic | Commands |
|---|---|
| Parsing | [`frog-cdft`](frog-cdft.md), [`frog-charges`](frog-charges.md), [`frog-hessian`](frog-hessian.md), [`frog-mo`](frog-mo.md), [`frog-nbo`](frog-nbo.md), [`frog-si`](frog-si.md), [`frog-spin`](frog-spin.md), [`frog-xyz`](frog-xyz.md) |
| Thermochemistry | [`frog-er`](frog-er.md), [`frog-profile`](frog-profile.md), [`frog-rrho`](frog-rrho.md) |
| Geometry | [`frog-crest`](frog-crest.md), [`frog-fragments`](frog-fragments.md), [`frog-internals`](frog-internals.md), [`frog-mirror`](frog-mirror.md), [`frog-rmsd`](frog-rmsd.md), [`frog-sort`](frog-sort.md), [`frog-sort-ez`](frog-sort-ez.md), [`frog-split`](frog-split.md), [`frog-stereocenters`](frog-stereocenters.md), [`frog-steric`](frog-steric.md), [`frog-sym`](frog-sym.md) |
| NMR | [`frog-nics`](frog-nics.md), [`frog-nmr`](frog-nmr.md), [`frog-nmr-equiv`](frog-nmr-equiv.md) |
| Spectroscopy & grids | [`frog-cie`](frog-cie.md), [`frog-cube`](frog-cube.md), [`frog-density`](frog-density.md), [`frog-plot`](frog-plot.md), [`frog-solvent`](frog-solvent.md), [`frog-tddft`](frog-tddft.md), [`frog-vib`](frog-vib.md) |

## Shared options

| Flag | Available on | Purpose |
|---|---|---|
| `-v`, `--verbose` | all | Debug logging |
| `-q`, `--quiet` | all | Hide banner, info and saved-file messages |
| `--format {table,json,csv}` | commands with tables | Format of the tables on stdout |
| `--table-file PATH` | commands with tables | Write all tables to `.json` / `.csv` / `.txt` |
| `-o`, `--output PATH` | commands with a primary output | Primary output file (or prefix) |
| `--out-dir DIR` | commands with per-input files | Where per-input files go (default: next to the input) |
| `--plot [PATH]` | commands with optional plots | Save the plot |
| `--fig-format`, `--dpi`, `--show` | commands with plots | Image format, resolution, interactive window |
| `-c`, `--checkpoint`, `--read-boltzmann`, `-e`, `-T`, `--individual` | ensemble commands | Boltzmann averaging |

See [CLI Output Conventions](conventions.md) for the complete rules.
