(frog-tddft)=
# frog-tddft

{bdg-warning}`Spectroscopy & grids` Summarise TD-DFT excited states, SOC and charge transfer, and plot UV/ECD spectra.

## What it does

A TD-DFT calculation gives the vertical excited states of a molecule: their energies, how bright
they are in absorption (oscillator strength f), their sign in circular dichroism (rotatory
strength R) and which orbitals are involved. This command turns the long ORCA/Gaussian output into
one readable table, draws the **UV-Vis** and **ECD** spectra (to compare with experiment or to
assign the absolute configuration from ECD), shows the **spin-orbit couplings** (SOC) between
singlets and triplets (relevant for intersystem crossing, phosphorescence, TADF), and measures
whether an excitation is **local** or **charge transfer** (CT) with the D_CT index (distance
between the regions where electron density is lost and gained). With a conformer ensemble it
Boltzmann-averages states and spectra.

## How it works

```{include} _parts/frog-tddft/how_it_works.md
```

## Input

An **ORCA output of a TD-DFT (or TDA) calculation**, e.g. `! B3LYP def2-TZVP` with
`%tddft nroots 10 end` (more roots = wider spectrum; 10–30 is typical for UV-Vis). Rotatory
strengths for ECD are printed by ORCA automatically. For triplets add `triplets true`, for SOC
`dosoc true` inside `%tddft`. A **Gaussian 16** output with `td=(nstates=10)` is also read
(energies, f, R and transitions; with `td=(50-50,nstates=10)` singlets and triplets are numbered
S1…, T1… as in ORCA; checked against ORCA `tda false` on (R)-methyloxirane).

For `--dct` and `--orbital-grid` the output must also contain the basis set and all the MO coefficients: ORCA
`! PrintBasis PrintMOs`; Gaussian `#p ... pop=full iop(3/33=1) iop(6/80=1) gfinput` (pure `5D 7F` or
Cartesian `6D 10F` functions). Alternatively give an existing difference-density cube
(`.cube`, e.g. written by an earlier `--dct` run) and it is analysed directly. For `-c` you need a
`checkpoint.json` (or csv/json) with Boltzmann populations of the conformers.

### Arguments

**Positional arguments**

| Argument | Default | Description |
|---|---|---|
| `files` … | required | ORCA/Gaussian output files or CUBE files |

**Options**

| Argument | Default | Description |
|---|---|---|
| `--raw-orbitals` |  | Show orbital numbers instead of frontier labels (H, L, H-1, ...) |
| `--soc-states` `SOC_STATES …` |  | States to show in the SOC matrix (e.g. S0 S1 T1 T2, S0-S3, T1-T5) |
| `--soc-singlets` `SOC_SINGLETS …` |  | Singlet indices to show in the SOC matrix (e.g. 0 1) |
| `--soc-triplets` `SOC_TRIPLETS …` |  | Triplet indices to show in the SOC matrix (e.g. 1 2) |

**Spectra**

| Argument | Default | Description |
|---|---|---|
| `--uv` |  | Plot the UV-Vis spectrum |
| `--ecd` |  | Plot the ECD spectrum |
| `--shift` `SHIFT` | `0.0` | Shift of the excitation energies in eV |
| `--fwhm` `FWHM` | `0.3` | Gaussian broadening FWHM in eV |
| `--x-start` `X_START` | `2.0` | Lower end of the energy window in eV |
| `--x-end` `X_END` | `8.0` | Upper end of the energy window in eV |
| `--save-spectra` |  | Also write the plotted curves as CSV next to each spectrum plot |
| `--save-pickle` |  | Also pickle each spectrum figure (.pickle next to the plot) |
| `--exp` `[KIND=]FILE[:COL] …` |  | Experimental spectrum drawn on every UV/ECD plot: uv=FILE and/or ecd=FILE (KIND may be left out with only --uv or only --ecd); x in nm or eV, y in column COL (0-based, default 1) |

**Charge transfer (DCT)**

| Argument | Default | Description |
|---|---|---|
| `--dct` |  | Compute the difference densities and the charge-transfer distance Δr |
| `--dct-states` `DCT_STATES …` |  | States for the DCT analysis (e.g. S1 T1, S1-S3, T1); all if not given |
| `--dct-threshold` `DCT_THRESHOLD` | `100.0` | Density percentile kept when locating the Δρ centroids (100 = no trimming, as in the Le Bahers D_CT definition) |
| `--ct-threshold` `CT_THRESHOLD` | `2.0` | Δr in Å above which a state is labelled charge transfer |
| `--le-threshold` `LE_THRESHOLD` | `1.5` | Δr in Å below which a state is labelled local excitation |
| `--voxels` `N …` | `60` | Grid points: N on every axis, or NX NY NZ |
| `--padding` `PADDING` | `3.0` | Grid padding around the molecule in Å |
| `--no-save-cube` |  | Do not write the difference-density cube files |
| `--chimerax` |  | Write the ChimeraX commands for the Δρ centroid spheres to <stem>_dct.cxc |

**Orbital grid (ChimeraX)**

| Argument | Default | Description |
|---|---|---|
| `--orbital-grid` |  | Write a multicube of the orbitals of the chosen states and a ChimeraX script (<stem>_grid.py) that lays them out; with --dct also the difference densities |
| `--grid-states` `GRID_STATES …` |  | States for the grid (e.g. S1-S3 T1); default: the 4 lowest in energy |
| `--grid-weight` `GRID_WEIGHT` | `0.1` | Minimum weight of a transition for its orbitals to enter the grid |
| `--grid-frontier` `N` |  | Also HOMO-N ... HOMO and LUMO ... LUMO+N |
| `--grid-orbitals` `I …` |  | 0-based orbital indices (e.g. 14-17 20), instead of the automatic choice |
| `--grid-iso` `GRID_ISO` | `0.02` | Isovalue of the orbitals (a.u.) |
| `--grid-dct-iso` `GRID_DCT_ISO` | `0.002` | Isovalue of the difference densities (a.u.) |
| `--yes` |  | Do not ask before writing the grid (it asks only in an interactive terminal) |

**Transition diagram and state character**

| Argument | Default | Description |
|---|---|---|
| `--transition-diagram` |  | Draw the orbital levels and transitions of the chosen states (<stem>_transitions) |
| `--diagram-states` `STATE …` |  | States of the diagram (e.g. S1-S3 T1); default: the 6 lowest in energy, or only the --diagram-pick ones when that is given |
| `--diagram-pick` `{npi,pipi,ct} …` |  | Add the lowest n→π*, π→π* or charge-transfer (between the --frag fragments) state; needs the MO coefficients |
| `--frag` `ATOMS …` |  | One or two fragments as 0-based atoms (e.g. 1,5,8-10 2,3-4,11-15): %% of each orbital on them and, with two, the charge transfer A→B / B→A of each state |
| `--diagram-weight` `DIAGRAM_WEIGHT` | `0.1` | Minimum weight of a transition to draw its arrow |
| `--diagram-fmin` `DIAGRAM_FMIN` | `0.01` | Oscillator strength below which a state is drawn dashed (dark) |
| `--diagram-labels` `SPEC` |  | Own text on levels, 0-based: 'a51=pi*(C=S),b48=n(S),50=pi' (a/b = alpha/beta, bare index = closed shell or both spins) |

**Thresholds**

| Argument | Default | Description |
|---|---|---|
| `-t`, `--threshold` `THRESHOLD` | `0.2` | Minimum weight of an orbital transition to list it |

**Plot options**

| Argument | Default | Description |
|---|---|---|
| `--fig-format` `{png,svg,pdf,eps}` | `png` | Image format, unless the path already has an extension |
| `--dpi` `DPI` | `300` | Raster resolution of saved plots |
| `--show` |  | Also open the plot in an interactive window |
| `--title` `TEXT` |  | Plot title ('' removes it) |
| `--xlabel` `TEXT` |  | Label of the x axis |
| `--ylabel` `TEXT` |  | Label of the y axis |
| `--xlim` `MIN MAX` |  | Range of the x axis |
| `--ylim` `MIN MAX` |  | Range of the y axis |
| `--colors` `COLOR …` |  | Colours of the plotted series, in order (matplotlib names or #hex) |
| `--linewidth` `W` |  | Line width in points |
| `--linestyle` `{solid,dashed,dotted,dashdot}` |  | Line style |
| `--legend`, `--no-legend` |  | Show or hide the legend (default: decided by the plot) |
| `--grid`, `--no-grid` |  | Show or hide the grid (default: decided by the plot) |
| `--figsize` `W H` |  | Figure size in inches |
| `--font-size` `PT` |  | Base font size in points (titles and labels scale with it) |

**Ensemble averaging**

| Argument | Default | Description |
|---|---|---|
| `-c`, `--checkpoint` `PATH` |  | Checkpoint file (checkpoint.json, or csv/json) with Boltzmann populations for ensemble averaging |
| `--read-boltzmann` `PROTOCOL` |  | Protocol whose populations are read from the checkpoint (default: protocol of each file, or the latest) |
| `-e`, `--energy-term` `{E,EZPVE,H,G}` | `G` | Energy used for on-the-fly Boltzmann weights |
| `-T`, `--temp` `TEMP` | `298.15` | Temperature in K |
| `--individual` |  | Also show per-conformer results next to the ensemble average |

**Output**

| Argument | Default | Description |
|---|---|---|
| `-o`, `--output` `PREFIX` | `spectra` | Prefix of the aggregate spectra (superimposed, ensemble average), relative to the current directory |
| `--out-dir` `DIR` |  | Directory for per-input output files (default: next to each input file) |

Shared by every command: `-v/--verbose`, `-q/--quiet`, `--format {table,json,csv}`, `--table-file PATH` — see [CLI conventions](conventions.md).

## Output

| Kind | Name | When | Description |
|---|---|---|---|
| Terminal | `Excited States Summary (<file>)` | always | One row per state: multiplicity, energy (eV), f, R (1e-40 cgs), <S²> and the orbital transitions with weight above -t |
| Terminal | `Spin-Orbit Coupling (SOC) Matrix (<file>)` | always | SOC between singlets (rows) and triplets (columns), cm⁻¹; only for SOC calculations, filtered by --soc-states/--soc-singlets/--soc-triplets |
| Terminal | `Charge Transfer Distance Analysis (<file>)` | `--dct` | Per state: energy, wavelength, f, Δr (Å) with CT/LE class, CT dipole q_CT·Δr (e·Å), transferred charge q_CT (e) and sum of the transition weights Σw |
| Terminal | `Orbitals of the grid (<file>)` | `--orbital-grid` | Index, cube id (index + 1), H/L label and energy (eV) of each orbital of the grid |
| Terminal | `State Character (<file>)` | `--frag/--diagram-pick` | Per state: energy, f, share of n→π* and π→π* transitions and, with two --frag fragments, A→B, B→A, A loc, B loc; Type = share ≥ 0.5 (CT first), else mixed |
| Terminal | `Orbitals of the diagram (<file>)` | `--transition-diagram` | Index (0-based), [spin], H/L label, type (n, π, π*, σ, σ*), energy (eV) and % on each fragment of every level of the diagram |
| Terminal | `Charge Transfer Distance (CUBE)` | always | Δr (Å), CT dipole q_CT·Δr (e·Å) and grid size of each CUBE input |
| Terminal | `Ensemble Weights (<n> conformers)` | `-c` | Conformer, protocol, file, Boltzmann population (%) and normalized weight (%) |
| Terminal | `Ensemble-Averaged Excited States (Boltzmann Weighted)` | `-c` | Weighted energy, f, R and <S²> per state, transitions of the most populated conformer |
| Terminal | `Ensemble-Averaged Spin-Orbit Coupling (SOC) Matrix (Boltzmann Weighted)` | `-c` | Weighted SOC matrix (cm⁻¹) |
| File | `<stem>_<state>_delta_rho.cube` | `--dct` | Difference density of each state (not with --no-save-cube) |
| File | `<stem>_dct.cxc` | `--chimerax` | ChimeraX script: opens the Δρ cubes (blue +, red −) and the +/− centroid spheres, for --dct or CUBE inputs |
| File | `<stem>_orbitals.cube` | `--orbital-grid` | Multicube of the orbitals of the chosen states (cube ids 1-based = index + 1) |
| File | `<stem>_grid.py` | `--orbital-grid` | ChimeraX script that lays out the orbitals (virtual on top, occupied below) and the Δρ of the states: open it in ChimeraX |
| File | `<plot>.csv` | `--save-spectra` | Normalized curves of every saved spectrum plot, same name: Energy_eV, Wavelength_nm, one column per curve |
| File | `<plot>.pickle` | `--save-pickle` | Pickled matplotlib figure of every saved spectrum plot |
| Plot | `<stem>_transitions.png` | `--transition-diagram` | Orbital levels (one column, or α | β for open shell) with one arrow per transition of the chosen states and a legend |
| Plot | `<stem>_UV.png, <stem>_ECD.png` | `--uv/--ecd` | Spectrum of each file, next to it (or --out-dir); with --exp also the experimental spectrum |
| Plot | `<prefix>_UV_superimposed.png` | `--uv/--ecd` | All files on one plot, only with 2 or more files; prefix from -o (spectra, in the current directory) |
| Plot | `<prefix>_UV_ensemble.png` | `-c --uv/--ecd` | Boltzmann-averaged spectrum (ECD likewise) |

### How to read it

**Excited States Summary**: one row per state with its label, multiplicity, **Energy (eV)**,
**f** (dimensionless), **R** (rotatory strength, 10⁻⁴⁰ cgs, length gauge for both ORCA and
Gaussian: Gaussian's `R(length)` column, not `R(velocity)`), **<S\*\*2>** and the orbital
transitions with their weight, e.g. `H->L (0.99)` (H = HOMO, L = LUMO, H-1 = HOMO−1; α/β marks the
spin in open-shell runs). States are labelled per multiplicity: **S1, S2… T1, T2… D1… Q1…**
(S0 is the ground state), and the same labels are used in the SOC matrix and in `--dct-states`.
To convert: λ (nm) = 1239.84 / E (eV).

* f > 0.1 is a bright transition, f < 0.01 essentially dark. R has a sign: its pattern
  (+/−) is what you compare with an experimental ECD spectrum; for an achiral molecule R ≈ 0.
* <S\*\*2> should be 0 for singlets and 2 for triplets (closed-shell reference); in open-shell
  (UKS) runs a value far from S(S+1) means spin contamination: be careful with that state.
* **SOC matrix**: rows S0, S1…, columns T1, T2…, values in cm⁻¹. ⟨S|H_SO|T⟩ of a few cm⁻¹ is
  typical for organic molecules; tens to hundreds of cm⁻¹ appear with heavy atoms or n→π*/π→π*
  (El-Sayed) state pairs.
* Spectra are **normalised** to a maximum of 1 (shape only, no ε in L mol⁻¹ cm⁻¹), on a wavelength
  axis with energy on top. The ECD bands are weighted by the transition energy (Δε ∝ E·R).
  An experimental spectrum (`--exp`) is normalised on its own inside the plotted window, so Δε,
  mdeg or absorbance all work; only the shape and the sign pattern are compared.
  TD-DFT with hybrid functionals typically overestimates energies by 0.1–0.4 eV, hence `--shift`.
* **D_CT** (Δr, Å): **< 1.5 Å** local excitation (*Local Exc.*), **> 2 Å** charge transfer
  (*Charge Trans.*), in between *Mixed CT/LE* (change with `--le-threshold`/`--ct-threshold`). The
  *Dipole Moment* column is q_CT·Δr in e·Å. A grid that is too coarse or a too small `--padding`
  makes Δr noisy: compare states computed with the same grid.
* **q_CT** (e) is the charge that moves: the integral of the positive part of Δρ (equal to the
  negative part). **Σw** is the sum of the weights of the transitions printed by ORCA/Gaussian, the
  only ones Δρ is built from; Δρ is divided by Σw, so a value well below 1 means that many small
  transitions are missing and q_CT is less reliable. Δr does not depend on this scaling.
* **Orbital grid** (`--orbital-grid`): a table of the orbitals (index, cube id = index + 1, H/L
  label, energy) and, in ChimeraX, one copy of the molecule per orbital: virtual orbitals on top
  (LUMO first), occupied below (HOMO first), Δρ of the states at the bottom. Blue is the positive
  lobe (density gained, for Δρ), red the negative one; a caption lists the states and their
  transitions. Any number of orbitals works, 3 per row; above 12 the command warns that the
  picture gets crowded.
* **Transition diagram**: levels ordered by energy (spacing schematic, energies printed), empty above
  the dashed line, occupied below; ↑↓ electrons (open shell: α ↑ in the left column, β ↓ in the right
  one, an open circle marks the empty β partner of a singly occupied α orbital, SOMO). Each arrow is one
  transition: colour = state, width ∝ weight (ORCA: the weight it prints, already
  normalised; Gaussian: 2c² closed shell, c² open shell), dashed = dark state
  (f < `--diagram-fmin`). Level labels: 0-based index, H/L name, type, % on the fragments, energy.
* **Orbital type** (from the MO coefficients, C² analysis as frog-mo): **π/π\*** when ≥ 60% of the MO
  is in p functions perpendicular to the local plane of unsaturated atoms (sp2/sp C, N, B; carbonyl O/S;
  lone-pair N/O/S conjugated with them), **n** for an occupied MO with < 40% π and ≥ 40% on one
  heteroatom (N, O, S, P, halogens), otherwise σ/σ\*. The local plane is that of each atom and its
  bonded neighbours, so twisted molecules work; strongly pyramidal or cumulated (allene, alkyne)
  systems are less reliable. **State character** = share of the transition weights going n→π\*,
  π→π\*, and with two fragments A→B (Σ w·p_A(donor)·p_B(acceptor)), B→A, A loc, B loc. Type: CT
  A→B / B→A if that share is ≥ 0.5, else n→π\* or π→π\* if ≥ 0.5, else *mixed*. Checked on
  formaldehyde (S1 n→π\*, bright π→π\* higher up) and on a benzene–TCNE complex (S1/S2 CT benzene→TCNE).
* An output whose TD-DFT part did not finish has no states: no table is printed (the UV/ECD
  plots are then empty). Check that the job ended normally.

Example (`soc.out`, PBE0/def2-TZVPP, `nroots 1`, `triplets true`, `dosoc true`): S1 2.778 eV,
f 0.080, R 20.696, `H->L (0.99)`; T1 2.506 eV, <S\*\*2> 2.000; SOC S0–T1 6.857 cm⁻¹ and S1–T1
1.040 cm⁻¹. Water (B3LYP/def2-TZVPP, `--dct --voxels 40`): S1 7.577 eV, f 0.034, Δr 0.86 Å
(Local Exc.).

## Step by step

1. Run `frog-tddft job.out` to print the excited-state table (and the SOC matrix if the job had `dosoc true`); lower `-t` (default 0.20) to see more orbital transitions per state, `--raw-orbitals` to see MO numbers instead of H/L labels.
2. Plot spectra with `--uv` and/or `--ecd`: the files `<stem>_UV.png` / `<stem>_ECD.png` go next to the output (or `--out-dir`). Adjust the band width with `--fwhm` (eV, default 0.3), shift all energies with `--shift` (eV, e.g. −0.2 to match experiment), set the window with `--x-start`/`--x-end` (eV, default 2–8 eV = 620–155 nm), and add `--save-spectra` to get the curves as CSV.
3. Compare with experiment: `--exp ecd=exp_cd.txt` (and/or `uv=exp_uv.txt`) draws the measured spectrum in black on every ECD (UV) plot, normalised on its own in the plotted window. The file is plain text with x in nm (or eV) in the first column and y in the second; `ecd=jasco.txt:2` takes y from column 2 (0-based). Header lines are skipped; with only `--ecd` (or only `--uv`) the `ecd=` can be left out.
4. Several files (e.g. functionals, or conformers) → one plot each plus a superimposed plot `spectra_UV_superimposed.png` (prefix from `-o`); with `-c checkpoint.json` the states and the spectrum are Boltzmann-averaged (`spectra_UV_ensemble.png`).
5. Charge-transfer analysis: `--dct` for all states, or `--dct --dct-states S1-S3 T1` for some of them, with the same labels as the table; `--voxels` sets the grid (60 points per axis by default, or `--voxels NX NY NZ`), `--chimerax` writes a ChimeraX script that opens the Δρ cubes and draws the +/− centroids, `--no-save-cube` skips the Δρ cube files (they are still written when `--chimerax` or `--orbital-grid` need them).
6. Orbital figure: `--orbital-grid` writes `<stem>_orbitals.cube` (one multicube) and `<stem>_grid.py`; open the script in ChimeraX (`open job_grid.py`, kept next to the cubes). The orbitals are those of the transitions with weight ≥ `--grid-weight` (0.10) in the states of `--grid-states` (default: the 4 lowest), plus HOMO−N … LUMO+N with `--grid-frontier N`; `--grid-orbitals 14-17 20` gives them by hand instead. In a terminal the command lists them and asks before writing (Enter = write, `n` = cancel, or type other indices); `--yes` skips the question. Add `--dct` to show the Δρ of the `--dct-states` in a bottom row.
7. Restrict the SOC matrix to the states you care about with `--soc-states S0 S1 T1 T2` (ranges like `T1-T5` work).
8. Transition diagram: `--transition-diagram` writes `<stem>_transitions.png` (`--fig-format svg` for a vector figure) with the orbital levels of the 6 lowest states (or `--diagram-states S1-S3 T1`) and one arrow per transition with weight ≥ `--diagram-weight` (0.10). `--diagram-labels 'a51=π*(C=S),b48=n(S)'` adds your own text to levels (0-based, a/b = α/β).
9. State character (needs the MO coefficients, as `--dct`): `--diagram-pick npi pipi` finds the lowest n→π* and π→π* states by itself; `--frag 1,5,8-10 2,3-4,11-15` gives two fragments (0-based atoms) and `--diagram-pick ct` the lowest charge-transfer state between them. The `State Character` table lists every state; with `--diagram-pick` and no `--diagram-states` the diagram shows only the picked states.

## Real example

```{include} _examples/frog-tddft.md
```

## Full reference

Every option, as printed by `frog-tddft --help`:

:::{dropdown} `frog-tddft --help`
```text
usage: frog-tddft [-h] [-v] [-q] [--format {table,json,csv}] [--table-file PATH] [-c PATH]
                  [--read-boltzmann PROTOCOL] [-e {E,EZPVE,H,G}] [-T TEMP] [--individual]
                  [-t THRESHOLD] [--raw-orbitals] [--soc-states SOC_STATES [SOC_STATES ...]]
                  [--soc-singlets SOC_SINGLETS [SOC_SINGLETS ...]]
                  [--soc-triplets SOC_TRIPLETS [SOC_TRIPLETS ...]] [--uv] [--ecd] [--shift SHIFT]
                  [--fwhm FWHM] [--x-start X_START] [--x-end X_END] [--save-spectra]
                  [--save-pickle] [--exp [KIND=]FILE[:COL] [[KIND=]FILE[:COL] ...]] [--dct]
                  [--dct-states DCT_STATES [DCT_STATES ...]] [--dct-threshold DCT_THRESHOLD]
                  [--ct-threshold CT_THRESHOLD] [--le-threshold LE_THRESHOLD] [--voxels N [N ...]]
                  [--padding PADDING] [--no-save-cube] [--chimerax] [--orbital-grid]
                  [--grid-states GRID_STATES [GRID_STATES ...]] [--grid-weight GRID_WEIGHT]
                  [--grid-frontier N] [--grid-orbitals I [I ...]] [--grid-iso GRID_ISO]
                  [--grid-dct-iso GRID_DCT_ISO] [--yes] [--transition-diagram]
                  [--diagram-states STATE [STATE ...]]
                  [--diagram-pick {npi,pipi,ct} [{npi,pipi,ct} ...]] [--frag ATOMS [ATOMS ...]]
                  [--diagram-weight DIAGRAM_WEIGHT] [--diagram-fmin DIAGRAM_FMIN]
                  [--diagram-labels SPEC] [-o PREFIX] [--out-dir DIR]
                  [--fig-format {png,svg,pdf,eps}] [--dpi DPI] [--show] [--title TEXT]
                  [--xlabel TEXT] [--ylabel TEXT] [--xlim MIN MAX] [--ylim MIN MAX]
                  [--colors COLOR [COLOR ...]] [--linewidth W]
                  [--linestyle {solid,dashed,dotted,dashdot}] [--legend | --no-legend]
                  [--grid | --no-grid] [--figsize W H] [--font-size PT]
                  files [files ...]

Summarise TD-DFT excited states, SOC and charge transfer, and plot UV/ECD spectra.

Reads ORCA or Gaussian outputs: one table of excited states per file (energy, oscillator and
rotatory strength, <S²>, dominant orbital transitions) and the SOC matrix when present. --dct
computes the excited-state density differences on a grid and the charge-transfer distance Δr; CUBE
inputs are analysed directly. --uv/--ecd broaden the transitions with Gaussians and save the
spectra; with -c the excited states, SOC and spectra are Boltzmann averaged over the conformers.

positional arguments:
  files                         ORCA/Gaussian output files or CUBE files

options:
  -h, --help                    show this help message and exit
  --raw-orbitals                Show orbital numbers instead of frontier labels (H, L, H-1, ...)
  --soc-states SOC_STATES [SOC_STATES ...]
                                States to show in the SOC matrix (e.g. S0 S1 T1 T2, S0-S3, T1-T5)
  --soc-singlets SOC_SINGLETS [SOC_SINGLETS ...]
                                Singlet indices to show in the SOC matrix (e.g. 0 1)
  --soc-triplets SOC_TRIPLETS [SOC_TRIPLETS ...]
                                Triplet indices to show in the SOC matrix (e.g. 1 2)

spectra:
  --uv                          Plot the UV-Vis spectrum
  --ecd                         Plot the ECD spectrum
  --shift SHIFT                 Shift of the excitation energies in eV (default: 0.0)
  --fwhm FWHM                   Gaussian broadening FWHM in eV (default: 0.3)
  --x-start X_START             Lower end of the energy window in eV (default: 2.0)
  --x-end X_END                 Upper end of the energy window in eV (default: 8.0)
  --save-spectra                Also write the plotted curves as CSV next to each spectrum plot
  --save-pickle                 Also pickle each spectrum figure (.pickle next to the plot)
  --exp [KIND=]FILE[:COL] [[KIND=]FILE[:COL] ...]
                                Experimental spectrum drawn on every UV/ECD plot: uv=FILE and/or
                                ecd=FILE (KIND may be left out with only --uv or only --ecd); x in
                                nm or eV, y in column COL (0-based, default 1)

charge transfer (DCT):
  --dct                         Compute the difference densities and the charge-transfer distance
                                Δr
  --dct-states DCT_STATES [DCT_STATES ...]
                                States for the DCT analysis (e.g. S1 T1, S1-S3, T1); all if not
                                given
  --dct-threshold DCT_THRESHOLD
                                Density percentile kept when locating the Δρ centroids (100 = no
                                trimming, as in the Le Bahers D_CT definition) (default: 100.0)
  --ct-threshold CT_THRESHOLD   Δr in Å above which a state is labelled charge transfer (default:
                                2.0)
  --le-threshold LE_THRESHOLD   Δr in Å below which a state is labelled local excitation (default:
                                1.5)
  --voxels N [N ...]            Grid points: N on every axis, or NX NY NZ (default: 60)
  --padding PADDING             Grid padding around the molecule in Å (default: 3.0)
  --no-save-cube                Do not write the difference-density cube files
  --chimerax                    Write the ChimeraX commands for the Δρ centroid spheres to
                                <stem>_dct.cxc

orbital grid (ChimeraX):
  --orbital-grid                Write a multicube of the orbitals of the chosen states and a
                                ChimeraX script (<stem>_grid.py) that lays them out; with --dct
                                also the difference densities
  --grid-states GRID_STATES [GRID_STATES ...]
                                States for the grid (e.g. S1-S3 T1); default: the 4 lowest in
                                energy
  --grid-weight GRID_WEIGHT     Minimum weight of a transition for its orbitals to enter the grid
                                (default: 0.1)
  --grid-frontier N             Also HOMO-N ... HOMO and LUMO ... LUMO+N
  --grid-orbitals I [I ...]     0-based orbital indices (e.g. 14-17 20), instead of the automatic
                                choice
  --grid-iso GRID_ISO           Isovalue of the orbitals (a.u.) (default: 0.02)
  --grid-dct-iso GRID_DCT_ISO   Isovalue of the difference densities (a.u.) (default: 0.002)
  --yes                         Do not ask before writing the grid (it asks only in an interactive
                                terminal)

transition diagram and state character:
  --transition-diagram          Draw the orbital levels and transitions of the chosen states
                                (<stem>_transitions)
  --diagram-states STATE [STATE ...]
                                States of the diagram (e.g. S1-S3 T1); default: the 6 lowest in
                                energy, or only the --diagram-pick ones when that is given
  --diagram-pick {npi,pipi,ct} [{npi,pipi,ct} ...]
                                Add the lowest n→π*, π→π* or charge-transfer (between the --frag
                                fragments) state; needs the MO coefficients
  --frag ATOMS [ATOMS ...]      One or two fragments as 0-based atoms (e.g. 1,5,8-10 2,3-4,11-15):
                                % of each orbital on them and, with two, the charge transfer A→B /
                                B→A of each state
  --diagram-weight DIAGRAM_WEIGHT
                                Minimum weight of a transition to draw its arrow (default: 0.1)
  --diagram-fmin DIAGRAM_FMIN   Oscillator strength below which a state is drawn dashed (dark)
                                (default: 0.01)
  --diagram-labels SPEC         Own text on levels, 0-based: 'a51=pi*(C=S),b48=n(S),50=pi' (a/b =
                                alpha/beta, bare index = closed shell or both spins)

thresholds:
  -t THRESHOLD, --threshold THRESHOLD
                                Minimum weight of an orbital transition to list it (default: 0.2)

plot options:
  --fig-format {png,svg,pdf,eps}
                                Image format, unless the path already has an extension (default:
                                png)
  --dpi DPI                     Raster resolution of saved plots (default: 300)
  --show                        Also open the plot in an interactive window
  --title TEXT                  Plot title ('' removes it)
  --xlabel TEXT                 Label of the x axis
  --ylabel TEXT                 Label of the y axis
  --xlim MIN MAX                Range of the x axis
  --ylim MIN MAX                Range of the y axis
  --colors COLOR [COLOR ...]    Colours of the plotted series, in order (matplotlib names or #hex)
  --linewidth W                 Line width in points
  --linestyle {solid,dashed,dotted,dashdot}
                                Line style
  --legend, --no-legend         Show or hide the legend (default: decided by the plot)
  --grid, --no-grid             Show or hide the grid (default: decided by the plot)
  --figsize W H                 Figure size in inches
  --font-size PT                Base font size in points (titles and labels scale with it)

ensemble averaging:
  -c PATH, --checkpoint PATH    Checkpoint file (checkpoint.json, or csv/json) with Boltzmann
                                populations for ensemble averaging
  --read-boltzmann PROTOCOL     Protocol whose populations are read from the checkpoint (default:
                                protocol of each file, or the latest)
  -e {E,EZPVE,H,G}, --energy-term {E,EZPVE,H,G}
                                Energy used for on-the-fly Boltzmann weights (default: G)
  -T TEMP, --temp TEMP          Temperature in K (default: 298.15)
  --individual                  Also show per-conformer results next to the ensemble average

output:
  -v, --verbose                 Enable debug output
  -q, --quiet                   Suppress banner, info and saved-file messages
  --format {table,json,csv}     Format of the tables printed on stdout (default: table)
  --table-file PATH             Also write all tables to PATH (.json, .csv or .txt; otherwise the
                                --format is used)
  -o PREFIX, --output PREFIX    Prefix of the aggregate spectra (superimposed, ensemble average),
                                relative to the current directory (default: spectra)
  --out-dir DIR                 Directory for per-input output files (default: next to each input
                                file)

outputs:
  terminal (stdout; --format table|json|csv, --table-file PATH):
    Excited States Summary (<file>)
                                One row per state: multiplicity, energy (eV), f, R (1e-40 cgs),
                                <S²> and the orbital transitions with weight above -t
    Spin-Orbit Coupling (SOC) Matrix (<file>)
                                SOC between singlets (rows) and triplets (columns), cm⁻¹; only for
                                SOC calculations, filtered by --soc-states/--soc-singlets/--soc-
                                triplets
    Charge Transfer Distance Analysis (<file>)
                                [--dct] Per state: energy, wavelength, f, Δr (Å) with CT/LE class,
                                CT dipole q_CT·Δr (e·Å), transferred charge q_CT (e) and sum of
                                the transition weights Σw
    Orbitals of the grid (<file>)
                                [--orbital-grid] Index, cube id (index + 1), H/L label and energy
                                (eV) of each orbital of the grid
    State Character (<file>)    [--frag/--diagram-pick] Per state: energy, f, share of n→π* and
                                π→π* transitions and, with two --frag fragments, A→B, B→A, A loc,
                                B loc; Type = share ≥ 0.5 (CT first), else mixed
    Orbitals of the diagram (<file>)
                                [--transition-diagram] Index (0-based), [spin], H/L label, type
                                (n, π, π*, σ, σ*), energy (eV) and % on each fragment of every
                                level of the diagram
    Charge Transfer Distance (CUBE)
                                Δr (Å), CT dipole q_CT·Δr (e·Å) and grid size of each CUBE input
    Ensemble Weights (<n> conformers)
                                [-c] Conformer, protocol, file, Boltzmann population (%) and
                                normalized weight (%)
    Ensemble-Averaged Excited States (Boltzmann Weighted)
                                [-c] Weighted energy, f, R and <S²> per state, transitions of the
                                most populated conformer
    Ensemble-Averaged Spin-Orbit Coupling (SOC) Matrix (Boltzmann Weighted)
                                [-c] Weighted SOC matrix (cm⁻¹)
  files (next to each input, or --out-dir):
    <stem>_<state>_delta_rho.cube
                                [--dct] Difference density of each state (not with --no-save-cube)
    <stem>_dct.cxc              [--chimerax] ChimeraX script: opens the Δρ cubes (blue +, red −)
                                and the +/− centroid spheres, for --dct or CUBE inputs
    <stem>_orbitals.cube        [--orbital-grid] Multicube of the orbitals of the chosen states
                                (cube ids 1-based = index + 1)
    <stem>_grid.py              [--orbital-grid] ChimeraX script that lays out the orbitals
                                (virtual on top, occupied below) and the Δρ of the states: open it
                                in ChimeraX
    <plot>.csv                  [--save-spectra] Normalized curves of every saved spectrum plot,
                                same name: Energy_eV, Wavelength_nm, one column per curve
    <plot>.pickle               [--save-pickle] Pickled matplotlib figure of every saved spectrum
                                plot
  plots (saved, not shown; --fig-format, --dpi, --show):
    <stem>_transitions.png      [--transition-diagram] Orbital levels (one column, or α | β for
                                open shell) with one arrow per transition of the chosen states and
                                a legend
    <stem>_UV.png, <stem>_ECD.png
                                [--uv/--ecd] Spectrum of each file, next to it (or --out-dir);
                                with --exp also the experimental spectrum
    <prefix>_UV_superimposed.png
                                [--uv/--ecd] All files on one plot, only with 2 or more files;
                                prefix from -o (spectra, in the current directory)
    <prefix>_UV_ensemble.png    [-c --uv/--ecd] Boltzmann-averaged spectrum (ECD likewise)

examples:
  frog-tddft tddft.out -t 0.1
      Excited states with transitions of weight above 0.1
  frog-tddft conf_*/tddft.out --uv --ecd --fwhm 0.25 --shift -0.2 --save-spectra
      Per-file and superimposed spectra, plus their curves as CSV
  frog-tddft conf_*/tddft.out -c checkpoint.json --ecd --shift -0.2 --exp exp_cd.txt
      Boltzmann-averaged ECD spectrum compared with the experimental one
  frog-tddft tddft.out --uv --ecd --exp uv=jasco.txt:3 ecd=jasco.txt:1
      UV and ECD from the same instrument file (CD in column 1, absorbance in column 3)
  frog-tddft tddft.out --dct --dct-states S1-S3 T1 --chimerax --out-dir dct
      Charge-transfer distance of S1-S3 and T1, cubes and ChimeraX script in dct/
  frog-tddft tddft.out --orbital-grid --dct --dct-states S1 S2 --voxels 60
      Orbital multicube, Δρ of S1 and S2, and <stem>_grid.py to open in ChimeraX
  frog-tddft td.log --transition-diagram --diagram-pick npi pipi --fig-format svg
      Diagram of the lowest n→π* and π→π* states, as SVG
  frog-tddft td.out --transition-diagram --frag 1,5,8-10 2,3-4,11-15 --diagram-pick ct
      Charge transfer between two fragments: State Character table and the lowest CT state

Data go to stdout, messages to stderr. Atom indices are 0-based unless stated otherwise.
Step-by-step guide (what it is for, what you need, what to expect): docs/cli/frog-tddft.md.
```
:::
