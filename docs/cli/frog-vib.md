(frog-vib)=
# frog-vib

{bdg-warning}`Spectroscopy & grids` Plot IR and VCD spectra from frequency calculations and compare them with experiment.

## What it does

A frequency calculation gives the vibrational modes of a molecule: their wavenumbers, how strongly
each one absorbs infrared light (**IR** intensity) and, for a chiral molecule, the sign and size of its
**VCD** band (rotational strength). This command lists the modes and draws the IR and VCD spectra, on
their own, overlaid for several files (functionals, conformers), **Boltzmann-averaged** over a
conformer ensemble and next to the **experimental** spectrum. Comparing the sign pattern of the
computed and measured VCD is the standard way to assign the absolute configuration.

## How it works

```{include} _parts/frog-vib/how_it_works.md
```

## Input

An **ORCA output of a frequency calculation** (`! Freq` or `! NumFreq`; the IR table is printed
automatically; for VCD add `%freq vcd true end`, ORCA 5 or later) or a **Gaussian** output of
`freq` (`freq=vcd` for VCD). The geometry should be a minimum: imaginary modes are left out of the
spectra and reported. For `--exp`, a text file with the wavenumber (cm⁻¹) in the first column and the
absorbance, ε or ΔA/Δε in another one (header lines are skipped). For `-c`, a `checkpoint.json` (or
csv/json) with the Boltzmann populations of the conformers.

### Arguments

**Positional arguments**

| Argument | Default | Description |
|---|---|---|
| `files` … | required | ORCA/Gaussian frequency output files |

**Spectra**

| Argument | Default | Description |
|---|---|---|
| `--ir` |  | Plot the IR spectrum |
| `--vcd` |  | Plot the VCD spectrum |
| `--scale` `SCALE` | `1.0` | Scaling factor of the harmonic frequencies (e.g. 0.97) |
| `--fwhm` `FWHM` | `10.0` | Band width (FWHM) in cm⁻¹ |
| `--line-shape` `{gaussian,lorentzian}` | `lorentzian` | Band shape |
| `--x-start` `X_START` | `400.0` | Lower end of the wavenumber window in cm⁻¹ |
| `--x-end` `X_END` | `4000.0` | Upper end of the wavenumber window in cm⁻¹ |
| `--exp` `[KIND=]FILE[:COL] …` |  | Experimental spectrum drawn on every IR/VCD plot: ir=FILE and/or vcd=FILE (KIND may be left out with only --ir or only --vcd); x in cm⁻¹, y in column COL (0-based, default 1) |
| `--save-spectra` |  | Also write the plotted curves as CSV next to each spectrum plot |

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
| Terminal | `Vibrational Modes (<file>)` | always | One row per mode: number, frequency (cm⁻¹), scaled frequency (with --scale), IR intensity (km/mol) and VCD rotational strength (1e-44 esu²cm²) when printed |
| Terminal | `Ensemble Weights (<n> conformers)` | `-c` | Conformer, protocol, file, Boltzmann population (%) and normalized weight (%) |
| File | `<plot>.csv` | `--save-spectra` | Normalized curves of every saved spectrum plot, same name: Wavenumber_cm-1, one column per curve |
| Plot | `<stem>_IR.png, <stem>_VCD.png` | `--ir/--vcd` | Spectrum of each file, next to it (or --out-dir); with --exp also the experimental spectrum |
| Plot | `<prefix>_IR_superimposed.png` | `--ir/--vcd` | All files on one plot, only with 2 or more files; prefix from -o (spectra, in the current directory) |
| Plot | `<prefix>_IR_ensemble.png` | `-c --ir/--vcd` | Boltzmann-averaged spectrum (VCD likewise) |

### How to read it

**Vibrational Modes**: mode number as printed by the program (ORCA counts from 0 including the
6 translations/rotations, so the first vibration is mode 6; Gaussian counts the vibrations from 1),
**Freq (cm⁻¹)**, **Scaled** (with `--scale`), **IR (km/mol)** and **VCD R (1e-44 esu²cm²)**.

* IR intensities above ~100 km/mol are strong bands (the C=O stretch near 1700 cm⁻¹ is often the
  strongest); VCD rotational strengths of a few units are typical, and their **sign** is what is
  compared with the experiment. An achiral molecule has no VCD.
* Spectra are **normalised** to a maximum of 1 in the plotted window (shape only); the experimental
  spectrum is normalised on its own, so absorbance, ε or ΔA all work. The wavenumber axis runs from
  high (left) to low (right), as in spectrometers. The VCD bands are weighted by the frequency
  (Δε ∝ ν̃·R).
* Harmonic frequencies are too high by 2–5%: use `--scale` (e.g. 0.96–0.98 for hybrid functionals)
  before comparing peak positions. Lorentzian bands of 8–15 cm⁻¹ match solution spectra.
* A warning about **imaginary modes** means the geometry is not a minimum: those modes are not in the
  spectrum (ORCA does not print them in its IR table) and the structure should be re-optimised.

## Step by step

1. Run `frog-vib freq.out` to print the table of modes (frequency, IR intensity in km/mol, VCD rotational strength).
2. Plot with `--ir` and/or `--vcd`: `<stem>_IR.png` / `<stem>_VCD.png` go next to the output (or `--out-dir`). Scale the harmonic frequencies with `--scale` (e.g. 0.97 for B3LYP), set the band width with `--fwhm` (cm⁻¹, default 10), the window with `--x-start`/`--x-end` (cm⁻¹, default 400–4000; 900–1800 for a typical VCD), and add `--save-spectra` to get the curves as CSV.
3. Compare with experiment: `--exp vcd=exp_vcd.txt` (and/or `ir=exp_ir.txt`) draws the measured spectrum in black on every VCD (IR) plot; `vcd=data.txt:2` takes y from column 2 (0-based). With only `--ir` (or only `--vcd`) the `vcd=` can be left out.
4. Several files → one plot each plus `spectra_IR_superimposed.png` (prefix from `-o`); with `-c checkpoint.json` the spectrum is Boltzmann-averaged (`spectra_VCD_ensemble.png`), `--individual` keeps the per-file plots too.

## Real example

```{include} _examples/frog-vib.md
```

## Full reference

Every option, as printed by `frog-vib --help`:

:::{dropdown} `frog-vib --help`
```text
usage: frog-vib [-h] [-v] [-q] [--format {table,json,csv}] [--table-file PATH] [-c PATH]
                [--read-boltzmann PROTOCOL] [-e {E,EZPVE,H,G}] [-T TEMP] [--individual] [--ir]
                [--vcd] [--scale SCALE] [--fwhm FWHM] [--line-shape {gaussian,lorentzian}]
                [--x-start X_START] [--x-end X_END] [--exp [KIND=]FILE[:COL] [[KIND=]FILE[:COL]
                ...]] [--save-spectra] [-o PREFIX] [--out-dir DIR]
                [--fig-format {png,svg,pdf,eps}] [--dpi DPI] [--show] [--title TEXT]
                [--xlabel TEXT] [--ylabel TEXT] [--xlim MIN MAX] [--ylim MIN MAX]
                [--colors COLOR [COLOR ...]] [--linewidth W]
                [--linestyle {solid,dashed,dotted,dashdot}] [--legend | --no-legend]
                [--grid | --no-grid] [--figsize W H] [--font-size PT]
                files [files ...]

Plot IR and VCD spectra from frequency calculations and compare them with experiment.

Reads ORCA or Gaussian frequency outputs: one table of the vibrational modes per file (frequency,
IR intensity, VCD rotational strength). --ir/--vcd broaden the sticks with Lorentzians (or
Gaussians) and save the spectra; --exp draws a measured spectrum on the same axes; with -c the
spectra are Boltzmann averaged over the conformers.

positional arguments:
  files                         ORCA/Gaussian frequency output files

options:
  -h, --help                    show this help message and exit

spectra:
  --ir                          Plot the IR spectrum
  --vcd                         Plot the VCD spectrum
  --scale SCALE                 Scaling factor of the harmonic frequencies (e.g. 0.97) (default:
                                1.0)
  --fwhm FWHM                   Band width (FWHM) in cm⁻¹ (default: 10.0)
  --line-shape {gaussian,lorentzian}
                                Band shape (default: lorentzian)
  --x-start X_START             Lower end of the wavenumber window in cm⁻¹ (default: 400.0)
  --x-end X_END                 Upper end of the wavenumber window in cm⁻¹ (default: 4000.0)
  --exp [KIND=]FILE[:COL] [[KIND=]FILE[:COL] ...]
                                Experimental spectrum drawn on every IR/VCD plot: ir=FILE and/or
                                vcd=FILE (KIND may be left out with only --ir or only --vcd); x in
                                cm⁻¹, y in column COL (0-based, default 1)
  --save-spectra                Also write the plotted curves as CSV next to each spectrum plot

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
    Vibrational Modes (<file>)  One row per mode: number, frequency (cm⁻¹), scaled frequency (with
                                --scale), IR intensity (km/mol) and VCD rotational strength (1e-44
                                esu²cm²) when printed
    Ensemble Weights (<n> conformers)
                                [-c] Conformer, protocol, file, Boltzmann population (%) and
                                normalized weight (%)
  files (next to each input, or --out-dir):
    <plot>.csv                  [--save-spectra] Normalized curves of every saved spectrum plot,
                                same name: Wavenumber_cm-1, one column per curve
  plots (saved, not shown; --fig-format, --dpi, --show):
    <stem>_IR.png, <stem>_VCD.png
                                [--ir/--vcd] Spectrum of each file, next to it (or --out-dir);
                                with --exp also the experimental spectrum
    <prefix>_IR_superimposed.png
                                [--ir/--vcd] All files on one plot, only with 2 or more files;
                                prefix from -o (spectra, in the current directory)
    <prefix>_IR_ensemble.png    [-c --ir/--vcd] Boltzmann-averaged spectrum (VCD likewise)

examples:
  frog-vib freq.out
      Table of the modes with IR intensity and VCD rotational strength
  frog-vib freq.out --ir --scale 0.97 --fwhm 12 --exp ir_exp.txt
      Scaled IR spectrum compared with the experimental one
  frog-vib conf_*/freq.out -c checkpoint.json --vcd --x-start 900 --x-end 1800 --exp vcd_exp.txt
      Boltzmann-averaged VCD spectrum in the fingerprint region, with the experiment

Data go to stdout, messages to stderr. Atom indices are 0-based unless stated otherwise.
Step-by-step guide (what it is for, what you need, what to expect): docs/cli/frog-vib.md.
```
:::
