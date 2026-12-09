(frog-plot)=
# frog-plot

{bdg-warning}`Spectroscopy & grids` Plot x-y data files (experimental spectra, CSV tables) with the FROG plot style.

## What it does

Measured data (a UV-Vis, CD, IR or VCD spectrum from the spectrometer, a titration, a kinetic trace)
often has to go in the same paper or slide as figures made by FROG. This command draws any x-y text
file with the same fonts, line widths, colours and plot options as every other FROG plot, and with
`--spectrum` uses exactly the axes of the computed spectra of `frog-tddft` and `frog-vib`, so
experimental and computed figures match side by side.

## How it works

```{include} _parts/frog-plot/how_it_works.md
```

## Input

One or more **text files with columns of numbers**: the export of a spectrometer (JASCO, Agilent,
Bruker, …), a CSV written by Excel or by another FROG command (`--save-spectra`). Separators may be
tabs, commas, semicolons or blanks (a comma is read as decimal mark in tab/semicolon files); header
lines and trailing metadata are skipped. You need to know which column holds x and which y
(0-based: 0 is the first column).

### Arguments

**Positional arguments**

| Argument | Default | Description |
|---|---|---|
| `files` … | required | Text/CSV files with columns of numbers |

**Options**

| Argument | Default | Description |
|---|---|---|
| `--x-col` `X_COL` | `0` | Column of x (0-based) |
| `--y-col` `COL …` | `1` | Column(s) of y (0-based); several give several curves per file |
| `--labels` `TEXT …` |  | Legend labels, one per curve in order (default: file or column names) |
| `--spectrum` `{ecd,ir,uv,vcd}` |  | Draw as a spectrum with the axes of frog-tddft (uv, ecd) or frog-vib (ir, vcd) |
| `--normalize`, `--no-normalize` |  | Scale each curve to a maximum \|y\| of 1 (default: on with --spectrum) |
| `--points` |  | Draw the data as points instead of lines |
| `--invert-x` |  | Reverse the x axis (high values on the left) |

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

**Output**

| Argument | Default | Description |
|---|---|---|
| `-o`, `--output` `PATH` |  | Plot path (default: <stem>_plot.png, or xy_plot.png for several files, in the current directory) |

Shared by every command: `-v/--verbose`, `-q/--quiet` — see [CLI conventions](conventions.md).

## Output

| Kind | Name | When | Description |
|---|---|---|---|
| Plot | `<stem>_plot.png` | always | All curves on one plot, in the current directory (path from -o; xy_plot.png for several files) |

### How to read it

One figure with one curve per file (and per `--y-col`), labelled with the file name or the column
name, saved as PNG (or `--fig-format svg/pdf/eps`, `--dpi` for raster resolution).

* Rows are sorted by x, so files exported from high to low wavelength are drawn correctly.
* With `--spectrum` every curve is normalised to a maximum |y| of 1 (sign kept for ECD/VCD) inside
  `--xlim` when given; `--no-normalize` keeps the raw values (mdeg, absorbance, …) and the y label
  becomes *Intensity* (change it with `--ylabel`).
* For UV/ECD an x column whose values are all below 20 is taken as energy in eV and converted to nm.
* *no numeric data found* means that no row could be read as numbers: check the separator, or that
  the file is not a binary instrument format (export it as text/CSV first).

## Step by step

1. Plot the second column against the first: `frog-plot data.txt` writes `data_plot.png` in the current directory (`-o figure.svg` to choose name and format).
2. Pick columns with `--x-col` and `--y-col` (0-based; several `--y-col` give several curves), name the curves with `--labels`, and use the shared options (`--xlabel`, `--xlim`, `--colors`, `--figsize`, …) to finish the figure.
3. For a spectrum use `--spectrum uv`, `ecd`, `ir` or `vcd`: the axis labels, the energy axis on top (UV/ECD, x in nm or eV), the reversed wavenumber axis (IR/VCD), the zero line (ECD/VCD) and the normalisation are those of `frog-tddft`/`frog-vib`.
4. Other options: `--normalize` scales each curve to a maximum of 1, `--points` draws the data as points, `--invert-x` reverses the x axis.

## Real example

```{include} _examples/frog-plot.md
```

## Full reference

Every option, as printed by `frog-plot --help`:

:::{dropdown} `frog-plot --help`
```text
usage: frog-plot [-h] [-v] [-q] [--x-col X_COL] [--y-col COL [COL ...]] [--labels TEXT [TEXT ...]]
                 [--spectrum {ecd,ir,uv,vcd}] [--normalize | --no-normalize] [--points]
                 [--invert-x] [-o PATH] [--fig-format {png,svg,pdf,eps}] [--dpi DPI] [--show]
                 [--title TEXT] [--xlabel TEXT] [--ylabel TEXT] [--xlim MIN MAX] [--ylim MIN MAX]
                 [--colors COLOR [COLOR ...]] [--linewidth W]
                 [--linestyle {solid,dashed,dotted,dashdot}] [--legend | --no-legend]
                 [--grid | --no-grid] [--figsize W H] [--font-size PT]
                 files [files ...]

Plot x-y data files (experimental spectra, CSV tables) with the FROG plot style.

Each file is a text table (tab, comma, semicolon or blank separated; header lines skipped). One
curve per file and per --y-col. With --spectrum uv/ecd/ir/vcd the axes are those of frog-tddft and
frog-vib (wavelength with energy on top, or wavenumber from high to low, normalized curves), so an
experimental spectrum gets the same figure as the computed ones.

positional arguments:
  files                         Text/CSV files with columns of numbers

options:
  -h, --help                    show this help message and exit
  --x-col X_COL                 Column of x (0-based) (default: 0)
  --y-col COL [COL ...]         Column(s) of y (0-based); several give several curves per file
                                (default: [1])
  --labels TEXT [TEXT ...]      Legend labels, one per curve in order (default: file or column
                                names)
  --spectrum {ecd,ir,uv,vcd}    Draw as a spectrum with the axes of frog-tddft (uv, ecd) or frog-
                                vib (ir, vcd)
  --normalize, --no-normalize   Scale each curve to a maximum |y| of 1 (default: on with
                                --spectrum)
  --points                      Draw the data as points instead of lines
  --invert-x                    Reverse the x axis (high values on the left)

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

output:
  -v, --verbose                 Enable debug output
  -q, --quiet                   Suppress banner, info and saved-file messages
  -o PATH, --output PATH        Plot path (default: <stem>_plot.png, or xy_plot.png for several
                                files, in the current directory)

outputs:
  plots (saved, not shown; --fig-format, --dpi, --show):
    <stem>_plot.png             All curves on one plot, in the current directory (path from -o;
                                xy_plot.png for several files)

examples:
  frog-plot exp_cd.txt --spectrum ecd -o exp_ecd.svg
      Experimental ECD spectrum with the axes of frog-tddft --ecd
  frog-plot jasco.txt --x-col 0 --y-col 1 3 --labels CD Abs --normalize
      Two columns of one file as two normalized curves
  frog-plot run1.csv run2.csv --xlabel "Time (s)" --ylabel "Absorbance"
      Two data files on one plot with custom axis labels

Data go to stdout, messages to stderr. Atom indices are 0-based unless stated otherwise.
Step-by-step guide (what it is for, what you need, what to expect): docs/cli/frog-plot.md.
```
:::
