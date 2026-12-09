#!/usr/bin/env python3
"""Plot x-y data files (experimental spectra, tables) in the FROG style."""

import argparse
from pathlib import Path
from typing import List, Tuple

import numpy as np

from frogchem.cli.base import CLICommand, Guide, Output, split_name
from frogchem.exceptions import InputError
from frogchem.printer import print_info
from frogchem.spectra import KINDS, electronic_x_to_nm, kind_of, normalize, plot_spectra, read_xy

# ponytail: matplotlib is imported lazily by frogchem.plotter


class PlotXY(CLICommand, name='frog-plot'):
    """Plot x-y data files (experimental spectra, CSV tables) with the FROG plot style.

    Each file is a text table (tab, comma, semicolon or blank separated; header lines skipped).
    One curve per file and per --y-col. With --spectrum uv/ecd/ir/vcd the axes are those of
    frog-tddft and frog-vib (wavelength with energy on top, or wavenumber from high to low,
    normalized curves), so an experimental spectrum gets the same figure as the computed ones.
    """
    category = 'spectroscopy'
    has_tables = False
    outputs = [
        Output('plot', '<stem>_plot.png', 'All curves on one plot, in the current directory (path from '
                                          '-o; xy_plot.png for several files)'),
    ]
    guide = Guide(
        why="""
            Measured data (a UV-Vis, CD, IR or VCD spectrum from the spectrometer, a titration, a kinetic trace)
            often has to go in the same paper or slide as figures made by FROG. This command draws any x-y text
            file with the same fonts, line widths, colours and plot options as every other FROG plot, and with
            `--spectrum` uses exactly the axes of the computed spectra of `frog-tddft` and `frog-vib`, so
            experimental and computed figures match side by side.
            """,
        needs="""
            One or more **text files with columns of numbers**: the export of a spectrometer (JASCO, Agilent,
            Bruker, …), a CSV written by Excel or by another FROG command (`--save-spectra`). Separators may be
            tabs, commas, semicolons or blanks (a comma is read as decimal mark in tab/semicolon files); header
            lines and trailing metadata are skipped. You need to know which column holds x and which y
            (0-based: 0 is the first column).
            """,
        how=[
            "Plot the second column against the first: `frog-plot data.txt` writes `data_plot.png` in the current "
            "directory (`-o figure.svg` to choose name and format).",
            "Pick columns with `--x-col` and `--y-col` (0-based; several `--y-col` give several curves), name the "
            "curves with `--labels`, and use the shared options (`--xlabel`, `--xlim`, `--colors`, `--figsize`, "
            "…) to finish the figure.",
            "For a spectrum use `--spectrum uv`, `ecd`, `ir` or `vcd`: the axis labels, the energy axis on top "
            "(UV/ECD, x in nm or eV), the reversed wavenumber axis (IR/VCD), the zero line (ECD/VCD) and the "
            "normalisation are those of `frog-tddft`/`frog-vib`.",
            "Other options: `--normalize` scales each curve to a maximum of 1, `--points` draws the data as "
            "points, `--invert-x` reverses the x axis.",
        ],
        expect="""
            One figure with one curve per file (and per `--y-col`), labelled with the file name or the column
            name, saved as PNG (or `--fig-format svg/pdf/eps`, `--dpi` for raster resolution).

            * Rows are sorted by x, so files exported from high to low wavelength are drawn correctly.
            * With `--spectrum` every curve is normalised to a maximum |y| of 1 (sign kept for ECD/VCD) inside
              `--xlim` when given; `--no-normalize` keeps the raw values (mdeg, absorbance, …) and the y label
              becomes *Intensity* (change it with `--ylabel`).
            * For UV/ECD an x column whose values are all below 20 is taken as energy in eV and converted to nm.
            * *no numeric data found* means that no row could be read as numbers: check the separator, or that
              the file is not a binary instrument format (export it as text/CSV first).
            """,
    )
    examples = [
        ('frog-plot exp_cd.txt --spectrum ecd -o exp_ecd.svg',
         'Experimental ECD spectrum with the axes of frog-tddft --ecd'),
        ('frog-plot jasco.txt --x-col 0 --y-col 1 3 --labels CD Abs --normalize',
         'Two columns of one file as two normalized curves'),
        ('frog-plot run1.csv run2.csv --xlabel "Time (s)" --ylabel "Absorbance"',
         'Two data files on one plot with custom axis labels'),
    ]

    def setup_args(self, parser):
        parser.add_argument('files', nargs='+', type=Path, help='Text/CSV files with columns of numbers')
        parser.add_argument('--x-col', type=int, default=0, help='Column of x (0-based)')
        parser.add_argument('--y-col', type=int, nargs='+', default=[1], metavar='COL',
                            help='Column(s) of y (0-based); several give several curves per file')
        parser.add_argument('--labels', nargs='+', default=None, metavar='TEXT',
                            help='Legend labels, one per curve in order (default: file or column names)')
        parser.add_argument('--spectrum', choices=sorted(KINDS), default=None,
                            help='Draw as a spectrum with the axes of frog-tddft (uv, ecd) or frog-vib (ir, vcd)')
        parser.add_argument('--normalize', action=argparse.BooleanOptionalAction, default=None,
                            help='Scale each curve to a maximum |y| of 1 (default: on with --spectrum)')
        parser.add_argument('--points', action='store_true', help='Draw the data as points instead of lines')
        parser.add_argument('--invert-x', action='store_true', help='Reverse the x axis (high values on the left)')
        self.add_output_arg(parser, help='Plot path (default: <stem>_plot.png, or xy_plot.png for several '
                                         'files, in the current directory)')
        self.add_plot_args(parser, optional=False)

    def _curves(self, args) -> Tuple[List[Tuple[str, np.ndarray, np.ndarray]], List[str]]:
        curves, x_names = [], []
        many_files = len(args.files) > 1
        for path in self.require_files(args.files):
            x, ys, names = read_xy(path, args.x_col, args.y_col)
            x_names.append(names[0])
            stem = split_name(path)[0]
            for col, name, y in zip(args.y_col, names[1:], ys):
                if len(args.y_col) == 1:
                    label = stem if many_files else name
                else:
                    label = f"{stem}: {name}" if many_files else name
                curves.append((label, x, y))
            print_info(f"{path}: {len(x)} points, x = column {args.x_col}, y = column(s) "
                       f"{' '.join(map(str, args.y_col))}")
        if args.labels:
            if len(args.labels) != len(curves):
                raise InputError(f"--labels: {len(args.labels)} labels for {len(curves)} curves")
            curves = [(label, x, y) for label, (_, x, y) in zip(args.labels, curves)]
        # labels key the curves: make repeated ones unique ('a', 'a (2)')
        seen: dict = {}
        unique = []
        for label, x, y in curves:
            seen[label] = seen.get(label, 0) + 1
            unique.append((label if seen[label] == 1 else f"{label} ({seen[label]})", x, y))
        return unique, x_names

    def run(self, args):
        curves, x_names = self._curves(args)
        stem = split_name(args.files[0])[0]
        default = f"{stem}_plot" if len(args.files) == 1 else 'xy_plot'
        single_title = stem if len(args.files) == 1 else None

        if args.spectrum:
            spec = kind_of(args.spectrum)
            if spec.electronic:
                converted = []
                for label, x, y in curves:
                    x_nm, unit = electronic_x_to_nm(x)
                    if unit == 'eV':
                        print_info(f"{label}: x values below 20 read as eV and converted to nm")
                    order = np.argsort(x_nm, kind='stable')
                    converted.append((label, x_nm[order], y[order]))
                curves = converted
            normalized = args.normalize if args.normalize is not None else True
            opts = self.plot_options()
            if normalized:
                curves = [(label, x, normalize(y, x, opts.xlim)) for label, x, y in curves]
            fig = plot_spectra(args.spectrum, curves, opts=opts, normalized=False,
                               title=f"Experimental {spec.name} Spectrum",
                               ylabel='Normalized Intensity' if normalized else 'Intensity',
                               markers=args.points)
        else:
            from frogchem import plotter
            same_x = len(set(x_names)) == 1
            y_name = curves[0][0] if len(curves) == 1 and not curves[0][0].startswith('col ') else 'y'
            opts = self.plot_options(
                title=single_title,
                xlabel=x_names[0] if same_x and not x_names[0].startswith('col ') else 'x',
                ylabel=f"Normalized {y_name}" if args.normalize else y_name,
                legend=len(curves) > 1,
            )
            if args.normalize:
                curves = [(label, x, normalize(y, x, opts.xlim)) for label, x, y in curves]
            draw = {'marker': 'o', 'linestyle': 'none', 'markersize': 3} if args.points else {}
            xs = [x for _, x, _ in curves]
            fig, _ax = plotter.line(xs if len(xs) > 1 else xs[0], {label: y for label, _, y in curves},
                                    invert_x=args.invert_x, opts=opts, **draw)
        if args.spectrum and args.invert_x:
            fig.axes[0].invert_xaxis()
        self.save_figure(fig, self.plot_path(default))


def main():
    PlotXY().main()


if __name__ == '__main__':
    main()
