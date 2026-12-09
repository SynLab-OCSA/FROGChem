#!/usr/bin/env python3
"""IR and VCD spectra from ORCA/Gaussian frequency calculations, optionally with the experiment."""

from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from frogchem.cli.base import CLICommand, ENSEMBLE_WEIGHTS, Guide, Output
from frogchem.exceptions import InputError
from frogchem.filetypes import load_calculation
from frogchem.printer import print_info, print_warning
from frogchem.spectra import LINE_SHAPES, load_exp, parse_exp_specs, plot_spectra

# ponytail: matplotlib is imported lazily by frogchem.plotter when a spectrum is drawn

#: (flag, name, attribute of the calculation)
_SPECTRA = (('ir', 'IR', 'ir_sticks'), ('vcd', 'VCD', 'vcd_sticks'))


def vib_sticks(calc, attr: str) -> np.ndarray:
    """[mode, cm-1, intensity] sticks of a parsed calculation, (0, 3) when not printed."""
    sticks = getattr(calc, attr, None)
    if sticks is None:
        return np.zeros((0, 3))
    return np.asarray(sticks, dtype=float).reshape(-1, 3)


def broaden(sticks: np.ndarray, x: np.ndarray, fwhm: float, scale: float = 1.0,
            shape: str = 'lorentzian', vcd: bool = False) -> np.ndarray:
    """Broadened spectrum of the real modes on grid x (cm⁻¹); frequencies scaled by `scale`.

    IR: ε(ν̃) ∝ Σ_k A_k g(ν̃ − ν̃_k), with A_k the integrated intensity (km/mol).
    VCD: Δε(ν̃) ∝ Σ_k ν̃_k R_k g(ν̃ − ν̃_k), the rotational strength weighted by its frequency
    (as for ECD). Imaginary modes (negative frequencies) are left out.
    """
    real = sticks[sticks[:, 1] > 0]
    centers = real[:, 1] * scale
    weights = real[:, 2] * centers if vcd else real[:, 2]
    return LINE_SHAPES[shape](x, centers, weights, fwhm)


class VibSpectra(CLICommand, name='frog-vib'):
    """Plot IR and VCD spectra from frequency calculations and compare them with experiment.

    Reads ORCA or Gaussian frequency outputs: one table of the vibrational modes per file
    (frequency, IR intensity, VCD rotational strength). --ir/--vcd broaden the sticks with
    Lorentzians (or Gaussians) and save the spectra; --exp draws a measured spectrum on the same
    axes; with -c the spectra are Boltzmann averaged over the conformers.
    """
    category = 'spectroscopy'
    supports_ensemble = True
    outputs = [
        Output('table', 'Vibrational Modes (<file>)',
               'One row per mode: number, frequency (cm⁻¹), scaled frequency (with --scale), IR intensity '
               '(km/mol) and VCD rotational strength (1e-44 esu²cm²) when printed'),
        ENSEMBLE_WEIGHTS,
        Output('file', '<plot>.csv', 'Normalized curves of every saved spectrum plot, same name: '
                                     'Wavenumber_cm-1, one column per curve', when='--save-spectra'),
        Output('plot', '<stem>_IR.png, <stem>_VCD.png', 'Spectrum of each file, next to it (or --out-dir); '
                                                        'with --exp also the experimental spectrum',
               when='--ir/--vcd'),
        Output('plot', '<prefix>_IR_superimposed.png', 'All files on one plot, only with 2 or more files; '
                                                       'prefix from -o (spectra, in the current directory)',
               when='--ir/--vcd'),
        Output('plot', '<prefix>_IR_ensemble.png', 'Boltzmann-averaged spectrum (VCD likewise)',
               when='-c --ir/--vcd'),
    ]
    guide = Guide(
        why="""
            A frequency calculation gives the vibrational modes of a molecule: their wavenumbers, how strongly
            each one absorbs infrared light (**IR** intensity) and, for a chiral molecule, the sign and size of its
            **VCD** band (rotational strength). This command lists the modes and draws the IR and VCD spectra, on
            their own, overlaid for several files (functionals, conformers), **Boltzmann-averaged** over a
            conformer ensemble and next to the **experimental** spectrum. Comparing the sign pattern of the
            computed and measured VCD is the standard way to assign the absolute configuration.
            """,
        needs="""
            An **ORCA output of a frequency calculation** (`! Freq` or `! NumFreq`; the IR table is printed
            automatically; for VCD add `%freq vcd true end`, ORCA 5 or later) or a **Gaussian** output of
            `freq` (`freq=vcd` for VCD). The geometry should be a minimum: imaginary modes are left out of the
            spectra and reported. For `--exp`, a text file with the wavenumber (cm⁻¹) in the first column and the
            absorbance, ε or ΔA/Δε in another one (header lines are skipped). For `-c`, a `checkpoint.json` (or
            csv/json) with the Boltzmann populations of the conformers.
            """,
        how=[
            "Run `frog-vib freq.out` to print the table of modes (frequency, IR intensity in km/mol, VCD "
            "rotational strength).",
            "Plot with `--ir` and/or `--vcd`: `<stem>_IR.png` / `<stem>_VCD.png` go next to the output (or "
            "`--out-dir`). Scale the harmonic frequencies with `--scale` (e.g. 0.97 for B3LYP), set the band width "
            "with `--fwhm` (cm⁻¹, default 10), the window with `--x-start`/`--x-end` (cm⁻¹, default 400–4000; "
            "900–1800 for a typical VCD), and add `--save-spectra` to get the curves as CSV.",
            "Compare with experiment: `--exp vcd=exp_vcd.txt` (and/or `ir=exp_ir.txt`) draws the measured "
            "spectrum in black on every VCD (IR) plot; `vcd=data.txt:2` takes y from column 2 (0-based). With "
            "only `--ir` (or only `--vcd`) the `vcd=` can be left out.",
            "Several files → one plot each plus `spectra_IR_superimposed.png` (prefix from `-o`); with "
            "`-c checkpoint.json` the spectrum is Boltzmann-averaged (`spectra_VCD_ensemble.png`), "
            "`--individual` keeps the per-file plots too.",
        ],
        expect="""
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
            """,
    )
    examples = [
        ('frog-vib freq.out', 'Table of the modes with IR intensity and VCD rotational strength'),
        ('frog-vib freq.out --ir --scale 0.97 --fwhm 12 --exp ir_exp.txt',
         'Scaled IR spectrum compared with the experimental one'),
        ('frog-vib conf_*/freq.out -c checkpoint.json --vcd --x-start 900 --x-end 1800 --exp vcd_exp.txt',
         'Boltzmann-averaged VCD spectrum in the fingerprint region, with the experiment'),
    ]

    def setup_args(self, parser):
        parser.add_argument('files', nargs='+', type=Path, help='ORCA/Gaussian frequency output files')
        spectra = parser.add_argument_group('spectra')
        spectra.add_argument('--ir', action='store_true', help='Plot the IR spectrum')
        spectra.add_argument('--vcd', action='store_true', help='Plot the VCD spectrum')
        spectra.add_argument('--scale', type=float, default=1.0,
                             help='Scaling factor of the harmonic frequencies (e.g. 0.97)')
        spectra.add_argument('--fwhm', type=float, default=10.0, help='Band width (FWHM) in cm⁻¹')
        spectra.add_argument('--line-shape', choices=sorted(LINE_SHAPES), default='lorentzian',
                             help='Band shape')
        spectra.add_argument('--x-start', type=float, default=400.0,
                             help='Lower end of the wavenumber window in cm⁻¹')
        spectra.add_argument('--x-end', type=float, default=4000.0,
                             help='Upper end of the wavenumber window in cm⁻¹')
        spectra.add_argument('--exp', nargs='+', default=None, metavar='[KIND=]FILE[:COL]',
                             help='Experimental spectrum drawn on every IR/VCD plot: ir=FILE and/or vcd=FILE '
                                  '(KIND may be left out with only --ir or only --vcd); x in cm⁻¹, y in '
                                  'column COL (0-based, default 1)')
        spectra.add_argument('--save-spectra', action='store_true',
                             help='Also write the plotted curves as CSV next to each spectrum plot')
        self.add_output_arg(parser, default='spectra', metavar='PREFIX',
                            help='Prefix of the aggregate spectra (superimposed, ensemble average), '
                                 'relative to the current directory')
        self.add_out_dir_arg(parser)
        self.add_plot_args(parser, optional=False)

    # --------------------------------------------------------------- helpers
    def _grid(self) -> np.ndarray:
        lo, hi = sorted((self.args.x_start, self.args.x_end))
        if lo == hi:
            raise InputError("--x-start and --x-end must differ")
        # 0.25 cm⁻¹ steps resolve the narrowest sensible bands
        return np.linspace(lo, hi, int(max(2000, (hi - lo) * 4)) + 1)

    def _spectrum(self, calc, flag: str, attr: str, x: np.ndarray) -> np.ndarray:
        return broaden(vib_sticks(calc, attr), x, self.args.fwhm, self.args.scale,
                       self.args.line_shape, vcd=flag == 'vcd')

    def _save_spectrum(self, x, y_data: Dict[str, np.ndarray], name: str, path: Path,
                       superimposed: bool = False) -> None:
        exp = self._exp.get(name.lower())
        if superimposed:
            title, labels = f"Superimposed {name} Spectra", list(y_data)
        else:
            title = f"Computed {name} Spectrum" if exp is None else f"{name} Spectrum"
            labels = ['Computed' if exp is not None else f"{name} Spectrum"] * len(y_data)
        curves = [(label, x, y) for label, y in zip(labels, y_data.values())]
        fig = plot_spectra(name, curves, opts=self.plot_options(), exp=exp, title=title,
                           xlim=(x[0], x[-1]))
        if self.args.save_spectra:
            csv = path.with_suffix('.csv')
            peak = max((np.max(np.abs(y)) for y in y_data.values()), default=0.0) or 1.0
            np.savetxt(csv, np.column_stack([x] + [y / peak for y in y_data.values()]), delimiter=',',
                       comments='', header=','.join(['Wavenumber_cm-1'] + list(y_data)))
            self.saved(csv, 'spectrum data')
        self.save_figure(fig, path)

    def _load_exp(self, args) -> None:
        """--exp → self._exp {kind: ExpSpectrum}; an experimental spectrum turns on its --ir/--vcd."""
        requested = [flag for flag, _, _ in _SPECTRA if getattr(args, flag)]
        specs = parse_exp_specs(args.exp, [flag for flag, _, _ in _SPECTRA],
                                default=requested[0] if len(requested) == 1 else None)
        self._exp = {}
        for kind, (path, col) in specs.items():
            if not getattr(args, kind):
                print_info(f"Experimental {kind.upper()} spectrum given: plotting the computed one too")
                setattr(args, kind, True)
            self._exp[kind] = load_exp(kind, path, col)
            print_info(f"Experimental {kind.upper()} spectrum: {path} ({len(self._exp[kind].x)} points)")

    def _modes_table(self, calc, file_path: str) -> None:
        ir, vcd = vib_sticks(calc, 'ir_sticks'), vib_sticks(calc, 'vcd_sticks')
        modes: Dict[int, Dict[str, float]] = {}
        for key, sticks in (('ir', ir), ('vcd', vcd)):
            for mode, freq, value in sticks:
                modes.setdefault(int(mode), {'freq': freq})[key] = value
        scaled = self.args.scale != 1.0
        headers = ['Mode', 'Freq (cm⁻¹)'] + (['Scaled (cm⁻¹)'] if scaled else [])
        headers += ['IR (km/mol)'] + (['VCD R (1e-44 esu²cm²)'] if len(vcd) else [])
        rows = []
        for mode in sorted(modes):
            d = modes[mode]
            row = [mode, d['freq']] + ([d['freq'] * self.args.scale] if scaled else [])
            row += [d.get('ir', float('nan'))] + ([d.get('vcd', float('nan'))] if len(vcd) else [])
            rows.append(row)
        self.output(rows, headers=headers, title=f"Vibrational Modes ({file_path})",
                    floatfmt=['d', '.2f'] + (['.2f'] if scaled else []) + ['.2f'] + (['.3f'] if len(vcd) else []))

    # ------------------------------------------------------------------- run
    def run(self, args):
        if not args.scale > 0:
            raise InputError(f"--scale must be positive, got {args.scale}")
        self._load_exp(args)
        x = self._grid()
        confs: List[Dict[str, Any]] = []
        for p in self.require_files(args.files):
            print_info(f"Processing file: {p}")
            try:
                calc = load_calculation(str(p))
            except Exception as e:
                print_warning(f"Failed to parse {p}: {e}")
                continue
            if not len(vib_sticks(calc, 'ir_sticks')) and not len(vib_sticks(calc, 'vcd_sticks')):
                print_warning(f"{p} has no IR/VCD table: is it a frequency calculation?")
                continue
            freq = getattr(calc, 'freq', None)
            freq = np.asarray(freq if freq is not None else [], dtype=float).ravel()
            n_imag = int(np.sum(freq < 0))
            if n_imag:
                print_warning(f"{p}: {n_imag} imaginary mode(s), left out of the spectra "
                              "(the geometry is not a minimum)")
            for flag, name, attr in _SPECTRA:
                if getattr(args, flag) and not len(vib_sticks(calc, attr)):
                    print_warning(f"{p} has no {name} intensities: no {name} spectrum for it")
            confs.append({'path': p, 'file_path': str(p), 'calc': calc})

        if not confs:
            raise InputError("No frequency calculations with IR/VCD intensities found in the provided files.")
        if not (args.ir or args.vcd):
            print_info("Add --ir and/or --vcd to plot the spectra")

        if args.checkpoint:
            self._run_ensemble(confs, x)
            if not args.individual:
                return

        spectra: Dict[str, Dict[str, np.ndarray]] = {name: {} for _, name, _ in _SPECTRA}
        for item in confs:
            self._modes_table(item['calc'], item['file_path'])
            for flag, name, attr in _SPECTRA:
                if getattr(args, flag) and len(vib_sticks(item['calc'], attr)):
                    y = self._spectrum(item['calc'], flag, attr, x)
                    spectra[name][item['file_path']] = y
                    self._save_spectrum(x, {item['file_path']: y}, name,
                                        self.derived_path(item['path'], name, args.fig_format))

        for _, name, _ in _SPECTRA:
            if len(spectra[name]) >= 2:
                print_info(f"Generating superimposed {name} spectra...")
                self._save_spectrum(x, spectra[name], name,
                                    self.plot_path('spectra', tag=f'{name}_superimposed'), superimposed=True)

    def _run_ensemble(self, confs: List[Dict[str, Any]], x: np.ndarray) -> None:
        """Boltzmann-weighted IR/VCD spectra of the conformers."""
        print_info(f"Loading Boltzmann populations from checkpoint: {self.args.checkpoint}")
        try:
            ens = self.build_ensemble(confs, path_extractor=lambda item: item['file_path'])
        except Exception as e:
            raise InputError(f"Failed to load checkpoint {self.args.checkpoint}: {e}") from e
        self.output_weights(ens)
        for flag, name, attr in _SPECTRA:
            if not getattr(self.args, flag):
                continue
            y = np.zeros_like(x)
            for item, w in zip(confs, ens.weights):
                if len(vib_sticks(item['calc'], attr)):
                    y += w * self._spectrum(item['calc'], flag, attr, x)
            self._save_spectrum(x, {'Ensemble Average': y}, name,
                                self.plot_path('spectra', tag=f'{name}_ensemble'))


def main():
    VibSpectra().main()


if __name__ == '__main__':
    main()
