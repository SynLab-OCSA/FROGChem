"""Spectra shared by frog-tddft, frog-vib and frog-plot: line shapes, experimental files and the
common look of UV-Vis, ECD, IR and VCD plots.

* `gaussian` / `lorentzian` broaden stick spectra (area-normalised bands, FWHM in the units of x).
* `read_xy` reads a two- (or more-) column text file from a spectrometer or another program.
* `parse_exp_specs` / `load_exp` turn the `--exp [KIND=]FILE[:COL]` tokens into spectra.
* `plot_spectra` draws computed and experimental curves with the axes of each kind: wavelength with
  the energy on top for UV/ECD, wavenumber decreasing to the right for IR/VCD, a zero line for CD.

Every figure goes through frogchem.plotter (same style, same --title/--colors/... options).
"""
import re
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from frogchem.exceptions import InputError

_HC_NM_EV = 1239.84193


def ev_to_nm(x: np.ndarray) -> np.ndarray:
    """eV <-> nm (the same reciprocal both ways)."""
    x = np.asarray(x, dtype=float)
    with np.errstate(divide='ignore'):
        return np.where(x == 0, np.inf, _HC_NM_EV / x)


# ---------------------------------------------------------------- kinds
@dataclass(frozen=True)
class SpectrumKind:
    """Axes of one kind of spectrum."""
    name: str            # 'UV', 'ECD', 'IR', 'VCD' (file tag and title)
    xlabel: str
    signed: bool         # CD spectrum: positive and negative bands, zero line
    electronic: bool     # x in nm with an energy (eV) axis on top; else cm⁻¹, high wavenumber on the left


KINDS: Dict[str, SpectrumKind] = {
    'uv': SpectrumKind('UV', 'Wavelength (nm)', signed=False, electronic=True),
    'ecd': SpectrumKind('ECD', 'Wavelength (nm)', signed=True, electronic=True),
    # mathtext: Arial has no superscript-minus glyph
    'ir': SpectrumKind('IR', r'Wavenumber (cm$^{-1}$)', signed=False, electronic=False),
    'vcd': SpectrumKind('VCD', r'Wavenumber (cm$^{-1}$)', signed=True, electronic=False),
}


def kind_of(name: str) -> SpectrumKind:
    try:
        return KINDS[name.lower()]
    except KeyError:
        raise InputError(f"Unknown spectrum kind {name!r}: use one of {', '.join(KINDS)}") from None


# ---------------------------------------------------------- line shapes
def _check_fwhm(fwhm: float, shape: str) -> None:
    if not np.isfinite(fwhm) or fwhm <= 0:
        raise InputError(f"The {shape} FWHM must be a positive number, got {fwhm}")


def gaussian(x: np.ndarray, centers: np.ndarray, intensities: np.ndarray, fwhm: float) -> np.ndarray:
    """Sum of area-normalised Gaussians (FWHM in the units of x) weighted by `intensities`."""
    _check_fwhm(fwhm, 'Gaussian')
    x = np.asarray(x, dtype=float)
    centers, intensities = np.asarray(centers, float), np.asarray(intensities, float)
    mask = intensities != 0
    if not mask.any():
        return np.zeros_like(x)
    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    dx = x[:, None] - centers[mask][None, :]
    bands = np.exp(-0.5 * (dx / sigma) ** 2) / (sigma * np.sqrt(2.0 * np.pi))
    return bands @ intensities[mask]


def lorentzian(x: np.ndarray, centers: np.ndarray, intensities: np.ndarray, fwhm: float) -> np.ndarray:
    """Sum of area-normalised Lorentzians (FWHM in the units of x) weighted by `intensities`."""
    _check_fwhm(fwhm, 'Lorentzian')
    x = np.asarray(x, dtype=float)
    centers, intensities = np.asarray(centers, float), np.asarray(intensities, float)
    mask = intensities != 0
    if not mask.any():
        return np.zeros_like(x)
    gamma = fwhm / 2.0
    dx = x[:, None] - centers[mask][None, :]
    bands = gamma / (np.pi * (dx ** 2 + gamma ** 2))
    return bands @ intensities[mask]


LINE_SHAPES = {'gaussian': gaussian, 'lorentzian': lorentzian}


def _inside(x: np.ndarray, window: Optional[Tuple[float, float]]) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if window is None:
        return np.isfinite(x)
    lo, hi = sorted(window)
    return (x >= lo) & (x <= hi)


def peak_abs(x: np.ndarray, y: np.ndarray, window: Optional[Tuple[float, float]] = None) -> float:
    """Largest |y| with x inside `window` (whole curve when window is None or holds no point)."""
    y = np.asarray(y, dtype=float)
    inside = _inside(x, window)
    ref = y[inside] if inside.any() else y
    return float(np.max(np.abs(ref))) if ref.size else 0.0


def normalize(y: np.ndarray, x: Optional[np.ndarray] = None,
              window: Optional[Tuple[float, float]] = None) -> np.ndarray:
    """Scale y so that its largest |value| (inside `window` of x, when given) is 1. Sign is kept."""
    y = np.asarray(y, dtype=float)
    peak = peak_abs(x if x is not None else np.arange(y.size), y, window if x is not None else None)
    return y / peak if peak > 0 else y


# ------------------------------------------------------ experimental data
_COMMENT = ('#', '%', '!', '//', ';')


def _numbers(line: str) -> Optional[List[float]]:
    """The numbers of a data row, or None for a header/text row.

    Separators: tab, semicolon, comma or blanks. A comma is a decimal mark when the row is split
    by tabs or semicolons and the field has no dot (European exports: '250,5;12,3').
    """
    if '\t' in line or ';' in line:
        parts = [p.strip() for p in re.split(r'[\t;]+', line) if p.strip()]
        parts = [p if '.' in p else p.replace(',', '.') for p in parts]
    else:
        parts = [p for p in re.split(r'[\s,]+', line) if p]
    try:
        return [float(p) for p in parts]
    except ValueError:
        return None


def _fields(line: str) -> List[str]:
    return [h.strip() for h in re.split(r'[\t;,]+|\s{2,}', line) if h.strip()]


def read_xy(path: Union[str, Path], x_col: int = 0, y_cols: Sequence[int] = (1,)
            ) -> Tuple[np.ndarray, List[np.ndarray], List[str]]:
    """Read columns of a text file: (x, [y of each y_col], [name of x, names of y_cols]).

    Columns are 0-based. Header and text lines (instrument metadata, column titles) are skipped;
    the data are the first block of numeric rows, so trailing metadata (e.g. the 'Extended
    Information' of JASCO files) is ignored. Rows are sorted by x. Column names come from the
    last text line before the data when it has as many fields as the data, else 'col N'.
    """
    path = Path(path)
    if not path.is_file():
        raise InputError(f"File not found: {path}")
    rows: List[List[float]] = []
    header: List[str] = []
    for line in path.read_text(encoding='utf-8', errors='replace').splitlines():
        text = line.strip()
        if not text:
            continue
        values = None if text.startswith(_COMMENT) else _numbers(text)
        if values is None:
            if rows:
                break                      # end of the data block
            header = _fields(text.lstrip('#%!/; '))
            continue
        if rows and len(values) != len(rows[0]):
            break
        rows.append(values)
    if not rows:
        raise InputError(f"{path}: no numeric data found")
    data = np.array(rows, dtype=float)
    n_cols = data.shape[1]
    for col in (x_col, *y_cols):
        if not 0 <= col < n_cols:
            raise InputError(f"{path}: column {col} requested but the file has {n_cols} "
                             f"(columns are 0-based: 0 is the first)")
    data = data[np.argsort(data[:, x_col], kind='stable')]
    names = header if len(header) == n_cols else [f"col {i}" for i in range(n_cols)]
    return data[:, x_col], [data[:, c] for c in y_cols], [names[c] for c in (x_col, *y_cols)]


@dataclass(frozen=True)
class ExpSpectrum:
    """An experimental spectrum given with --exp: x in nm (UV/ECD) or cm⁻¹ (IR/VCD)."""
    kind: str
    path: Path
    x: np.ndarray
    y: np.ndarray
    label: str = 'Experimental'


def electronic_x_to_nm(x: np.ndarray) -> Tuple[np.ndarray, str]:
    """UV/ECD abscissa in nm: values all below 20 are energies in eV and are converted."""
    x = np.asarray(x, dtype=float)
    if x.size and np.nanmax(x) < 20:
        return ev_to_nm(x), 'eV'
    return x, 'nm'


def parse_exp_specs(tokens: Optional[Sequence[str]], kinds: Sequence[str],
                    default: Optional[str] = None) -> Dict[str, Tuple[Path, int]]:
    """--exp tokens → {kind: (path, y column)}.

    Token form: [KIND=]FILE[:COL]. KIND is one of `kinds` (e.g. uv, ecd); without it the token is
    a `default` spectrum (an error when there is no default). COL is the 0-based y column
    (default 1, the second column).
    """
    specs: Dict[str, Tuple[Path, int]] = {}
    for token in tokens or ():
        kind, sep, rest = token.partition('=')
        if not sep or kind.strip().lower() not in kinds and Path(token).exists():
            if default is None:
                raise InputError(f"--exp {token}: say which spectrum it is, e.g. "
                                 + ' or '.join(f"{k}={token}" for k in kinds))
            kind, rest = default, token
        kind = kind.strip().lower()
        if kind not in kinds:
            raise InputError(f"--exp {token}: unknown spectrum {kind!r} (use {', '.join(kinds)})")
        col = 1
        match = re.fullmatch(r'(.+):(\d+)', rest)
        if match and not Path(rest).exists():
            rest, col = match.group(1), int(match.group(2))
        if kind in specs:
            raise InputError(f"--exp: two experimental {kind.upper()} spectra given")
        specs[kind] = (Path(rest), col)
    return specs


def load_exp(kind: str, path: Union[str, Path], col: int = 1, label: str = 'Experimental') -> ExpSpectrum:
    """Read an experimental spectrum of `kind`; UV/ECD abscissae in eV are converted to nm."""
    x, (y,), _names = read_xy(path, 0, (col,))
    if kind_of(kind).electronic:
        x, _unit = electronic_x_to_nm(x)
        order = np.argsort(x, kind='stable')
        x, y = x[order], y[order]
    return ExpSpectrum(kind.lower(), Path(path), x, y, label)


# ------------------------------------------------------------------ plots
Curve = Tuple[str, np.ndarray, np.ndarray]   # (label, x, y)


def plot_spectra(kind: str, curves: Sequence[Curve], opts=None, exp: Optional[ExpSpectrum] = None,
                 xlim: Optional[Tuple[float, float]] = None, title: Optional[str] = None,
                 normalized: bool = True, ylabel: Optional[str] = None, markers: bool = False):
    """Plot `curves` (and an experimental spectrum) with the axes of `kind`. Returns the figure.

    x of every curve is in nm (UV/ECD) or cm⁻¹ (IR/VCD). With `normalized` the curves are scaled
    to |max| = 1 inside the x range: the computed curves by one common factor (their relative
    intensities are kept), the experimental one on its own, so shapes are compared, not absolute
    intensities. Colours: --colors in order, the experimental curve last; without --colors it is
    black. `markers` draws points instead of lines (raw data).
    """
    from frogchem import plotter
    spec = kind_of(kind)
    opts = (opts or plotter.PlotOptions()).with_defaults(
        title=title if title is not None else f"{spec.name} Spectrum",
        xlabel=spec.xlabel,
        ylabel=ylabel or ('Normalized Intensity' if normalized else 'Intensity'),
        xlim=tuple(sorted(xlim)) if xlim is not None else None,
        legend=len(curves) + (exp is not None) > 1,
    )
    window = opts.xlim
    if normalized and curves:
        peak = max(peak_abs(x, y, window) for _, x, y in curves)
        if peak > 0:
            curves = [(label, x, y / peak) for label, x, y in curves]

    n = len(curves)
    draw = {'marker': 'o', 'linestyle': 'none', 'markersize': 3} if markers else {}
    with plotter.style(opts):
        fig, ax = plotter.new_figure(opts=opts)
        if curves:
            xs = [x for _, x, _ in curves]
            plotter.line(xs if n > 1 else xs[0], {label: y for label, _, y in curves}, ax=ax,
                         opts=replace(opts, colors=opts.colors[:n] if opts.colors else None), **draw)
        if exp is not None:
            ey = normalize(exp.y, exp.x, window) if normalized else exp.y
            color = opts.colors[n] if opts.colors and len(opts.colors) > n else 'black'
            plotter.line(exp.x, {exp.label: ey}, ax=ax, opts=replace(opts, colors=None), color=color)
        if spec.signed:
            ax.axhline(0.0, color='0.6', linewidth=0.8, zorder=0)
        if not spec.electronic and not ax.xaxis_inverted():
            ax.invert_xaxis()                # IR/VCD: high wavenumber on the left
        plotter.finish(ax, opts)
        if spec.electronic:
            ax_ev = ax.secondary_xaxis('top', functions=(ev_to_nm, ev_to_nm))
            ax_ev.set_xlabel("Energy (eV)")
            ax.set_title(ax.get_title(), pad=20)   # room for the energy axis on top
    return fig
