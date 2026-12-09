import logging
import numpy as np
import re

logger = logging.getLogger(__name__)

def get_freq(fl, reg):
    """Mode numbers and frequencies (cm-1) of the last VIBRATIONAL FREQUENCIES block.

    Translations/rotations are included as zero frequencies, imaginary modes are negative.

    NOTE: copied verbatim in ensemble_analyzer/parsers/vibrations.py (orca_get_freq).
    """
    f_ = re.findall(reg['frequency'], fl)[-1]
    match = np.array(re.findall(r'(\d+):\s+(-?[\d.]+)\s+cm\*\*-1*', f_), dtype=np.float64)
    numbers_mode, freq = match[:, 0].astype(int), match[:, 1]
    return numbers_mode, freq.astype(np.float64)


def get_normal_modes(fl, reg, N):
    """Cartesian displacement vectors of the NORMAL MODES block.

    Returns an (N, n_modes) matrix: N = 3 * n_atoms rows (x0, y0, z0, x1, ...), one column per
    mode as numbered by ORCA (translations/rotations included, so n_modes = N for a full Hessian).
    The number of columns is read from the block headers.

    NOTE: copied verbatim in ensemble_analyzer/parsers/vibrations.py (orca_get_normal_modes).
    Keep the two copies in sync.
    """
    matches = re.findall(reg['normal_modes'], fl, re.DOTALL)
    if not matches:
        raise ValueError("Pattern 'normal_modes' non trovato nel file")

    target_text = matches[-1].split('\n\n')[-1]
    header_pattern = r'^\s*(\d+(?:\s+\d+)*)\s*$'
    data_pattern = r'^\s*(\d+)\s+((?:[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s*)+)'

    lines = target_text.strip().split('\n')
    n_cols = max(
        (int(line.split()[-1]) + 1 for line in lines if re.match(header_pattern, line.strip())),
        default=N,
    )
    matrix = np.zeros((N, n_cols))
    current_columns = []

    for line in lines:
        line = line.strip()
        if not line:
            continue

        header_match = re.match(header_pattern, line)
        if header_match:
            current_columns = [int(x) for x in header_match.group(1).split()]
            continue

        data_match = re.match(data_pattern, line)
        if data_match and current_columns:
            try:
                row_idx = int(data_match.group(1))
                coefficients_str = data_match.group(2)
                coefficients = re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', coefficients_str)
                coefficients = [float(c) for c in coefficients]

                for i, coeff in enumerate(coefficients):
                    if i < len(current_columns) and row_idx < N and current_columns[i] < n_cols:
                        matrix[row_idx, current_columns[i]] = coeff
            except (ValueError, IndexError) as e:
                logger.warning("Errore processando riga dati '%s': %s", line, e)
                continue

    return matrix


def to_displacements(normal_modes, n_atoms):
    """(3N, n_modes) normal-mode matrix -> (n_modes, n_atoms, 3) displacement vectors.

    NOTE: copied verbatim in ensemble_analyzer/parsers/vibrations.py.
    """
    normal_modes = np.asarray(normal_modes, dtype=np.float64)
    return np.ascontiguousarray(normal_modes[:3 * n_atoms].T).reshape(-1, n_atoms, 3)


def get_hessian_graphs_impulses(fl, reg):
    d = {}
    ir = fl.split(reg['ir_graph'])[-1].split('\n\n')[0].splitlines()[3:]
    if len(ir) > 1:
        d['ir'] = [i.split()[reg['ir_imp_idx']] for i in ir if i]
    vcd = fl.split(reg['vcd_graph'])[-1].split('\n\n')[0].splitlines()[3:]
    if len(vcd) > 1:
        d['vcd'] = [i.split()[reg['vcd_imp_idx']] for i in vcd if i]
    return d


_VIB_ROW = re.compile(r'^\s*(\d+):\s+(-?\d+\.\d+)\s+(.*)$')


def _vib_table(fl, header, column):
    """(mode, freq cm-1, value) rows of the last ORCA table that starts with `header`.

    `column` indexes the whitespace fields after the frequency (0 = first one). Rows end at the
    first blank line after the data.
    """
    if header not in fl:
        return np.zeros((0, 3))
    rows = []
    for line in fl.split(header)[-1].splitlines()[1:]:
        match = _VIB_ROW.match(line)
        if match:
            fields = match.group(3).replace('(', ' ').replace(')', ' ').split()
            try:
                rows.append((int(match.group(1)), float(match.group(2)), float(fields[column])))
            except (IndexError, ValueError):
                continue
        elif rows and not line.strip():
            break
    return np.array(rows, dtype=np.float64).reshape(-1, 3)


def get_vib_spectra(fl, reg):
    """IR and VCD sticks of the last frequency calculation.

    Returns {'ir': (n, 3), 'vcd': (n, 3)} arrays of [mode, frequency (cm-1), intensity]: IR
    intensity in km/mol (the 'Int' column), VCD rotational strength in 1e-44 esu^2 cm^2. A
    spectrum that is not printed is an empty (0, 3) array.
    """
    return {
        'ir': _vib_table(fl, reg['ir_graph'], reg['ir_imp_idx'] - 2),
        'vcd': _vib_table(fl, reg['vcd_graph'], reg['vcd_imp_idx'] - 2),
    }


# ---------------------------------------------------------------------------
# Localization — operate on Calculation data passed explicitly
# ---------------------------------------------------------------------------

def displace_geometry(calc, mode, max_displ=1, ngeom=30, path=None):
    """Write a multi-frame XYZ of the geometry displaced along normal mode `mode`.

    Frames span -max_displ..+max_displ (Å) in `ngeom` steps. The file at `path`
    (default 'displ_geometry_{mode}.xyz' in the current directory) is overwritten.
    """
    fname = path if path is not None else f'displ_geometry_{mode}.xyz'
    steps = np.linspace(-max_displ, max_displ, ngeom)
    mode_vec = calc.normal_modes[:, mode].reshape(calc.geom.shape)

    with open(fname, 'w') as f:
        for step in steps:
            frame = calc.geom + step * mode_vec
            f.write(f'{len(calc.geom)}\nDisplaced by {step:.3f} Å along mode {mode}\n')
            f.write('\n'.join(
                f'{calc.atoms[a]} {j[0]:>10.6f} {j[1]:>10.6f} {j[2]:>10.6f}'
                for a, j in enumerate(frame)
            ))
            f.write('\n')
    return True


def localize_mode(calc, mode: int) -> np.ndarray:
    displ = calc.normal_modes[:, mode].reshape(calc.geom.shape)
    sq = np.sum(displ ** 2, axis=1)
    total = np.sum(sq)
    if total < 1e-14:
        return np.zeros(len(calc.atoms))
    return (sq / total) * 100.0


def inverse_participation_ratio(calc, mode: int) -> float:
    displ = calc.normal_modes[:, mode].reshape(calc.geom.shape)
    sq = np.sum(displ ** 2, axis=1)
    num = np.sum(sq ** 2)
    denom = np.sum(sq) ** 2
    if denom < 1e-28:
        return 0.0
    return float(num / denom)


