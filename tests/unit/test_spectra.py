"""frogchem.spectra (line shapes, experimental files, --exp tokens) and the IR/VCD table parsers."""
from pathlib import Path

import numpy as np
import pytest

from frogchem.exceptions import InputError
from frogchem.spectra import (ExpSpectrum, ev_to_nm, gaussian, load_exp, lorentzian, normalize,
                              parse_exp_specs, plot_spectra, read_xy)


# ------------------------------------------------------------------ line shapes
@pytest.mark.parametrize('shape', [gaussian, lorentzian])
def test_bands_are_area_normalised_and_centred(shape):
    x = np.linspace(0, 4000, 400001)
    y = shape(x, np.array([1000.0, 2000.0]), np.array([3.0, 1.0]), 10.0)
    assert abs(np.trapezoid(y, x) - 4.0) < 0.01                   # Lorentzian tails: ~0.3 % lost
    assert abs(x[np.argmax(y)] - 1000.0) < 0.02


@pytest.mark.parametrize('shape', [gaussian, lorentzian])
def test_fwhm_is_respected(shape):
    x = np.linspace(900, 1100, 200001)
    y = shape(x, np.array([1000.0]), np.array([1.0]), 10.0)
    above = x[y >= y.max() / 2]
    assert abs((above[-1] - above[0]) - 10.0) < 0.01


@pytest.mark.parametrize('bad', [0.0, -1.0, float('nan')])
def test_fwhm_must_be_positive(bad):
    with pytest.raises(InputError):
        lorentzian(np.linspace(0, 1, 5), np.array([0.5]), np.array([1.0]), bad)


def test_normalize_inside_window_keeps_sign():
    x = np.array([100.0, 200.0, 300.0])
    y = np.array([-10.0, -2.0, 1.0])
    assert np.allclose(normalize(y, x, (150, 350)), [-5.0, -1.0, 0.5])
    assert np.allclose(normalize(y), [-1.0, -0.2, 0.1])
    assert np.allclose(normalize(np.zeros(3)), 0.0)


# ------------------------------------------------------------------ files
def test_read_xy_jasco_like(tmp_path):
    f = tmp_path / 'cd.txt'
    f.write_text("TITLE\tsample\nXUNITS\tNANOMETERS\nXYDATA\n"
                 "300.0\t1.5\t500\n250.0\t-2.0\t510\n200.0\t0.5\t520\n\n"
                 "##### Extended Information\n[Comments]\n1\t2\n")
    x, (cd, ht), names = read_xy(f, 0, (1, 2))
    assert np.allclose(x, [200, 250, 300])                       # sorted by x
    assert np.allclose(cd, [0.5, -2.0, 1.5]) and np.allclose(ht, [520, 510, 500])
    assert names == ['col 0', 'col 1', 'col 2']


def test_read_xy_csv_header_and_decimal_comma(tmp_path):
    csv = tmp_path / 'a.csv'
    csv.write_text("Wavenumber,Absorbance\n1000,0.1\n1001,0.2\n")
    x, (y,), names = read_xy(csv)
    assert names == ['Wavenumber', 'Absorbance'] and np.allclose(y, [0.1, 0.2])
    euro = tmp_path / 'b.csv'
    euro.write_text("nm;Abs\n250,5;0,12\n251,5;0,13\n")
    x, (y,), _ = read_xy(euro)
    assert np.allclose(x, [250.5, 251.5]) and np.allclose(y, [0.12, 0.13])


def test_read_xy_errors(tmp_path):
    f = tmp_path / 'a.txt'
    f.write_text("1 2\n3 4\n")
    with pytest.raises(InputError, match='0-based'):
        read_xy(f, 0, (2,))
    empty = tmp_path / 'e.txt'
    empty.write_text("only text\n")
    with pytest.raises(InputError, match='no numeric data'):
        read_xy(empty)
    with pytest.raises(InputError, match='not found'):
        read_xy(tmp_path / 'missing.txt')


def test_load_exp_converts_ev_to_nm(tmp_path):
    f = tmp_path / 'uv_ev.txt'
    f.write_text("4.0 1.0\n5.0 2.0\n")
    exp = load_exp('uv', f)
    assert np.allclose(exp.x, ev_to_nm(np.array([5.0, 4.0])))   # ascending nm
    assert np.allclose(exp.y, [2.0, 1.0])
    ir = tmp_path / 'ir.txt'
    ir.write_text("1000 1\n1001 2\n")
    assert np.allclose(load_exp('ir', ir).x, [1000, 1001])       # cm⁻¹ untouched


def test_parse_exp_specs(tmp_path):
    kinds = ['uv', 'ecd']
    specs = parse_exp_specs(['ecd=cd.txt', 'uv=cd.txt:3'], kinds)
    assert specs == {'ecd': (Path('cd.txt'), 1), 'uv': (Path('cd.txt'), 3)}
    assert parse_exp_specs(['cd.txt:2'], kinds, default='ecd')['ecd'] == (Path('cd.txt'), 2)
    with pytest.raises(InputError, match='say which spectrum'):
        parse_exp_specs(['cd.txt'], kinds)
    with pytest.raises(InputError, match='unknown spectrum'):
        parse_exp_specs(['ir=cd.txt'], kinds)
    with pytest.raises(InputError, match='two experimental'):
        parse_exp_specs(['ecd=a.txt', 'ecd=b.txt'], kinds)
    # an existing file whose name contains ':' or '=' is taken as it is
    odd = tmp_path / 'run=1:2.txt'
    odd.write_text("1 2\n")
    assert parse_exp_specs([str(odd)], kinds, default='uv')['uv'] == (odd, 1)


def test_plot_spectra_axes():
    from frogchem import plotter
    x = np.linspace(900, 1800, 50)
    fig = plot_spectra('vcd', [('Computed', x, np.sin(x / 50) * 7)])
    ax = fig.axes[0]
    assert ax.xaxis_inverted()                                   # IR/VCD: high wavenumber on the left
    assert np.isclose(np.max(np.abs(ax.lines[0].get_ydata())), 1.0)
    plotter.close(fig)

    nm = np.linspace(200, 400, 50)
    exp = ExpSpectrum('ecd', Path('exp.txt'), nm, -nm)
    fig = plot_spectra('ecd', [('Computed', nm, nm * 0 + 2.0)], exp=exp, xlim=(200, 400))
    ax = fig.axes[0]
    labels = [line.get_label() for line in ax.lines]
    assert 'Experimental' in labels
    assert [a.get_xlabel() for a in ax.child_axes] == ['Energy (eV)']   # energy axis on top
    exp_line = ax.lines[labels.index('Experimental')]
    assert exp_line.get_color() == 'black' and np.isclose(exp_line.get_ydata().min(), -1.0)
    plotter.close(fig)


# ------------------------------------------------------------------ parsers
_ORCA_IR_VCD = """
-----------
IR SPECTRUM
-----------

 Mode   freq       eps      Int      T**2         TX        TY        TZ
       cm**-1   L/(mol*cm) km/mol    a.u.
----------------------------------------------------------------------------
  7:    1010.51   0.000091   12.46  0.001965  ( 0.040441  0.005096 -0.017436)
  8:    1720.39   0.002014  210.07  0.000210  (-0.005689 -0.004114 -0.012690)

* The epsilon (eps) is given for a Dirac delta lineshape.

-------------------
VCD SPECTRUM CALCULATION
-------------------

   Mode   Freq    VCD-Intensity
          (1/cm)  (1E-44*esu^2*cm^2)
----------------------------------
     7:   1010.51      -3.25000
     8:   1720.39       5.10000

"""


@pytest.mark.parametrize('version', ['6'])
def test_orca_ir_vcd_tables(version):
    from frogchem.orca_parser.hessian import get_vib_spectra
    from frogchem.orca_parser.regex_ORCA import REGEXS
    reg = REGEXS[version]
    vib = get_vib_spectra(_ORCA_IR_VCD, reg)
    assert np.allclose(vib['ir'], [[7, 1010.51, 12.46], [8, 1720.39, 210.07]])
    assert np.allclose(vib['vcd'], [[7, 1010.51, -3.25], [8, 1720.39, 5.10]])
    empty = get_vib_spectra("no frequencies here", reg)
    assert empty['ir'].shape == (0, 3) and empty['vcd'].shape == (0, 3)


_GAUSSIAN_FREQ = """ Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering
 activities (A**4/AMU), depolarization ratios for plane and unpolarized
 incident light, reduced masses (AMU), force constants (mDyne/A),
 and normal coordinates:
                      1                      2
                      A                      A
 Frequencies --   1010.5000              1720.4000
 Red. masses --      1.0000                 1.0000
 Frc consts  --      1.0000                 1.0000
 IR Inten    --     12.4600               210.0700
 Dip. str.   --     49.1000               487.2000
 Rot. str.   --     -3.2500                 5.1000
 E-M angle   --     95.0000                85.0000


"""


def test_gaussian_ir_vcd():
    from frogchem.gaussian_parser.hessian import get_vib_spectra
    from frogchem.gaussian_parser.regex_gaussian import REGEXS
    vib = get_vib_spectra(_GAUSSIAN_FREQ, REGEXS)
    assert np.allclose(vib['ir'], [[1, 1010.5, 12.46], [2, 1720.4, 210.07]])
    assert np.allclose(vib['vcd'], [[1, 1010.5, -3.25], [2, 1720.4, 5.10]])
    no_vcd = get_vib_spectra(_GAUSSIAN_FREQ.replace(' Rot. str.', ' Xxx. xxx.'), REGEXS)
    assert no_vcd['vcd'].shape == (0, 3) and len(no_vcd['ir']) == 2


def test_broaden_vcd_weighting_and_imaginary_modes():
    from frogchem.cli.vib_spectra import broaden
    sticks = np.array([[6, -150.0, 50.0], [7, 1000.0, 1.0], [8, 2000.0, -1.0]])
    x = np.linspace(100, 2500, 24001)
    vcd = broaden(sticks, x, fwhm=10.0, vcd=True)
    i1, i2 = np.argmin(abs(x - 1000)), np.argmin(abs(x - 2000))
    assert abs(abs(vcd[i2] / vcd[i1]) - 2.0) < 0.01             # Δε ∝ ν̃ R
    assert vcd[i1] > 0 > vcd[i2]
    ir = broaden(sticks, x, fwhm=10.0, scale=0.5)
    assert abs(x[np.argmax(ir)] - 500.0) < 0.2                   # scaled; imaginary mode left out
    assert np.all(np.abs(ir[x < 200]) < 1e-3)
