"""frog-vib, frog-plot and frog-tddft --exp: files written, experimental curve on the plot, errors."""
import json
import pickle
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import frogchem.cli.vib_spectra as vs
from frogchem.cli.plot_xy import PlotXY
from frogchem.cli.tddft_parser import TddftParser

DATA = Path(__file__).resolve().parents[1] / 'data'


def _flat(text: str) -> str:
    """Messages are wrapped to the terminal width (narrow on CI): compare them as one line."""
    return ' '.join(text.split())


def _fake_freq():
    # ORCA numbering: modes 0-5 translations/rotations, 6 imaginary (not in the IR table)
    return SimpleNamespace(
        freq=np.array([0.0] * 6 + [-120.0, 1100.0, 1700.0]),
        ir_sticks=np.array([[7, 1100.0, 40.0], [8, 1700.0, 250.0]]),
        vcd_sticks=np.array([[7, 1100.0, -3.0], [8, 1700.0, 4.5]]),
    )


@pytest.fixture
def freq_out(tmp_path, monkeypatch):
    path = tmp_path / 'freq.out'
    path.write_text('fake')
    monkeypatch.setattr(vs, 'load_calculation', lambda _p: _fake_freq())
    return path


def _exp_file(tmp_path, name='exp.txt'):
    x = np.arange(1899.0, 899.0, -1.0)                       # high → low, as spectrometers export
    f = tmp_path / name
    np.savetxt(f, np.column_stack([x, np.exp(-((x - 1680) / 10) ** 2)]), header='cm-1 A', comments='')
    return f


def test_frog_vib_table_plots_and_exp(freq_out, tmp_path, capsys):
    exp = _exp_file(tmp_path)
    vs.VibSpectra().main([str(freq_out), '--ir', '--vcd', '--scale', '0.98', '--exp', f'ir={exp}',
                          '--save-spectra', '--format', 'json', '-q'])
    table = json.loads(capsys.readouterr().out)[0]
    assert table['columns'] == ['Mode', 'Freq (cm⁻¹)', 'Scaled (cm⁻¹)', 'IR (km/mol)', 'VCD R (1e-44 esu²cm²)']
    assert [r['Mode'] for r in table['rows']] == [7, 8]
    assert table['rows'][1]['Scaled (cm⁻¹)'] == pytest.approx(1666.0)
    for name in ('freq_IR.png', 'freq_VCD.png', 'freq_IR.csv', 'freq_VCD.csv'):
        assert (tmp_path / name).is_file(), name
    csv = np.loadtxt(tmp_path / 'freq_IR.csv', delimiter=',', skiprows=1)
    assert abs(csv[np.argmax(csv[:, 1]), 0] - 1700 * 0.98) < 0.5
    assert np.isclose(csv[:, 1].max(), 1.0)


def test_frog_vib_exp_needs_kind_with_both_spectra(freq_out, tmp_path, capsys):
    exp = _exp_file(tmp_path)
    with pytest.raises(SystemExit) as err:
        vs.VibSpectra().main([str(freq_out), '--ir', '--vcd', '--exp', str(exp), '-q'])
    assert err.value.code == 1
    assert 'say which spectrum' in _flat(capsys.readouterr().err)


def test_frog_vib_exp_turns_on_its_spectrum(freq_out, tmp_path):
    exp = _exp_file(tmp_path)
    vs.VibSpectra().main([str(freq_out), '--exp', f'vcd={exp}', '-q', '--format', 'json'])
    assert (tmp_path / 'freq_VCD.png').is_file() and not (tmp_path / 'freq_IR.png').exists()


def test_frog_plot_generic_and_spectrum(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    data = tmp_path / 'scan.csv'
    data.write_text("Time,A,B\n0,1,2\n1,2,3\n2,3,1\n")
    PlotXY().main([str(data), '--y-col', '1', '2', '-q'])
    assert (tmp_path / 'scan_plot.png').is_file()
    cd = tmp_path / 'cd.txt'
    cd.write_text("XYDATA\n" + "\n".join(f"{x}\t{np.sin(x / 20):.4f}" for x in range(190, 400)))
    PlotXY().main([str(cd), '--spectrum', 'ecd', '-o', str(tmp_path / 'cd.svg'), '-q'])
    assert (tmp_path / 'cd.svg').is_file()


def test_frog_plot_label_count_checked(tmp_path, capsys):
    data = tmp_path / 'a.txt'
    data.write_text("1 2\n2 3\n")
    with pytest.raises(SystemExit):
        PlotXY().main([str(data), '--labels', 'one', 'two', '-o', str(tmp_path / 'a.png'), '-q'])
    assert '2 labels for 1 curves' in _flat(capsys.readouterr().err)


def test_frog_tddft_exp_on_ecd(tmp_path):
    out = DATA / 'orca7' / 'g05_methyloxirane_td.out'
    if not out.is_file():
        pytest.skip('ORCA TD-DFT test output missing')
    exp = tmp_path / 'cd.txt'
    exp.write_text("\n".join(f"{x} {np.sin(x / 15):.4f}" for x in range(140, 300)))
    cmd = TddftParser()
    cmd.main([str(out), '--exp', f'ecd={exp}:1', '--x-start', '4', '--x-end', '9',
              '--out-dir', str(tmp_path), '--save-pickle', '-q', '--format', 'json'])
    assert cmd.args.ecd and not cmd.args.uv                      # --exp ecd= turns on --ecd
    fig = pickle.loads((tmp_path / 'g05_methyloxirane_td_ECD.pickle').read_bytes())
    labels = [line.get_label() for line in fig.axes[0].lines]
    assert labels[:2] == ['Computed', 'Experimental']


def test_frog_vib_ensemble_weights_spectra(tmp_path, monkeypatch):
    ckpt = tmp_path / 'checkpoint.json'
    ckpt.write_text(json.dumps({'conformers': {
        '1': {'number': 1, 'energies': {'1': {'Pop': 25.0}}},
        '2': {'number': 2, 'energies': {'1': {'Pop': 75.0}}}}}))
    paths = []
    for i in (1, 2):
        p = tmp_path / f'conf_{i}' / 'protocol_1' / 'freq.out'
        p.parent.mkdir(parents=True)
        p.write_text('fake')
        paths.append(str(p))
    calcs = {paths[0]: SimpleNamespace(freq=np.array([1000.0]), ir_sticks=np.array([[6, 1000.0, 100.0]])),
             paths[1]: SimpleNamespace(freq=np.array([1500.0]), ir_sticks=np.array([[6, 1500.0, 100.0]]))}
    monkeypatch.setattr(vs, 'load_calculation', lambda p: calcs[p])
    monkeypatch.chdir(tmp_path)
    vs.VibSpectra().main(paths + ['-c', str(ckpt), '--ir', '--save-spectra', '-q', '--format', 'json'])
    csv = np.loadtxt(tmp_path / 'spectra_IR_ensemble.csv', delimiter=',', skiprows=1)
    i1, i2 = np.argmin(abs(csv[:, 0] - 1000)), np.argmin(abs(csv[:, 0] - 1500))
    assert csv[i2, 1] == pytest.approx(1.0, abs=1e-3)
    assert csv[i1, 1] / csv[i2, 1] == pytest.approx(25 / 75, rel=1e-2)
    assert not (tmp_path / 'conf_1' / 'protocol_1' / 'freq_IR.png').exists()   # no --individual
