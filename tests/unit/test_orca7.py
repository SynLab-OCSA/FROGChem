"""ORCA 7 outputs parse as their ORCA 6.1.1 twins (same inputs), plus energy-decomposition edge cases."""
from pathlib import Path

import numpy as np
import pytest

from frogchem.orca_parser.calculation import Calculation
from frogchem.orca_parser.opt import get_energy_decomposition
from frogchem.orca_parser.regex_ORCA import REGEXS

DATA = Path(__file__).resolve().parents[1] / "data"
TWINS = {
    "g01_h2o_pure": DATA / "gaussian_ref" / "orca",
    "g03_ch3_uks": DATA / "gaussian_ref" / "orca",
    "g04_ticl4": DATA / "gaussian_ref" / "orca",
    "g05_methyloxirane_td": DATA / "gaussian_ref" / "orca",
    "allyl": DATA / "tddft",
    "h2co": DATA / "tddft",
}


def _pair(name):
    return Calculation(str(TWINS[name] / f"{name}.out")), Calculation(str(DATA / "orca7" / f"{name}.out"))


def test_version_7_is_supported():
    assert "7" in REGEXS
    assert Calculation(str(DATA / "orca7" / "g01_h2o_pure.out")).version == "7"


@pytest.mark.parametrize("name", sorted(TWINS))
def test_orca7_matches_orca6(name):
    v6, v7 = _pair(name)
    assert (v6.version, v7.version) == ("6", "7")
    assert v7.final_energy == pytest.approx(v6.final_energy, abs=1e-5)
    assert v7.charge == v6.charge and v7.mult == v6.mult
    np.testing.assert_array_equal(v7.atoms, v6.atoms)
    for kind in ("mulliken", "loewdin"):
        a, b = getattr(v6, kind), getattr(v7, kind)
        assert a.keys() == b.keys()
    np.testing.assert_allclose(np.asarray(v7.orbital_energies, float),
                               np.asarray(v6.orbital_energies, float), atol=1e-4)
    # degenerate MOs may rotate between versions: compare shapes only
    assert np.shape(v7.orbital_coefficients) == np.shape(v6.orbital_coefficients)
    assert np.shape(v7.basis_coeff) == np.shape(v6.basis_coeff)


@pytest.mark.parametrize("name", ["g05_methyloxirane_td", "allyl", "h2co"])
def test_orca7_tddft_matches_orca6(name):
    v6, v7 = _pair(name)
    assert v6.tddft_states.keys() == v7.tddft_states.keys()
    for mult in v6.tddft_states:
        s6, s7 = v6.tddft_states[mult], v7.tddft_states[mult]
        assert s6.keys() == s7.keys()
        for root in s6:
            assert s7[root]["energy"] == pytest.approx(s6[root]["energy"], abs=2e-3)


D3_BLOCK = """
----------------
TOTAL SCF ENERGY
----------------

Total Energy       :       -192.85183177670416 Eh           -5247.76513 eV

Components:
Nuclear Repulsion  :        124.40157081285057 Eh            3385.13884 eV
Electronic Energy  :       -317.24871026788844 Eh           -8632.77629 eV

---------------------------------------

-------------------------------------------------------------------------------
                          DFT DISPERSION CORRECTION                            
                                                                               
                              DFTD3 V3.1  Rev 1                                
                          USING Becke-Johnson damping                          
-------------------------------------------------------------------------------
The B3LYP functional is recognized
Active option DFTDOPT                   ...         4   

molecular C6(AA) [au] = 702.421842 


            DFT-D V3
 parameters
 s6 scaling factor         :     1.0000 

 Edisp/kcal,au: -5.825775114350  -0.009283962607 

-------------------------   ----------------
Dispersion correction           -0.009283963
-------------------------   ----------------
"""


@pytest.mark.parametrize("version", ["6", "7"])
def test_d3_dispersion_block_with_blank_lines(version):
    # the D3 block contains a triple newline before "DFT-D V3" (ORCA 6 and 7)
    d = get_energy_decomposition(D3_BLOCK, REGEXS[version])
    assert d["Dispersion correction"] == pytest.approx(-0.009283963)
    assert d["Total Energy"] == pytest.approx(-192.85183177670416 - 0.009283963)


def test_energy_decomposition_without_scf_block():
    assert get_energy_decomposition("SCF NOT CONVERGED AFTER   2 CYCLES", REGEXS["7"]) == {}
