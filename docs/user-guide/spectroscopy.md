# Excited States & Spectroscopy

A TD-DFT calculation gives the vertical excited states of a molecule. FROG turns them into a readable
table, UV-Vis and ECD spectra, spin-orbit couplings, a charge-transfer index, and CIE colour
coordinates. The examples use the sample files in `files/`; run them from the repository root.
Each command is described in detail in its own page under [Command-line tools](../cli/reference.md).

---

## 1. The calculation you need

ORCA, for absorption and ECD (rotatory strengths are printed automatically):

```text
! B3LYP def2-TZVP
%tddft
  nroots 20
end
```

* More roots = a wider spectrum: 10–30 roots cover the near-UV/visible of a typical organic molecule.
* `triplets true` adds the triplet states; `dosoc true` (inside `%tddft`) adds spin-orbit couplings.
* For the charge-transfer analysis (`--dct`) also add `! PrintBasis PrintMOs`.
* Gaussian: `td=(nstates=20)` is also read (energies, f, R and transitions).

---

## 2. Excited-state table and SOC

```bash
frog-tddft files/soc.out
```

```text
│ State │ Mult │ Energy (eV) │     f │ R (1e-40 cgs) │ <S**2> │ Population  │
│ S1    │    1 │       2.778 │ 0.080 │        20.696 │  0.000 │ H->L (0.99) │
│ T1    │    3 │       2.506 │ 0.000 │        -0.000 │  2.000 │ H->L (0.88) │

│ State │    T1 │
│ S0    │ 6.857 │
│ S1    │ 1.040 │
```

* States are labelled per multiplicity: **S1, S2… T1, T2… D1… Q1…**; S0 is the ground state. The same
  labels are used in the SOC matrix (cm⁻¹; rows singlets, columns triplets) and in `--dct-states`.
* **f** (oscillator strength): > 0.1 bright, < 0.01 dark. **R** (rotatory strength, 10⁻⁴⁰ cgs): its sign
  pattern is what you compare with an experimental ECD spectrum.
* *Population* lists the orbital transitions with weight above `-t` (default 0.20): `H->L (0.99)` = 99 %
  HOMO → LUMO. Use `frog-mo` to see what those orbitals are made of.

---

## 3. UV-Vis and ECD spectra

```bash
frog-tddft files/tddft_mos.out --uv --fwhm 0.3 --x-start 6 --x-end 12 --save-spectra --out-dir spectra
```

(`--ecd` works the same way; water is achiral, so its rotatory strengths are zero.) Each transition becomes a Gaussian band of full width at half maximum `--fwhm` (eV) and the curves are
plotted on a wavelength axis (energy on top), **normalised** to a maximum of 1. ECD bands are weighted by
the transition energy (Δε ∝ E·R). `--shift -0.2` moves all energies by −0.2 eV, a common empirical
correction (hybrid functionals typically overestimate excitation energies by 0.1–0.4 eV). With several
files you also get a superimposed plot; with `-c checkpoint.json` a Boltzmann-averaged spectrum.
`--save-spectra` writes the curves as CSV (`Energy_eV`, `Wavelength_nm`, one column per curve).

The same functions are available in Python:

```python
import numpy as np
import frogchem as frog
from frogchem.cli.tddft_parser import extract_peaks, gaussian_convolution, state_label

calc = frog.read("files/soc.out")
for mult, states in calc.tddft_states.items():          # {multiplicity: {root: {...}}}
    for n, st in states.items():
        print(f"{state_label(mult, n)}: {st['energy']:.3f} eV  {1239.84193 / st['energy']:.1f} nm  "
              f"f = {st['fosc']:.4f}  R = {st['R']:.2f}")

calc = frog.read("files/tddft_mos.out")                     # water, 10 singlets
x = np.linspace(6.0, 12.0, 601)                           # energy grid, eV
E, f = extract_peaks(calc.tddft_states, 'fosc', shift=0.0)
uv = gaussian_convolution(x, E, f, fwhm=0.3)
print(f"UV maximum at {x[np.argmax(uv)]:.2f} eV ({1239.84193 / x[np.argmax(uv)]:.1f} nm)")
```

```text
S1: 2.778 eV  446.3 nm  f = 0.0800  R = 20.70
T1: 2.506 eV  494.7 nm  f = 0.0000  R = -0.00
UV maximum at 9.70 eV (127.8 nm)
```

For ECD, multiply the rotatory strengths by their energies before broadening
(`frogchem.cli.tddft_parser.ecd_band_intensities(E, R)`).

### Comparing with an experimental spectrum

`--exp` draws a measured spectrum in black on the same axes as the computed one:

```bash
frog-tddft conf_*/tddft.out -c checkpoint.json --ecd --shift -0.2 --exp exp_cd.txt
frog-tddft tddft.out --uv --ecd --exp uv=jasco.txt:3 ecd=jasco.txt:1
```

The file is plain text (instrument export or CSV): header lines are skipped, x is in nm (or in eV when
all values are below 20) in the first column, y in the column after `:` (0-based, default 1). With both
`--uv` and `--ecd` say which spectrum each file is (`uv=`, `ecd=`); an `--exp ecd=…` alone also turns on
`--ecd`. The experimental curve is normalised on its own inside the plotted window, so Δε, mdeg or
absorbance can be given as they are.

---

## 4. Charge-transfer distance (D_CT)

For each state FROG builds the difference density Δρ = ρ(excited) − ρ(ground) on a grid, finds the
barycentres of the regions where density is gained and lost, and reports their distance Δr (the D_CT
index of Le Bahers, Adamo and Ciofini, *JCTC* 2011, 7, 2498):

```bash
frog-tddft files/tddft_mos.out --dct --dct-states S1 S2 --voxels 40 --chimerax --out-dir dct
```

```text
│ State │ Energy (eV) │ Wavelength (nm) │ Osc. Strength (f) │ Δr (Å)            │ Dipole Moment │ q_CT (e) │ Σw    │
│ S1    │ 7.58        │ 163.6           │ 0.0337            │ 0.86 (Local Exc.) │ 0.7181        │ 0.831    │ 0.999 │
│ S2    │ 9.46        │ 131.1           │ 0.0000            │ 0.89 (Local Exc.) │ 0.7643        │ 0.862    │ 0.996 │
```

* Δr < 1.5 Å = local excitation, > 2 Å = charge transfer, in between = mixed (`--le-threshold`,
  `--ct-threshold`). *Dipole Moment* is q_CT·Δr in e·Å.
* *q_CT* is the charge that moves (the integral of the positive part of Δρ). Δρ is built only from the
  transitions printed in the output, and *Σw* is the sum of their weights: Δρ is divided by Σw, so a
  value well below 1 means that many small transitions are missing. Δr does not depend on this scaling.
* One cube per state (`<stem>_S1_delta_rho.cube`) is written unless `--no-save-cube`; `--chimerax`
  writes a ChimeraX script that opens these cubes and draws the two barycentres (blue +, red −).
* A difference-density cube can be analysed again directly:
  `frog-tddft files/1_p8_orca_S1_delta_rho.cube` gives Δr = 0.77 Å (Local Exc.).

### Orbital grid for ChimeraX

```bash
frog-tddft files/tddft_mos.out --orbital-grid --dct --dct-states S1-S3 --voxels 40 --out-dir grid
```

takes the orbitals of the transitions with weight ≥ 0.10 in the four lowest states (`--grid-states`,
`--grid-weight`), writes them to one multicube (`grid/tddft_mos_orbitals.cube`) and writes
`grid/tddft_mos_grid.py`. Opened in ChimeraX (`open grid/tddft_mos_grid.py`), the script shows one copy of
the molecule per orbital, virtual orbitals on top and occupied below, and with `--dct` the Δρ of the
states at the bottom, with a caption of the states and their transitions. `--grid-frontier N` adds
HOMO−N … LUMO+N, `--grid-orbitals 14-17 20` chooses the orbitals by hand. Run from a terminal, the
command lists the orbitals and asks before writing (`--yes` skips the question).

---

## 5. Colour: CIE 1931 coordinates

`frog-cie` converts spectra in CSV files (the file names below are placeholders for your own spectra) (columns `wavelength` in nm and `intensity`, or names given
with `--wl`/`--int`) into CIE 1931 (x, y) chromaticity coordinates and draws them on the diagram. It needs
the optional package `colour-science`.

```bash
frog-cie green_emission.csv                                  # emission: shape of the spectrum only
frog-cie uv_absorbance.csv --spectrum-type absorption -o abs.png   # perceived colour of the sample (D65)
```

For a synthetic Gaussian emission band at 520 nm (σ = 20 nm) the result is x = 0.1468, y = 0.6902 (green);
for an absorbance of 1.0 at 450 nm (σ = 30 nm) with `--spectrum-type absorption` it is x = 0.4160,
y = 0.4748 (the sample looks yellow, the complement of the absorbed blue).

---

## 6. IR and VCD spectra

`frog-vib` reads ORCA (`! Freq`, `%freq vcd true end` for VCD) and Gaussian (`freq`, `freq=vcd`) outputs,
lists the modes and draws the spectra with the same look and options as the UV/ECD ones:

```bash
frog-vib files/test.out --ir --scale 0.98 --fwhm 12 --x-start 500 --x-end 3500
frog-vib conf_*/freq.out -c checkpoint.json --vcd --x-start 900 --x-end 1800 --exp vcd_exp.txt
```

Bands are Lorentzians of FWHM `--fwhm` (cm⁻¹) centred at the frequencies scaled by `--scale`; VCD bands are
weighted by the frequency (Δε ∝ ν̃·R). The wavenumber axis runs from high to low, imaginary modes are left
out (with a warning), and `--exp` works as in `frog-tddft` (`ir=`/`vcd=`, x in cm⁻¹).

---

## 7. Plotting experimental data in the same style

`frog-plot` draws any x-y text file with the FROG style; `--spectrum uv|ecd|ir|vcd` uses the axes of the
computed spectra, so a measured spectrum gets a figure that matches them:

```bash
frog-plot exp_cd.txt --spectrum ecd -o exp_ecd.svg
frog-plot jasco.txt --y-col 1 3 --labels CD Abs --normalize
```

