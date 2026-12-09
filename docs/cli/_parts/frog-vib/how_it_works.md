The parser reads the sticks of the last frequency calculation: from ORCA the `IR SPECTRUM` table (mode,
ν̃ₖ in cm⁻¹, integrated intensity Aₖ in km/mol) and, when printed, the `VCD SPECTRUM` table (rotational
strength Rₖ in 10⁻⁴⁴ esu² cm²); from Gaussian the `Frequencies`, `IR Inten` and `Rot. str.` (`freq=vcd`)
lines. ORCA leaves imaginary modes out of its IR table; Gaussian prints them with a negative frequency and
they are dropped here.

1. **Modes table.** One row per mode with its frequency, the scaled frequency (`--scale` s), Aₖ and Rₖ.
2. **Spectra** (`--ir`, `--vcd`). The window `--x-start`…`--x-end` (400–4000 cm⁻¹) is sampled every
   0.25 cm⁻¹. Each real mode becomes an area-normalised band g (Lorentzian of FWHM `--fwhm`, 10 cm⁻¹, or
   Gaussian with `--line-shape gaussian`) centred at s·ν̃ₖ:

   $$
   \varepsilon(\tilde\nu) \propto \sum_k A_k\, g(\tilde\nu - s\tilde\nu_k)
   \qquad
   \Delta\varepsilon(\tilde\nu) \propto \sum_k s\tilde\nu_k\, R_k\, g(\tilde\nu - s\tilde\nu_k)
   $$

   (the VCD bands are weighted by the frequency, as the ECD bands by the energy in `frog-tddft`). All the
   curves of one plot are divided by the largest |value| among them, so relative heights in a superimposed
   plot are kept. The x axis runs from high to low wavenumber; VCD plots have a zero line.
3. **Ensemble** (`-c`). The spectrum of each conformer is computed as above and summed with its Boltzmann
   weight before the normalisation.
4. **Experiment** (`--exp`). The measured spectrum (first block of numeric rows, sorted by x, y from column
   COL) is drawn in black on every plot of its kind, divided by its own largest |y| inside the window.
