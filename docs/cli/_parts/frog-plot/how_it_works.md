1. **Reading.** Each file is read as text (`frogchem.spectra.read_xy`). A line is a data row when all its
   fields are numbers; fields are split on tabs or semicolons (then a comma is a decimal mark when the field
   has no dot) or else on commas and blanks. Lines before the data (instrument header, column titles) are
   skipped, and the data end at the first text line or the first row with a different number of columns
   (trailing metadata). Rows are sorted by x. The last text line before the data gives the column names
   when it has as many fields as the data.
2. **Curves.** One curve per file and per `--y-col`, labelled with the column name (one file) or the file
   name (several files), or with `--labels`. `--normalize` divides each curve by its largest |y| (inside
   `--xlim` when given).
3. **Spectrum axes** (`--spectrum`). The figure is drawn by the same function as the spectra of
   `frog-tddft` and `frog-vib`: UV/ECD on a wavelength axis with the energy (eV) on top (an x column with all
   values below 20 is read as eV and converted, λ = 1239.84193 / E), IR/VCD on a wavenumber axis from high
   to low, a zero line for ECD/VCD, curves normalised unless `--no-normalize`.
4. **Style.** Every figure goes through `frogchem.plotter`: same fonts, line widths and options
   (`--title`, `--colors`, `--figsize`, …) as the other FROG plots.
