# XView user guide

Desktop program for X-ray diffraction (XRD), X-ray reflectivity (XRR) and rocking curves. It opens the files of many diffractometers and finds the type of each scan by itself.

## Use

1. **Open files…**, the **Import** menu (files, folder, recent files), or drop files or a folder on the window. All types can be mixed. A file with several scans gives one row per scan.
2. **Check type and wavelength.** XView finds the type from the scan axis, the angle range and the file name. If it is wrong, choose the type under *Set type and wavelength* and click *Apply to selected*. A gray wavelength was not in the file; Cu Kα1 is assumed.
3. **Look at the tabs:** Scan (the selected row with its fit), XRD, XRR and Rocking curve (all ticked rows of that type in one plot), and All.
4. **Export…** Only ticked rows are saved.

## Plots

- **Scale** and **x axis:** log or linear; 2θ or q; for rocking curves the angle or the distance from the center. XRR can also be shown as I × q⁴, which makes the fringes easier to see.
- **Normalize** divides every curve by its highest value.
- **Offset** moves the curves apart: decades on a log scale, full heights on a linear one. The numbers of the y axis are hidden then, because they mean nothing for moved curves.
- **Reference lines…** marks the peaks of known materials. Own lines are typed as `35.90 AlScN 002; 41.68 Al₂O₃ 006`, with 2θ for Cu Kα1.
- **Double-click** in an XRD scan (tab *Scan*) adds a peak, or removes one that is already found. *Edit → Find peaks automatically again* undoes this.
- **Axes…** sets range, increment and minor ticks. Click a color in the file list to change the color of one curve.

XView remembers these settings for each type of scan.

## XRR layer model

Select an XRR curve and click **Layer model…** (or press Ctrl+L).

1. **Enter the layers** from the surface down to the substrate. *Add layer* puts a new one above the selected row. Choose a material or type its formula, for example `Al0.67Sc0.33N`. Sapphire (0006), Si (100) and Si (111) are first in the list of substrates.
2. **Check values and limits.** Ticked values are fitted between their limits. Give the thickness limits that are wide enough to include the real value. If you know the density, untick it.
3. Click **Fit**. The curve is updated while XView searches. **Stop** keeps the best answer so far. **Refine** is fast and only improves values that are already close.
4. **Look at the curve, not only at the numbers.** The yellow note gives the deviation of the fit (about 1 or less is good) and says if other values fit almost as well.

- **2θ shift:** tick it if the critical angle of curve and model do not fit together although the substrate is right. Keep the density of the substrate fixed then, because it sets the scale.
- **Beam wider than the sample:** at small angles a part of the beam misses the sample, so the intensity first rises with the angle.
- **The direct beam** at very small angles is not part of the model. Start the fit above it. The gray parts of the plot are not used.
- **Si substrates** usually have 1 to 2 nm of native oxide. Add a SiO2 layer directly above the substrate and see if the fit improves. A thin surface oxide can be tested in the same way.
- Start with few layers. Every layer adds three unknown values, and a good fit with many of them is not always the right one.
- XRR cannot tell the orientation of a crystal. Si (100) and Si (111) give the same curve.
- **Fit all ticked** fits all ticked XRR curves with the same layers and limits. *Save model…* and *Open model…* keep the layers for another day.
- **Export…** saves the layers of all models as `XRR_layer_models.csv`, and curve and density profile with the Origin data.

## Menus

- **File:** export, remove from the list, exit
- **Import:** files, a whole folder, recent files, demo data
- **Edit:** copy the results table or the plot, legend text, colors, peaks
- **View:** tabs (Ctrl+1 to Ctrl+5), axes, reset zoom, reference lines
- **Tools:** calculator (2θ, d and q, lattice constant, crystallite size, thickness from fringes, density from the critical angle), file header, palettes, reset settings
- **Help:** this guide, calculations, files, keyboard shortcuts, check for updates, report a problem, licenses, about

## Files

XView looks at the content of a file, not only at its name.

| Diffractometer | Files |
|---|---|
| Rigaku | `.ras`, `.rasx`, `.raw` (SmartLab), `.asc`, text |
| Bruker, Siemens | `.brml`, `.raw` (versions 1 to 4), `.uxd`, text |
| Malvern Panalytical, Philips | `.xrdml`, `.udf`, `.csv`, text |
| Others | `.xy`, `.xye`, `.txt`, `.dat`, `.csv`, `.xlsx`, `.xls`, Jade `.mdi`, Sietronics `.cpi`, FullProf |

- A text or Excel file needs one column with the angle and one with the intensity. Names above the columns are used if they are there.
- If a machine writes a format that XView does not know, export the scan as text (`.xy`, `.txt` or `.csv`) there and open that file.
- Reciprocal space maps and results files of layer models are not opened. A message says so.
- Rigaku files give the attenuator as a factor. XView multiplies the counts by it.
- **Tools → File header** shows all settings that the diffractometer wrote.

## Calculations

### XRD

- **Peak search:** peaks that stand out from the noise by *Smallest peak*. Lower it to find weaker peaks. Look at very weak peaks with care: close to the limit, noise can look like a peak.
- **Fit:** pseudo-Voigt, Gauss or Lorentz on a straight background. Peaks that overlap are fitted together. With *Kα2 in the beam*, every peak gets a partner of half the height at the Kα2 angle.
- **d** = λ / (2 sin θ).
- **Crystallite size** = 0.9 λ / (β cos θ), the Scherrer equation, with the FWHM β in radians. If you enter the *Instrument width* b, β² = FWHM² − b². The size is a lower limit, because strain also makes peaks wider. Sizes above 300 nm are not shown.
- **Subtract background:** the SNIP method.
- **Align peak to:** adds one constant to 2θ so that the chosen peak sits at the given angle, for example a substrate peak. The change is written in the note.
- **Reference lines** come from usual lattice constants of the unstrained materials.

### XRR

- **Critical angle** 2θc: where the intensity falls to half of the total reflection.
- **Electron density** = π θc² / (re λ²). The calculator turns 2θc and a composition into g/cm³. For a thin film on a denser layer this is only an estimate.
- **Thickness:** the fringes are repeated evenly in √(q² − qc²), with a period of 2π / t. XView finds the strongest periods of I × q⁴ with a Fourier transform. If the fringe minima (red triangles) are as regular as those of a single film, thickness 1 is calculated from their spacing.
- In a stack, some periods belong to the sum of neighboring layers, not to one layer.
- **Thickness resolution** is 2π divided by the used range. Periods closer than this cannot be separated.
- *XRR range* chooses another part of the curve.

### XRR layer model

- **Curve:** Parratt recursion. Rough interfaces are described by the factor of Nevot and Croce, exp(−2 k₁ k₂ σ²).
- **Optical constants:** δ = re λ² NA ρ Σ n f₁ / (2π Σ n M), and β in the same way with f₂. f₁ and f₂ are the tables of C. T. Chantler (NIST), for wavelengths from 0.42 to 3.09 Å.
- **Measurement:** the curve is multiplied by the intensity and by sin θ / sin θs below the angle θs where the beam is wider than the sample, blurred with a Gauss curve (resolution), and the background is added.
- **Fit:** differences of log₁₀ of the intensity, weighted with the counting noise and a floor of 7 %. *Fit* runs a differential evolution three times from random values and refines the best answer by least squares.
- **Deviation of the fit:** root mean square of the weighted differences.
- **± values** come from the noise only. The real uncertainty is larger, because a real layer is never perfectly even. Typical are 1 % for the thickness and a few % for the density.
- **Density limits** start at 75 to 110 % of the bulk value. For alloys such as AlScN, the bulk value is calculated from the binary nitrides. The real value depends on the crystal structure, so it is only a starting point.

### Rocking curves

- The whole scan is fitted with a constant background, and all points count the same. This is an ordinary least-squares fit.
- **Gauss fit** and the chosen shape are both given, each with its R² = 1 − Σ(y − fit)² / Σ(y − mean)².
- **FWHM (read off)** is measured at half height above a straight line between the ends of the scan, without a fit. If it differs clearly from the fit, the peak is not a single one.
- **Lorentz part:** 0 % is a Gauss peak, 100 % a Lorentz peak.
- **Two peaks** fits a narrow peak on a broad one and gives both widths.
- φ and χ scans are treated in the same way.

## Notes in the Status column

*Check note* means that a value may be wrong. Select the row and read the yellow line, for example: the scan is too short for the peak, there are too few points across the FWHM, or the detector may have been saturated.
