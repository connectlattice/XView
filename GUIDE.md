# XView user guide

The same topics with pictures are in **Help → User manual (PDF)**.

Desktop program for X-ray diffraction (XRD), X-ray reflectivity (XRR), rocking curves and phi scans. It opens the files of many diffractometers and finds the type of each scan by itself.

## Use

1. **Open files…**, the **Import** menu (files, folder, recent files), or drop files or a folder on the window. All types can be mixed. A file with several scans gives one row per scan.
2. **Check type and wavelength.** XView finds the type from the scan axis, the angle range and the file name. If it is wrong, right-click the row and choose *Type*, or use *Settings → Type and wavelength*. A gray wavelength was not in the file; Cu Kα1 is assumed.
3. **Look at the tabs:** Scan (the selected row with its fit), XRD, XRR, Rocking curve and Phi scan (all ticked rows of that type in one plot), and All.
4. **Use the panel on the left.** It changes with the tab and holds what belongs to this type of scan. An orange line says which other settings are on.
5. **Export…** Only ticked rows are saved.
6. **Open in Origin** draws the visible plot in Origin.

## Plots

- **Scale** and **x axis:** linear, log or square root; 2θ or q; for rocking curves the angle or the distance from the center. XRR can also be shown as I × q⁴, which makes the fringes easier to see.
- **Normalize** divides every curve by its highest value.
- **Offset** moves the curves apart: decades on a log scale, full heights on the others. The numbers of the y axis are hidden then, because they mean nothing for moved curves.
- **Double-click a text in the plot** to change it: legend labels, layer names, the title, and both axis titles. Enter takes the new text, Esc leaves the old one, and an empty field brings back the automatic text. XView remembers the labels of a file.
- **Peak labels** writes the position at every peak, in the *Scan* tab and in the XRD and phi scan tabs.
- **Reference lines…** marks the peaks of known materials. A line is shown only if the scan has a peak within the distance that you set there. Make it larger for strained or alloyed films. Si, STO and BFO are listed by surface, so Si (100) and Si (111) stay apart. Own lines are typed as `34.42 ZnO 002; 42.91 MgO 200`, with 2θ for Cu Kα1. *Show all lines* draws them without a peak too.
- **Double-click** in an XRD scan (tab *Scan*) adds a peak, or removes one that is already found. *Analysis → Find peaks automatically again* undoes this.

XView remembers these settings for each type of scan.

## Graph properties

Click the graph with the gear beside the magnifier, or press Ctrl+G. The window belongs to the visible plot, and every change shows at once. An orange dot on the icon means that you changed an axis of this plot.

- **Lines and symbols:** draw the measured data as line, scatter or line + symbol. Choose the symbol from the table of Origin's symbols, its size and edge, the line width, and at how many points a symbol is drawn. *Another symbol for every curve* helps in black and white print. *Curve* changes all files of this type together or only one; a right-click on a file and *Line and symbol…* does the same. Fits stay lines. Every type of scan has its own settings.
- **Colors:** in a comparison the palette, *Spread* (spaces the colors evenly over the palette, good for a series) and *Reverse*; in the tab *Scan* the colors of data and fit. Click a color in the file list to change one curve.
- **Axes:** title, range, increment, and major and minor ticks (in, out or none). In titles and labels, `H_{2}O` gives a subscript and `cm^{-1}` a superscript.

## Open in Origin

**Open in Origin** (or File → Open in Origin, Ctrl+Shift+G) draws the visible plot in Origin. Origin starts by itself if it is closed; that can take half a minute. In an open Origin, a new workbook and a new graph are added to your project, and nothing else is changed.

- It needs Origin or OriginPro 2021 or later on the same computer. XView works without it as well.
- The graph is a normal Origin graph: every curve, color, text and axis can be changed there. Its numbers are in the workbook, in the sheet *Plot*; the sheets *Measured* hold the measured data and the fits.
- Curves, fits, reference lines, lines of crystal structures, colors, legend, axis titles, ranges and scales are taken over. If you zoomed in, Origin shows the same part.
- The format is always the same: a frame of 80 × 60 mm, Arial, axis titles 18 pt and numbers 12 pt. The page gets wider only for long numbers. Phi scans of several layers share one frame of this size.
- Lines, symbols and colors are those of Graph properties.
- Texts can sit a little differently, because Origin places them in its own way.
- If something looks wrong, Help → Details of the last plot in Origin shows what XView asked for.

## Compare with CIF

Open **CIF…** above the XRD plot (Ctrl+F), or drop a CIF file on the window. XView contains no CIF files and keeps none; it only remembers where yours are.

- **Powder:** all reflections, with their strength. **Film or single crystal:** only the planes parallel to the surface, for example `001`, `111` or `0001`. In a 2θ-ω scan of an epitaxial film no other peaks appear.
- The lines are drawn below the curves, one strip for each structure. For powders, the calculated curve can also be drawn over the scan.
- **Fit to the peaks** changes the lattice until the calculated peaks meet the measured ones, and says by how much. For a film, this is the spacing of the planes parallel to the surface.
- The change is compared with the CIF. The CIF of a pure material says nothing about the strain of an alloy: a different composition changes the lattice too.
- First move the scan to the substrate peak with *Align peak to*, otherwise a shift of the scan looks like a change of the lattice.
- If a CIF names a space group but lists no symmetry operations, open it in VESTA and export it again.

## Analysis

- **Peaks and baseline:** *Peak sensitivity* says how clearly a peak must stand out from the noise. *High* finds weaker peaks, but it can take noise for a peak. Here you also subtract the background and read the area between two angles.
- **Smoothing:** moving average, Savitzky–Golay or Gauss, for all scans of one type. The fits still use the measured points, unless you tick *Calculate with the smoothed data too*. Smoothing can make peaks wider, so mention it in a publication. Peaks are always searched in the measured points.

## Rocking curve fit

Open **Rocking curve fit…** (Ctrl+J).

- **Function:** Gauss, Lorentz, pseudo-Voigt, Voigt, Pearson VII or asymmetric pseudo-Voigt, with one or two peaks and a constant or sloping background.
- **Values:** type a value to keep it fixed, tick it to fit it again. Limits are typed as `0.5 – 2`. *Use for all ticked* gives the same fixed values and limits to all ticked rocking curves.
- **Compare functions** fits all of them and ranks them. Every further value makes R² better, so the ranking uses the BIC, which counts the number of values. A difference below 6 means practically as good.
- **Residual:** it should look like noise. A wave means that the function does not suit the peak.

## Phi scans

Open the phi scan of every layer, one file each. One layer on a substrate, or a single scan, works as well.

- The tab **Phi scan** shows one panel per layer. The layer with the widest peaks comes first and the substrate last. Drag the names on the left to change the order, and double-click one to rename it, for example `Layer A (101)`.
- **In-plane rotation** is the smallest angle between the peaks of two layers. It is right only if the scans were measured without turning the sample on the holder in between. Choose the layer to compare with under *Rotation compared with*.
- XView uses the file name as the name of the layer. If the file holds 2θ and χ, it suggests the reflection.

## Z scans

Open a Z scan like any other file, or with *Analysis → Z scan*.

- **First scan**, 2θ = 0, the sample cuts the direct beam: the curve looks like stairs. Set Z to the middle of the fall. If there are two falls, the sample covers only a part of the beam: the first one counts. The width of the fall is the beam height, if the surface was parallel to the beam. Use a step of about 1/20 of the slit.
- **Second scan**, on a reflection: the curve is a hill. Set Z to its top, or to the middle if the top is flat.
- A **peak before the fall** means that the detector also catches the reflected beam. Set 2θ to the center of the direct beam (measured with the sample out of the beam) and scan again.
- *Save as XRR setup* keeps the beam height for the layer model.

## XRR layer model

Select an XRR curve and click **Layer model…** (or press Ctrl+L).

1. **Enter the layers** from the surface down to the substrate. *Add layer* puts a new one above the selected row. Choose a material or type its formula, for example `Mg0.2Zn0.8O`. Sapphire (0006), Si (100) and Si (111) are first in the list of substrates.
2. **Check values and limits.** Ticked values are fitted between their limits. Give the thickness limits that are wide enough to include the real value. If you know the density, untick it.
3. Click **Fit**. The curve is updated while XView searches. **Stop** keeps the best answer so far. **Refine** is fast and only improves values that are already close.
4. **Give beam height and sample length** (along the beam). At small angles the beam is longer than the sample, and a part misses it. XView calculates the angle where this ends. Keep the beam height as a *setup*, for example one for every slit. The slit on the tube side is a good first value; a Z scan is better.
5. **Try your own values.** Type thickness, density or roughness: the curve and the deviation follow at once. *Keep for comparison* keeps the present values, so you can put several models next to each other.
6. **Look at the curve, not only at the numbers.** The yellow note gives the deviation of the fit (about 1 or less is good) and says if other values fit almost as well.
7. **Click Check model** before you use the values. It fits the curve again with other ranges, a free 2θ shift and a thin surface layer. The ± then shows how much the values change, and the note says whether a surface layer makes the fit clearly better. Often the curve cannot tell; then only the sum of film and surface layer is reliable.

- **2θ shift:** tick it if the critical angle of curve and model do not fit together although the substrate is right. Keep the density of the substrate fixed then, because it sets the scale.
- **Beam longer than the sample:** at small angles a part of the beam misses the sample, so the intensity first rises with the angle.
- **The direct beam** at very small angles is not part of the model. Start the fit above it. The gray parts of the plot are not used.
- **Si substrates** usually have 1 to 2 nm of native oxide. Add a SiO2 layer directly above the substrate and see if the fit improves. *Check model* tests a thin layer on the surface.
- Start with few layers. Every layer adds three unknown values, and a good fit with many of them is not always the right one.
- XRR cannot tell the orientation of a crystal. Si (100) and Si (111) give the same curve.
- **Fit all ticked** fits all ticked XRR curves with the same layers and limits. *Save model…* and *Open model…* keep the layers for another day.
- **Report…** makes a folder with a report (PDF and HTML), the drawing of the layers, fit, residual, density profile, and every curve as a text file.
- **Export…** saves the layers of all models as `XRR_layer_models.csv`, and curve and density profile with the Origin data.

## Menus

- **File:** export, remove from the list, exit
- **Import:** files, a whole folder, recent files
- **Edit:** copy the results table or the plot, legend text, colors
- **View:** tabs (Ctrl+1 to Ctrl+6), graph properties, axes, reset zoom, reference lines
- **Analysis:** peaks and baseline, rocking curve fit, compare with CIF, Z scan, XRR layer model and report, smoothing
- **Tools:** calculator (2θ, d and q, lattice constant, crystallite size, thickness from fringes, density from the critical angle), file header
- **Settings:** type and wavelength, diffractometer (instrument width, Kα2, counts per second), palettes, reset
- **Help:** manual, this guide, daily look for a new version (can be switched off), calculations, files, keyboard shortcuts, check for updates, report a problem, licenses, about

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

- **Peak search:** peaks that stand out from the counting noise by 5 times its size (*Peak sensitivity: Normal*). Look at very weak peaks with care: close to the limit, noise can look like a peak.
- If no good fit is possible, position and width are read off the curve, and a note says so.
- **Fit:** pseudo-Voigt, Gauss or Lorentz on a straight background. Peaks that overlap are fitted together. With *Kα2 in the beam*, every peak gets a partner of half the height at the Kα2 angle.
- **d** = λ / (2 sin θ).
- **Crystallite size** = 0.9 λ / (β cos θ), the Scherrer equation, with the FWHM β in radians. If you enter the *Instrument width* b, β² = FWHM² − b². The size is a lower limit, because strain also makes peaks wider. Sizes above 300 nm are not shown.
- **Subtract background:** the SNIP method.
- **Align peak to:** adds one constant to 2θ so that the chosen peak sits at the given angle, for example a substrate peak. The change is written in the note.
- **Reference lines** come from usual lattice constants of the unstrained materials. Every line belongs to one peak at most.
- **Area between two angles** is the sum of the counts above a straight line, times the step.

### XRR

- **Critical angle** 2θc: where the intensity falls to half of the total reflection.
- **Electron density** = π θc² / (re λ²). The calculator turns 2θc and a composition into g/cm³. For a thin film on a denser layer this is only an estimate.
- **Thickness:** the fringes are repeated evenly in √(q² − qc²), with a period of 2π / t. XView finds the strongest periods of I × q⁴ with a Fourier transform. If the fringe minima (red triangles) are as regular as those of a single film, thickness 1 is calculated from their spacing.
- In a stack, some periods belong to the sum of neighboring layers, not to one layer.
- **Thickness resolution** is 2π divided by the used range. Periods closer than this cannot be separated.
- *Thickness from 2θ* chooses another part of the curve.

### XRR layer model

- **Curve:** Parratt recursion. Rough interfaces are described by the factor of Nevot and Croce, exp(−2 k₁ k₂ σ²).
- **Optical constants:** δ = re λ² NA ρ Σ n f₁ / (2π Σ n M), and β in the same way with f₂. f₁ and f₂ are the tables of C. T. Chantler (NIST), for wavelengths from 0.42 to 3.09 Å.
- **Measurement:** the curve is multiplied by the intensity and by sin θ / sin θs below the angle θs where the beam is wider than the sample, blurred with a Gauss curve (resolution), and the background is added.
- **Fit:** differences of log₁₀ of the intensity, weighted with the counting noise and a floor of 7 %. *Fit* runs a differential evolution three times from random values and refines the best answer by least squares.
- **Deviation of the fit:** root mean square of the weighted differences.
- **± values** after *Fit* come from the noise only and are much too small. After *Check model*, the ± is the largest change of the value in fits with 85 % and 70 % of the range, with a later start, with a free 2θ shift and with a surface layer. What a surface layer takes from the uppermost film is not part of the ±; the note says it.
- **Surface layer:** the oxide of the main metal of the uppermost layer, or the same material with a lower density if it is an oxide. XView calls it probable only if the deviation falls below 70 % of the one without it.
- **Fringes and model:** a warning appears if the thickness from the fringes fits to no layer and no sum of neighboring layers.
- All equations are in chapter 13 of the PDF manual.
- **Density limits** start at 75 to 110 % of the bulk value. For alloys such as AlScN, the bulk value is calculated from the binary nitrides. The real value depends on the crystal structure, so it is only a starting point.

### Rocking curves

- The whole scan is fitted with a constant or sloping background, and all points count the same. This is an ordinary least-squares fit.
- **Gauss fit** and the chosen function are both given, each with its R² = 1 − Σ(y − fit)² / Σ(y − mean)².
- **FWHM (read off)** is measured at half height above a straight line between the ends of the scan, without a fit. If it differs clearly from the fit, the peak is not a single one.
- **Lorentz part:** 0 % is a Gauss peak, 100 % a Lorentz peak.
- **Two peaks** fits a narrow peak on a broad one and gives both widths.
- **Voigt** is a Gauss peak blurred by a Lorentz peak. Its FWHM is calculated from the curve. **Pearson VII** goes from Lorentz (m = 1) to Gauss (large m).
- **BIC** = n ln(sum of squares / n) + k ln n, with n points and k fitted values. The lowest one is best.
- χ scans are treated in the same way.

### Compare with CIF

- Structure factors from all atoms of the cell, with the angle-dependent scattering factors of D. Waasmaier and A. Kirfel (1995), the anomalous parts of C. T. Chantler, occupancies and isotropic thermal parameters. Without thermal parameters in the file, B = 0.5 Å².
- Strength of a powder line: |F|² of all planes with this spacing times (1 + cos² 2θ) / (sin² θ cos θ). A monochromator, absorption and preferred orientation are not included.
- A measured peak belongs to the nearest calculated one, within the distance that you set.

### Beam height and sample length

- The beam is longer than the sample up to 2θ = 2 arcsin(beam height / sample length). This holds for a beam with sharp edges; a Gaussian one gives a value up to 28 % larger (A. Das et al., arXiv:1804.00839), so the fit may move it from 0.95 to 1.3 times.
- Z scan: the first fall is fitted with a beam of constant height with soft edges. The beam height is the whole fall divided by its steepest slope.

### Phi scans

- Peaks are searched on the full circle, so one at 0° is not cut in two. Every peak is fitted with the counting statistics of the scan.
- **In-plane rotation:** the mean position of the peaks of each layer within one period, and the difference of two layers.
- Peaks narrower than 1.5 steps get no FWHM, only a limit.

## Notes in the Status column

*Check note* means that a value may be wrong. Select the row and read the yellow line, for example: the scan is too short for the peak, there are too few points across the FWHM, or the detector may have been saturated.
