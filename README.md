<p align="center"><img src="assets/xview_logo.png" width="112" alt="XView logo"></p>
<h1 align="center">XView</h1>
<p align="center"><b>From diffractometer file to finished figure.</b><br>
Analyze and plot XRD, XRR, rocking curves and phi scans.</p>
<p align="center"><a href="https://github.com/connectlattice/XView/releases">Download</a> · <a href="XView_Manual.pdf">User manual (PDF)</a> · <a href="GUIDE.md">User guide</a> · <a href="https://connectlattice.net/">Website</a> · <a href="https://github.com/connectlattice/XView/issues">Report a problem</a></p>

![Comparing XRD scans in XView](assets/xrd.png)

> **Early version.** Check important results independently before you publish them.

## What you can do

- **Open** files of Rigaku, Bruker, Malvern Panalytical and other diffractometers, and any text or Excel table with angle and intensity
- **XRD:** peak search and fit, d, FWHM, crystallite size, Kα2, background, alignment to a substrate peak, reference lines of common films and substrates
- **XRR:** thickness from the fringes, critical angle, electron density
- **XRR layer model:** fit of thickness, density and roughness of every layer, with density profile, comparison of models, and a report
- **Rocking curves (ω, χ):** FWHM in degrees and arcsec with Gauss, Lorentz, Voigt, pseudo-Voigt, Pearson VII or an asymmetric peak, a ranking of these functions, and two peaks for a narrow peak on a broad one
- **Phi scans:** the layers of an epitaxial stack below each other, symmetry, FWHM and in-plane rotation
- **Compare with your own CIF files:** calculated peaks for powders and films, with the change of the lattice constants
- **Smooth** noisy scans. The measured points are never changed
- **Compare** many files with offset, normalization, color palettes and exact axis ranges
- **Graph properties**: line, scatter or line + symbol with the symbols of Origin, colors and axes in one window
- **Export** figures as TIFF, JPG or PNG up to 1000 dpi, PDF, SVG or PowerPoint, and clean data for Origin
- **Open in Origin**: the visible plot as an editable graph in Origin 2021 or later, with its data in a workbook

| XRR layer model | Phi scan |
|---|---|
| ![XRR layer model](assets/xrr.png) | ![Phi scan](assets/phi.png) |

All pictures show made-up curves, not measurements.

## Install

1. Open the [releases page](https://github.com/connectlattice/XView/releases).
2. Download the file ending in `_Setup.exe` and follow the wizard. You need neither Python nor an administrator password.
3. If you cannot install software, download the file ending in `_Portable.exe` instead and start it directly. It opens more slowly.

You need 64-bit Windows 10 or 11. The program is not signed, so Windows may show a warning: choose **More info**, then **Run anyway**.

Once a day at the start, XView asks GitHub if there is a newer version, and offers it to you. You can switch this off in the **Help** menu. It sends no data about you or your measurements.

## Run from source

You need Python 3.10 or newer. On Windows, download the source and double-click `run_windows.bat`. Or, on any system:

```
python -m pip install -r requirements.txt
python app.py
```

Run the tests with `python -m unittest discover -s tests`. `manual/make_manual.py` makes the PDF manual. `build_windows_exe.bat` makes the Windows program, and the installer if [Inno Setup](https://jrsoftware.org/isinfo.php) is installed.

`xv_read.py` and `xv_core.py` have no interface code, so you can use them in your own scripts:

```python
from xv_core import process
from xv_read import load_file

scan = load_file("sample.ras")[0]
result = process(scan)
for peak in result.peaks:
    print(peak.x, peak.fwhm)
```

How each value is calculated is described in the [user guide](GUIDE.md#calculations).

## License

XView is free software under the [GNU General Public License, version 3](LICENSE). If you distribute a changed version, you must share its source code under the same license.

Copyright (C) 2026 Shahbaz Afzal and the XView contributors

XView includes other open source software under its own licenses. See [THIRD_PARTY_NOTICES.txt](THIRD_PARTY_NOTICES.txt). It is independent software and not a product of Rigaku, Bruker, Malvern Panalytical or OriginLab.
