<p align="center"><img src="assets/xview_logo.png" width="112" alt="XView logo"></p>
<h1 align="center">XView</h1>
<p align="center"><b>From diffractometer file to finished figure.</b><br>
Analyze and plot XRD, XRR and rocking curves.</p>
<p align="center"><a href="https://github.com/connectlattice/XView/releases">Download</a> · <a href="GUIDE.md">User guide</a> · <a href="https://connectlattice.net/">Website</a> · <a href="https://github.com/connectlattice/XView/issues">Report a problem</a></p>

![Comparing XRD scans in XView](assets/xrd.png)

> **Early version.** Check important results independently before you publish them.

## What you can do

- **Open** files of Rigaku, Bruker, Malvern Panalytical and other diffractometers, and any text or Excel table with angle and intensity
- **XRD:** peak search and fit, d, FWHM, crystallite size, Kα2, background, alignment to a substrate peak, reference lines of 20 materials
- **XRR:** thickness from the fringes, critical angle, electron density
- **XRR layer model:** fit of thickness, density and roughness of every layer, with density profile
- **Rocking curves (ω, φ, χ):** Gauss and pseudo-Voigt fit with FWHM in degrees and arcsec, R², and two peaks for a narrow peak on a broad one
- **Compare** many files with offset, normalization, color palettes and exact axis ranges
- **Export** figures as TIFF, JPG or PNG up to 1000 dpi, PDF, SVG or PowerPoint, and clean data for Origin

| XRR | Rocking curve |
|---|---|
| ![XRR](assets/xrr.png) | ![Rocking curve](assets/rocking.png) |

All pictures show the synthetic demo data that comes with the program (**Import → Demo data**).

## Install

1. Open the [releases page](https://github.com/connectlattice/XView/releases).
2. Download the file ending in `_Setup.exe` and follow the wizard. You need neither Python nor an administrator password.
3. If you cannot install software, download the file ending in `_Portable.exe` instead and start it directly. It opens more slowly.

You need 64-bit Windows 10 or 11. The program is not signed, so Windows may show a warning: choose **More info**, then **Run anyway**.

XView goes online only when you choose **Help → Check for updates**, and sends no data about you or your measurements.

## Run from source

You need Python 3.10 or newer. On Windows, download the source and double-click `run_windows.bat`. Or, on any system:

```
python -m pip install -r requirements.txt
python app.py
```

Run the tests with `python -m unittest discover -s tests`. `build_windows_exe.bat` makes the Windows program, and the installer if [Inno Setup](https://jrsoftware.org/isinfo.php) is installed.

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
