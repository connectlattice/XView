# PyInstaller recipe. Use: python -m PyInstaller --noconfirm --clean XView.spec
# Makes dist/XView.exe (one portable file) and dist/XView_app (a folder for the installer; starts faster).
import sys

from PyInstaller.utils.hooks import collect_data_files

data = [(f, ".") for f in ("xview.ico", "GUIDE.md", "LICENSE", "THIRD_PARTY_NOTICES.txt", "xv_scattering.npz", "xv_form_factors.npz", "XView_Manual.pdf")] + [("assets/xview_logo.png", "assets")]
a = Analysis(["app.py"], datas=data + collect_data_files("pptx"),
             hiddenimports=["matplotlib.backends.backend_pdf", "matplotlib.backends.backend_svg", *(["originpro", "OriginExt"] if sys.platform == "win32" else [])],   # loaded by name
             excludes=["tkinter", "PySide6.QtQml", "PySide6.QtQuick"])
pyz = PYZ(a.pure)
look = dict(name="XView", icon="xview.ico", console=False, upx=False)
portable = EXE(pyz, a.scripts, a.binaries, a.datas, **look)
app = EXE(pyz, a.scripts, exclude_binaries=True, **look)
folder = COLLECT(app, a.binaries, a.datas, name="XView_app", upx=False)
