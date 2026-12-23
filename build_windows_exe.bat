@echo off
rem Makes the Windows downloads in dist\release. Run run_windows.bat once before this.
rem The installer is made too when Inno Setup is installed (https://jrsoftware.org/isinfo.php).
cd /d "%~dp0"
if not exist .venv\installed.txt (
  echo Start run_windows.bat once first, then run this again.
  pause
  exit /b 1
)
.venv\Scripts\python -m pip install pyinstaller || .venv\Scripts\python -m pip install -i https://pypi.tuna.tsinghua.edu.cn/simple pyinstaller || goto failed
powershell -NoProfile -ExecutionPolicy Bypass -File tools\build_windows.ps1 -Python .venv\Scripts\python.exe || goto failed
echo.
echo Done and tested. The files are in dist\release
explorer dist\release
pause
exit /b
:failed
echo The build did not finish. See the messages above.
pause
exit /b 1
