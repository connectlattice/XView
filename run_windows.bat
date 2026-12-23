@echo off
rem First run installs what the program needs (a few minutes). Later runs start directly.
cd /d "%~dp0"
fc /b requirements.txt .venv\installed.txt >nul 2>nul && goto start
where py >nul 2>nul && (set "PY=py -3") || (set "PY=python")
%PY% --version >nul 2>nul || goto nopython
echo Preparing the program for first use...
if not exist .venv\Scripts\python.exe %PY% -m venv .venv || goto failed
.venv\Scripts\python -m pip install -r requirements.txt
if errorlevel 1 (
  echo Trying the Tsinghua mirror...
  .venv\Scripts\python -m pip install -i https://pypi.tuna.tsinghua.edu.cn/simple -r requirements.txt || goto failed
)
copy /y requirements.txt .venv\installed.txt >nul
:start
start "" .venv\Scripts\pythonw.exe app.py %*
exit /b
:nopython
echo Python 3.10 or newer was not found. Install it from https://www.python.org/downloads/
echo and tick "Add python.exe to PATH" in the installer.
pause
exit /b 1
:failed
echo Installation failed. Check the internet connection and the messages above.
pause
exit /b 1
