# SPDX-License-Identifier: GPL-3.0-only
# Builds and tests the Windows downloads. Everything to publish ends up in dist\release.
# Needs Python with requirements.txt and pyinstaller, and Inno Setup (https://jrsoftware.org) for the installer.
param([string]$Python = "python", [switch]$TestInstaller)
$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot)

function Invoke-Checked([string]$What, [scriptblock]$Command) {
    Write-Host "== $What"
    & $Command
    if ($LASTEXITCODE -ne 0) { throw "$What failed (code $LASTEXITCODE)" }
}

function Start-Checked([string]$What, [string]$File, [string[]]$Arguments) {
    Write-Host "== $What"
    Remove-Item xview_selftest.log -ErrorAction SilentlyContinue
    $p = Start-Process $File -ArgumentList $Arguments -Wait -PassThru
    if (Test-Path xview_selftest.log) { Get-Content xview_selftest.log }
    if ($p.ExitCode -ne 0) { throw "$What failed (code $($p.ExitCode))" }
}

$version = (Select-String -Path app.py -Pattern '^VERSION = "([^"]+)"').Matches[0].Groups[1].Value
Write-Host "XView $version"
Remove-Item dist -Recurse -Force -ErrorAction SilentlyContinue

Invoke-Checked "Collect licenses" { & $Python tools/third_party_notices.py }
Invoke-Checked "Build the program" { & $Python -m PyInstaller --noconfirm --clean XView.spec }
# scans for the test only: calculated here, deleted at the end, never part of the program
$data = Join-Path ([IO.Path]::GetTempPath()) "XView_test_scans"
Invoke-Checked "Calculate scans for the test" { & $Python tests/made_up.py $data }
$test = "--selftest", "`"$data`""
Start-Checked "Test the portable program" "dist\XView.exe" $test
Start-Checked "Test the program folder" "dist\XView_app\XView.exe" $test

New-Item dist\release -ItemType Directory -Force | Out-Null
Copy-Item dist\XView.exe "dist\release\XView_${version}_Portable.exe"

$places = "${env:ProgramFiles(x86)}\Inno Setup *\ISCC.exe", "$env:ProgramFiles\Inno Setup *\ISCC.exe", "$env:LOCALAPPDATA\Programs\Inno Setup *\ISCC.exe"
$iscc = Get-ChildItem $places -ErrorAction SilentlyContinue | Sort-Object FullName | Select-Object -Last 1
if ($iscc) {
    Invoke-Checked "Build the installer" { & $iscc.FullName /Q "/DAppVersion=$version" XView.iss }
} elseif ($TestInstaller) {
    throw "Inno Setup was not found."
} else {
    Write-Host "Inno Setup is not installed, so only the portable program was made."
}

if ($TestInstaller) {
    $target = Join-Path ([IO.Path]::GetTempPath()) "XView installer test"
    $quiet = "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART"
    $before = "$target before"
    Start-Checked "Install in a first folder" "dist\release\XView_${version}_Setup.exe" ($quiet + "/CURRENTUSER" + "/DIR=`"$before`"")
    if (-not (Test-Path "$before\XView.exe")) { throw "The first installation is missing." }
    Start-Checked "Install in another folder" "dist\release\XView_${version}_Setup.exe" ($quiet + "/CURRENTUSER" + "/DIR=`"$target`"")
    if (Test-Path "$before\XView.exe") { throw "Two versions are installed: the first one was not removed." }
    Start-Checked "Test the installed program" "$target\XView.exe" $test
    Start-Checked "Uninstall" "$target\unins000.exe" $quiet
    for ($i = 0; $i -lt 30 -and (Test-Path "$target\XView.exe"); $i++) { Start-Sleep 1 }
    if (Test-Path "$target\XView.exe") { throw "Uninstalling left the program behind." }
}

Remove-Item $data -Recurse -Force -ErrorAction SilentlyContinue
$sums = Get-ChildItem dist\release\*.exe | ForEach-Object { (Get-FileHash $_ -Algorithm SHA256).Hash.ToLower() + "  " + $_.Name }
$sums | Out-File dist\release\SHA256SUMS.txt -Encoding ascii
$sums
