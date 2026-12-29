; Inno Setup script for the XView installer.
; tools\build_windows.ps1 calls it like this:  ISCC.exe /DAppVersion=1.2 XView.iss
#ifndef AppVersion
  #error Give the version: ISCC.exe /DAppVersion=1.2 XView.iss
#endif

[Setup]
; Never change AppId: Windows uses it to recognize older versions and replace them.
AppId={{7826E876-F7F8-4F47-9512-258641537416}
AppName=XView
AppVersion={#AppVersion}
AppVerName=XView {#AppVersion}
AppPublisher=Team connectlattice.net
AppPublisherURL=https://connectlattice.net
AppSupportURL=https://github.com/connectlattice/XView/issues
AppUpdatesURL=https://github.com/connectlattice/XView/releases
AppCopyright=Copyright (C) 2026 Shahbaz Afzal and the XView contributors
; Installs for the current user, so no administrator password is needed. The user can choose "all users".
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
DefaultDirName={autopf}\XView
DisableProgramGroupPage=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0
WizardStyle=modern
SetupIconFile=xview.ico
WizardSmallImageFile=assets\installer.bmp
; Left side of the last page: logo, name and department. One file per screen scale (100 to 250 %)
WizardImageFile=assets\installer_side_100.bmp,assets\installer_side_125.bmp,assets\installer_side_150.bmp,assets\installer_side_200.bmp,assets\installer_side_250.bmp
UninstallDisplayIcon={app}\XView.exe
UninstallDisplayName=XView
Compression=lzma2/max
SolidCompression=yes
OutputDir=dist\release
OutputBaseFilename=XView_{#AppVersion}_Setup

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[InstallDelete]
; Files of an older version that the new one no longer has
Type: filesandordirs; Name: "{app}\_internal"
; Shortcuts of older versions: their names had no version, or another one
Type: files; Name: "{autodesktop}\XView.lnk"
Type: files; Name: "{autodesktop}\XView ?.*.lnk"
Type: files; Name: "{autoprograms}\XView.lnk"
Type: files; Name: "{autoprograms}\XView ?.*.lnk"

[Files]
Source: "dist\XView_app\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "LICENSE"; DestDir: "{app}"; Flags: ignoreversion
Source: "THIRD_PARTY_NOTICES.txt"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\XView {#AppVersion}"; Filename: "{app}\XView.exe"
Name: "{autodesktop}\XView {#AppVersion}"; Filename: "{app}\XView.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\XView.exe"; Description: "{cm:LaunchProgram,XView}"; Flags: nowait postinstall skipifsilent

[Code]
{ Only one XView on a PC. Setup itself replaces an older version in the same folder. The code below removes an older one
  that is somewhere else: in another folder, or installed for all users while this one is for the current user (or the
  other way round). The settings of XView are not touched. }
const
  UninstallKey = 'Software\Microsoft\Windows\CurrentVersion\Uninstall\{7826E876-F7F8-4F47-9512-258641537416}_is1';

function RemoveOther(Root: Integer): String;
var
  Folder, Exe, Version: String;
  Code, I: Integer;
begin
  Result := '';
  if not RegQueryStringValue(Root, UninstallKey, 'Inno Setup: App Path', Folder) then
    Exit;
  if CompareText(RemoveBackslash(Folder), RemoveBackslash(ExpandConstant('{app}'))) = 0 then
    Exit;
  if not RegQueryStringValue(Root, UninstallKey, 'UninstallString', Exe) then
    Exit;
  Exe := RemoveQuotes(Exe);
  if not FileExists(Exe) then
    Exit;
  RegQueryStringValue(Root, UninstallKey, 'DisplayVersion', Version);
  Log('Removing XView ' + Version + ' in ' + Folder);
  if ShellExec('', Exe, '/VERYSILENT /SUPPRESSMSGBOXES /NORESTART', '', SW_SHOWNORMAL, ewWaitUntilTerminated, Code) then
    for I := 1 to 60 do
    begin
      if not FileExists(Exe) then
        Exit;
      Sleep(500);
    end;
  Result := 'XView ' + Version + ' is still installed in ' + Folder + ' and could not be removed.' + #13#10 + #13#10 +
    'Close XView, uninstall it in the Windows settings under Apps, then run this setup again.';
end;

function PrepareToInstall(var NeedsRestart: Boolean): String;
begin
  Result := RemoveOther(HKCU);
  if Result = '' then
    Result := RemoveOther(HKLM64);
end;
