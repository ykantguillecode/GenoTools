; Instalador de Windows. Uso: ISCC /DVersion=x.y.z packaging\genotools.iss
[Setup]
AppId={{6F1D3A52-9C0B-4E77-A0B4-2D9E5C7B8A14}
AppName=GenoTools
AppVersion={#Version}
AppPublisher=ykantguillecode
AppPublisherURL=https://github.com/ykantguillecode/GenoTools
DefaultDirName={autopf}\GenoTools
DisableProgramGroupPage=yes
; Sin permisos de administrador salvo que el usuario elija instalar para todos.
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
LicenseFile=..\LICENSE
SetupIconFile=..\dist\genotools.ico
UninstallDisplayIcon={app}\genotools.ico
OutputDir=..\dist
OutputBaseFilename=GenoTools-{#Version}-setup-x64
SolidCompression=yes
WizardStyle=modern

[Languages]
Name: "en"; MessagesFile: "compiler:Default.isl"
Name: "es"; MessagesFile: "compiler:Languages\Spanish.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; Flags: unchecked

[Files]
Source: "..\target\release\genotools.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\dist\genotools.ico"; DestDir: "{app}"

[Icons]
Name: "{autoprograms}\GenoTools"; Filename: "{app}\genotools.exe"; IconFilename: "{app}\genotools.ico"
Name: "{autodesktop}\GenoTools"; Filename: "{app}\genotools.exe"; IconFilename: "{app}\genotools.ico"; Tasks: desktopicon

[Run]
Filename: "{app}\genotools.exe"; Description: "{cm:LaunchProgram,GenoTools}"; Flags: nowait postinstall skipifsilent
