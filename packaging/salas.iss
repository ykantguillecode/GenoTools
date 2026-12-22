; Instalador de Windows. Uso: ISCC /DVersion=x.y.z packaging\salas.iss
[Setup]
; AppId se conserva del instalador de GenoTools (proyecto renombrado a Salas): así actualiza instalaciones existentes en vez de duplicarlas.
AppId={{6F1D3A52-9C0B-4E77-A0B4-2D9E5C7B8A14}
AppName=Salas
AppVersion={#Version}
AppPublisher=ykantguillecode
AppPublisherURL=https://github.com/ykantguillecode/Salas
DefaultDirName={autopf}\Salas
DisableProgramGroupPage=yes
; Sin permisos de administrador salvo que el usuario elija instalar para todos.
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
LicenseFile=..\LICENSE
SetupIconFile=..\dist\salas.ico
UninstallDisplayIcon={app}\salas.ico
OutputDir=..\dist
OutputBaseFilename=Salas-{#Version}-setup-x64
SolidCompression=yes
WizardStyle=modern

[Languages]
Name: "en"; MessagesFile: "compiler:Default.isl"
Name: "es"; MessagesFile: "compiler:Languages\Spanish.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; Flags: unchecked

[Files]
Source: "..\target\release\salas.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\dist\salas.ico"; DestDir: "{app}"

[Icons]
Name: "{autoprograms}\Salas"; Filename: "{app}\salas.exe"; IconFilename: "{app}\salas.ico"
Name: "{autodesktop}\Salas"; Filename: "{app}\salas.exe"; IconFilename: "{app}\salas.ico"; Tasks: desktopicon

[Run]
Filename: "{app}\salas.exe"; Description: "{cm:LaunchProgram,Salas}"; Flags: nowait postinstall skipifsilent
