# Launch the pinned OpenModelica 1.28 development OMEdit in an isolated profile.
# Process-local only: no user/machine environment variables, registry keys or the
# 1.27.1 installation and its %APPDATA% configuration are touched.
#
# Pinned build: OpenModelica-v1.28.0-dev-2213-gc3316fef06-64bit
#   upstream commit c3316fef06369e3c25d0d21cddb2aff84df0655e (2026-11-30)
param(
  [string[]]$Files = @(),
  [string]$WorkDir
)
$ErrorActionPreference = 'Stop'
$Root    = $PSScriptRoot
$OMHome  = Join-Path $Root 'openmodelica-1.28.0-dev-2213'
$Profile = Join-Path $Root 'profiles\om-1.28-dev'
if (-not $WorkDir) { $WorkDir = Join-Path $Profile 'work' }
$Roaming = Join-Path $Profile 'AppData\Roaming'
$Local   = Join-Path $Profile 'AppData\Local'
foreach ($d in $Roaming, $Local, $WorkDir, (Join-Path $Local 'Temp')) { New-Item -ItemType Directory -Force $d | Out-Null }

$exe = Join-Path $OMHome 'bin\OMEdit.exe'
if (-not (Test-Path $exe)) { throw "OMEdit not found at $exe" }

$psi = New-Object Diagnostics.ProcessStartInfo $exe
$psi.UseShellExecute = $false
$psi.WorkingDirectory = $WorkDir
$psi.Arguments = ($Files | ForEach-Object { '"' + $_ + '"' }) -join ' '
$e = $psi.EnvironmentVariables
# Qt QSettings (omedit.ini) follows the RoamingAppData known folder; omc's
# package manager and library index follow APPDATA. Redirect both.
$e['USERPROFILE']      = $Profile
$e['APPDATA']          = $Roaming
$e['LOCALAPPDATA']     = $Local
$e['TEMP']             = Join-Path $Local 'Temp'
$e['TMP']              = Join-Path $Local 'Temp'
$e['OPENMODELICAHOME'] = $OMHome
if ($e.ContainsKey('OPENMODELICALIBRARY')) { $e.Remove('OPENMODELICALIBRARY') }
if ($e.ContainsKey('HOME')) { $e.Remove('HOME') }
$e['PATH'] = (Join-Path $OMHome 'bin') + ';' + $e['PATH']
$p = [Diagnostics.Process]::Start($psi)
"Started OMEdit 1.28.0-dev-2213 pid=$($p.Id) profile=$Profile"
