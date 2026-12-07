# Launch the pinned OpenModelica 1.28 development OMEdit in an isolated profile (Sollab: tools/omedit-bridge).
# The OpenModelica installation and the profiles live in the local tools folder: $env:SOLLAB_TOOLS, else
# <Documents>\sollab-tools next to the sollab-viewer folder that holds this repository checkout.
# Process-local only: no user/machine environment variables, registry keys or the
# 1.27.1 installation and its %APPDATA% configuration are touched.
#
# Pinned build: OpenModelica-v1.28.0-dev-2213-gc3316fef06-64bit
#   upstream commit c3316fef06369e3c25d0d21cddb2aff84df0655e (2026-11-30)
#
# -Smooth     start bin\OMEdit-smooth.exe (96-sided pipe shapes; see sollab-tools\patches\omedit-pipe-segments)
#             instead of the unmodified bin\OMEdit.exe, which stays the default and the fallback.
# -Bridge     load the animation bridge into OMEdit (this folder's plugins\, built by build.py; nothing installed) and start the
#             sollab-animation MCP server if it is not running. Ports follow the profile's OMEdit MCP port P:
#             bridge P+20, sollab-animation MCP P+30 (owner profile: 3001 / 3021 / 3031).
# -ProfileDir use another profile folder (e.g. a disposable test profile); default profiles\om-1.28-dev.
# -Exe        start another executable from bin\ (qualification only, e.g. a deliberately mismatched copy).
param(
  [string[]]$Files = @(),
  [string]$WorkDir,
  [switch]$Smooth,
  [switch]$Bridge,
  [string]$ProfileDir,
  [string]$Exe
)
$ErrorActionPreference = 'Stop'
$Root    = if ($env:SOLLAB_TOOLS) { $env:SOLLAB_TOOLS } else { [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..\..\..\..\sollab-tools')) }
$OMHome  = if ($env:SOLLAB_OMHOME) { $env:SOLLAB_OMHOME } else { Join-Path $Root 'openmodelica-1.28.0-dev-2213' }
$Profile = if ($ProfileDir) { $ProfileDir } else { Join-Path $Root 'profiles\om-1.28-dev' }
if (-not $WorkDir) { $WorkDir = Join-Path $Profile 'work' }
$Roaming = Join-Path $Profile 'AppData\Roaming'
$Local   = Join-Path $Profile 'AppData\Local'
# Desktop/Documents: Windows shell dialogs resolve them under USERPROFILE and complain if they are missing.
foreach ($d in $Roaming, $Local, $WorkDir, (Join-Path $Local 'Temp'), (Join-Path $Profile 'Desktop'), (Join-Path $Profile 'Documents')) {
  New-Item -ItemType Directory -Force $d | Out-Null
}

$exeName = if ($Exe) { $Exe } elseif ($Smooth) { 'OMEdit-smooth.exe' } else { 'OMEdit.exe' }
$exePath = Join-Path $OMHome "bin\$exeName"
if (-not (Test-Path $exePath)) { throw "OMEdit not found at $exePath" }

$psi = New-Object Diagnostics.ProcessStartInfo $exePath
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
foreach ($k in 'QT_PLUGIN_PATH', 'QT_QPA_GENERIC_PLUGINS', 'SOLLAB_BRIDGE_PORT', 'SOLLAB_BRIDGE_LOG') { if ($e.ContainsKey($k)) { $e.Remove($k) } }

$extra = ''
if ($Bridge) {
  $ini = Join-Path $Roaming 'openmodelica\omedit.ini'
  $mcpPort = 3001
  if (Test-Path $ini) {  # port= inside [modelContextProtocol] only
    $section = ''
    foreach ($line in Get-Content $ini) {
      if ($line -match '^\s*\[(.+)\]\s*$') { $section = $Matches[1]; continue }
      if ($section -eq 'modelContextProtocol' -and $line -match '^\s*port\s*=\s*(\d+)') { $mcpPort = [int]$Matches[1]; break }
    }
  }
  $bridgeDir = $PSScriptRoot
  $plugin = Join-Path $bridgeDir 'plugins\generic\sollabbridge.dll'
  if (-not (Test-Path $plugin)) { throw "bridge plugin not built: run python $bridgeDir\build.py" }
  $e['QT_PLUGIN_PATH']         = Join-Path $bridgeDir 'plugins'
  $e['QT_QPA_GENERIC_PLUGINS'] = 'sollabbridge'
  $e['SOLLAB_BRIDGE_PORT']     = [string]($mcpPort + 20)
  $e['SOLLAB_BRIDGE_LOG']      = Join-Path $Local 'sollab-bridge.log'
  $animPort = $mcpPort + 30
  $listening = Get-NetTCPConnection -State Listen -LocalPort $animPort -ErrorAction SilentlyContinue
  $server = Join-Path $bridgeDir 'sollab_animation_mcp.py'
  if ($listening) {  # an animation server already runs on this port: warn if it is not this checkout's
    $owner = Get-CimInstance Win32_Process -Filter "ProcessId=$($listening[0].OwningProcess)" -ErrorAction SilentlyContinue
    if ($owner -and $owner.CommandLine -notlike "*$server*") {
      Write-Warning "port $animPort is served by another sollab-animation server (pid $($owner.ProcessId)): $($owner.CommandLine). Stop it to use $server."
    }
  }
  if (-not $listening) {
    $py = Join-Path $env:LOCALAPPDATA 'Programs\Python\Python310\pythonw.exe'
    if (-not (Test-Path $py)) { $py = (Get-Command pythonw.exe -ErrorAction SilentlyContinue).Source }
    if (-not $py) { throw 'pythonw.exe (Python 3.10+) not found for the sollab-animation MCP server' }
    Start-Process -FilePath $py -WindowStyle Hidden -ArgumentList @('-I', "`"$(Join-Path $bridgeDir 'sollab_animation_mcp.py')`"",
      '--omedit-port', $mcpPort, '--log', "`"$(Join-Path $Local 'sollab-animation-mcp.log')`"") | Out-Null
  }
  $extra = " bridge=127.0.0.1:$($mcpPort + 20) animation-mcp=http://127.0.0.1:$animPort/mcp"
}
$p = [Diagnostics.Process]::Start($psi)
"Started $exeName 1.28.0-dev-2213 pid=$($p.Id) profile=$Profile$extra"
