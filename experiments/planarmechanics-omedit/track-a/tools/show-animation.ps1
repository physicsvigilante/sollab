# Take a model that exists in a running OMEdit (authored through MCP) to an open native animation.
#
#   .\show-animation.ps1 -Model SollabSlider [-Spec specs\slider.json] [-Port 3001] [-Screenshot out.png]
#
# 1. (optional) author the model from a spec through native MCP tools
# 2. MCP checkModel, then MCP simulate = the validation gate (build-only, external-function allowlist, run)
# 3. make the model current in OMEdit (Modeling perspective, Libraries tree) and verify via MCP activeModel
# 4. invoke the native 'Simulate with Animation' toolbar button (same action as Simulation > Simulate with Animation)
#    through UI Automation; the toolbar button is used because popup menus are not reliably exposed
# 5. confirm: the animation window for <Model>_res.mat exists, result + _visual.xml are newer than step 4,
#    and MCP getSimulationResultPath points at the result
# Exit code 0 only if all confirmations pass; a JSON summary is printed either way.
param(
  [Parameter(Mandatory)][string]$Model,
  [string]$Spec,
  [int]$Port = 3001,
  [string]$Screenshot,
  [int]$TimeoutSeconds = 120
)
$ErrorActionPreference = 'Stop'
$Here = $PSScriptRoot
$ui = Join-Path $Here 'omedit_ui.ps1'
$url = "http://127.0.0.1:$Port/mcp"
$sw = [Diagnostics.Stopwatch]::StartNew()
$r = [ordered]@{ model = $Model; ok = $false }

function Invoke-Mcp([string]$Tool, [hashtable]$Arguments = @{}) {
  $body = @{ jsonrpc = '2.0'; id = 1; method = 'tools/call'; params = @{ name = $Tool; arguments = $Arguments } } | ConvertTo-Json -Depth 8 -Compress
  $reply = Invoke-RestMethod -Uri $url -Method Post -Body $body -ContentType 'application/json' -TimeoutSec 600
  $text = ($reply.result.content | ForEach-Object { $_.text }) -join "`n"
  if ($reply.error -or $reply.result.isError) { throw "$Tool failed: $text" }
  return $text
}
# UI Automation calls can block forever behind a modal dialog; always bound them.
function Invoke-Ui([string[]]$UiArgs, [int]$Seconds = 20) {
  $out = [IO.Path]::GetTempFileName()
  # Start-Process joins ArgumentList without quoting, so quote every value token.
  $quoted = ($UiArgs | ForEach-Object { if ($_ -like '-*') { $_ } else { '"' + $_ + '"' } }) -join ' '
  $line = "-NoProfile -ExecutionPolicy Bypass -File `"$ui`" -ProcessId $($script:OmPid) $quoted"
  $err = [IO.Path]::GetTempFileName()
  $p = Start-Process powershell -ArgumentList $line -RedirectStandardOutput $out -RedirectStandardError $err -WindowStyle Hidden -PassThru
  $null = $p.Handle   # cache the handle, otherwise ExitCode can read back empty on Windows PowerShell 5.1
  if (-not $p.WaitForExit($Seconds * 1000)) { $p.Kill(); throw "UI step timed out: $($UiArgs -join ' ')" }
  $p.WaitForExit()   # parameterless call finalizes the process object so ExitCode is populated
  $text = (Get-Content $out -Raw) + (Get-Content $err -Raw); Remove-Item $out, $err -ErrorAction SilentlyContinue
  if ($p.ExitCode -ne 0) { throw "UI step failed ($($UiArgs -join ' ')): $text" }
  return $text
}
function Get-Dialogs { & (Join-Path $Here 'list_windows.ps1') -ProcessId $script:OmPid | Where-Object { $_ -match '\| #32770 \|' } }

try {
  $conn = Get-NetTCPConnection -State Listen -LocalPort $Port -ErrorAction Stop
  $script:OmPid = $conn.OwningProcess
  $r.omeditPid = $script:OmPid

  if ($Spec) {
    & python -I (Join-Path $Here 'author_model.py') $Spec --url $url | Out-Null
    if ($LASTEXITCODE -ne 0) { throw 'authoring failed' }
    $r.authoredSeconds = [math]::Round($sw.Elapsed.TotalSeconds, 1)
  }
  Invoke-Ui @('-Maximize') | Out-Null   # a narrow window hides most toolbar buttons in an overflow menu
  $r.check = (Invoke-Mcp checkModel @{ className = $Model }) -replace "`n", ' '
  Invoke-Mcp simulate @{ className = $Model } | Out-Null            # validation gate
  $r.gateSeconds = [math]::Round($sw.Elapsed.TotalSeconds, 1)

  # OMEdit switches to the Plotting perspective when a simulation finishes (possibly after we return), and the
  # Simulate actions only exist in the Modeling perspective. So each attempt re-selects Modeling and the model first.
  $t0 = Get-Date; $invoked = $false
  for ($try = 1; $try -le 6 -and -not $invoked; $try++) {
    try {
      Invoke-Ui @('-Select', 'Modeling') | Out-Null; Start-Sleep -Milliseconds 800
      Invoke-Ui @('-DoubleClick', $Model) | Out-Null; Start-Sleep -Milliseconds 800
      if ((Invoke-Mcp activeModel) -ne $Model) { throw "active model is not $Model" }
      $t0 = Get-Date
      Invoke-Ui @('-Click', 'Simulate with Animation') -Seconds 20 | Out-Null; $invoked = $true
    } catch {
      $d = Get-Dialogs; if ($d) { throw "blocked by dialog: $($d -join '; ')" }
      if ($try -eq 6) { throw }
      Start-Sleep -Milliseconds 1500
    }
  }
  $r.attempts = $try - 1

  # confirm
  $work = Join-Path (Split-Path (Invoke-Mcp getSimulationResultPath @{ className = $Model }) -Parent) '.'
  $deadline = (Get-Date).AddSeconds($TimeoutSeconds); $confirmed = $false
  while ((Get-Date) -lt $deadline -and -not $confirmed) {
    Start-Sleep -Milliseconds 1000
    $res = Join-Path $work "${Model}_res.mat"; $vis = Join-Path $work "${Model}_visual.xml"
    if ((Test-Path $res) -and (Test-Path $vis) -and (Get-Item $res).LastWriteTime -gt $t0 -and (Get-Item $vis).LastWriteTime -gt $t0) {
      $wins = Invoke-Ui @('-List', 'Window', '-NameFilter', "${Model}_res.mat") -Seconds 20
      if ($wins -match [regex]::Escape("${Model}_res.mat")) { $confirmed = $true }
    }
  }
  $r.animationWindow = $confirmed
  $r.resultPath = (Invoke-Mcp getSimulationResultPath @{ className = $Model }).Trim()
  $r.dialogs = @(Get-Dialogs)
  if ($Screenshot) { Invoke-Ui @('-Screenshot', $Screenshot) | Out-Null; $r.screenshot = $Screenshot }
  $r.animateSeconds = [math]::Round(((Get-Date) - $t0).TotalSeconds, 1)
  $r.ok = $confirmed -and ($r.dialogs.Count -eq 0)
} catch { $r.error = "$_" }
$r.totalSeconds = [math]::Round($sw.Elapsed.TotalSeconds, 1)
$r | ConvertTo-Json -Depth 4
if (-not $r.ok) { exit 1 }
