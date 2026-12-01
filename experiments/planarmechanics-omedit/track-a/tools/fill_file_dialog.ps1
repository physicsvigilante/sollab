# Fill and accept a native Open-File dialog owned by an OMEdit process, using plain keyboard input.
# (UI Automation calls into a modal file dialog can hang, so this uses only Win32 + SendKeys.)
#   .\fill_file_dialog.ps1 -ProcessId 123 -Path C:\full\path\Model_res.mat
param([Parameter(Mandatory)][int]$ProcessId, [Parameter(Mandatory)][string]$Path, [int]$WaitSeconds = 10)
Add-Type -AssemblyName System.Windows.Forms
Add-Type @'
using System; using System.Runtime.InteropServices;
public static class FD { [DllImport("user32.dll")] public static extern bool SetForegroundWindow(IntPtr h); }
'@
$hwnd = $null
for ($i = 0; $i -lt $WaitSeconds * 4 -and -not $hwnd; $i++) {
  $line = & (Join-Path $PSScriptRoot 'list_windows.ps1') -ProcessId $ProcessId | Where-Object { $_ -match '\| #32770 \|' } | Select-Object -First 1
  if ($line) { $hwnd = [IntPtr][Convert]::ToInt64(($line -split ' \| ')[0], 16) } else { Start-Sleep -Milliseconds 250 }
}
if (-not $hwnd) { throw 'no file dialog appeared' }
[FD]::SetForegroundWindow($hwnd) | Out-Null
Start-Sleep -Milliseconds 500
$escaped = [regex]::Replace($Path, '[+^%~(){}\[\]]', '{$0}')   # SendKeys metacharacters
[Windows.Forms.SendKeys]::SendWait($escaped + '{ENTER}')
"Typed path into dialog: $Path"
