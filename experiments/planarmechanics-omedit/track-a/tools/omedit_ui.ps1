# UI Automation helpers for driving a specific OMEdit process.
# Usage examples:
#   .\omedit_ui.ps1 -ProcessId 123 -Screenshot out.png
#   .\omedit_ui.ps1 -ProcessId 123 -Menu 'Simulation>Simulate with Animation'
#   .\omedit_ui.ps1 -ProcessId 123 -List 'Window'      # dump elements of a control type
#   .\omedit_ui.ps1 -ProcessId 123 -Click 'Rotate Left' # invoke a button by name
param(
  [Parameter(Mandatory)][int]$ProcessId,
  [switch]$Maximize,       # maximize the window (narrow windows collapse toolbar buttons into an overflow menu)
  [string]$Screenshot,
  [string[]]$Menu,
  [string]$List,
  [string]$Click,
  [string]$DoubleClick,
  [string]$CloseWindow,    # close an MDI sub-window (e.g. an animation) by its exact title
  [string]$Select,         # select a tab / list item by name (e.g. the Modeling perspective tab)
  [string]$MouseAt,        # 'x,y' screen coordinates for a left click
  [string]$Keys,           # SendKeys string sent to the foreground OMEdit window
  [string]$NameFilter = ''
)
Add-Type -AssemblyName UIAutomationClient, UIAutomationTypes, System.Drawing, System.Windows.Forms
Add-Type @'
using System; using System.Runtime.InteropServices;
public static class W {
  [DllImport("user32.dll")] public static extern bool SetForegroundWindow(IntPtr h);
  [DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr h, int c);
  [DllImport("user32.dll")] public static extern bool GetWindowRect(IntPtr h, out RECT r);
  [DllImport("user32.dll")] public static extern bool SetCursorPos(int x, int y);
  [DllImport("user32.dll")] public static extern void mouse_event(uint f, uint x, uint y, uint d, IntPtr e);
  public static void Click(int x, int y, int n) { SetCursorPos(x, y); for (int i = 0; i < n; i++) { mouse_event(2,0,0,0,IntPtr.Zero); mouse_event(4,0,0,0,IntPtr.Zero); System.Threading.Thread.Sleep(60);} }
  [StructLayout(LayoutKind.Sequential)] public struct RECT { public int L, T, R, B; }
}
'@
$AE = [Windows.Automation.AutomationElement]
$TS = [Windows.Automation.TreeScope]
$proc = Get-Process -Id $ProcessId
$h = $proc.MainWindowHandle
$root = $AE::FromHandle($h)
function Find-ByName($scope, $name) {
  $c = New-Object Windows.Automation.PropertyCondition($AE::NameProperty, $name)
  $scope.FindFirst($TS::Descendants, $c)
}
function Invoke-El($el) {
  $p = $null
  if ($el.TryGetCurrentPattern([Windows.Automation.InvokePattern]::Pattern, [ref]$p)) { $p.Invoke(); return }
  if ($el.TryGetCurrentPattern([Windows.Automation.ExpandCollapsePattern]::Pattern, [ref]$p)) { $p.Expand(); return }
  if ($el.TryGetCurrentPattern([Windows.Automation.TogglePattern]::Pattern, [ref]$p)) { $p.Toggle(); return }
  throw "No invoke pattern on '$($el.Current.Name)'"
}
if ($Menu) {
  $Menu = @($Menu | ForEach-Object { $_ -split '>' } | ForEach-Object { $_.Trim() })   # 'Simulation>Simulate with Animation'
  [W]::SetForegroundWindow($h) | Out-Null
  $scope = $root
  foreach ($m in $Menu) {
    $el = $null
    for ($i = 0; $i -lt 20 -and -not $el; $i++) {
      $el = Find-ByName $scope $m
      if (-not $el) { $el = Find-ByName $AE::RootElement $m }  # popup menus are top-level
      if (-not $el) { Start-Sleep -Milliseconds 150 }
    }
    if (-not $el) { throw "Menu item not found: $m" }
    Invoke-El $el
    Start-Sleep -Milliseconds 300
  }
  "Invoked: $($Menu -join ' > ')"
}
if ($Click) {
  $el = Find-ByName $root $Click
  if (-not $el) { throw "Element not found: $Click" }
  Invoke-El $el; "Clicked: $Click"
}
if ($Maximize) { [W]::ShowWindow($h, 3) | Out-Null; Start-Sleep -Milliseconds 800; 'Maximized' }
if ($CloseWindow) {
  $c = New-Object Windows.Automation.AndCondition(
    (New-Object Windows.Automation.PropertyCondition($AE::NameProperty, $CloseWindow)),
    (New-Object Windows.Automation.PropertyCondition($AE::ControlTypeProperty, [Windows.Automation.ControlType]::Window)))
  $el = $root.FindFirst($TS::Descendants, $c)
  if (-not $el) { throw "Window not found: $CloseWindow" }
  # MDI sub-windows expose no WindowPattern: focus the window, then use Qt's standard Ctrl+F4 (close active sub-window)
  [W]::SetForegroundWindow($h) | Out-Null
  $el.SetFocus(); Start-Sleep -Milliseconds 400
  [Windows.Forms.SendKeys]::SendWait('^{F4}'); "Closed: $CloseWindow"
}
if ($Select) {
  $el = Find-ByName $root $Select
  if (-not $el) { throw "Element not found: $Select" }
  $sp = $null
  if ($el.TryGetCurrentPattern([Windows.Automation.SelectionItemPattern]::Pattern, [ref]$sp)) { $sp.Select() } else { Invoke-El $el }
  "Selected: $Select"
}
if ($DoubleClick) {
  [W]::SetForegroundWindow($h) | Out-Null
  # restrict to library-tree items so same-named tabs/messages are not matched
  $cond = New-Object Windows.Automation.AndCondition(
    (New-Object Windows.Automation.PropertyCondition($AE::NameProperty, $DoubleClick)),
    (New-Object Windows.Automation.PropertyCondition($AE::ControlTypeProperty, [Windows.Automation.ControlType]::TreeItem)))
  $el = $root.FindFirst($TS::Descendants, $cond)
  if (-not $el) { throw "Library tree item not found: $DoubleClick" }
  $b = $el.Current.BoundingRectangle
  [W]::Click([int]($b.X + [Math]::Min(40, $b.Width/2)), [int]($b.Y + $b.Height/2), 2); "Double-clicked: $DoubleClick"
}
if ($MouseAt) {
  [W]::SetForegroundWindow($h) | Out-Null
  $xy = $MouseAt -split ','; [W]::Click([int]$xy[0], [int]$xy[1], 1); "Clicked at $MouseAt"
}
if ($Keys) {
  [W]::SetForegroundWindow($h) | Out-Null
  Start-Sleep -Milliseconds 200
  [Windows.Forms.SendKeys]::SendWait($Keys); "Sent keys: $Keys"
}
if ($List) {
  $ct = [Windows.Automation.ControlType]::$List
  $c = New-Object Windows.Automation.PropertyCondition($AE::ControlTypeProperty, $ct)
  foreach ($el in $root.FindAll($TS::Descendants, $c)) {
    $n = $el.Current.Name
    if ($n -like "*$NameFilter*") {
      $v = ''
      $vp = $null
      if ($el.TryGetCurrentPattern([Windows.Automation.ValuePattern]::Pattern, [ref]$vp)) { $v = ' value=' + $vp.Current.Value }
      $sp = $null
      if ($el.TryGetCurrentPattern([Windows.Automation.SelectionPattern]::Pattern, [ref]$sp)) { $v += ' selected=' + (($sp.Current.GetSelection() | ForEach-Object { $_.Current.Name }) -join ',') }
      "{0} | {1} | enabled={2}{3}" -f $List, $n, $el.Current.IsEnabled, $v
    }
  }
}
if ($Screenshot) {
  [W]::ShowWindow($h, 3) | Out-Null   # maximize
  [W]::SetForegroundWindow($h) | Out-Null
  Start-Sleep -Milliseconds 700
  $r = New-Object W+RECT; [W]::GetWindowRect($h, [ref]$r) | Out-Null
  $bmp = New-Object Drawing.Bitmap ($r.R - $r.L), ($r.B - $r.T)
  $g = [Drawing.Graphics]::FromImage($bmp)
  $g.CopyFromScreen($r.L, $r.T, 0, 0, $bmp.Size)
  $bmp.Save($Screenshot, [Drawing.Imaging.ImageFormat]::Png); $g.Dispose(); $bmp.Dispose()
  "Saved $Screenshot"
}
