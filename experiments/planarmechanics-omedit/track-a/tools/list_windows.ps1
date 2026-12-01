# List visible top-level windows of a process using plain Win32 (never blocks on a busy/modal app).
param([Parameter(Mandatory)][int]$ProcessId)
Add-Type @'
using System; using System.Text; using System.Collections.Generic; using System.Runtime.InteropServices;
public static class EW {
  public delegate bool Cb(IntPtr h, IntPtr l);
  [DllImport("user32.dll")] static extern bool EnumWindows(Cb cb, IntPtr l);
  [DllImport("user32.dll")] static extern uint GetWindowThreadProcessId(IntPtr h, out uint pid);
  [DllImport("user32.dll", CharSet=CharSet.Unicode)] static extern int GetWindowText(IntPtr h, StringBuilder s, int n);
  [DllImport("user32.dll", CharSet=CharSet.Unicode)] static extern int GetClassName(IntPtr h, StringBuilder s, int n);
  [DllImport("user32.dll")] static extern bool IsWindowVisible(IntPtr h);
  public static List<string> For(uint pid) {
    var r = new List<string>();
    EnumWindows((h, l) => { uint p; GetWindowThreadProcessId(h, out p);
      if (p == pid && IsWindowVisible(h)) { var t = new StringBuilder(256); var c = new StringBuilder(128);
        GetWindowText(h, t, 256); GetClassName(h, c, 128); r.Add(h.ToInt64().ToString("X") + " | " + c + " | " + t); }
      return true; }, IntPtr.Zero);
    return r; }
}
'@
[EW]::For([uint32]$ProcessId)
