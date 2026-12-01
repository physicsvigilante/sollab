# OMEdit 1.28 development build (Active Desktop Runtime)

A pinned OpenModelica 1.28-dev nightly runs in an isolated Windows profile alongside 1.27.1, with its MCP server on port 3001. **Owner-approved (2026-12-01): isolated OpenModelica 1.28-dev is Sollab's active desktop runtime (Qt Quick 3D animation, camera-preserving `resimulate` reuse, 38 MCP tools), while official 1.27.1 remains the headless Linux CI runtime.** No binaries are in this repository.

## Pinned build

| | |
|---|---|
| Installer | `OpenModelica-v1.28.0-dev-2213-gc3316fef06-64bit.exe` from `https://build.openmodelica.org/omc/builds/windows/nightly-builds/64bit/` (built 2026-12-01 02:46 UTC; nightlies move to `older/` later) |
| MD5 (published) | `c5736e0018de541d82169ca3a85cdde8` (verified) |
| SHA-256 | `1a220a118a33fcb47cdba4e640a4ec9cf4cfa505ad4453b29d32f8f761df9db2` |
| `omc --version` | `v1.28.0-dev.2213+gc3316fef06.cmake` |
| Upstream commit | [`c3316fef06`](https://github.com/OpenModelica/OpenModelica/commit/c3316fef06369e3c25d0d21cddb2aff84df0655e) (2026-11-30). Includes [#18465](https://github.com/OpenModelica/OpenModelica/pull/18465) (reuse animation window on resimulate), [#18467](https://github.com/OpenModelica/OpenModelica/pull/18467) (Front/Top views), [#18374](https://github.com/OpenModelica/OpenModelica/pull/18374) (`editSourceCode`) and the Qt Quick 3D viewer that replaced OpenSceneGraph ([#16699](https://github.com/OpenModelica/OpenModelica/pull/16699)). |
| Libraries | Copies of MSL/ModelicaServices/Complex/ModelicaReference 4.1.0+maint.om and PlanarMechanics 1.7.0 at `8cfd91913caf663ee4b7918790165a266f477f95` |

## Local layout (outside every Git repository)

```
C:\Users\<user>\Documents\sollab-tools\
  downloads\                         installer, .md5sum, README, ChangeLog
  openmodelica-1.28.0-dev-2213\      installed tree (OPENMODELICAHOME for the launcher only)
  profiles\om-1.28-dev\              isolated USERPROFILE: AppData\Roaming\openmodelica\omedit.ini,
                                     AppData\Roaming\.openmodelica\libraries, Temp (simulation output),
                                     libraries\PlanarMechanics-8cfd919..., work\
  launch-omedit-1.28-dev.ps1         launcher (process-local environment only)
  mcp_call.py                        minimal JSON-RPC client, defaults to :3001
  omedit_ui.ps1                      UI Automation helper (menus, buttons, screenshots)
  check_resim.py                     period check (copy in this folder)
  baseline\                          pre-install fingerprints of the 1.27.1 setup
```

## Reproduce the install

1. Download the installer and check its MD5 against the published `.md5sum`.
2. Install per user, not as the default installation, without elevation:
   ```powershell
   $env:__COMPAT_LAYER = 'RunAsInvoker'
   Start-Process .\OpenModelica-v1.28.0-dev-2213-gc3316fef06-64bit.exe -Wait -ArgumentList '/S','/CurrentUser','/DEFAULT=0','/D=C:\Users\<user>\Documents\sollab-tools\openmodelica-1.28.0-dev-2213'
   ```
   `/DEFAULT=0` leaves `OPENMODELICAHOME` and the `.mo`/`.onb` associations alone ([installer script](https://github.com/OpenModelica/OpenModelica/blob/c3316fef06/.CI/installer/OpenModelica.nsi)). Unelevated, its registry, environment and Start Menu writes all failed. A before/after snapshot of `HKCU\Software`, `HKCU\Environment`, the uninstall keys, Start Menu and file associations was identical, and `HKLM` gained nothing. The tree, `Uninstall.exe` and `uninstall.log` are the only changes.
   Do not unpack the installer with 7-Zip: its `SetOutPath "\\?\$INSTDIR\..."` entries collapse into a `$R0` folder and files overwrite each other.
3. Seed `profiles\om-1.28-dev\AppData\Roaming\openmodelica\omedit.ini`:
   ```ini
   [modelContextProtocol]
   enabled=true
   enableAdminTools=false
   hostAddress=localhost
   port=3001
   ```
4. Copy the 4.1.0 libraries and `index.json` from the real `%APPDATA%\.openmodelica\libraries` and the pinned PlanarMechanics into the profile, so nothing is downloaded and nothing shared is edited.
5. Launch only through `launch-omedit-1.28-dev.ps1 -Files <package.mo>,<model.mo>`. It sets `USERPROFILE`, `APPDATA`, `LOCALAPPDATA`, `TEMP`/`TMP`, `OPENMODELICAHOME` and `PATH` for that process. Qt's `omedit.ini` follows the RoamingAppData known folder, which honors the process environment. omc's package manager follows `APPDATA`. Starting `OMEdit.exe` directly would use the real 1.27.1 `omedit.ini`.

Isolation checked after the tests: the real `omedit.ini` SHA-256 (`D2CF845D…AE39`), the library `index.json` and folders, and the 1.27.1 `omedit.exe` hash were all unchanged. 1.27.1 kept port 3000 and the nightly bound `127.0.0.1:3001`.

## Animation reuse and camera after resimulation

Model: `SollabPendulum` from this branch at `8b7e3d7` (copied into the profile). OMEdit flow, about 1.5 minutes end to end:

1. Open `SollabPendulum` (UI) and use **Simulation → Simulate with Animation** (UI; compilation and simulation finished in under a minute). One animation window opened in the Side view. `L` was listed as editable for resimulation.
2. Click **Rotate Left** three times (45°). On screen, the rod's horizontal/vertical extent ratio went from 64/113 = 0.57 (tan 30°) to 45/113 = 0.40 (cos 45° · tan 30°).
3. Resimulate through MCP on :3001 with `resimulate {"className":"SollabPendulum","variables":{"L":1.6}}`. It returned in **0.30 s**. The executable SHA-256 `85CD9377…E63C` and timestamp were unchanged, so there was no recompilation. The command line shows `-overrideFile=…_override.txt`.
4. Result:
   - **Window reuse: yes.** There is still exactly one animation MDI window (`SollabPendulum_res.mat`) plus `Plot : 1`, and it shows the new, longer rod.
   - **Camera preserved: yes.** The hinge stayed at the same pixel (890, 393) and the rod's on-screen ratio stayed 74/184 = 0.40. A reset to the default Side view would give 0.57. The perspective box still reads "Side".
   - Because the first run used Simulate with Animation, the MCP resimulation alone refreshed the animation. No GUI step was needed after the first run.
5. Physics (`python check_resim.py run1-L0.9_res.mat run2-L1.6-resim_res.mat`):
   ```
   L=0.9 rod.l=0.9 period=1.936253s exact=1.936253s relerr=-6.33e-08
   L=1.6 rod.l=1.6 period=2.581671s exact=2.581671s relerr=-2.64e-08
   period ratio=1.333333 sqrt(L2/L1)=1.333333
   ```
   The exact period is 4·√(L/g)·K(sin²(θ₀/2)) for θ₀ = 30°. The dependent `rod.l`, `rod.r` and `planarWorld.nominalLength` followed `L`.

Evidence (local, ignored): `results/om-1.28-dev/` contains screenshots `shot-01…04`, both result files and the visual XML.

## What this changes for the MCP proposal

- On 1.28-dev, "refresh after resimulation" works natively. Only the first animated run still needs the GUI.
- The remaining gaps for agent control are the same as before: `simulate` without an animation option, and no tools for open, play/pause, seek, camera or state. See the earlier [MCP assessment](OMEDIT-MCP.md).
- The notification bug is still present: `notifications/initialized` without an ID gets HTTP 200 with `{"error":{"code":0,"message":"Invalid request ID"}}` on :3001, the same as on :3000.
- :3001 lists 38 tools, versus 35 on 1.27.1. The new ones are `editSourceCode`, `getClassLocation` and `getSimulationResultPath`.

## Coordination

- Codex keeps 1.27.1 on :3000 as the default. Use :3001 only for 1.28-dev checks, and launch it only through the launcher.
- Both instances can run at once. Don't start a second nightly instance on the same profile.
- Record new findings for the nightly in this file. Its tree and profile are disposable: delete `sollab-tools\openmodelica-1.28.0-dev-2213` (or run its `Uninstall.exe`) and `profiles\om-1.28-dev` to remove it.
- For the current consolidated physics-lab workflow (direct `createClass` + `setSourceCode` MCP authoring, runtime-editable top-level parameters, manual **Simulate with Animation** handoff + `resimulate` refresh, PlanarMechanics/MSL composition patterns, and OPC UA / FMU interactive simulation limits), see [physics-lab/PHYSICS-LAB.md](physics-lab/PHYSICS-LAB.md) and [track-a/TRACK-A.md](track-a/TRACK-A.md).
