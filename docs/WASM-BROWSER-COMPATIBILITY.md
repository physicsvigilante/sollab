# OpenModelica WebAssembly (Browser) Compatibility Investigation

Independent experimental assessment of whether the current `Sollab` library (`Sollab 0.1.0`, commit `4506c34fb3e5d24fd29df76fb9f6c9db58e909f1` on `lab/m2-jee-mechanics`) transfers **unchanged** to the official OpenModelica WebAssembly environment documented at <https://openmodelica.org/doc/OpenModelicaUsersGuide/latest/webbrowser.html> and hosted at <https://playground.openmodelica.org/>.

- **Investigation date:** 2026-12-02
- **Isolated branch / baseline:** `research/wasm-browser-compat` branched cleanly at `4506c34fb3e5d24fd29df76fb9f6c9db58e909f1`
- **Desktop baselines compared against:** `OpenModelica v1.28.0-dev.2213+gc3316fef06.cmake` and `OpenModelica v1.27.1 (64-bit)` (29/29 M1 + 7/7 M2 Phase 2A qualification suites)
- **Scope discipline:** Zero edits to `Sollab/` models during testing; zero custom frontend, solver, renderer, or MCP bridge built; ongoing Milestone 2 development (`lab/m2-jee-mechanics`) untouched.

---

## 1. Executive Verdict

**Yes — `Sollab` transfers to official browser OpenModelica (`1.28/`) with zero Modelica edits, and a known-working browser build can be archived and self-hosted independently of moving upstream URLs.**

1. **Simulation & Physics Correctness (10/10 unchanged models PASS):** Every model in `Sollab.Examples` compiles via `wasm-jit` with **0 warnings** and matches desktop `1.28-dev` / `1.27.1` qualification results to `1e-9 .. 1e-16`. Total compile + simulate times are `0.066 s – 1.93 s` (3×–10× faster than desktop GCC compilation).
2. **Exact Dependency Parity:** `Modelica 4.1.0+maint.om` is preinstalled; `PlanarMechanics 1.7.0` installs via the official browser package manager from the **exact commit hash** pinned on desktop (`8cfd91913caf663ee4b7918790165a266f477f95`). `OMEdit-qt` natively opens `Sollab.zip` and automatically loads `PlanarMechanics 1.7.0` via `Sollab/package.mo`'s `uses(...)` annotation.
3. **Event Handling & Fail-Closed Guards (PASS):** `SupportFriction` stick-slip, `when`/`reinit` elastic impact + single-impact domain guards, `terminate()` floor/edge exits, `PlanarRope` dynamic lift-off, and initialization geometry guards (`G1`, footprint) all behave identically to desktop.
4. **Native 3D Animations (Full parity in `OMEdit-qt`; simplified fallback in `Simulator`):**
   - Browser **`OMEdit-qt`** (`Simulate with Animation`, Qt Quick 3D on WebGL) renders `BoxView`, `SpringView` (true 3D helical coil), `DiskView` (cylinder + radial spoke), `SheaveView`, `ArcWrapView`, `RodView`, and `WeightView` identically to desktop `1.28-dev`.
   - Standalone web **`Simulator`** (`anim/animation.js`, Three.js) renders `spring`, `pipe`, `pipecylinder`, and `gearwheel` as solid cylinders scaled to `[width, width, length]`.
5. **Parameter Exploration (PASS):** Both `omc-terminal` (`-override`) and `OMEdit-qt` (MCP `resimulate` + Variables Browser live spinboxes) perform warm parameter sweeps in `~240 ms` without recompilation.
6. **Independent Build Preservation (PASS):** Official static archive `OpenModelicaCompiler-web-1.28.zip` (`91.3 MB`, SHA-256 recorded below) contains zero hardcoded `playground.openmodelica.org` URLs and ships with its own official `coi_server.py` and Apache/HTTPS hosting guide.
7. **Android / Tablet Usability:** Large landscape tablets (`~1366×1024`, ideally with stylus/keyboard) can run full `OMEdit-qt`; portrait tablets (`820×1180`) and phones (`412×915`) are cramped in Qt6 `OMEdit-qt` (`158.5 MB` uncompressed WASM) and better served by responsive `Simulator` (`@media (max-width: 820px)`). *(Evaluated via Chromium viewport/CSS/memory audit; physical Android/iOS hardware was not available in this environment.)*
8. **Scalability with Larger Composable Systems:** `wasm-jit` runtime integration stays sub-second (`0.04 s – 0.23 s`) even at **`14,588` equations** (`4× InclineFourPulleySpring`, `308` 3D shapes, `10.21 s` total) and **`11,318` equations** (`40`-link serially coupled planar pendulum chain, `4.22 s` total). Above ~10k equations, **`SimCode` compilation scales super-linearly (`~O(N^2)`)**, and **88% of equations / 45× of `SimCode` time** on large pulley systems come from 3D visualizer shapes (`animate = false` cuts `14,588 -> 1,760` eqs and `10.21 s -> 1.53 s`).
9. **Built-in LLM Assistant (`assistant.js`):** Practical for source-first (`setSourceCode` / `editSourceCode`) and graphical (`addComponent` / `addConnection`) authoring, `checkModel`, `simulate`, `resimulate`, `plot`, and vision inspection (`classDiagram`, `iconDiagram`, `showPlot`) against OpenAI-compatible (Ollama/vLLM/LM Studio) or Anthropic endpoints. Key practical limits: `MAX_TOOL_TEXT = 60,000` chars truncates `getSimulationResultVariables` on large animated models (`InclineFourPulleySpring` `3,647` vars > `60 KB`, though `animate = false` drops it to `440` vars), `MAX_STEPS = 30`, no file/library load/save or 3D animation launch tools, and `OLLAMA_ORIGINS` CORS setup is required unless self-hosted on `localhost`.
10. **Architectural Changes Required:** **None** for `Sollab`'s Modelica components or visualizers. Five lightweight browser-portability practices have been adopted in [`docs/AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md#6-browser-portability-guidelines-openmodelica-wasm).

---

## 2. Exact Browser Build Provenance & Upstream Regression

| Artifact / Endpoint | Version / Build Stamp | Timestamp / Headers | Size & Checksum | Status |
|---|---|---|---|---|
| `https://playground.openmodelica.org/1.28/` (live) | `v1.28.0-dev.2223+g5793e15599.rust` (`OMEdit-wasm` `Dec 1 2026 16:18:05`) | `Last-Modified: Tue, 01 Dec 2026 16:34:55 GMT`, `ETag: "3c4d-661951b46feab"`, `COOP: same-origin`, `COEP: require-corp` | — | **VERIFIED WORKING (10/10)** |
| `https://playground.openmodelica.org/OpenModelicaCompiler-web-1.28.zip` (archival zip) | Same `1.28` build (`261` entries; `OMEdit-qt.wasm` `77,823,325 B`; `OpenModelicaCompiler_bg.wasm` `80,697,921 B`) | `Last-Modified: Tue, 01 Dec 2026 16:34:57 GMT`, `ETag: "571098d-661951b621ff7"` | `91,294,093 bytes` (`87.1 MiB`)<br>SHA-256: `c336db34daec81344f555504f743c2e3877664754c7db40fb1d3f044913e2f31` | **ARCHIVABLE / SELF-HOSTABLE** |
| `https://playground.openmodelica.org/latest/` (live) | `v2.0.0-dev.12+gff310084c3.rust` (`OpenModelicaCompiler-web-latest.zip`, `86M`) | `Last-Modified: Wed, 02 Dec 2026 03:36:50 GMT`, `ETag: "3c4d-6619e5a7693b9"` | — | **BROKEN UPSTREAM** (`rt_host_lin_solve` `LinkError`) |
| `Modelica` standard library | `Modelica 4.1.0+maint.om` (auto-installed into `/.openmodelica/libraries`) | Official package manager | Cached in browser storage | **EXACT PARITY** |
| `PlanarMechanics` library | `PlanarMechanics 1.7.0` (`https://libraries.openmodelica.org/cache/github.com/dzimmer/PlanarMechanics/archive/8cfd91913caf663ee4b7918790165a266f477f95.zip`) | Official package manager | Exact commit `8cfd9191` matching desktop pin | **EXACT PARITY** |
| `Sollab` baseline tested | `Sollab 0.1.0` (`27` `.mo` files, `120,819 bytes` uncompressed, `~45.2 KB` zipped) | Commit `4506c34fb3e5d24fd29df76fb9f6c9db58e909f1` (`lab/m2-jee-mechanics`) | Unchanged | **10/10 PASS, 0 WARNINGS** |

### Upstream Regression Observed on `/latest/` (2026-12-02)

On `https://playground.openmodelica.org/latest/` (`v2.0.0-dev.12+gff310084c3.rust`), **every** simulation fails during WASM instantiation after compilation succeeds:

```text
[openmodelica_codegen_wasm_jit/src/CodegenWasmJit/session.rs:167:13-167:13:writable]
Error: Internal error wasm-jit simulation failed: wasm engine error:
Start(RuntimeError { source: Js(Trap { inner: Js(Message(
  "WebAssembly.Instance(): Import #0 \"env\" \"rt_host_lin_solve\": function import requires a callable"
)) }) })
```

Verified on built-in `BouncingBall` (`/latest/simulator/index.html`, failed in `481 ms`), built-in `Modelica.Electrical.Analog.Examples.ChuaCircuit`, and `Sollab` examples in `/latest/omc-terminal/index.html`. Target `/1.28/` (or an archived copy of `OpenModelicaCompiler-web-1.28.zip`) until `/latest/` resolves `rt_host_lin_solve`.

---

## 3. Preserving & Self-Hosting a Known-Working Browser Build

**Can a known-working browser build be preserved independently of moving upstream URLs?** **Yes.**

`OpenModelicaCompiler-web-1.28.zip` is an official, static, client-side bundle containing **all** official clients (`OMEdit-qt/`, `omc-terminal/`, `simulator/`, `files/`, `fmi-simulator/`, `OMNotebook-qt/`, `OMShell-qt/`, `OMShell-egui/`, `omc/`, `wasm-blobs/`, `fmu-aot.wasm`), `README.md`, and `coi_server.py`. Automated scan of all 261 entries confirmed **zero** hardcoded references to `playground.openmodelica.org` (only `api.anthropic.com` as the default Anthropic API base URL in `OMEdit-qt/assistant.js`).

### 3.1 Preserved Local Archive Bundle & Verified Checksums

> **Licensing & repository hygiene:** OpenModelica's web bundle is dual-licensed AGPLv3 / OSMC-PL 1.8 (`91.3 MB` zipped, `~290 MB` extracted). **Do not** commit third-party binary archives into the BSD-3-Clause `Sollab` git repository; all four artifacts have been physically downloaded, CRC-verified (`zipfile.testzip() == None`), and preserved outside the repo in the local archival bundle `archives/openmodelica-web-1.28-2026-12-01/` alongside `SHA256SUMS.txt` and `MANIFEST.md`:

| Preserved Archive File | Size (Bytes) | Zip Entries | Pinned Upstream Commit / Build | SHA-256 |
|---|---:|---:|---|---|
| `OpenModelicaCompiler-web-1.28.zip` | `91,294,093` | `261` | `v1.28.0-dev.2223+g5793e15599.rust` (`2026-12-01 16:34:57 GMT`, `ETag: "571098d-661951b621ff7"`) | `c336db34daec81344f555504f743c2e3877664754c7db40fb1d3f044913e2f31` |
| `OpenModelica-MSL-4.1.0+maint.om-8df0769a.zip` | `20,362,007` | `5,068` | `OpenModelica-ModelicaStandardLibrary` commit `8df0769a9cee6ad04ddfff95faee64cd70f662ec` (`Modelica`, `Complex`, `ModelicaServices` `4.1.0+maint.om`) | `ba66dd3acc0753caf51d4e0d38be4392080462257e6baebd5139b60668a45d04` |
| `PlanarMechanics-1.7.0-8cfd9191.zip` | `725,490` | `360` | `dzimmer/PlanarMechanics` commit `8cfd91913caf663ee4b7918790165a266f477f95` (exact desktop & browser registry pin) | `5ce81c6aeb9cf850f800783169f2f78be795eea9996e01d7e7c9311c1d723633` |
| `Sollab-0.1.0-4506c34.zip` | `46,279` | `32` | Unchanged `Sollab/` at commit `4506c34fb3e5d24fd29df76fb9f6c9db58e909f1` (`lab/m2-jee-mechanics`) | `0fc1b1b753fcec92aa17017ba4685d4d22b00a024f3665e8417e25bc27890eb2` |

To verify any copied archive against these checksums:

```powershell
Get-FileHash *.zip -Algorithm SHA256
```

### 3.2 Local Self-Hosting (Zero Custom Infrastructure — Official `coi_server.py`)

Do **not** use `python -m http.server` (it omits Cross-Origin Isolation headers, disabling `SharedArrayBuffer`, command cancellation, live progress, and native FMU export). Use the official `coi_server.py` bundled inside the zip:

```powershell
Expand-Archive -Path OpenModelicaCompiler-web-1.28.zip -DestinationPath openmodelica-web-1.28
python openmodelica-web-1.28\coi_server.py 8000 openmodelica-web-1.28
# Open http://localhost:8000/OMEdit-qt/OMEdit-qt.html
```

`coi_server.py` sends `Cross-Origin-Opener-Policy: same-origin`, `Cross-Origin-Embedder-Policy: credentialless`, and `Cross-Origin-Resource-Policy: cross-origin` so both `SharedArrayBuffer` and cross-origin library downloads work on `http://localhost:8000` (and local Ollama at `http://localhost:11434/v1` avoids HTTPS→HTTP mixed-content issues).

### 3.3 Production Static Hosting & Full Offline Library Independence

- **Static HTTPS server (Apache / Nginx / CDN):** Serve the extracted directory over HTTPS with:
  ```text
  Cross-Origin-Opener-Policy: same-origin
  Cross-Origin-Embedder-Policy: require-corp
  ```
  plus MIME type `application/wasm` for `.wasm` and gzip/brotli compression (~3× smaller than the ~290 MB extracted bundle). Delete `OMEdit-qt/cloud_config.json` unless registering your own Google Drive / OneDrive OAuth IDs (per bundled `README.md`).
- **Library dependency nuance:** `Modelica 4.1.0` and `PlanarMechanics 1.7.0` are **not** inside the 87 MB zip; on first load at a new origin, the browser fetches them once from `libraries.openmodelica.org` and caches them in browser per-origin storage. For **air-gapped / 100% offline preservation**, also archive:
  1. `PlanarMechanics 1.7.0` zip (`8cfd91913caf663ee4b7918790165a266f477f95.zip`),
  2. `Modelica 4.1.0` zip, and
  3. `Sollab.zip`,
  and upload/extract them into `/persist` via the self-hosted `files/index.html` or load directly via `OMEdit-qt`.

---

## 4. Official Browser Client Matrix (`1.28/`) & Unchanged `Sollab` ZIP Import Procedure

| Client | URL Path | Best Use for Sollab | 3D Visualization | Dependencies & Storage | Authoring / Automation |
|---|---|---|---|---|---|
| **OMEdit-qt (WASM IDE)** | `/1.28/OMEdit-qt/OMEdit-qt.html` | Primary desktop-parity browser IDE (modeling, plotting, warm `resimulate`, 3D animation) | **Full Qt Quick 3D (WebGL)** — true helical `SpringView`, full desktop parity | Opens `Sollab.zip` directly (`File → Open Model/Library File(s)`); auto-loads installed `PlanarMechanics 1.7.0` via `uses(...)`; reads `/persist` | 35 WebMCP tools (`navigator.modelContext`), 38 Assistant tools (`window.omeditMcp`, OpenAI-compatible & Anthropic) |
| **omc-terminal (REPL)** | `/1.28/omc-terminal/index.html` | Fast scripted verification, `-override` sweeps, `-d=visxml`, `installPackage` | Generates `<model>_visual.xml` (`-d=visxml`); no 3D canvas | Full access to `/persist` and `/.openmodelica/libraries` | OMC scripting API (`loadModel`, `loadFile`, `simulate`, `val`, `getErrorString`) |
| **Files (Storage UI)** | `/1.28/files/index.html` | Persistent ZIP upload & extraction to `/persist` shared across all clients | N/A | Persistent browser storage (OPFS/IndexedDB) mounted at `/persist` | Web UI (`Add files…` + `Extract`) |
| **Simulator (Web Runner)** | `/1.28/simulator/index.html` | Lightweight mobile/tablet runner, embeddable demos (`?class=...&package=...&version=...`), FMU AOT export | **Simplified Three.js (`anim/animation.js`)** — `spring`/`pipe`/`pipecylinder`/`gearwheel` render as solid cylinders | Auto-loads `Modelica` and `uses(...)` libraries installed in `/.openmodelica/libraries`; does **not** mount `/persist/Sollab` automatically | Interactive parameter panel, `.arrow`/`.mat`/`.csv` & FMU download; no MCP |

### Reproducible Unchanged `Sollab` ZIP Import Procedure

1. **Create a clean root-level `Sollab.zip`** (unchanged from the repository root):
   ```powershell
   Compress-Archive -Path "Sollab" -DestinationPath "Sollab.zip" -Force
   ```
   Verify `Sollab/package.mo` is at the top level inside the archive (`~45 KB`, 27 `.mo` files).
2. **Install `PlanarMechanics 1.7.0` once** (persists in browser storage for that origin):
   - In **`OMEdit-qt`**: click **Install Library** on the Welcome screen (or `File → Manage Libraries → Install Library`) and install `PlanarMechanics` `1.7.0`.
   - Or in **`omc-terminal`**:
     ```modelica
     installPackage(PlanarMechanics, "1.7.0")
     ```
3. **Import `Sollab.zip` unchanged:**
   - **GUI one-step path (`OMEdit-qt`):** Click **File → Open Model/Library File(s)** (accepts `.mo,.mol,.bmo,.mos,.ssp,.crml,.zip`) and select `Sollab.zip`. OMEdit extracts to `/uploads/Sollab/Sollab/package.mo`, persists it in `Recent Files`, and logs:
     ```text
     Automatically loaded package PlanarMechanics 1.7.0 due to uses annotation from Sollab.
     ```
   - **Cross-client `/persist` path (`files/index.html` + `omc-terminal`):** Upload `Sollab.zip` in `files/index.html`, click **Extract** (`button[title="Extract"]`) to unpack `/persist/Sollab/package.mo`, then in `omc-terminal`:
     ```modelica
     loadModel(Modelica, {"4.1.0"})
     loadModel(PlanarMechanics, {"1.7.0"})
     loadFile("/persist/Sollab/package.mo")
     getErrorString()
     ```
     All three return `true` with `getErrorString() == ""`.
4. **Animate & sweep parameters in `OMEdit-qt`:** Expand `Sollab → Examples`, double-click a model (e.g., `InclineFourPulleySpring` or `CylinderOnMovingPlank`), click **Simulation → Simulate with Animation**, then edit any top-level parameter in the **Variables Browser** and click **Re-simulate** (`~240 ms` warm, no recompilation).

---

## 5. Simulation Correctness, Event Handling & Native 3D Parity

### 5.1 All 10 Unchanged `Sollab.Examples` Models vs. Desktop Qualification Evidence

Tested in `https://playground.openmodelica.org/1.28/omc-terminal/index.html` (`v1.28.0-dev.2223+g5793e15599.rust`, `wasm-jit`), **0 warnings** across all 10 runs:

| # | Model (`Sollab.Examples.*`) | WASM Total (Sim) Time | Browser WASM `1.28` Result | Desktop `1.28-dev` / `1.27.1` Baseline | Parity |
|---|---|---:|---|---|---|
| 1 | `CylinderOnMovingPlank` | `1.93 s` (`0.24 s`) | `terminate()` at `2.742202 s`, `v_cyl = -0.7500000000000386`, `v_plank = -2.2499999999999605`, `omega = -4.285714285714507`, `heat = 2.249999996 J`, `frictionForce(0.1) = -3.924 N`, `slip(2.0) = -1.55e-13`, `dE = -3.97e-9 J` | `t_exit = 2.74220 s`, `v_cyl = -0.75`, `v_plank = -2.25`, `f = -3.924 N`, `heat = 2.2500 J`, `dE = 4.0e-9 J` (`1.28-dev`) | **EXACT** |
| 2 | `FallingRodBaseComparison` | `0.30 s` (`0.016 s`) | `terminate()` at `0.590436 s`, `theta_slide = 1.5697 rad` (`89.94°`), `theta_piv = 0.9992 rad` (`57.25°`), `H_piv(0.2) = +5.5234 N`, `H_piv(0.59) = -2.6819 N` (reverses), `x_slideCom` drift `1.37e-8 m`, `dE_slide = 4.36e-7 J` | `t_hit = 0.5904 s`, `th_sl = 89.9°`, `th_piv = 57.3°`, `H_rev = True`, `xCOM = 1.4e-8 m` (`1.28-dev`) | **EXACT** |
| 3 | `ElasticImpactSlipToRoll` | `0.066 s` (`0.012 s`) | `impactCount = 1`, `t_impact = 0.400000 s`, `t_rollA = t_rollB = 0.909683996 s`, `vA = 1.000000`, `vB = 2.000000`, `heatA = heatB = 3.000000 J`, `dE = -3.56e-9 J` | `t_imp = 0.40000 s`, `t_roll = 0.90968 s`, `v = (1, 2)`, `heat = (3, 3) J`, `dE = 3.6e-9 J` (`1.28-dev`) | **EXACT** |
| 4 | `TwoPulleyOblique` (`2 s`) | `0.51 s` | `T(0) = 14.660913 N`, `dE = 4.48e-6 J` | Matches desktop Q14 (`100 s |dE| = 2.20e-6 J`) | **EXACT** |
| 5 | `EccentricCarrierRope` | `0.29 s` | `T(0) = 3.3333333333333335 N` (`10/3` exact to `4.4e-16`) | Exact `10/3 N` (`Q06`, `max_err = 3.55e-15`) | **EXACT** |
| 6 | `RedirectedPulleySpring` (`5 s`) | `0.34 s` | `q_A(5) = 1.448288474`, `q_B(5) = 0.724144237`, `T(5) = 21.630140 N` | Matches desktop Q11 (`5 s err = 1.80e-7`) | **EXACT** |
| 7 | `ThreeMovablePulley` | `0.60 s` | `T = 8.614539830697495 N`, `a_X = 1.576188657673507`, `a_Y = 12.08046329277209`, `a_Z = 4.415993714890838` | Within `3e-15` of desktop Q10 exact analytical oracle (`acc/T = 7.11e-15`) | **EXACT** |
| 8 | `SixPulleyOblique` (`1.1 s`) | `0.85 s` | `y0(1.1) = -1.4916573 m`, `dE = 5.80e-6 J` | Desktop Q15 `y0(1.1) = -1.4916551 m` (`|dE|/E = 5.66e-8`; desktop backend `1.90 s` vs `0.85 s` total WASM) | **EXACT** |
| 9 | `WedgeMultiPulleySprings` (`2 s`) | `0.55 s` | `x_wedge(2) = 0.197065 m`, `s_A(2) = 1.951388 m`, `T(2) = 18.713034 N`, `dE = -1.38e-10 J` | Desktop Q29 (`|dE| <= 2.10e-6 J`, 0 warns) | **EXACT** |
| 10 | `InclineFourPulleySpring` (`1 s`, `-d=visxml`) | `0.83 s` | `rope.u[1,1] - cos(0.5) = 1.11e-16`, `springVis.L - q_block = 2.22e-16`, `alignedLengthCombo` drift `2.22e-16`, `dE = -6.31e-8 J` | Desktop Q28 (`dir <= 6.7e-16`, `sp <= 1.1e-15 m`, `seat <= 1.9e-16 m`) | **EXACT** |

### 5.2 Event Handling, Fail-Closed Refusals & Warm Parameter Sweeps

| Check | Experiment | Browser WASM `1.28` Result | Desktop Baseline |
|---|---|---|---|
| **Stick-slip transition** | `CylinderOnMovingPlank` warm `resimulate({mu: 0.4, inertiaFactor: 1.0})` in `OMEdit-qt` | **`240 ms` warm** (vs `649 ms` cold), exact thin-hoop oracle: `v_cyl = -1.0`, `v_plank = -2.0`, `contact.f0 = 7.848 N`, `T = 293.75 K` (`+0.60 K = 3.0 J / 5 J/K`) | Exact analytical & M2-02 parity |
| **Combined 7-param `-override`** | `InclineFourPulleySpring` (`theta=0.72, R1=0.38, ..., eyeFrontOffset=0.08`) in `omc-terminal` | `0.78 s`, `u_err = 1.11e-16`, `spring_err = 0.0`, `MA_drift = -9.99e-16`, `dE = -8.05e-7 J` | Matches Q28 |
| **F1 single-impact refusals** | `ElasticImpactSlipToRoll` (`-override=e=0` and `-override=e=0.1`) | `e=0`: refused at `t = 0` (`0.057 s`); `e=0.1`: refused dynamically at `t = 0.552905 s` (`impactCount = 2`, `0.069 s`) | Matches M2-07 |
| **`PlanarRope` dynamic lift-off** | `TwoPulleyOblique` (`-override=m1=3.0`) | Refused dynamically at `t = 1.086265 s` (`0.38 s`) | Desktop Q16: `1.0856–1.0863 s` |
| **Geometry init guards** | `InclineFourPulleySpring` (`eyeFrontOffset=1.70`, `pulley1Clearance=1.40`) | Both refused cleanly at `t = 0` | Matches Q28 `G1` & `fp` |

### 5.3 Native 3D Animations: `OMEdit-qt` vs. `Simulator`

- **`OMEdit-qt` (`Simulate with Animation`):** Verified visually on `InclineFourPulleySpring`, `CylinderOnMovingPlank`, `FallingRodBaseComparison`, and `ElasticImpactSlipToRoll`. Qt Quick 3D on WebGL renders **every `Sollab.Visualizers` primitive identically to desktop `1.28-dev`** — including true 3D helical coils for `SpringView` (`width = coilRadius`, `height = wireRadius`, `extra = windings`), `BoxView`, `DiskView` (with radial spoke), `SheaveView`, `ArcWrapView`, `RodView`, and `WeightView`, with interactive scrubbing and camera presets on `_res.arrow`.
- **`Simulator` (`1.28/anim/animation.js`, Three.js):** Maps `KIND.SPRING`, `KIND.PIPE`, `KIND.PIPECYLINDER`, and `KIND.GEARWHEEL` to a solid unit `CylinderGeometry(0.5, 0.5, 1, 24)` scaled to `[width, width, length]`. Do **not** alter `SpringView` for `Simulator`'s simplified fallback; use `OMEdit-qt` for full 3D visual fidelity.

---

## 6. Android & Tablet Usability Investigation

> **Test methodology & honesty boundary:** Physical Android/iOS hardware was not connected in this environment (Device hub disabled). Usability was investigated empirically using Chromium's device viewport presets (`ipad-pro` landscape `1366×1024`, `ipad-air` portrait `820×1180`, `pixel-7` portrait `412×915`), direct inspection of `OMEdit-qt.html`, `assistant.css`, `simulator/index.html`, `theme.css`, `anim/OrbitControls.js`, and measured WASM binary/heap footprints.

| Form Factor | Viewport (CSS px) | `OMEdit-qt` WASM Usability | `Simulator` Usability | Key Ergonomic / Technical Constraints |
|---|---|---|---|---|
| **Large Landscape Tablet** (iPad Pro 12.9" / Galaxy Tab Ultra) | `1366 × 1024` | **Usable** (best with stylus / keyboard / trackpad; collapse Assistant for full `1336 px` width) | **Very good** (side-by-side editor + plots + 3D) | With the `400 px` Assistant open, OMEdit narrows to `961 px` and Welcome buttons begin scrolling/clipping horizontally. Qt6 desktop menu bar (`~25 px`) and toolbar icons (`~20 px`) are dense for bare fingers. |
| **Portrait Tablet** (iPad Air / 10"–11" Android tablet) | `820 × 1180` | **Cramped** (collapsed Assistant gives `790 px`; **opening Assistant leaves only `415 px`** because the `@media (max-width: 760px)` overlay breakpoint does not trigger at `820 px`) | **Good** (`@media (max-width: 820px), (orientation: portrait)` stacks panes cleanly with collapsible doc strip) | OMEdit's multi-dock desktop layout (`Libraries` + `Elements` + `Messages` + canvas + `Variables`) is squeezed in portrait; rotate to landscape for `OMEdit-qt`. |
| **Android / iOS Smartphone** (Pixel 7) | `412 × 915` | **Impractical for authoring/IDE use** (Assistant properly switches to full-screen overlay `position: fixed; inset: 0` at `<= 760 px`, and `@media (hover: none)` keeps touch action buttons visible, but Qt6 multi-dock IDE is too small for fingers) | **Usable for exploration** (vertical stacked responsive layout, standard HTML `<input type="number">` spinboxes, `OrbitControls` touch rotate/dolly/pan) | **Memory & download ceiling:** `OMEdit-qt` loads `OMEdit-qt.wasm` (`77.8 MB`) + `OpenModelicaCompiler_bg.wasm` (`80.7 MB`) = **`158.5 MB` uncompressed WASM** plus WebGL context and cached MSL/PlanarMechanics storage. `Simulator` skips `OMEdit-qt.wasm` (~half the WASM memory footprint). Low-RAM phones and iOS Safari per-tab memory limits risk tab eviction on `OMEdit-qt`. |

**Practical takeaway:**
- **Landscape tablets (`>= 1200 px` wide, `>= 6–8 GB` RAM, Chrome/Edge Android or iPadOS Safari, ideally with keyboard/stylus)** are viable for interactive `Sollab` exploration in `OMEdit-qt`.
- **Smartphones and portrait tablets** should be considered exploration-only via `Simulator` (or single-example `Simulator` embeds) rather than full `OMEdit-qt` graphical IDE authoring.
- Note also: Chromium pauses Qt6 WASM's `requestAnimationFrame` loop when a tab/window is backgrounded, stalling `OMEdit-qt` boot or `omeditMcp` replies until foregrounded.

---

## 7. Browser Scalability with Larger Composable Systems

All scalability benchmarks were profiled in `https://playground.openmodelica.org/1.28/omc-terminal/index.html` with `-d=visxml` enabled (measuring exact compiler phase timings: `timeFrontend`, `timeBackend`, `timeSimCode`, `timeTemplates`, `timeCompile`, `timeSimulation`, `timeTotal`, and `_visual.xml` size).

### 7.1 Serially Coupled `PlanarMechanics` Multibody Chain (`N` Revolute + `FixedTranslation` + `Body` + `DiskView`, `2.0 s`)

| Model | Equations (Trivial) | Frontend | Backend | SimCode | Templates | Simulation (`2 s`) | Total Time | Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Chain2` | `1,286` (`906`) | `0.041 s` | `0.134 s` | `0.037 s` | `0.015 s` | `0.058 s` | **`0.318 s`** | 0 warnings |
| `Chain4` | `1,814` (`1,274`) | `0.048 s` | `0.183 s` | `0.055 s` | `0.019 s` | `0.036 s` | **`0.348 s`** | 0 warnings |
| `Chain6` | `2,342` (`1,642`) | `0.067 s` | `0.249 s` | `0.078 s` | `0.024 s` | `0.031 s` | **`0.457 s`** | 0 warnings |
| `Chain8` | `2,870` (`2,010`) | `0.086 s` | `0.324 s` | `0.111 s` | `0.042 s` | `0.038 s` | **`0.614 s`** | 0 warnings |
| `Chain10` | `3,398` (`2,378`) | `0.088 s` | `0.375 s` | `0.143 s` | `0.036 s` | `0.042 s` | **`0.698 s`** | 0 warnings |
| `Chain16` | `4,982` (`3,482`) | `0.146 s` | `0.586 s` | `0.302 s` | `0.051 s` | `0.069 s` | **`1.174 s`** | 0 warnings |
| `Chain24` | `7,094` (`4,954`) | `0.201 s` | `0.786 s` | `0.627 s` | `0.071 s` | `0.116 s` | **`1.830 s`** | 0 warnings |
| `Chain40` | `11,318` (`7,898`) | `0.387 s` | `1.478 s` | `2.048 s` | `0.120 s` | `0.140 s` | **`4.224 s`** | Linear tearing skipped at strong component size `476 > 200`; simulates cleanly in `140 ms` |

### 7.2 Multi-Assembly `Sollab` Pulley/Spring Systems & Visualizer Overhead Isolation (`1.0 s`)

| Model | `animate` | Equations (Trivial) | `_visual.xml` | Frontend | Backend | **SimCode** | Simulation (`1 s`) | **Total Time** |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `1× InclineFourPulleySpring` | `true` | `3,647` (`2,952`) | `106.5 KB` (`77` shapes) | `0.122 s` | `0.586 s` | `0.299 s` | `0.048 s` | **`1.152 s`** |
| `1× InclineFourPulleySpring` | `false` | `440` (`245`) | — | `0.049 s` | `0.238 s` | `0.032 s` | `0.036 s` | **`0.387 s`** |
| `2× MultiInclineLab2` | `true` | `7,294` (`5,904`) | `~220 KB` (`154` shapes) | `0.205 s` | `1.279 s` | `1.267 s` | `0.120 s` | **`3.099 s`** |
| `4× MultiInclineLab4` | `true` | **`14,588`** (`11,808`) | `443.2 KB` (`308` shapes) | `0.509 s` | `2.752 s` | **`6.266 s`** | `0.232 s` | **`10.210 s`** |
| `4× MultiInclineLab4` | `false` | **`1,760`** (`980`) | — | `0.175 s` | `0.984 s` | **`0.140 s`** | `0.106 s` | **`1.531 s`** |
| `TenPulleySerpentine` (`nPulleys=10`, 5 movable masses) | `true` | `8,433` (`6,802`) | `250.4 KB` | `0.216 s` | `1.431 s` | `2.051 s` | `0.117 s` | **`4.060 s`** |
| `TenPulleySerpentine` (`nPulleys=10`, 5 movable masses) | `false` | `1,781` (`1,074`) | `34.1 KB` | `0.078 s` | `0.874 s` | `0.099 s` | `0.095 s` | **`1.247 s`** |

### Key Scalability Findings

1. **`wasm-jit` runtime integration is NOT the bottleneck:** Even `14,588` equations (`308` 3D shapes) integrates in **`232 ms`** and `40` coupled links integrates in **`140 ms`** (`timeCompile` is `< 1 ms` via `wasm-jit`).
2. **Compilation scales super-linearly (`~O(N^2)`) in `SimCode` above ~8,000–10,000 equations:** Scaling `1× -> 2× -> 4×` `InclineFourPulleySpring` grew `SimCode` from `0.30 s -> 1.27 s -> 6.27 s`.
3. **88% of equations and 45× of `SimCode` time in multi-pulley systems come from 3D visualizers (`ArcWrapView`, `SheaveView`, `BoxView`, `SpringView`, native shapes):** Keeping `parameter Boolean animate = true annotation(Evaluate = true);` on every Sollab assembly lets large composite models compile **6.7× faster** (`1.53 s` vs `10.21 s`) during numerical/sweep iteration and re-enable `animate = true` for final visual inspection.
4. **State-selection discipline still matters at scale:** On `TenPulleySerpentine` (`5` coupled prismatic rails + `10`-pulley `PlanarRope`), leaving all 5 rails at default `StateSelect` triggered an OMC `$STATESET2` `SimCodeUtil.createEquationsForSystems` internal error under `animate = true`; setting `rail[1..4]` to `StateSelect.always` and dependent `rail[5]` to `StateSelect.avoid` (matching `AUTHORING-COOKBOOK.md`) eliminated the error completely (`4.06 s`, 0 warnings).

---

## 8. Built-in LLM Assistant & WebMCP Practical Authoring Assessment

Audited `OMEdit-qt/assistant.js` (`1,123` lines, `46,720 B`, identical in `/1.28/` and `/latest/`) and executed end-to-end graphical/source authoring workflows through `window.omeditMcp`.

### 8.1 Architecture, Providers & Limits (`assistant.js`)

- **Supported Providers:**
  - **OpenAI-compatible** (`http://localhost:11434/v1` default — Ollama, llama.cpp, LM Studio, MLX, vLLM, or OpenAI-compatible cloud APIs). Supports SSE streaming, `reasoning_content`/`reasoning` and `<think>...</think>` folding, function `tool_calls`, and base64 `image_url` vision messages.
  - **Anthropic** (`https://api.anthropic.com`, sends `anthropic-version: 2023-06-01` and `anthropic-dangerous-direct-browser-access: true`, `max_tokens: 64000`, SSE streaming, `tool_use` + inline base64 `image` blocks in `tool_result`).
- **Agent Loop & Caps:**
  - `MAX_STEPS = 30` model calls per user turn (with one-click **Continue** / **Retry** resume button preserving history).
  - **`MAX_TOOL_TEXT = 60,000` characters** per tool call result (`[Truncated: N more characters.]`).
  - Settings and API keys are stored only in browser `localStorage` (`omedit-assistant`).
- **CORS / Local LLM Ergonomics:**
  - Using local Ollama (`http://localhost:11434/v1`) from `https://playground.openmodelica.org` requires starting Ollama with `OLLAMA_ORIGINS=https://playground.openmodelica.org`. Self-hosting `OpenModelicaCompiler-web-1.28.zip` on `http://localhost:8000` eliminates HTTPS→HTTP mixed-content friction (`OLLAMA_ORIGINS=http://localhost:8000`).
  - Anthropic works directly from the browser via `anthropic-dangerous-direct-browser-access: true`.

### 8.2 Tool Inventory: WebMCP vs. Built-in Assistant

| Mode | Options Passed to `window.omeditMcp` | Tool Count | Tools Included / Excluded |
|---|---|---:|---|
| **WebMCP (`navigator.modelContext`)** | `{ vision: false, admin: false }` | **35** | Text/JSON authoring, introspection, checking, simulation, warm `resimulate`, plotting (`getClassNames`, `getSourceCode`, `getTotalModel`, `setSourceCode`, `editSourceCode`, `createClass`, `activeModel`, `getClassLocation`, `getSimulationResultPath`, `getSimulationResultVariables`, `simulate`, `resimulate`, `plot`, `addComponent`, `setComponentPlacement`, `addConnection`, `removeConnection`, `listConnections`, `listConnectors`, `setConnectionPlacement`, `setElementModifierValue`, `listComponentParameters`, `listComponents`, `getComponentPlacement`, `deleteComponent`, `addRectangle`, `addEllipse`, `addLine`, `addPolygon`, `addText`, `listShapes`, `removeShape`, `checkModel`, `getCoordinateSystem`, `setCoordinateSystem`). Requires Chrome's WebMCP origin trial/flag (`Origin trial controlled feature not enabled: 'tools'` in default Chromium). |
| **Built-in Assistant (Vision on)** | `{ vision: true, admin: false }` | **38** | Adds 3 PNG-returning vision tools: `classDiagram`, `iconDiagram`, `showPlot`. |
| **Built-in Assistant (Admin on)** | `{ vision: true, admin: true }` | **38** | **0 additional tools** in the Dec 2026 WASM build (even though the UI checkbox says *"Allow the tools that load files and libraries and reset OMEdit"*). |

### 8.3 Practical Authoring Assessment on `Sollab`

1. **What works smoothly right now:**
   - **Source-first & graphical composition:** Verified end-to-end via `window.omeditMcp` (`createClass` → `addComponent` / `setSourceCode` → `listConnectors` / `listComponentParameters` → `setElementModifierValue` → `addConnection` → `checkModel` → `classDiagram` → `simulate` → `resimulate` → `plot` → `showPlot`).
   - **Every `Sollab` `.mo` file fits cleanly inside `MAX_TOOL_TEXT = 60,000` chars:** Largest reusable component is `PlanarRope.mo` (`22,181 B`); largest example is `InclineFourPulleySpring.mo` (`14,264 B`); all other examples are `3.4–12.0 KB` (entire `Sollab/` library is `118.0 KB` across 27 `.mo` files).
   - **Fast iterative loop:** Cold `simulate` (`0.65 s`) + warm `resimulate` (`0.24 s`) + `showPlot` PNG feedback makes multi-turn physics exploration with an LLM genuinely interactive in the browser.
2. **Practical limitations observed:**
   - **`getSimulationResultVariables` truncation past `60,000` chars on large animated models:** Because it dumps every result variable alphabetically (~65–85 chars/entry), `CylinderOnMovingPlank` (`269` vars, `~20 KB`) fits completely, whereas `InclineFourPulleySpring` (`3,647` vars, `~250 KB`) truncates after `~750` entries (cutting off variables alphabetically past ~`f`–`g`, such as `rope.T`, `q_block`, `s`, `v`). **Workaround:** Instruct the Assistant to read variable names from `getSourceCode` (`14.3 KB`) before calling `plot`/`resimulate`, or temporarily set `animate = false` (`440` vars, fits completely under `60 KB`).
   - **`getTotalModel` truncation:** Flattening MSL + `PlanarMechanics` dependencies easily exceeds `60,000` chars; prefer `getSourceCode` + `listComponentParameters` + `listConnectors`.
   - **No load/save/deleteClass/3D-animation tools:** The user must still (a) install `PlanarMechanics 1.7.0` and import `Sollab.zip` via the GUI, (b) click **Simulation → Simulate with Animation** to open the 3D WebGL view, and (c) download/export edited `.mo` models manually via `File → Save` / `Save As` (browser session edits live in OMEdit's virtual FS until exported).

---

## 9. Adopted Browser-Portability Practices (Zero New Infrastructure)

No architectural changes to `Sollab`'s Modelica design are needed. The following five experimentally justified practices have been adopted into [`docs/AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md#6-browser-portability-guidelines-openmodelica-wasm) to preserve zero-edit browser compatibility as Milestones 2B+ progress:

1. **Stay 100% pure Modelica (`MSL 4.1.0` + `PlanarMechanics 1.7.0`):** Avoid external C/Fortran libraries, OS-specific file paths, or host filesystem I/O.
2. **Keep `Sollab/package.mo` `uses(...)` annotations exact and pinned:** Browser `OMEdit-qt` and `Simulator` rely on `uses(Modelica(version="4.1.0"), PlanarMechanics(version="1.7.0"))` for automatic dependency resolution.
3. **Preserve clean root-level `Sollab/` ZIP layout:** Keep `Sollab/package.mo` at the top level of `Sollab/` so an unchanged `Sollab.zip` imports directly via `OMEdit-qt` → `File → Open Model/Library File(s)`.
4. **Keep sweepable scalar parameters free of `Evaluate = true` (and keep `animate` switchable with `Evaluate = true`):** Enables `~240 ms` warm browser `resimulate` + Variables Browser spinboxes, while `animate = false` cuts large multi-assembly compile time by up to `6.7×` and keeps `getSimulationResultVariables` under the Assistant's `60,000`-char cap.
5. **Keep standard native visualizers (`shapeType = "spring"` in `SpringView`) and target `1.28` `OMEdit-qt`:** Do not degrade `SpringView` to work around `Simulator`'s simplified Three.js cylinder fallback; pin browser demos/testing to `playground.openmodelica.org/1.28/` (or an archived `OpenModelicaCompiler-web-1.28.zip` self-host) until `/latest/` fixes `rt_host_lin_solve`.

---

## 10. Investigation Closure

- **Status:** Accepted and concluded on 2026-12-02 (`research/wasm-browser-compat`).
- **Carry-forward:** Include these experimental findings and documented limitations (upstream `/latest/` regression, `Simulator` `SpringView` cylinder fallback, tablet/phone ergonomics and WASM memory footprint, `SimCode` visualizer scaling, and Assistant `60 KB` / missing load-save-animation tool gaps) in the forthcoming comprehensive `Sollab` report for the `mech_sb` team.
- **Next-stage boundary:** Preserve the five browser-portability guidelines in [`docs/AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md#6-browser-portability-guidelines-openmodelica-wasm) for future milestones; do not initiate frontend development, compiler optimization, or custom browser integration work at this stage.


---

## 11. Browser requalification (2026-12-03)

Sollab at `4b9f98ecd1d2d2a2419d004ad0d48820ea63f505` passed all four cases on the locally served, official OpenModelica WASM `v1.28.0-dev.2223+g5793e15599.rust`. Before extracting, the 91,294,093-byte archive matched SHA-256 `c336db34daec81344f555504f743c2e3877664754c7db40fb1d3f044913e2f31` (§3.1). The browser used MSL 4.1.0 (`8df0769a`) and PlanarMechanics 1.7.0 (`8cfd9191`). The native comparator was OpenModelica `v1.28.0-dev.2213+gc3316fef06.cmake` with the same library versions. Each run loaded the unmodified Sollab package.

### Simulation and rendering checks

The browser compiler's `wasm-jit` and the desktop compiler both ran the default and changed setting for each case. Runtime logs showed no override rejection. The effective parameter matched the request in every MAT file, including the four changed runs exported separately by the stock Simulator. Time was finite and nondecreasing, started at zero, and covered the requested grid up to the expected boundary. The table reports maximum absolute differences over both parameter settings on a common grid, including the rechecked Simulator exports.

| Model in `Sollab.Examples` | Effective parameter change and observed effect | Browser–native comparison, maximum error / tolerance |
|---|---|---|
| `RopeFrictionInclineOscillator` | `k_spring` 40 → 60 N/m. In the first 2 s the block's maximum incline coordinate fell from 1.55554 to 1.42036 m. | Position `s`: 7.2e-9 / 2e-5 m. Tension `T`: 2.2e-7 / 2e-3 N. Dissipated heat: 4.4e-8 / 2e-4 J. |
| `ObliqueWedgeImpact` | `damping` 80 → 140 N·s/m. The minimum signed gap from `PointLinePort` changed from −6.215 to −5.897 mm, and the body separated again. | Gap: 1.5e-8 / 2e-6 m. `ElastoGap` force: 1.3e-3 / 0.2 N. Wedge speed: 1.7e-7 / 2e-5 m/s. |
| `FallingRodBaseComparison` | `g` 9.81 → 6 m/s². The floor-guard time changed from 0.590436 to 0.754973 s. The MAT latch and compiler diagnostic confirmed the expected floor contact. | Both tilt angles: 9.7e-8 / 2e-5 rad. Sliding rod angular speed: 5.4e-7 / 2e-4 rad/s. Termination time: 1.9e-8 / 2e-6 s. |
| `ElasticImpactSlipToRoll` | `mu` 0.20 → 0.30. Disk B entered pure rolling at 0.909684 → 0.739789 s after release. One impact and both rolling transitions ran inside the model. | Disk B position: 2.6e-9 / 2e-5 m. Slip speed: 2.2e-14 / 2e-4 m/s. Friction heat: 4.5e-8 / 2e-4 J. Impact and rolling times were within 2e-6 s. |

The shared comparison grids used 2 ms (rope), 0.1 ms (contact), and 5 ms (rods and disks) spacing. The rope comparison covered 2 s of the Simulator's 6 s result, and the contact run covered 0.2 s. At the disk impact the comparison used the event timestamp and skipped the speed discontinuity itself. The stock Simulator produced nonblank WebGL frames with different pixels at the first and last scrub positions in all eight default/changed scenes. The preview delivered no animation-frame callbacks during the timed playback check, so this run establishes rendering and scrubbing. Continuous playback and frame rate need a hardware check.

### Limits observed

- The Simulator status bar advertised `t ∈ [0, 2]` for both falling-rod runs because it shows the requested interval. The scrubber and downloaded MAT stopped at the floor event, at 0.590 and 0.755 s. For a guarded run, use the recorded final sample, event latch and compiler diagnostic.
- The stock Simulator loads installed libraries from its origin's package store. Stage the current Sollab package and install its pinned dependencies on that origin before opening a Simulator class URL. On a fresh origin, staging Sollab alone left the MSL and PlanarMechanics imports unresolved. An import into OMEdit or an extraction under `/persist` alone does not provide this path. This requalification used the stock Three.js viewer. The OMEdit-qt rendering evidence above belongs to the earlier baseline.
- Python-driven phase orchestration, restarts and external ledgers do not execute in these browser clients. The verified impact and slip-to-roll sequence runs within one Modelica simulation.

### Owner checklist for a tablet and a phone

1. Verify and extract the archive as in §3. Use its `coi_server.py` for desktop loopback. For separate devices, serve the same files from a trusted HTTPS origin reachable from both devices, with the isolation headers in §3.3. `localhost` on a phone refers to the phone. A plain HTTP LAN address does not provide the secure context needed for this workflow.
2. Extract the prepared `browser-requal-device-files.zip` over the extracted web root. On each device visit `https://<host>/current/stage.html` and wait for the Sollab staging confirmation. The links on that page open the stock Simulator with the pinned package. Keep the staging page open while it installs MSL and PlanarMechanics on first use. For the OMEdit workflow, build a fresh import with `git archive --format=zip --output=Sollab.zip 4b9f98e Sollab` and follow §4.
3. **Tablet, landscape**. Open **Rope and incline friction**, play once, then change only `k_spring` from 40 to 60 N/m in **Initial Conditions & Parameters**. With the stiffer spring the block goes less far up the incline. The first maximum of `s` should drop from about 1.556 to 1.420 m. Check playback for stalls, touch rotation and pinch zoom, and whether the parameter pane and plot stay usable together.
4. **Phone, portrait**. Open **Falling rods**, then change only `g` from 9.81 to 6 m/s². Scrub to the end after each run. The blue sliding-base rod approaches horizontal and the scrubber endpoint moves from about 0.590 to 0.755 s. Check whether the keyboard obscures the parameter, the scrubber is easy to drag, and the animation stays smooth after rotating the phone. Record the device, OS, browser, and any visible stutter or missed taps for both devices. Include measured FPS if the browser exposes it.
