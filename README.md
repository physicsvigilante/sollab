# SolLab

Open-source (BSD-3-Clause) enhancement ecosystem and computational laboratory for Modelica and OpenModelica, designed for scientifically reliable, composable, interactive, and LLM-authorable physics investigations.

## Entry Points & Documentation

- [Current capability inventory and verification status](docs/CAPABILITIES.md)
- **Approved Vision & Roadmap:** [docs/VISION.md](docs/VISION.md)
- **Standard Modelica Package (`Sollab` v0.1.0):** [Sollab/package.mo](Sollab/package.mo) (`Sollab.Ropes.PlanarRope`, `Sollab.Geometry`, `Sollab.Visualizers`, `Sollab.Examples`)
- [Thermal and fluid authoring](experiments/thermal-a/README.md) with native models, calibrated views and [live qualification](experiments/thermal-a/LIVE-ACCEPTANCE.md)
- **Milestone 1 Dual-Runtime Qualification Suite:** [tests/m1_planar_rope/README.md](tests/m1_planar_rope/README.md) (`29/29` PASS on both OpenModelica `1.27.1` and `1.28-dev`)
- **Authoring Cookbook (Modelica + PlanarMechanics + OMEdit):** [docs/AUTHORING-COOKBOOK.md](docs/AUTHORING-COOKBOOK.md)
- **Active Desktop Workflow (OMEdit 1.28-dev + MCP):** [experiments/planarmechanics-omedit/physics-lab/PHYSICS-LAB.md](experiments/planarmechanics-omedit/physics-lab/PHYSICS-LAB.md) and [OMEDIT-1.28-DEV.md](experiments/planarmechanics-omedit/OMEDIT-1.28-DEV.md)
- **License & Reuse Policy:** [LICENSE](LICENSE) (BSD-3-Clause) and [docs/REUSE-AND-ATTRIBUTION.md](docs/REUSE-AND-ATTRIBUTION.md)

## Runtime and scope

- **Active desktop runtime (Windows):** Isolated OpenModelica `v1.28.0-dev.2213+gc3316fef06.cmake` (Qt Quick 3D animation, camera-preserving MCP `resimulate` on port `3001`) with MSL `4.1.0+maint.om` and `PlanarMechanics 1.7.0` (`8cfd9191`).
- **Headless CI runtime (Linux Docker):** Official OpenModelica Linux image, version 1.27.1, pinned to its observed image digest. The workflow records the digest and checks the compiler version.
- Modelica Standard Library 4.1.0 installed via OpenModelica's package manager and checked at image build. The package manager's selected maintenance revision is recorded in msl-install.log; it is not yet an immutable source pin.
- Python 3, NumPy, SciPy and SymPy from the container distribution; exact installed versions recorded in each run. These packages are not yet immutable version pins.
- Native .mo and .mos scripts, optional Python analysis. No PhysLab engine, authoring grammar or verification layer.
- Linux OpenModelica is not the same binary as the frozen Windows PhysLab toolchain. Treat results as independent experiments, not exact v1 qualification.

## Run an experiment

1. Create a branch named `lab/<unique-name>` from main. Only trusted collaborators with repository write permission should do this.
2. Add `experiments/<unique-name>/run.mos`, any .mo files and optional `analyze.py`. All paths in the experiment are relative to its directory. The wrapper creates `results/` before running. Use native OMC scripting and explicit error/exit checks. To keep files, put them in `results/`; e.g. trajectories, flattened equations, plots, JSON, logs. See `experiments/smoke/`.
3. Commit the experiment files first. Then update root `request.txt` with the experiment name on its first line, e.g. `rc-investigation`. Pushing that change on main or a lab/* branch triggers the workflow. If the request name is unchanged, change an optional second line (a unique request ID), or manually run **OpenModelica experiment** in Actions and supply the experiment name. No issue-comment execution.
4. Go to [Actions](https://github.com/physicsvigilante/sollab/actions). Read the job log and download the `sollab-results-<run-id>-<attempt>` artifact. The log contains the environment versions and optional results/result.json. The artifact contains logs, provenance, the experiment's results, and execution status. Check the job conclusion and actual outputs before relying on them.
5. Record the experiment commit, run URL, output and interpretation in the project discussion.

Example for a connector: create_branch, create_file/update_file, then update request.txt using its current content SHA. A single atomic commit is also fine. For run discovery use GitHub's GET /repos/physicsvigilante/sollab/actions/runs?head_sha=<commit>; list jobs, fetch job logs and list/download artifacts. Manual workflow_dispatch is a fallback if the connector cannot trigger a push run. Agents do not wake automatically when a run ends; request a follow-up turn to inspect it.

## Scientific smoke test

The default experiment uses MSL electrical components to charge a capacitor with RC=1 s. The script exports flattened equations and a CSV trajectory; Python independently compares all samples with 1-exp(-t) and SciPy integration, and uses SymPy to verify the analytical solution. An explicit assertion gates the test. A green smoke test verifies this specific execution path only, not general physics correctness.

## Execution and safety

This repository is currently public. Do not publish confidential data, private project material, sealed test inputs, credentials or personal information. Results and logs can be public. Do not accept or execute arbitrary fork contributions, issue text, or unreviewed external model sources. No pull_request trigger or repository secrets are used. The GitHub token has read-only contents permission and is not mounted into the experiment. A fresh hosted Linux runner builds the runtime, then runs experiments in a non-root Docker container with no network, no capabilities, no-new-privileges, bounded CPU/memory/processes and only read-only input plus an output mount. These controls are defense-in-depth, not a demonstrated boundary for hostile code. Runtime build dependencies are fetched over the network; the experiment itself is offline. Job timeout: 20 minutes; artifact retention: 7 days. Avoid long sweeps without owner approval. Only explicit experiment results are exported, not generated compiler binaries.

SolLab was bootstrapped from the working ProLab commit [`fbaca148`](https://github.com/physicsvigilante/prolab/commit/fbaca1481dba1a693f56473bdd9dfc883c2b0bf9). No other physics repository is modified.

## Run locally (Windows or Linux)

The physics models and analysis scripts are independent of GitHub Actions and Docker. With OpenModelica 1.27.1 on PATH, MSL 4.1.0 installed in its local package library, and a Python environment with NumPy, SciPy and SymPy installed, run the smoke experiment from a checkout. For example, in PowerShell:

```powershell
git clone https://github.com/physicsvigilante/sollab.git
cd sollab/experiments/smoke
New-Item -ItemType Directory -Force results | Out-Null
omc --version
omc run.mos
if ($LASTEXITCODE -ne 0) { throw 'OpenModelica failed' }
python analyze.py
if ($LASTEXITCODE -ne 0) { throw 'Analysis failed' }
````

Install MSL 4.1.0 locally if it is missing, using OMEdit's library manager or the native OMC package manager. Use a Python virtual environment and install the three scientific libraries with pip if needed. For Linux, use `mkdir -p results` and `python3 analyze.py`. Each model is compiled on its target operating system; do not copy generated binaries between Linux and Windows. The Windows instructions are intended to be portable but have not yet been executed on a local Windows PC. Check that the model, script, numerical results and governing equations agree before treating the environments as equivalent.

## Shared project direction

**Mission:** Bring LLM authorability to OpenModelica (OMC), exploring its full capabilities for physics and scientific investigation. Educational problems, including JEE, are useful applications rather than a limit on the project.

The research question is how an LLM can turn a physical question into a native Modelica model, execute appropriate scientific investigations, interpret the governing mathematics and results, and explain the limits of the evidence.

- Explore the Modelica language, MSL, and native OMC scripting and analysis capabilities through working experiments. Include custom equations, hierarchical systems, events, initialization, coupled physics, parameter investigations, and mathematical analysis.
- Prefer native capabilities. Do not assume an engine, registry, closed grammar, or universal verification layer is necessary. Introduce reusable helpers only when experiments demonstrate a need.
- Keep scientific validity distinct from successful compilation and numerical execution. Use appropriate independent analytical or numerical checks, document assumptions, and report uncertainties.
- Keep models and scientific scripts portable between GitHub Actions and local OpenModelica installations. Preserve reproducible experiments and clear documentation.
- The owner and ChatGPT develop SolLab collaboratively. PhysLab and ProLab are separate projects; their architecture is not a requirement for SolLab.

The exploration sequence and eventual architecture remain open to evidence and owner decisions.

## Fixed-inlet liquid columns and experiment replay

Use [LiquidColumn](experiments/liquid-b1/README.md) for variable liquid inertia in a constant-area tube with a stationary inlet. Connect MSL translational loads separately. Supply a positive seed or entrance length and stop before dry-out or overflow. For a vertical circular capillary prefer CapillaryColumn with h0 for initialization. See [Live Viewer comparison replay](experiments/replay/README.md) for the ring, piston and fog cases.

## Planar hydrostatics

[Finite-heel flotation](experiments/hydro-b2/README.md) covers cylindrical and rectangular solids in a fixed bath, with native planar force and torque composition, asymmetric pontoons and independent pressure checks.

## Finite reservoirs

[Changing liquid level and bed support](experiments/reservoir-b3/README.md) covers an upright prism in a constant-area vessel. Use `draftAt` for a known pose or `equilibrium` for quasi-static support in one liquid. Try `Sollab.Examples.Reservoir.Ballast` and `Drain` for grounding and refloating. These examples assume a permeable bed and exclude impact and hydraulic port pressure correction.

## Stationary fitting loads and moving jets

[Momentum examples and checks](experiments/momentum-b4/README.md) cover force and torque on a stationary two-section fitting. Try `Sollab.Examples.Momentum.Bend` with a prescribed loss coefficient. For a translating point deflector use `Sollab.Examples.Momentum.Vane`, which tracks intercepted flow and changing jet energy separately.

## Open phase-change calorimetry

[Wash and qualification](experiments/open-b5/README.md) compare retained ice, slurry withdrawal and finite heat transfer. Use `Sollab.Thermo.OpenPhaseChangeStore` for a well-mixed solid and liquid at constant pressure with prescribed mass and enthalpy transport. The model has no vapor inventory.

## Spherical gas and films

[Pair and Pulse](experiments/films-b6/README.md) explore stability at fixed gas inventory and heat exchange with a film of finite heat capacity. Use `Sollab.Fluids.SphericalGas` with MSL SimpleAir, a prescribed tension per interface and a heat port. The radius follows quasistatic pressure balance. Film survival and rupture are outside the model.

## Molecular effusion

[Pair and Mixture](experiments/effusion-b7/README.md) combine native gas vessels, thermal ports and one-way `Sollab.Fluids.molecularFlux` moments. Compare molar current with kinetic power or observe helium and argon exchange reverse a temperature difference. Use sparse thin pores in free molecular flow and locally equilibrated ideal gases.

## Molecular wall loading

[Single-face qualification and Rig.View](experiments/face-b8/README.md) combine `Sollab.Fluids.freeMolecularFace` with native thermal, translational and electrical components. Choose total or excess force according to how static pressure is applied. The law assumes fresh monatomic Maxwellian incidence and normal motion. The experimental circuit and chamber are local to the study.

## Sealed wet steam

[WetPiston](experiments/wet-b9/README.md) couples `Sollab.Thermo.WetSteamCylinder` to a native mass, spring, damper and finite thermal bath. Compare phase volume with vapour mass fraction during heating and cooling. Use a fixed inventory of equilibrium water at 350 to 622 K with both phases present and 0.001 < x < 0.999. The model stops at a range violation.

## B11 reversible conversion and resolved cycles

Use [the conversion guide](experiments/converter-b11/README.md). Connect Sollab.Thermo.ReversibleConverter between two positive-temperature HeatPorts and a rotational network with defined speed or inertia. With k in J/(K rad), entropy current is k times shaft speed relative to the housing. Positive power leaves the converter. Count reaction power for a moving support. At stall torque can persist with zero heat and power. Keep losses, contacts, storage and controls external.

Load Sollab.Examples.Conversion.Cycle for 24 s. Pin G=10 W/K and try 3 W/K in reverse. Compare changes in Qc and meanCold over the final four seconds. The resolved piston can heat the cold bath while the cycle average predicts cooling. Use Drive for 60 s with torque 50 then 75 N m. Plot w and payload.f_liq separately to distinguish approach to stall from complete freezing.

## Spectral radiation

Use [the B12 guide](experiments/spectrum-b12/README.md). Sollab.Thermo.planckBandFraction(T,lo,hi) returns a blackbody energy fraction for 1 to 1e6 K and ordered vacuum wavelengths from 1 pm to 1 m. Multiply by sigma T^4 for band exitance. Evaluate both bodies separately for reciprocal exchange. Use MSL BodyRadiation for grey transfer.

Load Sollab.Examples.Spectrum.Shell for 3600 s. Pin 8 to 14 micrometres and change lo and hi together to 3e-6 and 8e-6 m. Plot T[1] and T[2]. Strip lengths show relative blackbody peak wavelength. Use Spectrum.Exchange to test reciprocity.

## W1 distributed mechanics

Use [the W1 guide](experiments/line-w1/README.md). Sollab.Mechanics.WaveLine1D is a finite linear lattice with half masses at both ends. Initialize each independent endpoint once in the assembly. Match cell transit times across joins and refine the mesh for the observable of interest. Keep loads, damping and visual magnification external. Sollab.Visualizers.PolylineView draws a sequence of world points without mechanical connections.

Load Sollab.Examples.Waves.Pulse for 0.30 s. Pin the default, set load=0 and compare q at 0.245 s. In Waves.Spring change mass from 0.1 to 10 kg at tip=1 kg. Plot bob.s and line.s[7] for 6 s to compare end and midpoint motion.
