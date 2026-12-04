# Held-out test: inclined rough guide with rigid payload, spring, and routed rope

Bounded exploratory held-out test measuring how the frozen interpretation scripts at commit `f95d40d` handle an unfamiliar physical configuration with **0 lines of analysis code changed**, alongside the Modelica authoring cost.

## Configuration and parameters

`HeldOutIncline.mo` assembles a 28° rough incline (`Sollab.Mechanics.GuideFriction`, `r = {cos(theta), sin(theta)}`, `supportSide = +1`, `useFlange = true`) on a fixed world base, carrying a rigid block-plus-payload cluster (`blockBody` $m_1 = 2.4\text{ kg}$, $I_1 = 0.05\text{ kg}\cdot\text{m}^2$, plus `payload` $m_3 = 0.8\text{ kg}$, $I_3 = 0.02\text{ kg}\cdot\text{m}^2$ offset $h_n = 0.12\text{ m}$ along the outward normal $\mathbf{n}_0 = \{-\sin\theta, \cos\theta\}$ through `PlanarMechanics.Parts.FixedTranslation`). A 1-D `Modelica.Mechanics.Translational.Components.Spring` ($k = 22.0\text{ N/m}$, $s_{\text{rel0}} = 0$) acts along the incline between `inclineGuide.support` and `inclineGuide.flange_a`. An ideal `Sollab.Ropes.PlanarRope` ($n_{\text{pulleys}} = 1$, $R = 0.22\text{ m}$, clockwise wrap $s = \{-1\}$) runs from `blockBody.frame_a` over a fixed pulley at $D_p\mathbf{e}_0 - R\mathbf{n}_0$ ($D_p = 3.2\text{ m}$), keeping span 1 parallel to the incline ($u_\parallel = 1$, $u_\perp = 0$), down to a hanging mass $m_2$ ($I_2 = 0.03\text{ kg}\cdot\text{m}^2$) on a vertical fixed-base `PlanarMechanics.Joints.Prismatic` ($L_{\text{drop}} = 1.6\text{ m}$, $\mathbf{r} = \{0, -1\}$). Gravity is $\mathbf{g} = \{0, -9.81\}\text{ m/s}^2$, friction coefficients are $\mu_s = 0.38$, $\mu_k = 0.24$, and initial rail displacement is $s_0 = 0.30\text{ m}$ from rest.

Two runs share `InclineBase` and differ only in `m2`:
- **`Slide`** (`m2 = 4.2 kg`): net upslope drive $+19.864\text{ N}$ exceeds $\mu_s N = 10.533\text{ N}$ (static reserve $-9.332\text{ N}$); block breaks away upslope at $a = +1.7854\text{ m/s}^2$, stretches the spring to $s_{\max} = 1.5011\text{ m}$, and arrests into stick around $t \approx 1.82\text{ s}$.
- **`Stick`** (`m2 = 2.6 kg`): net upslope drive $+4.168\text{ N}$ stays well inside $\mu_s N = 10.533\text{ N}$ (static reserve $+6.364\text{ N}$); block remains stuck at $s = 0.30\text{ m}$ for the entire trace.

## Reproduce

From `sollab-main` using the harness Python:

```powershell
# OMC 1.28-dev (default)
& ..\assessments\m3-2026-12-02\tool-env\Scripts\python.exe experiments/force-provenance/heldout/run_heldout.py "$env:TEMP\sollab-heldout-128"

# OMC 1.27.1
$env:SOLLAB_OMHOME = "C:\Users\samee\Documents\sim_therm\.tools\OpenModelica"
& ..\assessments\m3-2026-12-02\tool-env\Scripts\python.exe experiments/force-provenance/heldout/run_heldout.py "$env:TEMP\sollab-heldout-127"
```

Both runs simulate at `stopTime = 2 s` (`cuts`, 0.5 ms spacing, `tolerance = 1e-11`, `dumpXMLDAE` MathML export, `-d=infoXmlOperations`) and `stopTime = 3.1 s` (`regimes`, 0.5 ms spacing, `tolerance = 1e-11`), matching `integrated/run_integrated.py`. Class source SHA-256 pins (`ROPE_SOURCES | REGIME_SOURCES`) verified identically on both runtimes.

## Per-run and per-runtime results

OpenModelica builds tested:
- **1.28-dev**: `v1.28.0-dev.2213+gc3316fef06.cmake`
- **1.27.1**: `OpenModelica v1.27.1 (64-bit)`

### Native simulation, admissibility, oracle, and energy ledger

| Run | Runtime | Native (2 s & 3.1 s) | Minima: $N$ [N], $T$ [N], leg [m], wrap [rad] | Oracle: branch, static reserve [N], $a_1$ [m/s²], $T_0$ [N], max rel err | Frozen `energy_ledger` (`audited_equations=()`) | Analysis lines changed |
|---|---|---|---|---|---|---:|
| Slide | 1.28-dev | Pass, `refusedLiftOff=false` | 27.7175, 33.7032, 1.5999, 2.0585 | Pass: `slip`, $-9.3317$, $+1.785426$, $33.703212$, $8.71\times 10^{-16}$ | Pass: max \|res\| $= 5.04\times 10^{-7}\text{ J}$, rope peak $4.26\times 10^{-14}\text{ W}$, heat $7.9900\text{ J}$ | 0 |
| Slide | 1.27.1 | Pass, `refusedLiftOff=false` | 27.7175, 33.7032, 1.5999, 2.0585 | Pass: `slip`, $-9.3317$, $+1.785426$, $33.703212$, $8.71\times 10^{-16}$ | Pass: max \|res\| $= 4.97\times 10^{-7}\text{ J}$, rope peak $3.55\times 10^{-14}\text{ W}$, heat $7.9900\text{ J}$ | 0 |
| Stick | 1.28-dev | Pass, `refusedLiftOff=false` | 27.7175, 25.5060, 1.5999, 2.0585 | Pass: `stick`, $+6.3643$, $0$, $25.506000$, $4.26\times 10^{-16}$ | Pass: max \|res\| $= 0.0\text{ J}$, rope peak $0.0\text{ W}$, heat $0.0\text{ J}$ | 0 |
| Stick | 1.27.1 | Pass, `refusedLiftOff=false` | 27.7175, 25.5060, 1.5999, 2.0585 | Pass: `stick`, $+6.3643$, $0$, $25.506000$, $4.26\times 10^{-16}$ | Pass: max \|res\| $= 0.0\text{ J}$, rope peak $0.0\text{ W}$, heat $0.0\text{ J}$ | 0 |

Notes on oracle and ledger checks:
- **Oracle** (`heldout_oracle.py`) reads only parameters and native frame positions (`blockBody.frame_a`, `pulleyMount.frame`, `hanging.frame_a`, `payload.frame_a`, `inclineGuide.s`), reconstructs span tangents and full-trajectory rope length independently ($L$ max rel err $3.59\times 10^{-16}$ on `Slide`, $0$ on `Stick`; payload normal offset error $1.39\times 10^{-17}\text{ m}$), and checks $N$, $T$, $f_{\text{friction}}$, $a_1$, $a_2$, and the offset-COM orientation constraint couple `inclineGuide.frame_b.t` ($+0.613530\text{ N}\cdot\text{m}$ on `Slide`, $+0.442130\text{ N}\cdot\text{m}$ on `Stick`, rel err $0.0$) against native channels (`REL_TOL = 1e-7`, `ZERO_ATOL = 1e-9`).
- **Release mode note**: on `Slide`, `inclineGuide.mode[0] = 0` at $t = 0$ even though $a_1(0) = +1.785426\text{ m/s}^2$ and $f_{\text{friction}}(0) = -\mu_k N = -6.652198\text{ N}$ (the documented MSL `PartialFriction` zero-speed breakaway behavior; `mode` transitions to `1` during motion and back to `0` at arrest).
- **Energy ledger** (`tools/sollab_analysis.energy_ledger`, tolerances `energy_tol = 1e-6 J`, `rope_power_tol = 1e-8 W`, `audited_equations = ()`) ran completely automatically with zero changes. On `Slide`, $\Delta U_g = -31.7865\text{ J}$, $\Delta U_e = +23.7965\text{ J}$, frictional dissipation $= +7.9900\text{ J}$, peak kinetic $= 3.9673\text{ J}$, final kinetic $< 10^{-26}\text{ J}$ (confirming stick arrest); the $\sim 5\times 10^{-7}\text{ J}$ residual is trapezoidal quadrature error of `lossPower` on the 0.5 ms output grid.

### Frozen interpretation layers (per run and runtime)

All six frozen layers produced identical qualitative outcomes, balance statuses, refusal types, messages, and code sites across both `Slide`/`Stick` and both OMC runtimes (`1.28-dev` and `1.27.1`).

| Layer | Outcome (Slide & Stick; 1.28-dev & 1.27.1) | What followed automatically | What was partial | Exact refusal / exception & site |
|---|---|---|---|---|
| `attribute.attribute` | **Partial** (no exception; 7 rows, 6 unknowns, 15/15 checks pass with peak residual $1.95\times 10^{-14}$ on 1.28-dev / $2.84\times 10^{-14}$ on 1.27.1 for Slide, $7.11\times 10^{-15}$ for Stick) | `hanging` body balance **`verified complete`** (0 unknowns: `hangingGuide.frame_b`, `rope.frame_end` span 2, `planarWorld`); `pulleyMount` fixed-support rope spans 1 & 2 attributed with tangent/force/moment/node closure; `ropes["rope"]` guards & taut/leg/wrap margins; `contact["inclineGuide"]` sampled/release mode, normal, lift-off guard; gravity rows for `blockBody` & `payload`. | **`blockBody` and `payload` both `incomplete`** (3 unknowns each = 6 unknowns total): `inclineGuide.frame_b`, `rope.frame_start`, and partner body (`payload.frame_a` / `blockBody.frame_a`) flagged `"Ambiguous inertial ownership with [...]"`. Partial gravity rows are NOT a complete body balance. `subsystem_status`: `"out of scope for the single-support aggregate check"`. | None (returns structured partial report with explicit `unknowns` and `status: "incomplete"`). |
| `composite.pendulum` | **Refused** | Nothing | None | `Refusal` at `composite.py:48`: `Outside the CompositeBody pendulum oracle: requires the A/B/C rigid cluster, found []` |
| `rope_attribute.audit` | **Refused** | Nothing | None | `ValueError` at `rope_attribute.py:29`: `Ambiguous receiver for rope.frame_start: ['blockBody.frame_a', 'inclineGuide.frame_b', 'payload.frame_a', 'payloadOffset.frame_a', 'payloadOffset.frame_b']` |
| `symbolic_rope.run` | **Refused** | Nothing | None | `ValueError` at `rope_attribute.py:29` (called from `symbolic_rope.py:43`): `Ambiguous receiver for rope.frame_start: ['blockBody.frame_a', 'inclineGuide.frame_b', 'payload.frame_a', 'payloadOffset.frame_a', 'payloadOffset.frame_b']` |
| `regime_audit.audit` | **Refused** | Nothing | None | `Refusal` at `regime_audit.py:46`: `<Slide|Stick>: outside the horizontal-pair regime oracle: expected one rigid deck, found []` |
| `tools/native_symbolic.extract` | **Refused** | Nothing | None | `SymbolicRefusal` at `native_symbolic.py:282`: `Event indicators, time events, external objects or inputs` |

### Candid scope observations on the frozen layers

1. **Rigid-cluster cutoff is the immediate blocker for three layers** (`attribute`, `rope_attribute`, `symbolic_rope`): `blockBody` + `payloadOffset` (`FixedTranslation`) + `payload` form a two-body rigid cluster. `attribute.py` handles this conservatively by marking both cluster bodies `incomplete` with explicit unknowns while still verifying the independent `hanging` body and `pulleyMount` support cuts cleanly. `rope_attribute` and `symbolic_rope` both call `rope_attribute.receiving_node`, which requires a unique `Body` in the rigid group and immediately raises `ValueError`.
2. **Secondary scope limits masked behind the first refusal**:
   - In `attribute.py:174-183`, the `GuideFriction` branch checks `-f == normal*N + axis*f_friction` without inspecting `flange_a` drives; here `inclineSpring` is mounted on `inclineGuide.flange_a`/`support`, so even without the rigid payload cluster, `attribute.py` would fail its local force split on `inclineGuide.frame_b`.
   - In `symbolic_rope.py:49-57,141-149`, the script expects a raw `PlanarMechanics.Joints.Prismatic` peer (not `GuideFriction`) and gravity-only dynamics (no spring or friction).
   - `composite.pendulum` and `regime_audit.audit` are explicitly scoped to their own reference topologies (`CompositeBody.Pendulum` and horizontal `SpringRider` deck/cart/rider), and fail closed with descriptive `Refusal` messages.
   - `native_symbolic.extract` refuses the assembly because `GuideFriction` (MSL `Brake` + lift-off guard) and `PlanarRope` (wrap guards) introduce event indicators.
3. **What transferred with zero effort**: native Sollab composition (`GuideFriction` + `PlanarRope` + `PlanarMechanics` + MSL `Translational.Spring`), fail-closed runtime admissibility guards, and Sollab's frozen `energy_ledger` (closing full multi-body + elastic + friction + rope energy budgets on both runs and both OMC versions with `audited_equations=()`).

## Authoring effort

| Artifact | Lines | Role | Notes |
|---|---:|---|---|
| `heldout/HeldOutIncline.mo` | 75 | Physical model (`InclineBase`, `Slide`, `Stick`) | 12 components, 11 `connect(...)` statements, 0 custom equations, 17 scalar parameters. **2 build attempts** to first compile & simulate: attempt 1 failed at parse because the component name `block` is a reserved Modelica keyword; attempt 2 renamed `block` to `blockBody` and compiled/simulated cleanly on both OMC 1.28-dev and 1.27.1 with zero warnings. |
| `heldout/heldout_oracle.py` | 281 | Independent release oracle & `energy_ledger` harness | Closed-form Newton-Euler release solver (from parameters + native positions only), full-trajectory rope length check, and `export_energy_instance` + `energy_ledger` runner. |
| `heldout/run_heldout.py` | 117 | Thin driver (not analysis logic) | Calls `followup_native.export`, `heldout_oracle`, and the 6 frozen layers, capturing results or exact exceptions/sites. |
| **Frozen analysis code** | **0** | `experiments/force-provenance/*.py`, `integrated/`, `tools/` | `git diff f95d40d -- experiments/force-provenance/*.py experiments/force-provenance/integrated tools/` is empty. |

### Component and connection inventory (`HeldOutIncline.mo`)

**Components (12):**
1. `planarWorld` (`PlanarMechanics.PlanarWorld`) — uniform downward gravity `{0, -g}`, `enableAnimation=false`
2. `inclineBase` (`PlanarMechanics.Parts.Fixed`) — world origin base `{0, 0}`, `phi=0`
3. `inclineGuide` (`Sollab.Mechanics.GuideFriction`) — rail `r={cos(theta), sin(theta)}`, `supportSide=1`, `mu_s=0.38`, `mu_k=0.24`, `useFlange=true`, `s(start=0.30, fixed=true)`, `v(start=0, fixed=true)`
4. `blockBody` (`PlanarMechanics.Parts.Body`) — `m=2.4 kg`, `I=0.05 kg*m^2`
5. `payloadOffset` (`PlanarMechanics.Parts.FixedTranslation`) — normal offset `r={-h_n*sin(theta), h_n*cos(theta)}` (`h_n=0.12 m`)
6. `payload` (`PlanarMechanics.Parts.Body`) — `m=0.8 kg`, `I=0.02 kg*m^2`
7. `inclineSpring` (`Modelica.Mechanics.Translational.Components.Spring`) — `c=22.0 N/m`, `s_rel0=0`
8. `pulleyMount` (`PlanarMechanics.Parts.Fixed`) — fixed pulley center at `Dp*e0 - R*n0` (`Dp=3.2 m`, `R=0.22 m`)
9. `hangingBase` (`PlanarMechanics.Parts.Fixed`) — fixed vertical rail base at `(p_pulley_x + R, p_pulley_y - L_drop)` (`L_drop=1.6 m`)
10. `hangingGuide` (`PlanarMechanics.Joints.Prismatic`) — vertical guide `r={0, -1}`, `s(start=0, fixed=true)`, `v(start=0, fixed=false)`
11. `hanging` (`PlanarMechanics.Parts.Body`) — `m=m2` (`4.2 kg` in `Slide`, `2.6 kg` in `Stick`), `I=0.03 kg*m^2`
12. `rope` (`Sollab.Ropes.PlanarRope`) — `nPulleys=1`, `R={0.22}`, `s={-1}`, `useInitialLength=true`, `animate=false`

**Connections (11):**
1. `connect(inclineBase.frame, inclineGuide.frame_a);`
2. `connect(inclineGuide.frame_b, blockBody.frame_a);`
3. `connect(blockBody.frame_a, payloadOffset.frame_a);`
4. `connect(payloadOffset.frame_b, payload.frame_a);`
5. `connect(inclineGuide.support, inclineSpring.flange_a);`
6. `connect(inclineGuide.flange_a, inclineSpring.flange_b);`
7. `connect(blockBody.frame_a, rope.frame_start);`
8. `connect(pulleyMount.frame, rope.frame_pulley[1]);`
9. `connect(hangingBase.frame, hangingGuide.frame_a);`
10. `connect(hangingGuide.frame_b, hanging.frame_a);`
11. `connect(hanging.frame_a, rope.frame_end);`
