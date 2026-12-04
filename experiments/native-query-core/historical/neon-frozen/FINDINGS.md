# Minimal Reusable Native Query Operations: Audit, Freeze, and Contrasting Transfer (`CS2`)

Bounded scratch study auditing `experiments/llm-native-query-study/investigate.py` (670 lines), extracting the smallest reusable read-only query operations into `experiments/native-query-core/native_query_core.py`, freezing its SHA-256 hash after reproducing the `HeldOutIncline` (`fefa1a2`) baseline, and testing zero-edit transfer onto a contrasting already-qualified 4-domain native model (`Sollab.Examples.RopePulledCylinderOnPlank`, CS2).

---

## 1. Honest line-by-line audit of `investigate.py` (670 lines) and helper overlap

### 1.1 Exact non-overlapping accounting of `experiments/llm-native-query-study/investigate.py`

| Line range | Total lines | Code lines | Purpose |
|---|---:|---:|---|
| L1–29 | 29 | 21 | Header, imports, and `sys.path` wiring to `sollab-main/tools` and `heldout` |
| L30–65 | 36 | 28 | Proto-core: endpoint formatting, `cross2`, `parse_topology`, `port_domain` |
| L66–117 | 52 | 42 | Native MAT retrieval, world/guide vectors, COM coincidence & node conservation checks |
| L118–232 | 115 | 108 | Proto-core `eval_cut` (embedded `HeldOutIncline` `e0`/`n0` projections!) |
| L233–286 | 54 | 45 | Model-specific: `composite_body`, Q1 selections, `GuideFriction` flange decomposition |
| L287–318 | 32 | 29 | Model-specific: Q2 moments about 4 references & wrench-shift checks |
| L319–397 | 79 | 65 | Model-specific: Q3 expanding cuts, internal power/energy budget, pulley formula check |
| L398–440 | 43 | 39 | Model-specific: Q4 rope kinematics check & domain margins |
| L441–492 | 52 | 47 | Model-specific: Q5 duplicate-timestamp event listing & release static trial balance |
| L493–550 | 58 | 49 | Independent verification: closed-form slip/arrest oracle + `heldout_oracle` + `native_symbolic` refusal |
| L551–574 | 24 | 22 | Result dictionary assembly |
| L575–618 | 44 | 38 | Targeted transient SymPy rope constraint derivation (`symbolic_rope_check`) |
| L619–670 | 52 | 47 | CLI `main()` & console summary printing |
| **Total** | **670** | **580** | **Proto-core = 203 lines (178 code); model queries = 260 (225 code); independent/SymPy = 102 (87 code); boilerplate/reporting = 105 (90 code)** |

### 1.2 Audit of hidden `HeldOutIncline` assumptions in the prior proto-core
The prior report estimated a "~135-line core", which understated the actual 203-line proto-core (L30–232) and hid **7 model-specific assumptions**:
1. `port_domain` (L59–63) guessed domain from port name prefixes (`flange*`/`support`) instead of reading actual Modelica connector classes from `getModelInstance`; rotational flanges would be mislabeled translational, and thermal/signal/3-D connectors would be mislabeled planar.
2. `planarWorld.g[1..2]` was hardcoded by instance name (L86) and gravity was assumed enabled without checking `_bool_param(typ, "enableGravity", b)`.
3. `inclineGuide.e0` and `inclineGuide.n0` were hardcoded inside `eval_cut` (L87–88, L151–152, L161–162, L207–208, L224–225) instead of being caller-supplied projection axes.
4. `fmt_endpoint` did not refuse non-two-part endpoints or unresolved non-integer subscripts, and `parse_topology` ignored conditional components and component arrays.
5. `pairwise_body_split` labeled `len(inside_bodies) <= 1 and len(outside) == 1` as `"unique_single_receiver"` even when a single exterior port (e.g. `GuideFriction.frame_b`) bundled multiple internal physical sources or multiple inside connector ports met at the node.
6. `eval_cut` computed `F_ext - F_inert` assuming only `PlanarMechanics.Parts.Body` carried inertia without explicitly scoping that check or surfacing `non_body_members` and `non_planar_cuts`.
7. Duplicate-timestamp event-row extraction was inlined inside Q5 (L442–459) with hardcoded `HeldOutIncline` channel names.

### 1.3 Overlap audit with existing Sollab and `mech_sb` helpers
- **Reused directly (zero duplication):** `sollab_analysis._assembly_elements`, `_assembly_connections`, `_resolve_condition`, `_bool_param`, `_expand_array_names`; `native_run.read_trajectory`; `event_balance.Body` and `event_balance.composite_body` (used directly by callers, not wrapped); `sollab_analysis.energy_ledger` (orthogonal whole-system energy audit).
- **Borrowed conceptually from `mech_sb` (`8ba3886`):** Preserving unsummed per-incidence load records `(port, owner, owner_class, node_ownership, point, force, couple, moment_about_ref, source_note)` prior to reduction (`planar_scene_snapshot.py` / `planar_contribution_reduction.py`), without importing `mech_sb`'s solver, SymPy compilation, or scene schema.

---

## 2. Frozen reusable core and baseline verification

- **Extracted file:** `experiments/native-query-core/native_query_core.py` (**491 total lines, 442 non-blank code lines** — larger than the 203-line proto-core specifically because removing the 7 hidden assumptions required real `getModelInstance` connector-class typing, strict subscript/domain validation, explicit 1-D/other boundary preservation, `TrajectoryView` missing/non-finite guards, and standalone `reduce_planar_loads`/`project_vector`/`event_rows`/`snapshot_index`).
  - `extract_connection_sets` (115 lines): typed/indexed connection sets with explicit `planar_frame`, `translational_1d`, `rotational_1d`, and `other:<ClassName>` domains (plus causal signal connectors), refusing unresolved subscripts/conditionals and mixed-domain single nodes.
  - `TrajectoryView` (30 lines): thin wrapper over `native_run.read_trajectory` adding explicit missing-channel `KeyError` and non-finite `ValueError`.
  - `event_rows` & `snapshot_index` (33 lines): exact duplicate-timestamp `(left, right, time)` pairs and contiguous smooth row-index segments.
  - `cross2`, `transport_wrench`, `project_vector`, `reduce_planar_loads` (53 lines): caller-supplied origin wrench transport (explicitly documented as instantaneous for moving origins) and validated unit-vector projection.
  - `check_node_conservation` (21 lines) & `subsystem_cut` (180 lines): unsummed signed port loads, explicit `single_port_pair` vs `multi_port_node_no_pairwise_allocation`, preserved `non_planar_cuts`, internal `Body` gravity via unique `PlanarWorld` + `enableGravity` + COM check, and explicitly scoped `same_solve_body_inertia`.
- **Baseline check (before freeze):** `experiments/native-query-core/baseline_heldout.py` (110 lines) reused `experiments/llm-native-query-study/native/` (**0 new OMC runs**), reproduced all `HeldOutIncline` (`Slide` & `Stick`) cuts, 4-point moment transfers, mixed-boundary detection, and event pairs within `1.42e-14`, and verified fail-closed refusals on unknown components, non-unit projection axes, and missing MAT channels (`baseline_heldout.json`).
- **Pre-transfer freeze record (`experiments/native-query-core/FREEZE.txt`):**
  - Frozen at: `2026-12-04T13:15:48+05:30` (strictly **before** inspecting or choosing the contrasting model).
  - SHA-256: `3A188F4621F96C9F3030263D1ED34794063AE09982C7A7DB0726DFB84777FAC4` (491 lines, 23,471 bytes).
  - Post-transfer SHA-256 verified **identical** (`0` edits to `native_query_core.py`).

---

## 3. Contrasting transfer test (post-freeze): `Sollab.Examples.RopePulledCylinderOnPlank` (CS2)

### 3.1 Configuration & provenance (zero model edits)
- **Model:** `sollab-main/Sollab/Examples/RopePulledCylinderOnPlank.mo` at `fefa1a2d20cb28e2cc002789cc6811fe53dbb872` (git blob `3059150422de0127da706fd7841f0d9f4b9ee358`, SHA-256 `53D1099CA897602534592E21EEE084254F546AB1C893A0A00EC45C24445744DB`), already qualified in `sollab-main/tests/m2_phase2b/qualify_phase2b.py`.
- **Why contrasting:** Moving frictionless plank (`plankBody`, $3\text{ kg}$) carrying a spinning solid cylinder (`cylBody`, $2\text{ kg}$, $R=0.10\text{ m}$, $I=0.01\text{ kg}\cdot\text{m}^2$, real $\alpha_c \ne 0$) via `FixedTranslation` + `Prismatic(useFlange=true)` + `Revolute(useFlange=true)`, coupled through `IdealGearR2T` + `SupportFriction` + `HeatCapacitor` calorimeter + `PlanarRope` (`rope.frame_pulley[1]`) to `hangMass` ($1\text{ kg}$), with active conditional visualizers (`animate=true`), a slip-to-roll event transition, and finite-plank-edge `terminate()`. Exercises **4 distinct connector domains** (`planar_frame`, `translational_1d`, `rotational_1d`, and `HeatPort_a`).
- **Native export:** 1 OMC invocation (`transfer_native/export.mos`, 11 lines, `v1.28.0-dev.2213+gc3316fef06.cmake`, MSL `4.1.0`, PlanarMechanics `1.7.0`, `4.52 s`, 1 simulation stopping cleanly at `t = 0.991473 s` when `s = +1.0 m`).

### 3.2 Physical findings from frozen `native_query_core.py` (`transfer_cs2.py` / `transfer_cs2_results.json`)

- **Topology & node conservation (automatic, zero tuning):** All 21 active components (including 5 visualizers) and all 12 connection sets parsed on the first run: 8 `planar_frame`, 2 `translational_1d`, 1 `rotational_1d`, and 1 `other:Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a` (`calorimeter.port <-> contact.heatPort`, preserved and flagged `unchecked_unsupported_domain`). All 11 mechanical nodes closed flow conservation to $\le 1.01 \times 10^{-16}$.
- **Q1 — `cylBody` alone vs. `{cylBody, cylSpin}` (critical 1-D rotational flange lesson):**
  - `cylBody` alone (`t=0.1 s`, slip): single exterior port `cylSpin.frame_b` exerts force $(+3.270, +19.620)\text{ N}$ and spin couple $-0.4905\text{ N}\cdot\text{m} = I_c \alpha_c$ (same-solve residual `0.0`).
  - Expanding to `{cylBody, cylSpin}` separates the axle node into `cylRail.frame_b` ($(-4.905, +19.620)\text{ N}$, couple $-0.4905\text{ N}\cdot\text{m}$) and `rope.frame_start` ($(+8.175, 0)\text{ N}$, couple $0$) **and** surfaces the 1-D rotational flange `contactMap.flangeR <-> cylSpin.flange_a` (`domain="rotational_1d"`, `tau = -0.4905 N·m`) in `non_planar_cuts`.
  - **Subtlety caught cleanly (not silently broken):** Because `PlanarMechanics.Joints.Revolute` reacts its 1-D flange torque directly against `frame_a` (`frame_a.t = flange_a.tau = -frame_b.t`), `cylRail.frame_b` *already* delivers the $-0.4905\text{ N}\cdot\text{m}$ reaction couple into `{cylBody, cylSpin}` (`same_solve_max_moment_diff_Nm = 0.0`, and `max|tau_flange - couple_cylRail| = 0.0 N·m`). Had the helper blindly added 1-D `rotational_1d` flange torques to 2-D planar moments, it would have **double-counted the torque by 100%**! Keeping `non_planar_cuts` separate with an explicit semantics warning prevented that silent error.
- **Q2 — `plankBody` alone vs. `{plank + cylinder + contact mechanism}` cluster:**
  - `plankBody` alone (`t=0.1 s`): `plankRail.frame_b` supplies floor normal $+49.05\text{ N}$ (zero horizontal force) and `axleElevation.frame_a` supplies friction $+4.905\text{ N}$ (accelerating the plank rightward!) plus downward normal $-19.62\text{ N}$ and offset couple $+9.687375\text{ N}\cdot\text{m}$.
  - Full cluster `{plankRail, plankBody, axleElevation, cylRail, cylSpin, cylBody, contactMap, contact}` internalizes all 3 1-D mechanical flange nodes, leaving only 2 planar cuts (`floorBase.frame`, `rope.frame_start`) and 1 preserved thermal cut (`calorimeter.port`, `HeatPort_a`). Horizontal resultant equals rope tension $T$ to $1.78 \times 10^{-15}\text{ N}$ across both slip and pure rolling; `event_balance.composite_body` gives combined mass $5.0\text{ kg}$ and exact instantaneous COM/inertia.
- **Q3 — `cylBody` moments about 3 reference points via `reduce_planar_loads` (real rotation $\alpha_c \ne 0$):**
  - Slip (`t=0.1 s`): $M_{\text{COM}} = -0.4905\text{ N}\cdot\text{m}$ ($= I_c \alpha_c$), $M_{\text{contact}} = -0.8175\text{ N}\cdot\text{m}$ ($= -R T$, friction has zero arm! err `0.0`), $M_{\text{origin}} = -0.9810\text{ N}\cdot\text{m}$ (wrench-shift check err $5.55 \times 10^{-17}\text{ N}\cdot\text{m}$).
  - Pure roll (`t=0.5 s`): $M_{\text{COM}} = -0.1962\text{ N}\cdot\text{m}$, $M_{\text{contact}} = -0.7194\text{ N}\cdot\text{m}$ ($= -R T$, err $1.11 \times 10^{-16}$), $M_{\text{origin}} = -0.9810\text{ N}\cdot\text{m}$.
- **Q4 — Whole moving mechanical assembly (excluding fixed bases + thermal `calorimeter`):**
  - Only 3 planar cuts (`floorBase.frame`, `hangBase.frame`, `pulleyMount.frame` via indexed `rope.frame_pulley[1]`) + 1 preserved thermal `HeatPort_a` (`calorimeter.port`). Same-solve global balance closes to $1.24 \times 10^{-14}\text{ N}$ / $7.11 \times 10^{-15}\text{ N}\cdot\text{m}$.
- **Q5 — Event rows, kinematic constraints, and independent closed-form verification:**
  - `event_rows(traj.time)` isolates exact slip segment `[2..206]`, slip-to-roll event pair `(206, 207)` at $t = 0.203873598369\text{ s}$, pure-roll segment `[207..996]`, and edge-stop event at $t = 0.991473049534\text{ s}$.
  - Across row 206 $\to$ 207: $f_{\text{fric}}$ jumps $-4.905 \to -1.962\text{ N}$, $T$ jumps $8.175 \to 7.194\text{ N}$, $a_p$ jumps $1.635 \to 0.654\text{ m/s}^2$, $a_c$ jumps $1.635 \to 2.616\text{ m/s}^2$, $\alpha_c$ jumps $-49.05 \to -19.62\text{ rad/s}^2$. On `[207..996]`, no-slip constraint $|a_c - a_p + R\alpha_c| \le 2.22 \times 10^{-16}\text{ m/s}^2$ and rope coupling $|a_h + a_c| \le 2.22 \times 10^{-16}\text{ m/s}^2$.
  - **Independent closed-form analytical oracle (parameters only, zero native loads/accelerations used):**
    - Phase 1 (slip): $a_p = a_c = 1.635\text{ m/s}^2$, $\alpha_c = -49.05\text{ rad/s}^2$, $T = 8.175\text{ N}$, $t_{\text{roll}} = 1/4.905 = 0.203873598369\text{ s}$ (max err vs native: `0.0` on accelerations/tension, $2.22 \times 10^{-15}\text{ s}$ on $t_{\text{roll}}$).
    - Phase 2 (pure roll): $a_p = 0.654$, $a_c = 2.616$, $\alpha_c = -19.62$, $f_{\text{roll}} = -1.962\text{ N}$ (static reserve $+3.924\text{ N} > 0$, explaining no re-slip), $T = 7.194\text{ N}$, $t_{\text{edge}} = 0.991473050\text{ s}$ (max err vs native: $\le 8.88 \times 10^{-16}$ on forces/accelerations, $1.96 \times 10^{-12}\text{ s}$ on $t_{\text{edge}}$).

### 3.3 Minimal example of LLM composition and exact returned evidence
```python
topo = nqc.extract_connection_sets("transfer_native/CS2.instance.json")
traj = nqc.TrajectoryView("transfer_native/CS2_res.mat")
i = nqc.snapshot_index(traj.time, 0.1)["index"]  # row 102, t = 0.1 s (slip)
r_c = traj.vec2("cylBody", ("r[1]", "r[2]"))
cut = nqc.subsystem_cut(topo, traj, {"cylBody", "cylSpin"}, reference_point=r_c)
# Returns 1 planar cut (cylRail.frame_b: F=(-4.905, 19.62) N, couple=-0.4905 N*m;
# rope.frame_start: F=(+8.175, 0) N, couple=0; ownership='multi_port_node_no_pairwise_allocation')
# + 1 preserved non-planar cut (rotational_1d: cylSpin.flange_a <- contactMap.flangeR, tau=-0.4905 N*m).
r_contact = np.vstack((r_c[0], r_c[1] - float(traj.read("R")[0])))
m_ct = nqc.reduce_planar_loads(nqc.subsystem_cut(topo, traj, {"cylBody"})["unsummed_planar_records"], r_contact, idx=i)
# Returns total_moment = -0.8175 N*m == -R * T (exact).
```

---

## 4. Effort comparison & honest assessment

### 4.1 Marginal effort comparison (apples-to-apples, separating query code from oracles & reporting)

| Component of effort | Prior `investigate.py` (`HeldOutIncline`, no core) | Contrasting transfer `transfer_cs2.py` (with frozen core) |
|---|---:|---:|
| Physical model edits | 0 lines | **0 lines** |
| Frozen core / Sollab tool edits | — | **0 lines** (SHA-256 unchanged) |
| Native OMC export script & runs | 15 lines, 1 OMC run (2 sims, `6.89 s`) | **11 lines**, 1 OMC run (1 sim, `4.52 s`) |
| Recurring topology/cut/wrench/event infrastructure | **203 lines** (178 code; embedded 7 model assumptions) | **0 lines** (reused frozen 491-line `native_query_core.py`) |
| Model-specific query driver (selections, refs, 1-D checks, kinematics) | **260 lines** (225 code) | **121 lines** (99 code) |
| Independent verification (kept separate) | 102 lines (87 code, incl. SymPy) | **67 lines** (59 code, closed-form 2-phase oracle) |
| Reporting / JSON formatting / CLI | 105 lines (90 code) | **106 lines** (90 code, incl. freeze check) |

### 4.2 Verdict: Does extraction genuinely lower recurring effort?
- **Yes—materially and cleanly.** On a genuinely contrasting 4-domain model with rotating inertia, rolling contact, visualizers, and two hybrid events, the frozen core transferred with **0 edits**, eliminating ~200 lines of error-prone topology/cut/wrench/event boilerplate and cutting model-specific query code roughly in half (~121 vs ~260 lines, and ~10 lines for single-question interactive queries).
- **Exact split of reusable vs. class/config-specific:**
  - *Reusable (`native_query_core.py` + `sollab_analysis` + `native_run` + `event_balance`):* typed/indexed connection-set discovery, flow-sign-preserving boundary cuts with explicit ambiguity and non-planar preservation, arbitrary-origin wrench transport, validated unit-axis projection, and duplicate-timestamp event-row segmentation.
  - *Must stay caller/LLM/class-specific:* subsystem membership choices, reference-point and projection-axis definitions, host-joint semantics for 1-D flanges (e.g., `GuideFriction.flange_a` summing into `frame_b` vs. `Revolute.flange_a` reacting into `frame_a` without double-counting), thermal/non-mechanical power coupling, symbolic constraint derivation, and independent physical oracles.
- **What NOT to implement:**
  1. Do **not** auto-add 1-D translational/rotational flange forces/torques onto 2-D planar wrench balances (Q1b proved that blindly adding `Revolute.flange_a.tau` double-counts the torque by 100%).
  2. Do **not** build a class-level masslessness/physics registry, general Modelica equation/MathML parser, parallel symbolic solver, scene DSL, or pairwise multi-owner force splitter.
  3. Do **not** hide `same_solve_body_inertia` as independent verification; keep independent analytical/oracle checks separate.
