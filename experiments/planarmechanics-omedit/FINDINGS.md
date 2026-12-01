# PlanarMechanics in OMEdit

Investigation follows the [approved Sollab direction](https://github.com/physicsvigilante/sollab/pull/1) at `3ed114d37747ec267c1a497c3e63ca8ff14616b6`. This worktree starts at Sollab main `2d04cfc67060c1ff65b88a91cb82ce82dc0c7cd4`.

## Setup

- Windows 11 Home 25H2, build 26200.9974. OMC 1.27.1 (64-bit) with the sibling OMEdit executable. Target MSL and ModelicaServices versions are 4.1.0.
- Reuse the workspace's extracted [PlanarMechanics 1.7.0](https://github.com/dzimmer/PlanarMechanics/tree/8cfd91913caf663ee4b7918790165a266f477f95) at commit `8cfd91913caf663ee4b7918790165a266f477f95`, licensed BSD-3-Clause. Open its `PlanarMechanics/package.mo` directly. This leaves the global package library untouched. The existing local archive SHA-256 is `5ce81c6aeb9cf850f800783169f2f78be795eea9996e01d7e7c9311c1d723633`.
- Native 3D playback uses the OpenSceneGraph path documented for [OMEdit 1.27.1](https://openmodelica.org/doc/OpenModelicaUsersGuide/v1.27.1/omedit.html#d-visualization). The active GPU and driver are unmeasured.

## Reproduce the first example

From this experiment directory, set the `SOLLAB_PLANAR_PACKAGE` environment variable to the full path of the extracted `PlanarMechanics/package.mo`. Run `omc run.mos` with OMC 1.27.1. The script checks the library versions and uses the untouched example's settings, including its 3 s duration. Check that the compiler reports successful initialization and simulation. The result and native scene are `results/planar-pendulum_res.mat` and `results/planar-pendulum_visual.xml`.

In OMEdit, open the same `package.mo`. In the Libraries browser expand **PlanarMechanics → Examples**, open **Pendulum**, and choose **Simulation → Simulate with Animation**. The native time slider and playback buttons control the resulting trajectory. For direct replay, open the MAT with the folder in the animation toolbar and keep the matching XML beside it.

## Evidence at the owner handoff

| Case | Status | Evidence |
| --- | --- | --- |
| Untouched Pendulum | PASS | SOURCE-INSPECTED, EXPORTED, GUI-OBSERVED. OMC loaded PlanarMechanics 1.7.0 with Modelica and ModelicaServices 4.1.0, then completed the default 3 s DASSL run with 500 intervals and tolerance 1e-6. OMEdit recognized the local package and **Simulate with Animation** opened `Pendulum_res.mat`. Scrubbing changed the rod orientation. The initial Side view clipped the rod. Isometric view and scrubbing to 0.89 s showed the pivot, rod and bob together. OMEdit was left paused for owner playback. |
| Untouched DoublePendulum and WheelBasedCraneCrab | PARTIAL | EXPORTED. Earlier Sollab runs compiled and exported both MAT/XML pairs. Desktop playback is pending. |
| Broader suitability recommendation | NOT-TESTED | The first authored pendulum is documented below. The remaining systems and GUI composition comparison are pending. |

The local [handoff screenshot](results/pendulum-omedit.jpg) is available in the worktree.

## Authored experiment 1 — simple pendulum

[`SollabPendulum.mo`](SollabPendulum.mo) composes five native declarations (world, support, hinge, rod, bob) and three frame connections. It models a 1.2 kg point mass on a massless 0.9 m rigid rod, released at 30° from the downward vertical with zero angular velocity. The source supplies the rod vector, point-mass assumption, initial conditions, and diagram placement. The library supplies the kinematics, gravity, dynamics, and five animated shapes. No custom dynamics or visualization declarations were needed.

| Native visualization | What determines it |
| --- | --- |
| Rod | `FixedTranslation` derives length and direction from the specified frame offset. Its built-in cylinder follows the resolved frame and has width `L/20` with the default world width fraction. |
| Joint and bob | `Revolute` supplies a joint cylinder. `Body` supplies a sphere at its connected frame. Joint dimensions and default bob diameter come from the world scale. The source sets that scale from `L`; the sphere diameter is `L/9` independently of mass. |
| Arrows | The world supplies a gravity direction arrow. The model has no force or velocity arrow on the bob. The library provides force and velocity sensors for explicit composition. Spring geometry is outside this experiment. |

Run `omc run.mos` as above, then `python check_pendulum.py` with NumPy and SciPy. The independent checker uses the nonlinear pendulum equation, the finite-amplitude period and energy conservation. It compares all 602 rows, resolves 96 unique scene references per run, and verifies that the cylinder ends at the bob in all three exported coordinates. The maximum energy error over both compiled trajectories was 0.38 µJ.

| Length (m) | Measured period (s) | Maximum angular error (rad) |
| ---: | ---: | ---: |
| 0.9 | 1.936252912 | 3.81e-8 |
| 1.4 | 2.414931800 | 4.31e-8 |

The OMC editing API changed the in-memory `L` modifier with one call, `setElementModifierValue`, then the script rebuilt under a new prefix. Separately, the original 0.9 m executable accepted `-override=L=1.4` with its hash and modification time unchanged. The warm result passed the same motion and geometry checks using an unchanged copy of the baseline visual XML. The test covers this length modifier and model only. Graphical composition, other edits, and the remaining systems are pending.

To reproduce the warm check on Windows, put the OMC bin directory on PATH, change into `results`, run `./sollab-pendulum.exe -override=L=1.4 -r=sollab-pendulum-warm_res.mat`, and copy `sollab-pendulum_visual.xml` to `sollab-pendulum-warm_visual.xml`. Run `python check_pendulum.py --warm` from the experiment directory. Use the animation toolbar's folder to open either the rebuilt or warm MAT pair.

**PASS · GUI-OBSERVED for the authored baseline.** Loaded `SollabPendulum.mo` and used OMEdit's **Simulate with Animation**. Scrubbing in **Side** view moved the bob to the other side of the pivot. The default framing clipped the bob. Hiding the dock panels and zooming out showed the joint, rod, bob and gravity arrow at the paused handoff frame. A middle-button pan can center the full swing. [Local screenshot](results/sollab-pendulum-side.jpg). The longer result passed export checks and remains available for desktop replay.
