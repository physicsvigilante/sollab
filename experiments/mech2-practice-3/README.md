# Component-composed transition investigations

| Case | Native investigation and independent check |
| --- | --- |
| `ridge` | A sliding rectangle catches on a ridge and rocks about its lower corner. Check the angular-momentum jump, energy loss, support load and the rising rear corner. |
| `opposed` | Two synchronized incoming bodies (each with intrinsic inertia 0.02 kg·m²) attach to a free bar. Check the full composite inertia Σ[I_i + m_i‖r_i−r_CM‖²] against an independent rigid-assembly couple probe, reject omitted intrinsic attachment inertias, and verify momentum, material points and subsequent free motion. |
| `cascade` | Four successive point captures increase the moving aggregate's mass. Check each event time, jump loss and the final coast. |
| `slack` | A fixed-pivot tether slackens, enters projectile flight and captures at outward full extension. Check flight clearance, the tensile impulse and the successor tension. |
| `rough` | A bead leaves a rough circular arc tangentially and stops on a rough horizontal track. Check load-dependent friction, heat and dwell after lock. |
| `sprung` | A rod begins to rotate after a holding tie is cut. Check the new support reaction and spring load against the radial spring and pivot balances. |
| `driven` | A force ramp moves the pressure center to the footprint edge and continues through a corner-pivot restart. A lower-traction run reaches slip first. Check the force clock, support margins and work. |

From the repository root, use Python with OMPython, NumPy and SciPy and the pinned toolchain in the [native quickstart](../../docs/milestone3/QUICKSTART.md).

```powershell
python -B experiments/mech2-practice-3/verify.py
python -B experiments/mech2-practice-3/verify.py slack rough --out <scratch-directory>
```

OpenModelica builds each phase, and the verifier maps terminal native states to successor starts. The rectangular pivot fixtures assume an ideal corner that supplies the verified support wrench. The simultaneous capture prescribes permanent attachment at both material points. The cascade treats each body as a point along the track. The tether model assumes a fixed support and one specified capture. The sprung-rod simulation begins at the cut state. Terminations bound the verified regimes.

The checked-in audit lists cover guards, diagnostics and the declared friction input. The planar force in `driven` is outside the ledger whitelist. Its force and work are checked independently, and the verifier requires the ledger's unsupported-class diagnostic.
