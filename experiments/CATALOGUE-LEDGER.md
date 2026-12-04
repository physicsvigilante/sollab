# Catalogue-driven composability ledger

Running record of unfamiliar-problem trials (generic descriptions; the source mapping is private). Update one row per trial.

| Trial | System | New Modelica | Reused | Compile / init failures | Genuinely new capability | Verification | Boundary found |
|---|---|---|---|---|---|---|---|
| 1 `catalogue-spool` | stepped spool on free incline plank, wound line, Coulomb friction | 1 model, ~100 lines | PlanarMechanics joints, §3 incline frame, §11 winding gear, `SupportFriction` on moving support, visualizers | 1 compile error (`Revolute.a` does not exist), no init failure | none (recipe written: cookbook §11) | SymPy oracle (11 checks), mech_sb exact instant, live browser run | rolling reversal `m r = M(Ro-r)` vs slipping reversal `tan th = mu_k m/M`; `mu_min` |
| 2 `catalogue-liftoff` | spring–pulley block lift-off | 1 model, 83 lines | `SpringRedirectedRope`, §2 radial spring, `PlanarRope`, normal-force idiom, visualizers | none | none | SymPy + SciPy ODE oracle (10 checks), mech_sb exact instant at 5 positions | `k L > m_A g`; `m_B > k dL*^2/(2 g x*)` |
| 3 `catalogue-capture` | projectile captured by a pendulum hanging from a free trolley (flight, then swing) | 2 models | PlanarMechanics `Body`/`Prismatic`/`Revolute`, cookbook §14 capture pattern | not recorded | none | SciPy Lagrange oracle and closed forms (17 checks) | rigid-link maximum beyond 90 deg while a thread goes slack first |
| 4 `catalogue-sandcart` | cart collecting and leaking sand (variable mass, 1-D) | 1 model | `Sollab.Mechanics.OpenMass1D`, MSL `Sources.Force` | not recorded | none | closed forms and SciPy ODE (13 checks), momentum and energy audits | half of the held-speed agent power is dissipated in mixing; a passive leak needs no extra force |

Cumulative candidates to cut LLM effort (≥3 uses reached): shared `verify_kit.py`; mech_sb snapshot builder helper; scripted browser test; plot template.
