# Findings — Exploration 02: native stick-slip friction

Executed source: [7c13a3a](https://github.com/physicsvigilante/sollab/commit/7c13a3aec0798b83d7b13939dea6a642cd79ad0b). [Successful Actions run 46459323964](https://github.com/physicsvigilante/sollab/actions/runs/46459323964), job 141990899876, [artifact 15395899525](https://github.com/physicsvigilante/sollab/actions/runs/46459323964/artifacts/15395899525). GitHub-reported ZIP SHA-256: `04b6608cb746374b26a3fc86d9f2c326e074cd9fa5a5f505a1bcff3a2238f0e3`. Full CSVs, flattened model, result.json and logs are exported; artifact retention is seven days.

All three native OMC 1.27.1 / MSL 4.1.0 simulations passed the predeclared independent analytical and energy comparisons.

| Case | Samples | Max x error (m) | Max velocity error (m/s) | Max T error (K) | Max energy residual (J) | Mode mismatches outside event neighborhoods |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| baseline | 1926 | 3.622198e-7 | 7.361164e-7 | 1.448878e-7 | 2.912269e-7 | 0 |
| fast | 1936 | 3.053128e-7 | 6.359019e-7 | 1.221252e-7 | 2.940350e-7 | 0 |
| equal | 1906 | 2.191307e-7 | 4.172403e-7 | 8.765278e-8 | 1.123513e-7 | 0 |

## Switching and heating
### baseline
- Analytical release: 3.000000 s; observed forward transitions (s): 3.000000, 7.034444, 11.06889, 15.10333.
- Observed transitions back to sticking (s): 5.034444, 9.068888, 13.10333, 17.13778.
- Analytical slip duration: 2.034444 s; subsequent stick duration: 2.000000 s. In the equal-friction control the periodic zeros of velocity are tangencies, not finite stick phases.
- Largest event timing difference: 6.290442e-7 s.
- Maximum sampled speed: 0.8090165 m/s; final displacement: 4.034444 m; final calorimeter temperature: 294.7638 K.
- Max heat discrepancy versus Fk*x: 2.041034e-12 J.

### fast
- Analytical release: 1.500000 s; observed forward transitions (s): 1.500000, 4.856194, 8.212389, 11.56858, 14.92478, 18.28097.
- Observed transitions back to sticking (s): 3.856195, 7.212389, 10.56858, 13.92478, 17.28097.
- Analytical slip duration: 2.356194 s; subsequent stick duration: 1.000000 s. In the equal-friction control the periodic zeros of velocity are tangencies, not finite stick phases.
- Largest event timing difference: 4.783453e-7 s.
- Maximum sampled speed: 1.207106 m/s; final displacement: 8.719112 m; final calorimeter temperature: 296.6376 K.
- Max heat discrepancy versus Fk*x: 3.312906e-12 J.

### equal
- Analytical release: 2.000000 s; observed forward transitions (s): 2.000000.
- Observed transitions back to sticking (s): none.
- Analytical slip duration: 3.141593 s; subsequent stick duration: 0.000000 s. In the equal-friction control the periodic zeros of velocity are tangencies, not finite stick phases.
- Largest event timing difference: not scored for the tangency control.
- Maximum sampled speed: 0.4999996 m/s; final displacement: 4.183865 m; final calorimeter temperature: 294.8235 K.
- Max heat discrepancy versus Fk*x: 3.669953e-12 J.

## Lessons

- Native SupportFriction provides true discrete stuck/forward mode changes without custom event code. The baseline and faster variant exhibit sustained sticking, whereas the equal-friction control has no observed further stuck samples after initial release. This is stronger evidence than a velocity plot alone.
- Doubling drive speed halves the later stick interval (2 to 1 s), but increases the sliding duration (2.03444 to 2.35619 s), consistent with the exact piecewise solution.
- Heat-port coupling to an MSL HeatCapacitor transfers mechanical dissipation to a thermal state. This is an ideal insulated lumped calorimeter, not a contact-temperature prediction. The mechanical energy residual and heat relation corroborate the trajectory comparison, but use native computed trajectories.
- A spring force can exceed the static threshold during sliding: the threshold is a sticking constraint, not an upper bound on all applied forces.
- The first run [46459072542](https://github.com/physicsvigilante/sollab/actions/runs/46459072542) failed at parsing because the authored component identifier `block` is a reserved word. The correction only renamed it and retriggered the experiment; the scientific criteria were unchanged.
- These tests cover constant positive drive, ideal Coulomb friction, single mass, and no reversal. They do not establish general friction correctness or multi-contact behavior. No new engine or framework added. Local Windows execution remains untested.

## Possible next questions

Velocity-dependent friction, drive reversal, coupled friction contacts, and comparing the native ideal event-based model against a smooth regularization. Choose a scientific question before introducing more infrastructure.
