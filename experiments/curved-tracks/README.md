# Curved Tracks, Grooves, 3-D Sphere Contact & Parametric STL Prototypes

Research prototypes on branch `lab/curved-tracks-research` building directly on [`assessments/curved-tracks-2026-12-07/SOL-SURVEY.md`](../../../assessments/curved-tracks-2026-12-07/SOL-SURVEY.md).

## Contents

- [`PlanarCurveProto.mo`](PlanarCurveProto.mo): General $C^2$ planar curved-track contact port (`PlanarCurvePort`) with global bracket + safeguarded Newton closest-point projection, exact 1st and 2nd order differential-geometry `annotation(derivative)` (`curveSignedDist_der`, `curveSignedDist_der2`), global medial-axis/cusp guard (`maxConcaveKappa`), moving/rotating track virtual-work conservation, and full compatibility with `Sollab.Mechanics.UnilateralStop1D`, MSL `ElastoGap`, and MSL `Brake`.
- [`SphereSurfaceProto.mo`](SphereSurfaceProto.mo): Genuine 3-D `MultiBody` sphere-to-parametric-surface port (`SphereSurfacePort`) with 2-D coarse grid + damped 2-D Newton closest-point projection, shared spatial contact point $\mathbf{P} = \mathbf{c} - R\hat{\mathbf{n}}$ wrench application (conserving 3-D linear & angular momentum), non-adhesive compliant normal load, and isotropic 2-D tangent-plane regularized Coulomb friction. Tested on 3-D V-grooves (static, offset drop, inclined rolling), a freely tumbling 3-D elliptic paraboloid bowl, and a 3-D swept circular curved V-groove.
- [`../../tools/track_meshes.py`](../../tools/track_meshes.py): Adaptive chordal + normal-angle binary STL mesh generator for extruded planar tracks/grooves and thickened 3-D parametric surfaces, with watertight 2-manifold edge verification and analytic contact-face deviation auditing.
- [`verify.py`](verify.py): Self-cleaning (`tempfile.TemporaryDirectory()`) qualification suite with independent Python/cubic-root/`scipy.optimize` oracles and OMC `-d=visxml` physics invariance verification.

## Run

```powershell
python experiments/curved-tracks/verify.py
```

Full research report and promotion recommendations: `assessments/curved-tracks-2026-12-07/NEON-CURVED-RESEARCH.md`.
