# Milestone v1-C (+ v1.1 Hardening) — Multi-Contact Curved-Track Networks & Live STL Visualization

Representative showcase models and self-cleaning qualification suite (`verify.py`) updated for v1.1 hardening:

1. **`CurvedContactV1C.SplineRollerCoaster2D`** — Unique-ownership multi-feature planar curved-track network: a 2-span $C^2$ `CubicSpline2D` ski-jump ramp (`[0, 1.8]`) launching Ball 1 across a verified `0.489 s` force-free open-air gap into a physically separated `Circle2D` catch bowl where it collides with Ball 2 via `CircleCirclePort`, carried by a horizontally free recoiling cart (`gEntry = 0.0`, `blockNegativeEntry = false` strict defaults on every stop), rendered with a watertight extruded STL (`TrackMeshView`) + `ArcSurfaceView` + `DiskView`. Suite 2 also verifies a single continuous 3-span $C^2$ `CubicSpline2D` track with zero seams.
2. **`CurvedContactV1C.SpinningParaboloidBowl3D`** — 3-D rolling sphere inside a rotating non-axisymmetric elliptic paraboloid bowl ($z = a x^2 + b y^2$, `SphereSurfacePort(Paraboloid3D, useFnInput = true)` + `CompliantStop1D` + explicit `connect(stop.fn, port.fn)`), rendered with `ParaboloidView` (shipped rectangular `unit_paraboloid_rect.stl` on `[-1, 1]^2` affine-scaled live by `(\sqrt{H/a}, \sqrt{H/b}, H)` via `heightScale` so physical and visual rectangular domains coincide with zero ghost corners under warm `-override` / `param_panel.py`). Suite 3 includes the dynamic `BowlGhostContact` corner/outside-rectangle verification.
3. **`CurvedContactV1C.BankedCircularVGroove3D`** — Two 3-D rolling spheres crossing the periodic $u = \pm\pi$ seam and colliding inside a closed banked circular V-groove (`CircularVGroovePort3D(useFnInput = true)` + `CompliantStop1D` + explicit `outerFn`/`innerFn` wiring + native MSL `LineForceWithMass`/`ElastoGap`), rendered with `CircularVGrooveView` (shipped canonical `unit_vgroove_ring.stl` affine-scaled live by `(R_c, R_c, R_c\tan\alpha)` in warm-`-override` lockstep). Suite 1 also verifies `track_meshes.py` mid-facet deviation auditing (`max_surface_facet_deviation`) and strict `max_depth` `ValueError` enforcement.

## Running
```powershell
$env:PYTHONDONTWRITEBYTECODE='1'
& 'C:\Users\samee\Documents\sollab-viewer\assessments\m3-2026-12-02\tool-env\Scripts\python.exe' experiments\curved-contact-v1c\verify.py
```
Runs strictly inside `tempfile.TemporaryDirectory()` with redirected `TEMP`/`TMP`, leaving `0` generated build/MAT bytes on disk.
