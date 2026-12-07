# Milestone v1-C — Multi-Contact Curved-Track Networks & Live STL Visualization

Representative showcase models and self-cleaning qualification suite (`verify.py`) for Milestone v1-C on branch `lab/curved-contact-v1c`:

1. **`CurvedContactV1C.SplineRollerCoaster2D`** — Multi-feature planar curved-track network (`CubicSpline2D` 2-span $C^2$ chute + `Circle2D` catch bowl + `CircleCirclePort` ball–ball collision loop + `CompliantStop1D` + MSL `Brake`) carried by a horizontally free recoiling cart, rendered with a derivative-bounded watertight extruded STL (`TrackMeshView`) + `ArcSurfaceView` + `DiskView`.
2. **`CurvedContactV1C.SpinningParaboloidBowl3D`** — 3-D rolling sphere inside a rotating non-axisymmetric elliptic paraboloid bowl ($z = a x^2 + b y^2$, `SphereSurfacePort(Paraboloid3D)` + `CompliantStop1D` + isotropic 2-D friction), rendered with `ParaboloidView` (shipped canonical `unit_paraboloid_bowl.stl` affine-scaled live by `(\sqrt{H/a}, \sqrt{H/b}, H)` so physics and 3-D mesh reshape in exact lockstep under warm `-override` / `param_panel.py` with zero rebuild).
3. **`CurvedContactV1C.BankedCircularVGroove3D`** — Two 3-D rolling spheres crossing the periodic $u = \pm\pi$ seam and colliding inside a closed banked circular V-groove (`CircularVGroovePort3D` + `CompliantStop1D` + native MSL `LineForceWithMass`/`ElastoGap`), rendered with `CircularVGrooveView` (shipped canonical `unit_vgroove_ring.stl` affine-scaled live by `(R_c, R_c, R_c\tan\alpha)` in exact warm-`-override` lockstep).

## Running
```powershell
$env:PYTHONDONTWRITEBYTECODE='1'
& 'C:\Users\samee\Documents\sollab-viewer\assessments\m3-2026-12-02\tool-env\Scripts\python.exe' experiments\curved-contact-v1c\verify.py
```
Runs strictly inside `tempfile.TemporaryDirectory()` with redirected `TEMP`/`TMP`, leaving `0` generated build/MAT bytes on disk.
