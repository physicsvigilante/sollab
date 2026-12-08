"""Generate the deterministic watertight spline STL used by CurvedContactV1C.SplineRollerCoaster2D."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
import track_meshes as tm  # noqa: E402

U_KNOTS = (0.0, 0.9, 1.8)
BX = (
    (0.0, 0.3, 0.6, 0.9),
    (0.9, 1.2, 1.5, 1.8),
)
BY = (
    (1.25, 0.72, 0.45, 0.36),
    (0.36, 0.27, 0.36, 0.48),
)


def build_spline_track_stl(out_path: Path | None = None) -> tuple[Path, dict, float]:
    target = out_path or (HERE / "CurvedContactV1C" / "meshes" / "spline_s_track.stl")

    def eval_fn(u: float):
        return tm.eval_cubic_spline_2d(U_KNOTS, BX, BY, u)

    tris, us = tm.extrude_planar_curve(
        eval_fn,
        U_KNOTS[0],
        U_KNOTS[-1],
        knots=U_KNOTS,
        side=1.0,
        periodic=False,
        thickness=0.05,
        depth=0.36,
        max_chord_err=1e-4,
        max_angle_deg=1.5,
    )
    audit = tm.verify_watertight(tris)
    dev = tm.max_planar_contact_deviation(eval_fn, us)
    assert audit["watertight"], f"Spline STL failed watertight audit: {audit}"
    assert dev <= 1e-4, f"Spline STL exceeded 1e-4 m chord bound: {dev}"
    tm.write_stl(target, tris, header="CurvedContactV1C SplineRollerCoaster2D C2 spline track")
    return target, audit, dev


if __name__ == "__main__":
    p, audit, dev = build_spline_track_stl()
    print(
        f"Wrote {p.relative_to(REPO)} ({p.stat().st_size / 1e3:.1f} kB): "
        f"tris={audit['n_tris']}, unmatched={audit['unmatched_half_edges']}, "
        f"vol={audit['signed_volume']:.4f}, max_dev={dev:.2e} m"
    )
