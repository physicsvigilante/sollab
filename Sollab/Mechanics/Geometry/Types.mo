within Sollab.Mechanics.Geometry;
package Types "Shared status codes, boundary classifications, and contact-feature query results"

  type Status = enumeration(
    QUALIFIED "Unique well-conditioned contact foot satisfying the requested contract",
    OFF_SPAN "Nearest foot lies on a certified physical opening (not interior/seam); no loaded interior ambiguity",
    AMBIGUOUS "Multiple distinct admissible minima compete within the load threshold (or tie tolerance when R=0)",
    DEGENERATE "Invalid specification, singular chart (cusp/zero area), or non-positive-definite distance Hessian",
    UNRESOLVED "Root isolation or near-pole separation could not be certified within the numerical budget"
  ) "Qualification status of a geometry query";

  type Boundary = enumeration(
    INTERIOR "Strictly inside the smooth parametric chart",
    EDGE "Constrained on a 1-D boundary edge of a surface patch",
    VERTEX "Constrained on a 0-D corner/endpoint vertex",
    SEAM "On a periodic chart seam with merged unique physical foot",
    OPEN "On a physical open boundary outside the load-bearing interior"
  ) "Topological classification of the selected foot";

  // Note: Fields intentionally omit '= default' binding equations so CurveQueryResult / SurfaceQueryResult
  // can be declared as continuous/discrete variables in Modelica models and bound via `qr = Geom.project(...)`.
  record CurveQueryResult "Certified closest-point query result for a planar oriented curve feature"
    Real u "Selected canonical parameter in [uMin, uMax]";
    Real q[2] "Foot point q(u) in carrier-local metres";
    Real n[2] "Outward unit normal into free space";
    Real t[2] "Unit tangent in direction of increasing u";
    Real dist "Euclidean distance ||c - q|| (used for pruning, ties, and load-threshold checks)";
    Real d "Signed face coordinate (c - q) . n (used for contact gap g = d - R)";
    Real kappa "Signed curvature (+ when concave toward free side)";
    Real tanResidual "Physical tangential stationarity residual |(c - q) . t| [m]";
    Real condMargin "Conditioning margin 1 - kappa*d on interior/seam (<= 0 at or beyond focal point)";
    Integer candidateCount "Number of distinct admissible interior/seam minima reaching load threshold (or tie set when R=0)";
    Real secondDist "Euclidean distance of closest competing distinct admissible minimum (1e30 if none)";
    Boundary boundary "Boundary class of the canonical foot";
    Status status "Qualification outcome";
  end CurveQueryResult;

  record SurfaceQueryResult "Certified closest-point query result for a spatial oriented surface feature"
    Real u "Selected canonical u parameter in [uMin, uMax]";
    Real v "Selected canonical v parameter in [vMin, vMax]";
    Real q[3] "Foot point S(u, v) in carrier-local metres";
    Real n[3] "Outward unit normal into free space";
    Real dist "Euclidean distance ||c - q|| (used for pruning, ties, and load-threshold checks)";
    Real d "Signed face coordinate (c - q) . n (used for contact gap g = d - R)";
    Real tanResidual "Physical tangential stationarity residual ||J G^{-1} J^T (c - q)|| [m]";
    Real condMargin "Minimum generalized eigenvalue of G^{-1}(G - d*B) = min(1 - d*kappa1, 1 - d*kappa2)";
    Integer candidateCount "Number of distinct admissible interior/seam minima reaching load threshold (or tie set when R=0)";
    Real secondDist "Euclidean distance of closest competing distinct admissible minimum (1e30 if none)";
    Boundary boundary "Boundary class of the canonical foot";
    Status status "Qualification outcome";
  end SurfaceQueryResult;

  function defaultCurveResult "Create a fully initialized degenerate CurveQueryResult (safe for early returns)"
    output CurveQueryResult res;
  algorithm
    res := CurveQueryResult(
      u = 0.0, q = {0.0, 0.0}, n = {0.0, 1.0}, t = {1.0, 0.0},
      dist = 0.0, d = 0.0, kappa = 0.0, tanResidual = 0.0, condMargin = 0.0,
      candidateCount = 0, secondDist = 1e30,
      boundary = Boundary.OPEN, status = Status.DEGENERATE);
  end defaultCurveResult;

  function defaultSurfaceResult "Create a fully initialized degenerate SurfaceQueryResult (safe for early returns)"
    output SurfaceQueryResult res;
  algorithm
    res := SurfaceQueryResult(
      u = 0.0, v = 0.0, q = {0.0, 0.0, 0.0}, n = {0.0, 0.0, 1.0},
      dist = 0.0, d = 0.0, tanResidual = 0.0, condMargin = 0.0,
      candidateCount = 0, secondDist = 1e30,
      boundary = Boundary.OPEN, status = Status.DEGENERATE);
  end defaultSurfaceResult;

end Types;
