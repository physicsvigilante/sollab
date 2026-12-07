within Sollab.Mechanics.Geometry;
partial package BaseCurve2D
  "Base contract for planar C^2 oriented contact curves with exact 1st and 2nd distance derivatives"
  import T = Sollab.Mechanics.Geometry.Types;

  replaceable record Spec "Base parameters common to all planar curve families"
    Real side = 1.0 "+1: free side is +90 deg from q'(u); -1: -90 deg";
    Boolean periodic = false "True when uMin and uMax close smoothly with no physical opening";
    Real regTol = 1e-12 "Minimum tangent speed |q'(u)| for regularity";
    Real condTol = 1e-6 "Minimum conditioning margin 1 - kappa*d for smooth interior branch";
    Real tieTol = 1e-9 "Shared deterministic tie tolerance for canonical nearest-foot selection [m]";
  end Spec;

  replaceable function validate "Validate geometry spec regularity, bounds, orientation, and closure"
    input Spec spec;
    output Boolean ok;
    output String message;
  end validate;

  replaceable function eval "Evaluate q(u), q'(u), q''(u) in carrier-local metres"
    input Spec spec;
    input Real u;
    output Real q[2];
    output Real dq[2];
    output Real ddq[2];
  end eval;

  replaceable function project
    "Certified closest-point query on the curve feature.
     Canonical selected foot (u, q, n, d, dist, boundary) MUST depend only on (spec, c), not on R or loadMargin;
     R and loadMargin only govern loaded-contact candidate counting and AMBIGUOUS diagnostics."
    input Spec spec;
    input Real c[2];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.CurveQueryResult res;
  end project;

  replaceable function openExtension_der2
    "Second derivative of the scalar distance extension on a physical open boundary.
     Default applies to a constant-foot endpoint tangent-plane extension (d = (c - q_end).n_end => d_ddot = n.c_ddot)."
    input Spec spec;
    input T.CurveQueryResult res;
    input Real c[2];
    input Real dc[2];
    input Real ddc[2];
    output Real ddd;
  algorithm
    ddd := res.n[1]*ddc[1] + res.n[2]*ddc[2];
  end openExtension_der2;

  function signedDist "Differentiable signed distance d = (c - q) . n of the canonical bounded nearest foot"
    input Spec spec;
    input Real c[2];
    output Real d;
  protected
    T.CurveQueryResult res;
  algorithm
    res := project(spec, c, 0.0, 0.0);
    d := res.d;
    annotation(derivative(noDerivative = spec) = signedDist_der);
  end signedDist;

  function signedDist_der "Exact first derivative d_dot = n . c_dot"
    input Spec spec;
    input Real c[2];
    input Real dc[2];
    output Real dd;
  protected
    T.CurveQueryResult res;
  algorithm
    res := project(spec, c, 0.0, 0.0);
    dd := res.n[1]*dc[1] + res.n[2]*dc[2];
    annotation(derivative(order = 2, noDerivative = spec) = signedDist_der2);
  end signedDist_der;

  function signedDist_der2
    "Exact second derivative: interior/seam branch uses n.c_ddot - (kappa/(1 - kappa*d))*(t.c_dot)^2;
     open boundary dispatches to openExtension_der2. Never falls through on failed interior conditioning."
    input Spec spec;
    input Real c[2];
    input Real dc[2];
    input Real ddc[2];
    output Real ddd;
  protected
    T.CurveQueryResult res;
    Real vt;
  algorithm
    res := project(spec, c, 0.0, 0.0);
    if res.boundary == T.Boundary.INTERIOR or res.boundary == T.Boundary.SEAM then
      assert(res.condMargin > spec.condTol,
        "BaseCurve2D.signedDist_der2: interior/seam conditioning margin 1 - kappa*d <= condTol (focal singularity)");
      vt := res.t[1]*dc[1] + res.t[2]*dc[2];
      ddd := res.n[1]*ddc[1] + res.n[2]*ddc[2] - (res.kappa/res.condMargin)*vt*vt;
    else
      ddd := openExtension_der2(spec, res, c, dc, ddc);
    end if;
  end signedDist_der2;

end BaseCurve2D;
