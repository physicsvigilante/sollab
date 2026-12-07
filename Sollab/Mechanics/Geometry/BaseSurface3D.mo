within Sollab.Mechanics.Geometry;
partial package BaseSurface3D
  "Base contract for spatial C^2 oriented contact surfaces with exact 1st and 2nd Weingarten distance derivatives"
  import T = Sollab.Mechanics.Geometry.Types;

  replaceable record Spec "Base parameters common to all spatial surface families"
    Real side = 1.0 "+1: free normal aligns with +(Su x Sv); -1: -(Su x Sv)";
    Boolean periodicU = false "True when u closes smoothly onto uMin with no physical opening";
    Boolean periodicV = false "True when v closes smoothly onto vMin with no physical opening";
    Real regTol = 1e-12 "Minimum surface area element |Su x Sv| for regularity";
    Real condTol = 1e-6 "Minimum generalized Hessian eigenvalue min(1 - d*kappa1, 1 - d*kappa2)";
    Real tieTol = 1e-9 "Shared deterministic tie tolerance for canonical nearest-foot selection [m]";
  end Spec;

  replaceable function validate "Validate surface spec regularity, bounds, orientation, and periodicity"
    input Spec spec;
    output Boolean ok;
    output String message;
  end validate;

  replaceable function eval "Evaluate S(u,v) and 1st/2nd partials in carrier-local metres"
    input Spec spec;
    input Real u;
    input Real v;
    output Real S[3];
    output Real Su[3];
    output Real Sv[3];
    output Real Suu[3];
    output Real Suv[3];
    output Real Svv[3];
  end eval;

  replaceable function project
    "Certified closest-point query on the spatial surface feature.
     Canonical selected foot (u, v, q, n, d, dist, boundary) MUST depend only on (spec, c), not on R or loadMargin;
     R and loadMargin only govern loaded-contact candidate counting and AMBIGUOUS diagnostics."
    input Spec spec;
    input Real c[3];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.SurfaceQueryResult res;
  end project;

  replaceable function openExtension_der
    "First derivative of the scalar distance extension on a physical open/edge/vertex boundary.
     Default applies when n is constant or (c - q).n_dot == 0 (e.g. Plane3D, CircularArcFlank3D, fixed corners).
     Curved surface families with a moving-normal non-orthogonal edge (e.g. Paraboloid3D) MUST redeclare this."
    input Spec spec;
    input T.SurfaceQueryResult res;
    input Real c[3];
    input Real dc[3];
    output Real dd;
  algorithm
    dd := res.n*dc;
  end openExtension_der;

  replaceable function openExtension_der2
    "Second derivative of the scalar distance extension on a physical open/edge/vertex boundary.
     Default applies to a constant-normal extension (d = (c - q).n with n constant => d_ddot = n.c_ddot).
     Families with a moving-normal clamped edge (e.g. CircularArcFlank3D v-lip, Paraboloid3D edge) MUST redeclare this."
    input Spec spec;
    input T.SurfaceQueryResult res;
    input Real c[3];
    input Real dc[3];
    input Real ddc[3];
    output Real ddd;
  algorithm
    ddd := res.n*ddc;
  end openExtension_der2;

  function metricDiagnostics
    "Compute unit normal, physical tangential residual ||J G^{-1} J^T r||, and reparameterization-invariant
     conditioning margin min(1 - d*kappa1, 1 - d*kappa2) from surface partials."
    input Real side;
    input Real r[3] "c - S";
    input Real Su[3];
    input Real Sv[3];
    input Real Suu[3];
    input Real Suv[3];
    input Real Svv[3];
    input Real regTol;
    output Boolean regular;
    output Real n[3];
    output Real d;
    output Real tanResidual;
    output Real condMargin;
  protected
    Real cr[3], nrm, g11, g12, g22, detG, b11, b12, b22;
    Real rTan[3], trS, detS, disc, k1, k2;
  algorithm
    cr := cross(Su, Sv);
    nrm := sqrt(cr*cr);
    g11 := Su*Su;
    g12 := Su*Sv;
    g22 := Sv*Sv;
    // Lagrange identity det(G) = ||Su x Sv||^2 avoids catastrophic cancellation on nearly-collinear skew bases
    detG := cr*cr;
    if nrm <= regTol or detG <= regTol*regTol then
      regular := false;
      n := {0.0, 0.0, 1.0};
      d := 0.0;
      tanResidual := 0.0;
      condMargin := 0.0;
      return;
    end if;
    regular := true;
    n := side*cr/nrm;
    d := r*n;
    // Exact cancellation-free tangential projection ||r - (r.n)*n|| == ||J G^{-1} J^T r||
    rTan := r - d*n;
    tanResidual := sqrt(rTan*rTan);

    b11 := n*Suu;
    b12 := n*Suv;
    b22 := n*Svv;
    trS := (g22*b11 - 2.0*g12*b12 + g11*b22)/detG;
    detS := (b11*b22 - b12*b12)/detG;
    disc := max(0.0, trS*trS - 4.0*detS);
    k1 := 0.5*(trS + sqrt(disc));
    k2 := 0.5*(trS - sqrt(disc));
    condMargin := min(1.0 - d*k1, 1.0 - d*k2);
  end metricDiagnostics;

  function signedDist "Differentiable signed distance d = (c - q) . n of the canonical bounded nearest foot"
    input Spec spec;
    input Real c[3];
    output Real d;
  protected
    T.SurfaceQueryResult res;
  algorithm
    res := project(spec, c, 0.0, 0.0);
    d := res.d;
    annotation(derivative(noDerivative = spec) = signedDist_der);
  end signedDist;

  function signedDist_der "Exact first derivative: n.c_dot on interior/seam; dispatches to openExtension_der on open boundaries"
    input Spec spec;
    input Real c[3];
    input Real dc[3];
    output Real dd;
  protected
    T.SurfaceQueryResult res;
  algorithm
    res := project(spec, c, 0.0, 0.0);
    if res.boundary == T.Boundary.INTERIOR or res.boundary == T.Boundary.SEAM then
      dd := res.n*dc;
    else
      dd := openExtension_der(spec, res, c, dc);
    end if;
    annotation(derivative(order = 2, noDerivative = spec) = signedDist_der2);
  end signedDist_der;

  function signedDist_der2
    "Exact second derivative via the Weingarten shape operator on interior/seam branches:
     A = G - d*B, A*xidot = J^T*c_dot, n_dot = -J*G^{-1}*B*xidot, d_ddot = n.c_ddot + n_dot.c_dot.
     Dispatches to openExtension_der2 on physical boundaries; never falls through on failed interior conditioning."
    input Spec spec;
    input Real c[3];
    input Real dc[3];
    input Real ddc[3];
    output Real ddd;
  protected
    T.SurfaceQueryResult res;
    Real S[3], Su[3], Sv[3], Suu[3], Suv[3], Svv[3];
    Real g11, g12, g22, b11, b12, b22, a11, a12, a22, detA, detG;
    Real rhs1, rhs2, udot, vdot, s1, s2, w1, w2, ndot[3];
  algorithm
    res := project(spec, c, 0.0, 0.0);
    if res.boundary == T.Boundary.INTERIOR or res.boundary == T.Boundary.SEAM then
      assert(res.condMargin > spec.condTol,
        "BaseSurface3D.signedDist_der2: interior/seam conditioning margin <= condTol (focal/saddle singularity)");
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, res.u, res.v);
      g11 := Su*Su; g12 := Su*Sv; g22 := Sv*Sv;
      b11 := res.n*Suu; b12 := res.n*Suv; b22 := res.n*Svv;
      a11 := g11 - res.d*b11;
      a12 := g12 - res.d*b12;
      a22 := g22 - res.d*b22;
      detA := a11*a22 - a12*a12;
      detG := g11*g22 - g12*g12;
      assert(abs(detA) > 1e-18*detG and detG > spec.regTol*spec.regTol,
        "BaseSurface3D.signedDist_der2: singular Weingarten matrix A = G - d*B");
      rhs1 := Su*dc;
      rhs2 := Sv*dc;
      udot := (a22*rhs1 - a12*rhs2)/detA;
      vdot := (-a12*rhs1 + a11*rhs2)/detA;
      s1 := b11*udot + b12*vdot;
      s2 := b12*udot + b22*vdot;
      w1 := (g22*s1 - g12*s2)/detG;
      w2 := (-g12*s1 + g11*s2)/detG;
      ndot := -(w1*Su + w2*Sv);
      ddd := res.n*ddc + ndot*dc;
    else
      ddd := openExtension_der2(spec, res, c, dc, ddc);
    end if;
  end signedDist_der2;

end BaseSurface3D;
