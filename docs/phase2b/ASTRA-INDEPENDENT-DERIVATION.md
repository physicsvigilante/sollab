# Phase 2B independent derivation and oracle

Frozen specification 1f8a42207e42d5c0fe24b33948148fc3f37313d2. SI throughout, radians for angles. All analytical results below are **derived** unless labelled otherwise. The numerical tables at the end are part of this report. The companion script oracles.py regenerates the tables with Python, NumPy and SciPy.

## Interpretations for reconciliation

* I interpret “stuck if” as **stick whenever statically feasible**, including equality at the static limit, with 0 ≤ μk ≤ μs. This matters. A bare set-valued velocity–force graph with a static-to-kinetic drop need not select a unique trajectory starting from rest. An initially stuck body with load between the two thresholds can sometimes also depart under the kinetic law if spontaneous slip is permitted. The unilateral branch counts below use the stated stick preference.
* “Reachable” for CS1c has two mathematically different readings. A positive-load sliding contact branch can already be nonunique at initialization. I give such an explicit initialization below. **There is no first entry from an initially unique, strictly supported, taut solution** in the specified geometry with μk ≤ 2. A test requiring an initially unique trajectory and a later positive-load refusal would therefore test an impossible event. If algebraic consistency alone is sufficient, refuse the supplied example at time zero. No post-refusal state exists.
* Gravitational energy datum is world y=0 for every mass. The CS2 plank centre of mass is taken at half thickness. A different constant datum shifts Ug and EplusQ. Friction is signed on the block or cylinder. Event rows give the outgoing mode at internal events and the limiting contact solution at refusals. Initial and terminal events have checkpoints only on the physical side.

## CS1a — constant-normal-load oscillator

Project Newton's law along the incline and along the descending rope. Write v=ds/dt, a=dv/dt. The hanging height is y=C_y−1−(s−0.85), so its upward acceleration is −a. Then T=M(g−a), N=mg cosθ, and ma=T−mg sinθ−k(s−1)+f. In particular define F=(M−m sinθ)g=9.81 N. At each stop the applied tangential load at rest is B=F−k(s−1). Stick if |B|≤μs N, with f=−B and a=0. Otherwise start in direction j=sign B with f=−jμkN. From each turning position p the solution is

    e = 1+(F−jμkN)/k,  w = sqrt(k/(m+M))
    s = e+(p−e)cos(wτ),  v = −w(p−e)sin(wτ),  a = −w²(s−e).

The next stop is p'=2e−p after π/w. Starting at 0.85 m at rest the successive stopping positions are 1.555542907889, 1.019914184223, 1.385628723666, 1.189828368445 and 1.215714539444 m at multiples 1 through 5 of 0.993458826580 s. Slip signs are +,−,+,−,+. The six successive static-test loads (including initialization), in N, are +15.810000, −12.411716, +9.013433, −5.615149, +2.216865 and +1.181418. At the fifth stop B≈1.1814 N is inside the 2.0390 N static bound and the block stays there. T follows the cosine acceleration above on each open interval and becomes Mg on sticking. The accelerations and tension generally jump at reversals. N=16.9914184223 N. The maximum |a| on a slip interval is its initial amplitude w²|p−e|, at most 3.528 m/s², hence T stays positive.

K=(m+M)v²/2, Ug=g[m(s sinθ+h cosθ)+My], Us=k(s−1)²/2. Mechanical power loss is −fv so the heat increment on each slip arc is μkN|s−p|. It vanishes during stick. The rope length is (2.5−s)+0.05(π/2+θ)+(C_y−y). **Numerically verified** by integrating Newton's law and heat production on each slip interval and sampling against the explicit solution. Maximum absolute discrepancy over sampled s,v,Q was 2.7e−15.

## CS1b — geometry, reactions and unilateral solvability

Set d=H−h, r=rp, tangent u=(c,b)=(cosβ,sinβ) and left normal n=(−b,c). Upper tangent point is C+rn=P+ℓu. Hence ℓ=sqrt(x²+d²−r²), β=atan2(d,−x)+atan2(r,ℓ). The clockwise arc to the rightmost point subtends π/2+β. Put S=ℓ+r(π/2+β). Constant rope length S+H−y gives y=y0+S−S0. Differentiating C+rn=P+ℓu and projecting on n and u gives β'=b/ℓ, ℓ'=−c−rβ' (primes denote x derivatives). Thus S'=−c and S''=b²/ℓ. With v=dx/dt and a=dv/dt,

    vy = −cv,   ay = −ca+q,   q = b²v²/ℓ.

**Numerically verified** by central differencing S(x+vt+at²/2) at t=0 with h_step=0.0002 s. At three distinct positions, the largest absolute velocity and acceleration discrepancies were 6.4e−8 m/s and 1.6e−7 m/s². This check uses the straight length and changing circular arc.

For contact, ma=cT+f, 0=bT−mg+N, T=M(g+q−ca). During sliding j=sign v, f=−jμkN. Eliminate N and T to get

    D = m+Mc(c+jμk b)
    a = [M(c+jμk b)(g+q)−jμk mg]/D
    F = g(m+Mc²)−Mb(g+q)
    N = mF/D,   T = M(g+q−ca).

Stuck requires v=a=q=0, T=Mg, N0=g(m−Mb), f0=−Mgc. Accept stick only for N0>0, |f0|≤μs N0. K=(mv²+M c²v²)/2, Ug=g(mh+My), dQ/dt=−fv. Inserting the two Newton equations gives d(K+Ug)/dt=fv. Elastic energy is zero.

### Deriving the normal complementarity law

At a closed contact with zero normal speed, let w be the block's upward **acceleration**. The tangent and normal projections now give ma=cT−jμkN, mw=bT−mg+N. For a general moving endpoint the hanging acceleration is minus its acceleration projected on u plus the square of its transverse speed divided by ℓ (differentiate the span tangent geometry in time). At zero normal speed this is −ca−bw+q. Substitute into T=M(g+ay), then into the normal equation. The result is

    w = −F/(m+M) + D N/[m(m+M)],    0 ≤ w ⟂ N ≥ 0.

For N=0 the free solution has T_free=mM[g(1+b)+q]/(m+M)>0. Thus the second branch is physically taut when it exists. Full acceleration-level classification for **either** imposed slip direction follows by intersecting this affine line with the two nonnegative axes.

|D|F>0|F=0|F<0|
|---|---|---|---|
|positive|unique compressed contact|unique grazing N=w=0|unique separation|
|zero|inconsistent|continuum, w=0 and arbitrary N≥0|unique separation|
|negative|inconsistent|unique grazing N=w=0|two solutions, positive-load contact and separation|

Impose T>0 in addition on a proposed contact solution. The continuum at D=F=0 includes strictly positive tension for sufficiently small N by continuity. For positive-load sliding the exact extra guard is **D>0 in the active direction**, along with T>0,N>0. There is no reason to demand positivity for the unused direction. D is in kg. For D>0 a bilateral solve gives zero or negative N at grazing or separation, caught by a strict guard. For D<0,F>0 it gives a negative reaction in an inconsistent problem. For D<0,F<0 a positive bilateral reaction can pass both force guards and hide the other solution. With D=0 there is either no constrained solution or a singular family, so a post-solve force guard alone cannot diagnose it reliably. For D<0,F=0 the reaction guard rejects grazing. A negative tensile reaction on any branch is independently inadmissible.

### Rest, onset and reversal

At rest evaluate the static test first. If it passes strictly supported, F=g(m−Mb+Mc²)>0, so free flight cannot coexist. With T>0, N≥0, departure against c is impossible: when j opposes c, cT and −jμkN both oppose j, so ja cannot be positive. When stick fails, only j=sign c can depart (c≠0). Its D=m+M|c|(|c|+μk b)>0. For F>0 its N is positive and ja has numerator Mg|c|−μk N0, positive if the static test failed (also when N0≤0). Thus there is precisely one supported onset, subject to T>0. For F=0 the kinetic and free solutions meet at zero reaction; F<0 gives separation alone. At c=0 the rope has no horizontal drive, so at rest only stuck or vertical release/grazing is possible according to N0. Repeat these tests at a stop, without carrying the sign of incoming velocity into the new kinetic branch. Static-limit equality stays stuck under the adopted selection rule.

### B1 and B2 event integration

**Numerically verified** with DOP853, relative tolerance 3e−14, absolute 2e−15, maximum step 0.012 s, root location on N=0 or incoming v=0; no extrapolation past refusal. B1 cannot stick initially and moves forward until lift-off at **0.553321586184 s**, x=−0.522820427095, v=2.68482298107. B2 starts in backward slip, stops at **0.215796527049 s**, x=−0.760838169884. The static friction demand is 7.6328863 N versus available 0.8428011 N. It immediately reverses forward and reaches N=0 at **0.596051753540 s**, x=−0.431569057120, v=1.84760392924. Repeating with maximum step 0.004 s changed all three event times by less than 7e−16 s. No rope slack. The event rows include accelerations, reactions and energy. At the B2 reversal the incoming limits are a=6.86601939941, T=4.46774256573, N=5.04147533412 and f=+2.01659013365.

## CS1c — existence versus first entry

An explicit ill-posed initial datum has M=1, m=0.2, μk=μs=2, c=0.7, x=−0.6091218365521842 and v=−0.1. Use the usual initial hanging height and the constraint velocity. D=−0.309799979996 kg, F=−0.241287442247 N, constrained N=0.155769824291 N and T=2.52922814222 N. Free acceleration w=+0.201072868539 m/s² also solves the unilateral problem. This is an **initialization refusal** only, not a later loss of uniqueness.

Proof of non-entry from the unique supported regime:

1. Every positive-load unique sliding segment starts at D>0, F>0; any ordinary release from rest starts in the direction of the pull, also with D>0. A stop has the separate unique stick/departure decision just derived. An initial nonzero velocity may of course point against the pull.
2. For D to vanish it is necessary that jc<0. At D=0 substitute m+Mc²=Mμk|c|b into F, giving F=Mb[g(μk|c|−1)−q]. If c≤0, then for all x<0 the geometry bounds |c| on that portion by r/d=1/11 (β increases up to its x=0 value). Thus F<0 there for μk≤2, precluding a first D=0 with limiting F≥0.
3. The remaining possibility has c>0, v<0. Throughout such a supported part, ma=cT+μkN>0. The block moves left and slows. β decreases, b decreases, c increases, ℓ increases (ℓ'=x/ℓ), and q=b²v²/ℓ decreases. Hence F=g(m+Mc²)−Mb(g+q) strictly **increases in time**. It starts positive upon entering this sector from a uniquely supported state, including passage through c=0. It cannot approach zero.
4. Positive tension and b>0 bound N≤mg on the supported branch. From mF=DN, a first D→0 would force F→0, contradicting step 3. This also rules out a simultaneous singular stop. A lift-off or slack limit is already a refusal. These arguments use the actual finite pulley geometry and do not assume c>0 everywhere.

An exact singular boundary test has M=1, m=0.6, μs=μk=2, c=0.6, b=0.8, ℓ=0.725, x=−0.475 and v=−sqrt(0.2gℓ/b²)≈−1.49083135364. Here D=F=0. Every 0<N<mg gives T=(mg−N)/b>0 and w=0. At fixed geometry and direction a slightly smaller speed gives F>0 (inconsistency); a slightly larger speed gives F<0 (separation only). This is a boundary probe, not a continuation across refusal.

No positive-time CS1c transition or four-sided time history exists under the initially unique reading. Use D≤0 on a candidate sliding branch as the structural refusal test, including before dividing by D at initialization. At rest use the static/onset logic and the active outgoing branch. If diagnostics need the distinction between inconsistency and branch multiplicity, use F as well.

## MSL semantics (source-inspected)

Read Mechanics/Translational/Components/Brake.mo, SupportFriction.mo and Interfaces/PartialFriction.mo in the specified MSL 4.1.0 maintenance installation. Brake ties its two flanges to the same displacement relative to its support. Its internal positive forward friction is a resisting flange effort; the friction on the moving body has the opposite sign. Brake computes fn=fn_max·f_normalized directly; the documented normalized range is 0..1 and the equation does not clip. With cgeo=1 and constant mu_pos=[0,μk], slide magnitude is μk fn, static limit is peak times the zero-speed sliding magnitude, so peak=μs/μk for the nominal cases. Choose a positive reference fn_max and feed N/fn_max. fn≤0 makes Brake free with zero resisting effort; this does not model normal separation or issue a refusal. SupportFriction uses a speed-to-force table f_pos in newtons, with peak multiplying its zero-speed value; free=false. It can represent fixed N in CS1a. It has no measured-normal-force input.

PartialFriction uses pre(mode), direction-specific start flags, and a path parameter sa. Locked sets the relative acceleration to zero and the friction effort is the constraint reaction. From pre(Stuck), strict exceedance of the peak threshold starts motion, with event iteration retaining the start flag above the kinetic threshold. Sliding uses the signed speed table. Velocity sign updates the mode at a stop, and v_small participates in the opposite-pre-mode start tests; it is not a blanket band that forces stick for all small speeds. The state machine selects a tangential mode for the constrained model. It does not solve normal complementarity or certify its uniqueness. A positive fn can sustain the spurious unqualified branch in the example above. Source inspection alone does not establish how a particular DAE solver initializes a singular loop.

## CS2 — slip to rolling, edge and integral balances

The material point directly below the axle has velocity v_c+Rω by the cross product ωe_z×(−Re_y). Thus u=v_c+Rω−v_p, initially +1. Let f act on the cylinder. The hanging height is y_h=−0.9−(x_c+0.6), T=m_h(g−a_c), and N=m_cg. The horizontal balances and moment about the axle give

    a_p=−f/M_p,   a_c=(m_h g+f)/(m_c+m_h),   α=Rf/J
    du/dt = A+Bf,   A=m_h g/(m_c+m_h),
    B=1/(m_c+m_h)+R²/J+1/M_p.

Thus A=3.27 and B=5/3. Slip f=−4.905 N gives du/dt=−4.905 and t_roll=1/4.905=0.203873598369 s. At that time (x_p,v_p,x_c,v_c,ω)=(−0.169894665308,−2/3,−0.566021066938,1/3,−10). Rolling requires f=−A/B=−1.962 N, inside ±5.886 N throughout. No later re-slip. T changes from 8.175 to 7.194 N. In each phase positions are initial position plus initial velocity times elapsed time plus half the constant acceleration times elapsed time squared. In rolling set s=s_roll+(v_c−v_p)_roll τ+(a_c−a_p)τ²/2. The positive root for s=1 gives **t_edge=0.991473049536 s**, s increasing. C1 ends before the edge. At C2 refusal (x_p,v_p,x_c,v_c,ω)=(−0.492118649264,−0.151576625604,0.507881350736,2.39369349759,−25.4527012319).

K=[M_p v_p²+(m_c+m_h)v_c²+Jω²]/2, Ug=g[M_p t_p/2+m_c(t_p+R)+m_h y_h]. The heat rate is −fu, hence Q=μkN(t+½(du/dt)t²) before roll and Q=0.5 J thereafter. The conserved sum is −3.65025 J. P_x=M_p v_p+m_c v_c, dP_x/dt=T because cylinder–plank friction cancels in the sum. The rope impulse equals T_slip min(t,t_roll)+T_roll max(0,t−t_roll), and P_x−I_rope=−3 kg m/s. **Numerically verified** by integrating linear and angular rates, heat and impulse independently of their polynomial time solutions. Largest sampled absolute discrepancy was below 2e−14. A separate integration located u=0 and then s=1 without prescribing either event time; both agreed with the closed forms within 1e−12 s.

## Scope of confidence

The mathematical branch counts are instantaneous acceleration-level counts for closed contact with zero normal velocity. The stick-preference convention and the intended meaning of “consistent initial state” require coordinator reconciliation. No assertion is made about post-refusal dynamics. Event decimal places come from double precision, and exact-event force comparisons must use matching one-sided limits. Native Modelica mode selection, warning counts and refusal timing have not been tested by this investigation.

## Pre-registered numerical checkpoints

The following tables are frozen before implementation comparison. Initial and final times are included; flanking samples are 10 microseconds from each internal event. EplusQ denotes K+Ug+Us+Q with Us=0 where absent. Numerical roundoff at a zero is displayed as computed. The specification's comparison tolerances apply.



### CS1a

| t | mode | s | v | a | T | N | f | spring | yM | vyM | K | Ug | Us | Q | EplusQ | L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | forward | 0.85 | 0 | 3.52771453944 | 12.5645709211 | 16.9914184223 | -1.69914184223 | 6 | 0.293301270189 | -0 | 0 | 15.7922127633 | 0.45 | 0 | 16.2422127633 | 2.75471975512 |
| 1e-05 | forward | 0.850000000176 | 3.52771453886e-05 | 3.52771453768 | 12.5645709246 | 16.9914184223 | -1.69914184223 | 5.99999999294 | 0.293301270013 | -3.52771453886e-05 | 2.48895397353e-09 | 15.7922127616 | 0.449999998942 | 2.99704295776e-10 | 16.2422127633 | 2.75471975512 |
| 0.05 | forward | 0.85440046407 | 0.175651704572 | 3.48370989874 | 12.6525802025 | 16.9914184223 | -1.69914184223 | 5.8239814372 | 0.288900806119 | -0.175651704572 | 0.0617070426382 | 15.7490442108 | 0.423984497261 | 0.00747701262638 | 16.2422127633 | 2.75471975512 |
| 0.1 | forward | 0.867492073678 | 0.346921257436 | 3.35279380267 | 12.9144123947 | 16.9914184223 | -1.69914184223 | 5.30031705289 | 0.275809196511 | -0.346921257436 | 0.240708717722 | 15.6206155206 | 0.351167010764 | 0.0297215142932 | 16.2422127633 | 2.75471975512 |
| 0.99344882658 | forward | 1.55554290771 | 3.52771453883e-05 | -3.52771453768 | 26.6754290754 | 16.9914184223 | -1.69914184223 | -22.2217163085 | -0.412241637523 | -3.52771453883e-05 | 2.48895397349e-09 | 8.87083683868 | 6.17255844619 | 1.19881747598 | 16.2422127633 | 2.75471975512 |
| 0.99345882658 | backward | 1.55554290789 | -0 | -2.67814361833 | 24.9762872367 | 16.9914184223 | 1.69914184223 | -22.2217163155 | -0.4122416377 | 0 | 0 | 8.87083683695 | 6.17255845011 | 1.19881747628 | 16.2422127633 | 2.75471975512 |
| 0.99346882658 | backward | 1.55554290775 | -2.67814361787e-05 | -2.67814361699 | 24.976287234 | 16.9914184223 | 1.69914184223 | -22.2217163102 | -0.412241637566 | 2.67814361787e-05 | 1.43449064759e-09 | 8.87083683826 | 6.17255844713 | 1.19881747651 | 16.2422127633 | 2.75471975512 |
| 1.98690765316 | backward | 1.01991418436 | -2.6781436179e-05 | 2.67814361699 | 14.263712766 | 16.9914184223 | 1.69914184223 | -0.796567374257 | 0.123387085833 | 2.6781436179e-05 | 1.43449064762e-09 | 14.1253546148 | 0.00793149477162 | 2.10892665233 | 16.2422127633 | 2.75471975512 |
| 1.98691765316 | forward | 1.01991418422 | 0 | 1.82857269722 | 15.9628546056 | 16.9914184223 | -1.69914184223 | -0.7965673689 | 0.123387085967 | -0 | 0 | 14.1253546161 | 0.00793149466496 | 2.10892665256 | 16.2422127633 | 2.75471975512 |
| 1.98692765316 | forward | 1.01991418431 | 1.82857269693e-05 | 1.8285726963 | 15.9628546074 | 16.9914184223 | -1.69914184223 | -0.796567372557 | 0.123387085875 | -1.82857269693e-05 | 6.68735621589e-10 | 14.1253546152 | 0.00793149473779 | 2.10892665271 | 16.2422127633 | 2.75471975512 |
| 2.98036647974 | forward | 1.38562872357 | 1.82857269692e-05 | -1.8285726963 | 23.2771453926 | 16.9914184223 | -1.69914184223 | -15.425148943 | -0.242327453386 | -1.82857269692e-05 | 6.68735621587e-10 | 10.5376949851 | 2.97419024892 | 2.73032752868 | 16.2422127633 | 2.75471975512 |
| 2.98037647974 | backward | 1.38562872367 | -0 | -0.979001776106 | 21.5780035522 | 16.9914184223 | 1.69914184223 | -15.4251489466 | -0.242327453477 | 0 | 0 | 10.5376949842 | 2.97419025033 | 2.73032752884 | 16.2422127633 | 2.75471975512 |
| 2.98038647974 | backward | 1.38562872362 | -9.79001775949e-06 | -0.979001775617 | 21.5780035512 | 16.9914184223 | 1.69914184223 | -15.4251489447 | -0.242327453428 | 9.79001775949e-06 | 1.91688895462e-10 | 10.5376949847 | 2.97419024957 | 2.73032752892 | 16.2422127633 | 2.75471975512 |
| 3.97382530632 | backward | 1.18982836849 | -9.79001775948e-06 | 0.979001775617 | 17.6619964488 | 16.9914184223 | 1.69914184223 | -7.59313473976 | -0.0465270983047 | 9.79001775948e-06 | 1.91688895462e-10 | 12.4584964684 | 0.720696189702 | 3.06302010503 | 16.2422127633 | 2.75471975512 |
| 3.97383530632 | forward | 1.18982836845 | 0 | 0.129430854994 | 19.36113829 | 16.9914184223 | -1.69914184223 | -7.5931347378 | -0.0465270982558 | -0 | 0 | 12.4584964689 | 0.72069618933 | 3.06302010512 | 16.2422127633 | 2.75471975512 |
| 3.97384530632 | forward | 1.18982836845 | 1.29430854973e-06 | 0.129430854929 | 19.3611382901 | 16.9914184223 | -1.69914184223 | -7.59313473806 | -0.0465270982623 | -1.29430854973e-06 | 3.3504692438e-12 | 12.4584964688 | 0.720696189379 | 3.06302010513 | 16.2422127633 | 2.75471975512 |
| 4.9672841329 | forward | 1.21571453944 | 1.29430854962e-06 | -0.129430854929 | 19.8788617099 | 16.9914184223 | -1.69914184223 | -8.62858157749 | -0.072413269248 | -1.29430854962e-06 | 3.35046924323e-12 | 12.2045531315 | 0.930655250493 | 3.10700438138 | 16.2422127633 | 2.75471975512 |
| 4.9672941329 | stuck | 1.21571453944 | -0 | -0 | 19.62 | 16.9914184223 | -1.18141842225 | -8.62858157775 | -0.0724132692545 | 0 | 0 | 12.2045531314 | 0.930655250548 | 3.10700438139 | 16.2422127633 | 2.75471975512 |
| 4.9673041329 | stuck | 1.21571453944 | -0 | -0 | 19.62 | 16.9914184223 | -1.18141842225 | -8.62858157775 | -0.0724132692545 | 0 | 0 | 12.2045531314 | 0.930655250548 | 3.10700438139 | 16.2422127633 | 2.75471975512 |
| 6 | stuck | 1.21571453944 | 0 | -0 | 19.62 | 16.9914184223 | -1.18141842225 | -8.62858157775 | -0.0724132692545 | -0 | 0 | 12.2045531314 | 0.930655250548 | 3.10700438139 | 16.2422127633 | 2.75471975512 |

### B1

| t | mode | x | v | a | beta | ell | T | N | f | yM | vyM | ayM | K | Ug | Q | EplusQ | L | D |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | forward | -1.2 | 0 | 4.20220439209 | 0.467649043221 | 1.31909059583 | 6.05898402661 | 5.1166766663 | -2.04667066652 | -0.4 | -0 | -3.75101597339 | 0 | -3.5316 | 0 | -3.5316 | 2.42101286433 | 1.75774449028 |
| 1e-05 | forward | -1.19999999979 | 4.20220439217e-05 | 4.20220439232 | 0.467649043292 | 1.31909059564 | 6.05898402681 | 5.11667666582 | -2.04667066633 | -0.400000000188 | -3.75101597332e-05 | -3.75101597319 | 1.40984691175e-09 | -3.53160000184 | 4.30026423184e-10 | -3.5316 | 2.42101286433 | 1.75774449024 |
| 0.05 | forward | -1.19474606353 | 0.210204879116 | 4.2079057958 | 0.469451001508 | 1.31431280764 | 6.06419956198 | 5.10457584192 | -2.04183033677 | -0.404687690271 | -0.187464240055 | -3.74580043802 | 0.0352458571314 | -3.57758624156 | 0.0107403844317 | -3.5316 | 2.42101286433 | 1.7567191885 |
| 0.1 | forward | -1.17896986201 | 0.420991030491 | 4.22568303428 | 0.474940577043 | 1.29998843669 | 6.08052495342 | 5.06746348639 | -2.02698539456 | -0.418737582447 | -0.374395699645 | -3.72947504658 | 0.140979449058 | -3.7154156838 | 0.0428362347468 | -3.5316 | 2.42101286433 | 1.75355915191 |
| 0.553311586184 | forward | -0.522847274916 | 2.68474133447 | 8.16440608431 | 0.876637821059 | 0.757211511328 | 10.2100630311 | 0.000624064873743 | -0.000249625949497 | -0.941429645608 | -1.71753346834 | 0.400063031135 | 4.35809502063 | -8.84302482341 | 0.953329802785 | -3.5316 | 2.42101286433 | 1.40594522002 |
| 0.553321586184 | forward | -0.522820427095 | 2.68482298107 | 8.16491486976 | 0.876665073043 | 0.757192973414 | 10.2106433828 | 0 | -0 | -0.941446820922 | -1.71752946481 | 0.400643382839 | 4.35826350711 | -8.84319331325 | 0.953329806136 | -3.5316 | 2.42101286433 | 1.4059164422 |

### B2

| t | mode | x | v | a | beta | ell | T | N | f | yM | vyM | ayM | K | Ug | Q | EplusQ | L | D |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | backward | -0.6 | -1.5 | 7.12361689874 | 0.803415480357 | 0.812403840464 | 6.29907940064 | 3.31435419611 | 1.32574167845 | -0.4 | 1.04137880214 | -3.51092059936 | 1.44223490477 | -3.5316 | 0 | -2.08936509523 | 1.93111443082 | 1.08211641745 |
| 1e-05 | backward | -0.600014999644 | -1.49992876393 | 7.12359613951 | 0.803402191925 | 0.812414918498 | 6.2988330824 | 3.31458958957 | 1.32583583583 | -0.399989586388 | 1.0413436917 | -3.5111669176 | 1.44211286087 | -3.53149784246 | 1.98863591461e-05 | -2.08936509523 | 1.93111443082 | 1.08212950584 |
| 0.05 | backward | -0.666140066284 | -1.14648863664 | 7.01826472111 | 0.748100542249 | 0.862405118206 | 5.37101754314 | 4.19437756698 | 1.67775102679 | -0.352764469163 | 0.840355868843 | -4.43898245686 | 0.878873470731 | -3.06821944249 | 0.099980876528 | -2.08936509523 | 1.93111443082 | 1.13781922768 |
| 0.1 | backward | -0.714728884851 | -0.797741005945 | 6.93709295505 | 0.711348816765 | 0.900465090295 | 4.85650265466 | 4.67740276788 | 1.87096110715 | -0.316542083348 | 0.60427443838 | -4.95349734534 | 0.437130083466 | -2.71287783764 | 0.186382658951 | -2.08936509523 | 1.93111443082 | 1.17596826953 |
| 0.215786527049 | backward | -0.760838169541 | -6.86601939958e-05 | 6.86601939991 | 0.679205581529 | 0.937483183972 | 4.46774256832 | 5.0414753317 | 2.01659013268 | -0.281131151433 | 5.34225743341e-05 | -5.34225743168 | 3.31267462006e-09 | -2.36549659556 | 0.276131497017 | -2.08936509523 | 1.93111443082 | 1.20988984983 |
| 0.215796527049 | forward | -0.760838169884 | 5.68761448258e-17 | 4.34670234204 | 0.679205581299 | 0.937483184251 | 6.42795262284 | 3.81012017105 | -1.52404806842 | -0.281131151166 | -4.42537356586e-17 | -3.38204737716 | 2.27315489997e-33 | -2.36549659294 | 0.276131497709 | -2.08936509523 | 1.93111443082 | 1.60090221891 |
| 0.215806527049 | forward | -0.760838169667 | 4.34670234224e-05 | 4.34670234262 | 0.679205581445 | 0.937483184074 | 6.42795262358 | 3.81012016986 | -1.52404806794 | -0.281131151335 | -3.38204737692e-05 | -3.38204737642 | 1.32766507307e-09 | -2.3654965946 | 0.27613149804 | -2.08936509523 | 1.93111443082 | 1.60090221878 |
| 0.59604175354 | forward | -0.431587532828 | 1.84753771398 | 6.62139772675 | 0.977031338641 | 0.69732904607 | 9.46814109733 | 0.000424966695067 | -0.000169986678027 | -0.50639400148 | -1.03367066161 | -0.341858902668 | 1.89959576017 | -4.57532515451 | 0.586364299113 | -2.08936509523 | 1.93111443082 | 1.29851371074 |
| 0.59605175354 | forward | -0.43156905712 | 1.84760392924 | 6.62165519779 | 0.977053299073 | 0.697317611325 | 9.46851346503 | 1.24344978758e-14 | -4.97379915032e-15 | -0.506404338203 | -1.03367407834 | -0.341486534975 | 1.89969716186 | -4.57542655777 | 0.586364300683 | -2.08936509523 | 1.93111443082 | 1.29849005872 |

### C1

| t | mode | xp | vp | xc | vc | s | omega | u | f | T | N | yh | K | Ug | Q | EplusQ | Px | Irope |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | slip | 0 | -1 | -0.6 | 0 | -0.6 | 0 | 1 | -4.905 | 8.175 | 19.62 | -0.9 | 1.5 | -5.15025 | 0 | -3.65025 | -3 | 0 |
| 0.05 | slip | -0.04795625 | -0.91825 | -0.59795625 | 0.08175 | -0.55 | -2.4525 | 0.75475 | -4.905 | 8.175 | 19.62 | -0.90204375 | 1.30487296875 | -5.1702991875 | 0.21517621875 | -3.65025 | -2.59125 | 0.40875 |
| 0.1 | slip | -0.091825 | -0.8365 | -0.591825 | 0.1635 | -0.5 | -4.905 | 0.5095 | -4.905 | 8.175 | 19.62 | -0.908175 | 1.209991875 | -5.23044675 | 0.370204875 | -3.65025 | -2.1825 | 0.8175 |
| 0.203863598369 | slip | -0.169887998559 | -0.666683016667 | -0.56602440019 | 0.333316983333 | -0.396136401631 | -9.9995095 | 4.90500000001e-05 | -4.905 | 8.175 | 19.62 | -0.93397559981 | 1.33330063534 | -5.48355063414 | 0.499999998797 | -3.65025 | -1.33341508333 | 1.66658491667 |
| 0.203873598369 | roll | -0.169894665308 | -0.666666666667 | -0.566021066938 | 0.333333333333 | -0.396126401631 | -10 | 1.11022302463e-16 | -1.962 | 7.194 | 19.62 | -0.933978933062 | 1.33333333333 | -5.48358333333 | 0.5 | -3.65025 | -1.33333333333 | 1.66666666667 |
| 0.203883598369 | roll | -0.169901331941 | -0.666660126667 | -0.566017733474 | 0.333359493333 | -0.396116401533 | -10.0001962 | 2.22044604925e-16 | -1.962 | 7.194 | 19.62 | -0.933982266526 | 1.33336603462 | -5.48361603462 | 0.5 | -3.65025 | -1.33326139333 | 1.66673860667 |
| 0.79999 | roll | -0.451104591804 | -0.27680654 | 0.0974884319677 | 1.89277384 | 0.548593023772 | -21.6958038 | -3.88578058619e-16 | -1.962 | 7.194 | 19.62 | -1.59748843197 | 7.8423615176 | -11.9926115176 | 0.5 | -3.65025 | 2.95512806 | 5.95512806 |
| 0.8 | roll | -0.451107359837 | -0.2768 | 0.0975073598369 | 1.8928 | 0.548614719674 | -21.696 | -3.33066907388e-16 | -1.962 | 7.194 | 19.62 | -1.59750735984 | 7.8425472 | -11.9927972 | 0.5 | -3.65025 | 2.9552 | 5.9552 |

### C2

| t | mode | xp | vp | xc | vc | s | omega | u | f | T | N | yh | K | Ug | Q | EplusQ | Px | Irope |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | slip | 0 | -1 | -0.6 | 0 | -0.6 | 0 | 1 | -4.905 | 8.175 | 19.62 | -0.9 | 1.5 | -5.15025 | 0 | -3.65025 | -3 | 0 |
| 0.05 | slip | -0.04795625 | -0.91825 | -0.59795625 | 0.08175 | -0.55 | -2.4525 | 0.75475 | -4.905 | 8.175 | 19.62 | -0.90204375 | 1.30487296875 | -5.1702991875 | 0.21517621875 | -3.65025 | -2.59125 | 0.40875 |
| 0.1 | slip | -0.091825 | -0.8365 | -0.591825 | 0.1635 | -0.5 | -4.905 | 0.5095 | -4.905 | 8.175 | 19.62 | -0.908175 | 1.209991875 | -5.23044675 | 0.370204875 | -3.65025 | -2.1825 | 0.8175 |
| 0.203863598369 | slip | -0.169887998559 | -0.666683016667 | -0.56602440019 | 0.333316983333 | -0.396136401631 | -9.9995095 | 4.90500000001e-05 | -4.905 | 8.175 | 19.62 | -0.93397559981 | 1.33330063534 | -5.48355063414 | 0.499999998797 | -3.65025 | -1.33341508333 | 1.66658491667 |
| 0.203873598369 | roll | -0.169894665308 | -0.666666666667 | -0.566021066938 | 0.333333333333 | -0.396126401631 | -10 | 1.11022302463e-16 | -1.962 | 7.194 | 19.62 | -0.933978933062 | 1.33333333333 | -5.48358333333 | 0.5 | -3.65025 | -1.33333333333 | 1.66666666667 |
| 0.203883598369 | roll | -0.169901331941 | -0.666660126667 | -0.566017733474 | 0.333359493333 | -0.396116401533 | -10.0001962 | 2.22044604925e-16 | -1.962 | 7.194 | 19.62 | -0.933982266526 | 1.33336603462 | -5.48361603462 | 0.5 | -3.65025 | -1.33326139333 | 1.66673860667 |
| 0.991463049536 | roll | -0.492117133465 | -0.151583165604 | 0.507857413932 | 2.39366733759 | 0.999974547397 | -25.4525050319 | -2.22044604925e-16 | -1.962 | 7.194 | 19.62 | -2.00785741393 | 11.8680812307 | -16.0183312307 | 0.5 | -3.65025 | 4.33258517836 | 7.33258517836 |
| 0.991473049536 | roll | -0.492118649264 | -0.151576625604 | 0.507881350736 | 2.39369349759 | 1 | -25.4527012319 | 1.11022302463e-16 | -1.962 | 7.194 | 19.62 | -2.00788135074 | 11.8683160507 | -16.0185660507 | 0.5 | -3.65025 | 4.33265711836 | 7.33265711836 |

