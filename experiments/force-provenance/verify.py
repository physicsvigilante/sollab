"""Compare traceable port balances with full native samples. No equation parser."""
from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent


def result(name, out=HERE):
    mat = loadmat(out / f"{name}_res.mat", chars_as_strings=False)
    indices = {"".join(col).strip(" \0"): i for i, col in enumerate(mat["name"].T)}
    t = mat["data_2"][0]
    assert t[-1] == 2

    def channels(*keys):
        values = []
        for key in keys:
            dataset, row = mat["dataInfo"][:2, indices[key]]
            series = np.sign(row) * mat[f"data_{dataset}"][abs(row)-1]
            values.append(np.full(t.shape, series[0]) if dataset == 1 else series)
        return values[0] if len(values) == 1 else np.array(values)
    return t, channels


def compare(label, residual):
    error = np.max(np.abs(residual))
    print(f"{label}: max |residual| = {error:.3g}")
    assert error < 1e-7


def samples(t, **columns):
    for time in (0, .5, 1):
        i = np.argmin(abs(t-time))
        fields = " ".join(f"{k}={v[i]:+.6f}" for k, v in columns.items())
        print(f"t={t[i]:.2f} {fields}")


if __name__ == "__main__":
    t, get = result("SpringMass")
    x, v, a = get("body.s", "body.v", "body.a")
    spring, damper = -get("spring.flange_b.f", "damper.flange_b.f")
    compare("mass constitutive balance", get("m")*a-spring-damper)
    compare("spring law", spring+get("k")*x)
    compare("damper law", damper+get("d")*v)
    compare("body port aggregate", get("body.flange_a.f")-spring-damper)
    samples(t, spring=spring, damper=damper, ma=get("m")*a)

    for name in ("CartPendulum", "SpringCartPendulum"):
        t, get = result(name)
        print(name)
        cart, hinge, rail = get("cart.frame_a.fx", "hinge.frame_a.fx", "rail.frame_b.fx")
        bob_force = get("bob.frame_a.fx", "bob.frame_a.fy")
        bob_accel = get("bob.a[1]", "bob.a[2]")
        gravity = get("planarWorld.g[1]", "planarWorld.g[2]")
        gravity_force = gravity*get("m")
        drive = -get("cartSpring.flange_b.f") if name=="SpringCartPendulum" else np.zeros(t.shape)
        arm = get("rod.frame_b.x", "rod.frame_b.y")-get("rod.frame_a.x", "rod.frame_a.y")
        phi, L = get("hinge.phi", "L")
        compare("shared cart node cut sum", cart+hinge+rail)
        compare("horizontal source at rail", -rail-drive)
        compare("cart force", get("M")*get("cart.a[1]")-cart)
        compare("bob force plus gravity", get("m")*bob_accel-bob_force-gravity_force)
        compare("internal hinge force transfer", hinge-bob_force[0])
        compare("whole system horizontal force", get("M")*get("cart.a[1]")+get("m")*bob_accel[0]-drive)
        compare("rod offset", arm-np.array([L*np.sin(phi),-L*np.cos(phi)]))
        compare("rod length", np.linalg.norm(arm,axis=0)-L)
        compare("rod wrench lever arm", get("rod.frame_a.t")+get("rod.frame_b.t")
                -arm[0]*bob_force[1]+arm[1]*bob_force[0])
        compare("free hinge torque", get("hinge.frame_b.t"))
        samples(t, drive=drive, cartFx=cart, bobFx=bob_force[0], bobFy=bob_force[1])

    t, get = result("MovingWedgeGF")
    print("MovingWedgeGF")
    tangent=get("slopeGuide.e0[1]","slopeGuide.e0[2]")
    normal=get("slopeGuide.n0[1]","slopeGuide.n0[2]")
    N, f, mode, v=get("slopeGuide.N","slopeGuide.f_friction","slopeGuide.mode","slopeGuide.v")
    force=get("blockBody.frame_a.fx","blockBody.frame_a.fy")
    gravity=get("planarWorld.g[1]","planarWorld.g[2]")
    compare("local guide decomposition", force-N*normal-f*tangent)
    compare("block world force plus gravity", get("m_block")*
            (get("blockBody.a[1]","blockBody.a[2]")-gravity)-force)
    compare("horizontal internal cancellation", force[0]+get("wedgeBody.frame_a.fx"))
    relative=get("blockBody.frame_a.x","blockBody.frame_a.y")-get("slopeGuide.frame_a.x","slopeGuide.frame_a.y")
    compare("moving guide constraint", relative-get("slopeGuide.s")*tangent)
    moving=abs(v)>1e-6
    compare("resolved sliding law", f[moving]+get("mu_k")[moving]*N[moving]*np.sign(v[moving]))
    assert min(N)>0 and not np.any(get("slopeGuide.refusedLiftOff"))
    print("mode at release",mode[0],"sliding modes",np.unique(mode[moving]),"min N",min(N))
    samples(t,N=N,friction=f,blockFx=force[0],blockFy=force[1])
