"""Check the nonlinear branches and modes of the bistable rope lift."""
import numpy as np
from build import HERE, OUT
from sollab_analysis import open_model, operating_point, spectrum, mode_shape


def investigate(model, preload, seed, sign):
    op = operating_point(model, dict(preload=preload, seed=seed),
                         ["a.s","b.s","absorber.s","a.frame_a.fx","b.frame_a.fx","p.frame.fx",
                          "rope.T","p.frame.fy","rope.L_total"],
                         [j+"."+v for j in ("a","b","absorber") for v in ("a","v")])
    row = op.row
    modes = spectrum(op)
    values = modes.values
    def check(actual, expected):
        np.testing.assert_allclose(actual, expected, atol=2e-7, rtol=1e-7)
    x = row["a.s"] - 1
    expected = sign * np.sqrt(max(preload-16, 0)/64)
    check([x, row["b.s"]-1, row["absorber.s"]-1], [expected, -expected, expected])
    check([row["rope.T"], row["p.frame.fy"], row["rope.L_total"]], [19.62,-39.24,4+np.pi/4])
    check([row[n] for n in ("a.frame_a.fx", "b.frame_a.fx", "p.frame.fx")], 0)
    # Modal ansatz M q'' + K q = 0, mu = squared angular frequency.
    tangent = 16-preload+192*expected**2
    mus = np.sort(np.roots([4, -(tangent+20), 4*tangent]))
    roots = np.sqrt(-mus.astype(complex))
    expected_values = np.r_[0, roots, -roots]
    # All five roots are distinct at the sampled noncritical points.
    check([min(abs(values-z)) for z in expected_values], 0)
    check(len(values), len(expected_values))
    zero, = [entry for entry in modes.table if entry["zero"]]
    assert zero["dominant"] == "rope.wrap[1]"
    check(abs(modes.vectors[op.states.index(zero["dominant"]), np.argmin(abs(values))]), 1)
    ratios = []
    for mu in mus:
        target = np.sqrt(complex(-mu))
        idx = np.argmin(abs(values-target))
        ratio, = mode_shape(op, modes.vectors[:, idx], ["absorber.s"], "a.s")
        check(ratio, 4/(4-mu))
        ratios.append(ratio.real)
    np.savez(op.file.parent / f"p{preload}_s{seed}.npz", states=op.states, x0=op.x0, A=op.A,
             values=values, vectors=modes.vectors)
    print(preload, seed, x, values, ratios, op.margins)
    return x


if __name__ == "__main__":
    with open_model("BistableRopeAbsorber", [HERE/"RopeRest.mo", HERE/"BistableRopeAbsorber.mo"],
                    OUT/"batch3") as model:
        for preload, seed, sign in [(8,0,0), (32,0,0), (32,-0.55,-1), (32,0.55,1)]:
            investigate(model, preload, seed, sign)
        for h in (0.4, 0.2):
            plus = investigate(model, 32+h, 0.55, 1)
            minus = investigate(model, 32-h, 0.55, 1)
            gradient = (plus-minus)/(2*h)
            np.testing.assert_allclose(gradient, 1/64, rtol=1e-4)
            print("h", h, "dx/dpreload", gradient)
