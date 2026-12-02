"""Compare the three wedge modes and the solved static pose to the reference."""
import numpy as np
from build import HERE, OUT
from sollab_analysis import open_model, operating_point, spectrum, mode_shape

rails = ("floorRail", "inclineRail", "railB", "railC")
coords = [j+".s" for j in rails]
forces = ["rope.T", "N_floor", "N_incline"]
with open_model("WedgeRest", [HERE/"WedgeRest.mo"], OUT/"batch3") as model:
    op = operating_point(model, {}, [*coords, *forces, "rope.L_total"],
                         [j+"."+v for j in rails for v in ("a","v")])
    modes = spectrum(op)
    np.testing.assert_allclose([op.row[n] for n in [*coords,*forces,"rope.L_total"]],
                               [.15718139,1.92158880,.68004370,1.88507108,18.34831970,
                                76.36417,10.37752,10.48873665530161], atol=1e-5)
    indices = sorted(np.where(modes.values.imag > 1e-5)[0], key=lambda i: modes.values[i].imag)
    np.testing.assert_allclose(modes.values[indices], 1j*np.array([1.15170168,2.26794120,3.57125651]), atol=1e-6)
    assert sum(v["zero"] for v in modes.table) == 3 and len(modes.values) == 9
    for i, ref, expected in zip(indices, ("railC.s","floorRail.s","floorRail.s"),
                                [(-.0199,-.4669,1),(1,-.5686,-.6359),(1,.3979,.5107)]):
        projection = mode_shape(op, modes.vectors[:,i], [coords[0],*coords[2:]], ref)
        np.testing.assert_allclose(projection, expected, atol=6e-5)
    np.testing.assert_allclose(op.row["rope.L_total"],10.48873665530161,atol=1e-6,rtol=0)
    np.savez(op.file.with_suffix(".npz"), states=op.states, A=op.A, values=modes.values, vectors=modes.vectors)
    np.testing.assert_allclose(op.row["rope.T"],18.34831970,atol=1e-6,rtol=0)
    print(modes.values, op.margins)
