"""Qualify the native midpoint chain against discrete and continuum predictions."""
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
sys.path.insert(0, str(HERE.parent / "m3-native-analysis"))
from event_balance import Body, check_event_balance
from native_toolchain import OM, environment, require_effective_overrides, require_overrides_applied
from trajectory_checks import read_trajectory, require_logged_coverage

OUT = Path(tempfile.mkdtemp(prefix="chain-lip-"))
ENV = environment()
ENV.update(TMP=str(OUT), TEMP=str(OUT))
L, DENSITY, G, STATIC, KINETIC = 2., 1.5, 10., .5, .25
MASS = L*DENSITY
EXIT = "Chain tail left the top"


def build(n):
    name = f"Chain{n}"
    commands = [
        'loadModel(Modelica,{"4.1.0"});',
        f'loadFile("{(HERE / "ChainLip.mo").as_posix()}");',
        f'loadString("model {name} extends ChainLip(final n={n}); end {name};");',
        f'buildModel({name},stopTime=2,numberOfIntervals=1000,tolerance=1e-9);',
    ]
    mos = OUT / (name + ".mos")
    mos.write_text("\ngetErrorString();\n".join(commands) + "\ngetErrorString();")
    process = subprocess.run([OM / "bin/omc", mos], cwd=OUT, env=ENV, capture_output=True,
                             text=True, check=True, timeout=240)
    log = process.stdout + process.stderr
    (OUT / (name + "-build.log")).write_text(log)
    exe = OUT / (name + ".exe")
    assert exe.is_file(), log
    return exe


def continuum(x0):
    k = math.sqrt(G*(1+KINETIC)/L)
    equilibrium = KINETIC*L/(1+KINETIC)
    t_edge = math.acosh((L-equilibrium)/(x0-equilibrium))/k
    return k, equilibrium, t_edge


def run(exe, n, x0, moving, label):
    mat = OUT / f"{exe.stem}-{label}.mat"
    process = subprocess.run([exe, "-r="+str(mat), f"-override=x0={x0:.17g}"], cwd=OUT,
                             env=ENV, capture_output=True, text=True, timeout=90)
    log = process.stdout + process.stderr
    mat.with_suffix(".log").write_text(log)
    require_overrides_applied(log)
    assert process.returncode == 0 and "simulation finished successfully" in log, log
    require_effective_overrides(mat, {"x0": x0})
    time, read = read_trajectory(mat)
    require_logged_coverage(time, 2., .002, label, log, event=EXIT if moving else None)
    x, v, normal = read("x"), read("v"), read("normal")
    assert_allclose([x[0], v[0]], [x0, 0], atol=1e-9, rtol=0)
    for name, value in dict(n=n,L=L,g=G,muS=STATIC,muK=KINETIC).items():
        assert_allclose(read(name), value, rtol=0, atol=1e-12)
    assert_allclose(read("lambda"), DENSITY, rtol=0, atol=1e-12)
    dm = MASS/n
    initial_count = math.floor(n*x0/L+.5)
    reserve = STATIC*(MASS-initial_count*dm)*G - initial_count*dm*G
    assert (reserve < 0) == moving
    if not moving:
        assert_allclose(x, x0, rtol=0, atol=1e-9)
        assert_allclose(v, 0, rtol=0, atol=1e-9)
        assert_allclose(normal, (n-initial_count)*dm*G, atol=1e-8)
        assert_allclose(read("top.f"), initial_count*dm*G, atol=1e-8)
        assert_allclose(read("calorimeter.T"), 300, atol=1e-8, rtol=0)
        return reserve

    assert_allclose(x[-1], L, rtol=0, atol=2e-8)
    assert np.min(np.diff(x)) >= -1e-8 and np.max(x) <= L+2e-8
    midpoint = (np.arange(n)+.5)*L/n
    depths = np.maximum(x[:, None]-midpoint, 0.)
    grav = dm*G*(depths-depths[0]).sum(axis=1)
    travel = x-x0
    heat = read("calorimeter.C")*(read("calorimeter.T")-300)
    # Every cell travels the full distance; only the horizontal part heats.
    exact_heat = KINETIC*(MASS*G*travel-grav)
    kinetic = .5*MASS*v*v
    assert_allclose(heat, exact_heat, rtol=0, atol=3e-5)
    continuum_work = DENSITY*G*(x*x-x0*x0)/2
    continuum_heat = KINETIC*(MASS*G*travel-continuum_work)
    # Only the one cell straddling the lip has midpoint quadrature error.
    quadrature_bound = DENSITY*G*(L/n)**2/8
    assert_allclose(grav, continuum_work, rtol=0, atol=quadrature_bound+1e-8)
    assert_allclose(heat, continuum_heat, rtol=0, atol=KINETIC*quadrature_bound+3e-5)
    assert_allclose(kinetic, continuum_work-continuum_heat, rtol=0,
                    atol=(1+KINETIC)*quadrature_bound+3e-5)
    residual = np.max(abs(kinetic+heat-grav))
    assert residual < 3e-5, residual
    # Use the native mode transitions, including pre/post rows at each kink.
    count = np.rint(n-normal/(dm*G)).astype(int)
    assert_allclose(normal, (n-count)*dm*G, atol=1e-7)
    assert_allclose(read("bead[1].a"), (count*dm*G-KINETIC*normal)/MASS, atol=1e-7)
    assert_allclose(read("top.lossPower"), KINETIC*normal*v, atol=1e-7)
    switches = np.flatnonzero(np.diff(count))
    assert len(switches)==n-initial_count and np.all(np.diff(count)[switches]==1)
    # Independent piecewise constant-force timing, with no fitted coefficients.
    position, speed, elapsed = x0, 0., 0.
    for j, boundary in enumerate([*midpoint[initial_count:], L], start=initial_count):
        accel = G*((1+KINETIC)*j/n-KINETIC)
        distance = boundary-position
        next_speed = math.sqrt(speed**2+2*accel*distance)
        elapsed += 2*distance/(speed+next_speed)
        position, speed = boundary, next_speed
    assert_allclose(time[-1], elapsed, rtol=0, atol=2e-6)
    for i in switches:
        j = i+1
        assert_allclose(x[[i,j]], midpoint[count[i]], atol=1e-7, rtol=0)
        assert abs(time[j]-time[i]) < 1e-7
        # Only the turning cell changes direction. Positive axes right and up.
        # The guide supplies the transverse redirection impulse at fixed speed.
        impulse = (-dm*v[i], -dm*v[i])
        check_event_balance([Body(dm,(0,0),(v[i],0))], [Body(dm,(0,0),(0,-v[j]))],
                            tolerances={"mass":1e-12,"linear":1e-7,"kinetic":1e-7},
                            mass_transfer=0, impulses=[((0,0),impulse)], energy_transfers={})
    # Check coordinates and velocities of each native material mass.
    for i in range(1,n+1):
        assert_allclose(read(f"bead[{i}].s"), x, atol=1e-9)
        assert_allclose(read(f"bead[{i}].v"), v, atol=1e-9)
    k, eq, end = continuum(x0)
    overlap = time <= end
    predicted_x = eq+(x0-eq)*np.cosh(k*time[overlap])
    dx = np.max(abs(x[overlap]-predicted_x))
    v_edge = k*(x0-eq)*math.sinh(k*end)
    # Negative control: assigning friction to the whole chain overcounts heat.
    wrong_heat = KINETIC*MASS*G*(L-x0)
    assert abs(wrong_heat-heat[-1]) > 1.
    return time[-1], abs(time[-1]-end), v[-1], abs(v[-1]-v_edge), dx, heat[-1], residual


def main():
    print("Native MAT and logs:", OUT, flush=True)
    results = []
    for n in (10,20,40,80):
        exe = build(n)
        row = run(exe,n,.8,True,"slide")
        results.append(row)
        print(n, *(f"{number:.9g}" for number in row), flush=True)
        if n==80:
            # One cell on each side of the continuum threshold also resolves
            # the staircase support-load approximation at this resolution.
            critical = L*STATIC/(1+STATIC)
            held = run(exe,n,critical-L/n,False,"hold")
            run(exe,n,critical+L/n,True,"breakaway")
            print(f"Static bracket {critical-L/n:.9f} .. {critical+L/n:.9f} m; held reserve {held:g} N")
            off_grid = run(exe,n,.813,True,"off-grid")
            print(f"Off-grid exit {off_grid[0]:.9f} s, speed {off_grid[2]:.9f} m/s, heat {off_grid[5]:.9f} J")
    for col in (1,4):
        errors = np.array(results)[:,col]
        assert np.all(errors[1:] < errors[:-1]) and errors[-1] < errors[0]/8, errors
    assert results[-1][1] < .002 and results[-1][4] < .005
    print("Native sweep passed")


if __name__ == "__main__":
    main()
