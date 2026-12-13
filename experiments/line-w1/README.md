# W1 | A line with two mechanical ends

[WaveLine1D](../../Sollab/Mechanics/WaveLine1D.mo) supplies a lossless scalar displacement field. [PolylineView](../../Sollab/Visualizers/PolylineView.mo) draws ordered points in world metres. [Waves](../../Sollab/Examples/Waves.mo) shows how to use either independently. All trajectories come from native Modelica components. The analytical solutions below are acceptance controls.

## Try the examples

* **Waves.Pulse.** Simulate 0.30 s. Pin the default and set load=0. Compare q at 0.245 s. The free end sends the pulse back upright. With the original load, change Z and load together from 2 to 4 kg/s. Compare right.E at 0.115 s, before the first substantial return. Try k=400 N/m and d=1 N s/m with both impedances at 2. The junction can store and dissipate energy. The horizontal drawing uses one fifth of the physical length and transverse gain 250.
* **Waves.Spring.** Simulate 6 s with tip=1 kg. Change mass from 0.1 to 10 kg. Plot bob.s and line.s[7]. For the heavy spring, half the endpoint displacement is a poor estimate at the midpoint. The alternating segments show material intervals, with displacement magnified threefold. The initial displacement profile comes from the fundamental continuum mode. The subsequent motion is unconstrained apart from the physical boundary conditions.

## Constructing a line

Use n equal intervals of length dx=L/n with n at least two. Nodes 1 and n+1 coincide with the end flanges in displacement coordinates. Initialize nodes 2 through n with q0 and u0. At a shared or loaded end initialize each independent displacement and velocity once, for example on an attached mass. A fixed or prescribed end already has its own kinematic constraint. At a free end impose initial conditions on s and v and leave the flange unconnected. Positive power_a and power_b enter the line.

Each spring has stiffness K/dx. The two ends carry mu dx/2 each and each interior mass is mu dx. Two connected lines automatically contribute the correct half masses at a material junction. Add any physical bead as a separate MSL mass. A moving driver supplies the kinetic energy of the first half mass as well as the work passed through the first link.

| Interpretation | K in N | mu in kg/m | Meaning of extension/dx |
|---|---|---|---|
| Transverse string | Constant tension | Linear density | Small slope |
| Longitudinal rod | Young modulus times area | Density times area | Axial strain |
| Massive spring | Static stiffness times L | Spring mass divided by L | Relative extension |
| Plane acoustic displacement | rho A c squared | rho A | Minus acoustic pressure divided by rho c squared |

Keep loads, damping, radiation and domain-specific quantities external. The line omits transverse geometry changes, slack, coil contact, bending, transport delays, end corrections and fluid flow. K and mu are spatially uniform on each line. A piecewise uniform material is a network of lines.

## Choosing a mesh

cellTime=dx/c and cutoff=1/(pi cellTime). A harmonic below cutoff sees effective impedance Z sqrt(1-(f/cutoff)^2). Use equal cell transit times across a junction where continuum scattering is intended. Refine the mesh to test absolute phase and pulse shape. Equal numbers of cells per wavelength can control a difference of two close frequencies. No spatial discretization guarantees accurate beats from a cutoff check alone.

## Display contract

PolylineView takes n+1 world points and draws n straight RodView cylinders. Set color once or colors per edge. Give adjacent points distinct coordinates with at least one micrometre separation. Supply scaling outside the view. It cannot distinguish physical foldover from a reversed path. Disabling visible removes the shapes. One cylinder per edge still incurs native XML and scene costs. For large meshes, a caller can select a subset of material points and retain the full mechanical solution.

## Regression controls

The native examples and test rigs use MSL masses, springs, dampers, motion sources and native visualizers. No analytical motion is imposed on the free nodes. The prescribed-end fixture specifies the driver's motion only.

* Compare every node s and v, both end powers and E with visible and hidden shapes. Test all three world coordinates, colours, widths and both endpoints of the packed cylinders, including a separate moving path with no mechanics. Check the box centre on the spring and empty hidden visualization XML.
* Close each line's energy change against the integral of both inward flange powers. At the join, include the external spring storage rate and dashpot loss. Test identical material with 32/16 and 64/32 cells against 48/48. The first two meshes deliberately change transit time at the join.
* For impedance 2 to 4 kg/s the continuum first-pass energy fraction is 8/9. [Return](Checks.mo) clamps the two ends at equal transit times. The two simultaneous returns scatter back onto the first line. The right energy share falls from 0.888882 at 115 ms to 0.0000279 at 300 ms. Inspect both windows. Lattice dispersion and a small backward launch component limit the recurrence.
* Diagonalize the mass-normalized tip-loaded tridiagonal system independently and compare the full tip history with the native result. With 10 kg spring and 1 kg tip the measured 12-cell period is 3.111534 s. The continuum equation phase tan(phase)=mass/tip gives 3.109368 s.
* [Driven](Driven.mo) compares the continuum and lattice-matched dashpots at 10 Hz. Project the last five periods onto both travelling lattice modes. The continuum termination reflects about 1.775% in amplitude despite close agreement with the textbook power. The discrete correction only matches this frequency.
* [Pipes](Pipes.mo) uses two sets of displacement end conditions. Recover frequencies by zero crossings and compare all cell pressures to the discrete modes. Two nominal 330 Hz tones split by 0.231747 Hz on 32/32 cells. At 24/32 cells the artificial split falls below 1e-5 Hz. These differences predict beats from short tone measurements. No exterior acoustic field is simulated.

## Reproduction

Use a fresh results label from this directory. Keep each previous capture. The Windows build uses the external pinned OpenModelica installation, Modelica 4.1.0 and PlanarMechanics 1.7.0 with the paths in the [native toolchain](../../tools/native_toolchain.py). Packing requires the sibling live-pilot folder. Replay reads saved packets without importing the viewer. Use Python 3.10, NumPy 1.26.2 and SciPy 1.11.4 for the recorded baseline.

    python -B buildrig.py fresh
    python -B cases.py fresh standard 1e-10
    python -B cases.py fresh fine 1e-11
    python -B cases.py fresh repeat 1e-11
    python -B visual.py fresh fine --pack
    python -B replay.py fresh

For offline replay of the original archive run python -B replay.py qualified. The baseline includes raw SHA-256 hashes of library and fixture files and exact diagnostic metrics. Reproduce the original revision, Windows checkout line endings and numerical environment for this comparison. Use --record only when establishing a new baseline in a copy without evidence.json. Native runs, logs, XML and packets remain in the lossless research archive outside Git.

## Qualification record

The canonical build is results/qualified on OpenModelica v1.28.0-dev.2213. [Evidence](evidence.json) records 117 source digests, the standard and fine numerical checks and packed scene errors. Each of the three batches passed 41 accepted runs (43,385 rows) and 15 intended initialization refusals. The tighter run repeated the metrics exactly.

Neon High independently reviewed the component design and supplied [Audit](Audit.mo) and [its regression tests](audit.py). The 12 cases compare directly connected lines with an augmented matrix exponential and independent modal controls, including free drift, impedance steps, external loads, point masses, damping, forced acceleration, mirror symmetry and cutoff modes. Maximum normalized trajectory error fell from 2.53e-7 to 3.11e-8. The largest tight pulse or spring relative energy range was 3.36e-8.

Earlier builds are retained. The reviewer flagged remaining geometry computations in hidden views. The final examples conditionally remove the view instances and PolylineView removes its segments when invisible. The compiled hidden examples have no view variables or shapes and the same selected states as the visible examples. Pulse arrays agree exactly. Across the spring translations, the largest displacement difference was 3.36e-13 m and velocity difference 1.97e-12 m/s. We check these channels, powers and energy within 1e-11 in their respective SI units. A vertical segment was also challenged because RodView uses a z reference. The pinned scene packer produced a right-handed orthonormal basis and correct endpoints even for this edge. Check other renderers separately. Worst endpoint or marker error was 7.93e-8 display metres. These checks cover native scene packets, excluding browser playback.

The qualified build repeats all tests with Windows checkout line endings for WaveLine1D.mo and Audit.mo. Earlier raw bytes and metrics are preserved under results/final. In results/final the preliminary base attempt at tolerance 1e-9 missed the independent 5e-7 normalized trajectory gate (8.06e-7). The tight attempt exposed duplicate final timestamps in two spline root checks. We kept all raw rows and use the last coincident sample only in those interpolations. The original audit script is in base/initial_audit.py. Use standard, fine and repeat for qualification. Zero overrides can emit OpenModelica small-value notices.

## Live acceptance

The isolated Live Viewer rendered four Pulse settings and two Spring settings. The check covered side views, playback, two plot panels, pinned comparisons and retention of the previous result after Z=0 and tip=0 refusals. All 214 sampled float64 values agreed with the qualified fine runs within one part per million of each channel's peak magnitude plus 1e-11 in SI units. The viewer used tolerance 1e-11. This comparison allows for differences between independent solver runs.
