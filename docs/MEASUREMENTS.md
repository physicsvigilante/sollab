# Scientific measurements on recorded results

Use Python with NumPy and SciPy. From the repository root, read a full precision OpenModelica Atrajectory 1.1 binTrans result. No model edits, viewer or running compiler are required.

~~~python
from tools.sollab_measure import Run

r = Run("Spring_res.mat")
print(r.sha256, r.extrema("bob.s"))
print(r.periods("bob.s", method="cubic").mean())
print(r.mean_rate("total", 0, 6))
~~~

The same operations are available as JSON with a file hash and an author-supplied channel unit.

~~~powershell
python -B tools/measure_result.py Spring_res.mat bob.s --unit m periods --method cubic
python -B tools/measure_result.py Spring_res.mat bob.s --unit m fit 3.846 --cycles 3 --floor 1e-6
python -B tools/measure_result.py Spring_res.mat total --unit J rate --start 0 --end 6
~~~

Use the actual drive frequency for a driven response. A trial frequency on a free oscillator measures a projection. It cannot establish a natural frequency by itself.

## Choosing a measurement

* Use r.extrema(name, start, end) for signed sampled extrema. Endpoints are linearly clipped. The first time wins ties. Check output spacing for narrow peaks.
* Use r.jumps(name) to see values before and after changes at equal timestamps. Positive-duration intervals begin after an event and end before it. Neither native row is discarded.
* Use r.crossings(name, level=0, direction=1) for rising crossings, or direction=-1 for falling. A touch, dwell or jump alone does not count. A positive event_tol in channel units treats an unequal duplicate group entirely within that tolerance of the level as one exact hit. Default zero preserves small differences. Identical event copies keep their value. Event tolerance does not classify finite-duration sticking. Jumps reports every unequal adjacent pair, including solver jitter and intermediate iterations. Periods require at least two like crossings and reject intervening level jumps and dwells. Linear interpolation is the default. Cubic interpolation refines sign brackets separately between events and uses linear interpolation on pieces shorter than four samples.
* Use r.mean_rate("work", a, b, rate="power") for signed mean power. Supply a cumulative native work channel in joules. Omitting its derivative uses linear clipping. Providing the matching derivative enables local cubic Hermite clipping. Verify the derivative sign and units independently. Clipped intervals reject gross scale and sign contradictions, including inconsistent turns with neighbouring samples. These checks use a roundoff allowance based on the cumulative record magnitude. They cannot certify units or reconstruct unresolved reversals. Cumulative jumps in the closed window are refused.
* Use r.fit(name, omega, cycles=3, end=None, order=1, floor=0) for a known angular frequency in rad/s. The fit ends at end or the last time. DC and all requested harmonics are fitted jointly with time weights. Peak coefficients follow y = DC + Re(sum H_k exp(i k omega t)). A sine has negative imaginary coefficient. Phase in radians relative to time zero requires a positive floor in channel units and sufficient amplitude. The residual is weighted RMS. Set the floor above leakage from off-grid linear boundary interpolation and omitted harmonics. Check it under step refinement. The end must lie inside the recorded domain. Only the computed start permits a rounding correction of one trillionth of a period.
* For derived signals use the module functions with r.t and a real array, e.g. crossings(r.t, r["a"]-r["b"]). Preserve row ordering and precision. Array helpers promote real samples to double precision without recovering information lost to earlier rounding. The offline interface has no channel metadata for discrete holds. Use jumps for switches.

The fit rejects gaps exceeding one twenty-fourth of the shortest requested period. Omitted harmonics can alias even on grids that pass. Repeat with finer output and compare adjacent windows, signed work and changes in storage. A small residual alone cannot demonstrate settling or distinguish a node from slow beating.

Run python -B tests/test_measure.py for portable controls.
