# Finite-surface admission and exact arc ends

Run: `python experiments/contact-admission/verify.py [out_dir]`.

**A finite surface is one-sided.** A body that comes over its span from behind gets no contact until it is on the free side over the span. "Behind" means beyond an end, under a plank, or outside a bowl's rim.
- Each such entry counts in `law.blockedEntries`. A nonzero count means the body met a surface the model does not have.
- Arc ends are exact to `CircleCirclePort.spanTol` (1e-9 rad), so a pose exactly at an end is on the arc without extending the geometry.

| Case | Shows |
|---|---|
| `FlatFace`, wrong-side entry (enters the span at gap −0.15) | no load at all, counted once, straight path kept |
| `FlatFace`, entry exactly at gap 0, and with +1 cm clearance | impacts at t = 0.5 and 0.516667 |
| `FlatFace`, available at the start, falling | impact at t = 0.25, rebound e = 0.5 |
| `FlatFace`, behind the face over its span at the start | refused at initialisation (pose or normal-sign error) |
| `FlatFace`, starts beyond the end below the face, enters behind, rises through to the free side | contact admitted when it falls back from above; counted once |
| `Unbounded` (`useAvailable = false`) | unchanged control |
| `Bowl` (catalogue 09, frictionless floor, exact vertical rims), μ = 1.5 and 0 | zero relative horizontal velocity at release; every return is a grazing recapture (no elastic rebound); never escapes or passes through, over 8 s |
| `LippedBowl` (the former 1 mrad lip past the right rim) | the lip tilts the release, so elastic rebounds and an escape follow, but nothing is admitted from behind |

Lesson from the free bowl: never extend a surface past a vertical edge to make a start fit. The release then leaves at the extension's angle, and that changes what happens afterwards.
