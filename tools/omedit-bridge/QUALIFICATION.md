# Bridge qualification 2026-12-07 16:31:14: 93/93 passed

| Check | Result |
|---|---|
| status reports ready once OMEdit's main window is shown | pass |
| fresh OMEdit (no simulate yet): open switches to Plotting and frames are real images | pass |
| frame of a background tab is an error (not a squashed image); after layout it is a real frame | pass |
| bridge loaded on the allow-listed build | pass |
| open: native animation of the existing result, no recompile | pass |
| layout: animation pane enlarged | pass |
| frame determinism: same time, byte-identical frames (3/3) | pass |
| frame: different times give different frames | pass |
| frame(time) restores the previous time and pause state | pass |
| seek freshness at t=0.7: frame after seek equals frame(time) | pass |
| seek freshness at t=1.9: frame after seek equals frame(time) | pass |
| seek freshness at t=0.2: frame after seek equals frame(time) | pass |
| camera view Side: pose and pixels change | pass |
| camera view Front: pose and pixels change | pass |
| camera view Top: pose and pixels change | pass |
| camera view Isometric again: identical pose and frame | pass |
| camera orbit: pose and pixels change | pass |
| camera pan: pose and pixels change | pass |
| camera zoom: pose and pixels change | pass |
| camera fit: pose and pixels change | pass |
| camera set: exact pose round trip and identical frame | pass |
| visibility: hide 5 rings by prefix | pass |
| visibility: show restores the identical frame | pass |
| visibility: unknown name is an error (no silent no-op) | pass |
| visibility: list returns every object id | pass |
| play: model time advances at speed 1 | pass |
| speed 2: model time advances twice as fast | pass |
| pause: time stops | pass |
| repeat on/off is reported | pass |
| resimulate (playing): time, play state, hidden objects and camera kept | pass |
| resimulate (paused): time, play state, hidden objects and camera kept | pass |
| resimulate (paused after forward seek): time, play state, hidden objects and camera kept | pass |
| resimulate: OMEdit holds the new parameter value | pass |
| resimulate right after pause: stays paused at the same time | pass |
| native Simulate with Animation window opened (programmatically) | pass |
| native reload after resimulate: restored by the bridge before use | pass |
| resimulate near the stop time (native reload): ends paused at the stop time | pass |
| after an MCP simulate (flag cleared), resimulate still updates the animation | pass |
| animation_close closes the window | pass |
| cases: headless run reproduces OMEdit's result exactly before cases are trusted | pass |
| case R14: labelled, flagged inconsistent, time/hidden kept | pass |
| case R17: labelled, flagged inconsistent, time/hidden kept | pass |
| case R20: labelled, flagged inconsistent, time/hidden kept | pass |
| case R14: labelled, flagged inconsistent, time/hidden kept | pass |
| cases: different cases give different frames, the same case the same frame | pass |
| case baseline: back to OMEdit's result, consistent, identical frame | pass |
| state without className while a case is shown: reports the case, not consistent | pass |
| cases: a modified case file is refused | pass |
| reload of a result OMEdit cannot show (no scene file) fails loudly; window, path and label unchanged | pass |
| cases: non-numeric value is refused | pass |
| cases: injected newline is refused | pass |
| cases: reserved name is refused | pass |
| cases: misspelt variable is refused | pass |
| resimulate with an invalid variable is refused and changes nothing | pass |
| cases re-run while a case is shown: window back to baseline first, new case usable | pass |
| a failing new case set leaves the previous set intact and usable | pass |
| case names: PreviewA refused (reserved, case-insensitive) | pass |
| case names: case1 refused (duplicated, case-insensitive) | pass |
| resimulate while a case is shown returns to the consistent baseline first | pass |
| cases from before a resimulate are refused (stale baseline) | pass |
| cases are compact (scene + top-level, single precision) and a new set removes the previous one | pass |
| preview: exact run shown in place, labelled, inconsistent, time kept, frame returned | pass |
| preview: alternating result slots (the shown file is never overwritten) | pass |
| preview: invalid value refused | pass |
| preview then case: the case set stays usable | pass |
| preview full=true writes a complete result for inspection | pass |
| resimulate after previews returns to the consistent baseline | pass |
| preview -> case 'baseline' without any case set returns to OMEdit's result | pass |
| follow object: camera centre = the object's position from the result at each time; orientation and zoom kept | pass |
| follow variables (a point of the result): camera centre = the point | pass |
| follow continues through resimulate and preview (on the new results) | pass |
| follow keepOffset keeps the framing offset | pass |
| follow stop: a stationary camera stays put | pass |
| a failed follow request leaves the current follow in force | pass |
| follow variables continues through resimulate and a compact preview (followed variables are kept) | pass |
| follow: unknown object is an error | pass |
| co-rotating planar body (angle = body21.phi): the camera is rigidly attached (offset and view turn with the body) | pass |
| co-rotating: the view at a time does not depend on the path (seek detour, frame(time) round trip) | pass |
| a user pan while following is kept (co-rotating: it turns with the body; translating: a fixed offset) | pass |
| co-rotating with an object's own rotation (rotate = true on a spinning spoke) | pass |
| co-rotating continues through a compact preview (the angle variable is kept) | pass |
| co-rotating: invalid requests are errors and leave the current follow in force | pass |
| co-rotating: 200 seeks return the bit-identical camera; a zoom changes only the distance (no recapture) | pass |
| follow.offset reports the current world offset (after the body turns, and in the reply to a pan) | pass |
| structural rebuild: out-of-range, non-integer and NaN values are refused; model source and animation unchanged | pass |
| structural rebuild: n detected, rebuilt to 3 balls; time, camera orientation/zoom, follow and overrides restored | pass |
| structural rebuild restores hidden objects | pass |
| structural rebuild keeps a user pan while following (offset from the target unchanged) | pass |
| HTTP framing: aborted requests do not poison later ones; bad Content-Length, huge header and chunked are rejected | pass |
| concurrency: 6 resimulates while 2 bridge clients and 1 OMEdit MCP client hammer; no errors, OMEdit alive | pass |
| concurrency: final state consistent (5 hidden rings kept, parameter matches) | pass |
| fail closed: mismatched executable disables all pinned ops | pass |
| -Smooth: allow-listed, opens, deterministic frames, resimulate keeps the view | pass |

## Metrics

```json
{
 "simulate_s": 33.79,
 "open_ms": 49.92609999999695,
 "frame_grab_ms": [
  7.05,
  5.26,
  5.79,
  5.84,
  7.4
 ],
 "frame_png_ms": [
  26.81,
  20.92,
  24.58,
  21.36,
  20.67
 ],
 "resimulate": [
  {
   "resimulate_s": 4.382,
   "reload_s": 0.102,
   "reloadedBy": "bridge"
  },
  {
   "resimulate_s": 3.411,
   "reload_s": 0.056,
   "reloadedBy": "bridge"
  },
  {
   "resimulate_s": 3.155,
   "reload_s": 0.105,
   "reloadedBy": "bridge"
  }
 ],
 "native_reload_restore": {
  "generation": 2,
  "restore_ms": 3.356500000008964,
  "restoredHidden": 2,
  "restoredPlaying": false,
  "restoredTime": 0.8,
  "source": "omedit"
 },
 "cases_3_s": 4.34,
 "case_switch_s": [
  0.102,
  0.043,
  0.041,
  0.045
 ],
 "preview_with_frame_s": 1.874,
 "preview_timings": {
  "prepare_s": 0.0386,
  "simulate_s": 1.7351,
  "reload_s": 0.0563,
  "frame_s": 0.0373,
  "total_s": 1.8697
 },
 "structural_rebuild_s": 7.11,
 "concurrency_counts": {
  "bridge": 269,
  "omedit": 128,
  "resim": 6
 }
}
```