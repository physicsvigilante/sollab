# Review: post-simulation overlay consolidation (scratch)

- **Reviewer:** Opus, 2026-12-04. Read-only on the originals. Nothing was implemented, committed or dispatched.
- **Rerun folder:** this folder, a sibling of `sollab-overlay-consolidation`, because the examples resolve their inputs from the parent directory.

## Independently checked
- **Code:** `native_shapes.py` (79 lines), `overlay.py` (89 lines) and `examples.py` (65 lines). The line counts are as reported. The cart selection is lines 22–29, with checks at 30–32; the cylinder selection is lines 40–50, with reporting at 51–55.
- **Rerun.** Both examples reproduce **bit-identically**: the MAT arrays `name`, `dataInfo`, `data_1`, `data_2` and `description`, and the visual XML, all match the originals. The CS2 event sides are friction −4.905 / −1.962 N with dissipation about 0. P(0.1 s) = 2.499098 W.
- **Data preservation.** The original `data_1`, `dataInfo` and every native `data_2` row are preserved exactly.
- **Native descriptions are NOT preserved.** All 1,461 CS2 descriptions are replaced by "Native or display sample"; 899 of them carried OMC unit metadata, for example `"Temperature of element [K|degC]"`. The cart source had already lost its descriptions in the earlier playback stitch ("Playback sample").
- **Header.** The 71-byte header copy is byte-compatible here (scipy's `Aclass` block is also 71 bytes, type 51), and every write is guarded by an exact readback of the data.
- **Pairing.** A mismatched scene and MAT is refused: CS2 MAT with the cart scene gives `KeyError` on `scene.rail.box.length[1]`.
- **Event rows.** `trail()` refuses any result with duplicate-time rows: CS2 has 4, giving "Trail requires contiguous cases and unambiguous local times". `on_playback()` refuses sources whose event sides differ ("distinct duplicate-timestamp samples").
- **Sign.** The cart force `-spring.frame_b.(fx,fy)` is the force exerted by the spring on the cart node, consistent with the native flow convention. The CS2 friction direction and the contact point use class knowledge (a horizontal plank; the bottom point at `center − (0, R)`, checked against `t_p`).

## Findings
| Severity | Finding | Source |
|---|---|---|
| Consequential | Native variable descriptions, including units, are overwritten for every channel. Derived and display channels get the same generic description as native ones. The "exact readback" checks data only | `native_shapes.py:67` |
| Consequential (provenance) | Outputs record no source MAT, scene, template or code hashes. `native_shapes.py` and the template XML are unpinned. Imports point at other scratch folders and at a lab worktree, whose core does pin its own helpers | `examples.py:8-14` |
| Limitation (fails closed) | Trails and comparative playback refuse event-bearing results, which are common in Sollab hybrid models. Event sides are kept in the MAT, but OMEdit seeking picks one side | `overlay.py:44-45, 83-85` |
| Fragile | The MAT v4 header is patched by copying the source file's first 71 bytes. It is safe only because of the readback | `native_shapes.py:70-71` |
| Polish | Arrow head and width sizes are absolute (0.052 / 0.013 / 0.042 m), not scaled to the scene. OMEdit interpolates glyph channels between rows | `native_shapes.py:43-46` |
| Duplication | Four scratch MAT writers: `assemble-playback.py`, `build-glyphs.py`, `build-view.py` and `native_shapes.write` | three-case-lab |
| Reuse gap | Selections re-derive signs and points by hand. The native-query-core records already carry a world-XY `point` and `force` for each port and could feed `arrow()` directly | `examples.py:22-24, 40-44` |

## Not independently verified
OMEdit playback. I opened no GUI; `playback.txt` reports the clocks only.
