# Native post-simulation overlays (exploratory, source only)

This folder adds arrows, dots, trails and derived plot channels to an **existing** OMC result and its scene, for playback in OMEdit. There is no new simulation, no model edit and no new viewer.

- **Status:** an exploratory record, not a production capability. Nothing under `tools/` was changed, and merging into `main` is not authorised.
- **Approval:** owner-approved bounded follow-up to the overlay review (`historical/review/REVIEW.md`). It corrects the review's two consequential findings and adds one query-core link.

## Files

| Path | Role |
|---|---|
| `native_shapes.py` | The exporter and the **single MAT writer** of this folder: `write_mat`, `NativeOverlay`, provenance sidecars |
| `overlay.py` | The checked convenience layer: `arrow`, `dot`, `trail`, `plot`, `body_com`, `on_playback` |
| `assemble_playback.py` | The three-case comparative assembler. It now writes through `write_mat` |
| `examples.py` | The cart and CS2 examples, the query-core link, and the pinned query-core loader |
| `simulate_inputs.py` | Regenerates every native input with the historical settings. Nothing generated is committed |
| `controls.py` | Negative controls, plus a data-identity comparison with the original scratch outputs |
| `fixtures/CompareOne.mo`, `CompareTwo.mo`, `CompareThree.mo` | The three cart cases, verbatim from the scratch study |
| `historical/` | The original scratch sources, **byte-identical**: `consolidation/` (the 79-line `native_shapes.py`, the 89-line `overlay.py`, `examples.py`, `NOTES.txt`, `playback.txt`, `run.txt`), `three-case-lab/` (`assemble-playback.py`, `build-view.py`, `build-glyphs.py`) and `review/` (the review and its counterexample script) |
| `evidence/` | Results from the committed code: the run summary, the controls, and the input and output provenance |

### Superseded writers (historical only)
`historical/three-case-lab/build-view.py` and `build-glyphs.py` wrote their own MAT files for an earlier force-energy view. They are kept as evidence only. All writing now goes through `native_shapes.write_mat`, which both the overlay and the assembler use.

## Pinned dependency
`TrajectoryView` and the port records come from **`experiments/native-query-core/native_query_core.py` on `lab/native-query-core` at `04916b4`** (the second correction pass; the earlier pin was `af87dc13…` at `92d530a`):
- its LF-normalised SHA-256 is `838e8c5a…241`;
- `examples.load_query_core` refuses any other file;
- that core pins its own helpers in `tools/`, and `simulate_inputs.py` checks that this branch's `tools/` match the same pins.

Pass the folder explicitly, for example from a checkout or worktree of that commit.

## Reproduce
From this folder, with the Sollab harness Python and the pinned toolchain (OMC 1.28-dev, MSL 4.1.0, PlanarMechanics 1.7.0):

```text
python simulate_inputs.py <inputs> <query_core_dir>
python examples.py        <inputs> <out> <query_core_dir>
python controls.py        <inputs> <out> <query_core_dir> [<folder holding the original scratch outputs>]
```

The scripts take explicit paths only. Each output pair, `<name>_res.mat` plus `<name>_visual.xml`, gets a `<name>_provenance.json` sidecar. The sidecar records file names and SHA-256 of the inputs (result, scene, template, and any extra sources), of the outputs, and of the code, and lists every added channel with its description. It contains no machine paths. `native_shapes.verify_provenance` refuses any file that no longer matches.

## Pairing provenance (independent review, 2026-12-04)

The review showed that matching scene channel names, plus hashing whatever inputs the caller supplies, cannot show that a result and a scene came from one export. A scene with altered static geometry passed every check. The two properties are now reported separately in each sidecar under `pairing`:
- `channel_compatibility`: every scene `cref` exists in the result, as before;
- `input_pairing`: `verified_recorded_pair` when `NativeOverlay(..., pairing=(record, case))` or `assemble(..., pairing_record)` matched the result and scene hashes recorded at export, otherwise `caller_supplied_unverified`.

Verification runs before any augmentation and refuses a mismatch. Records come from the existing provenance files: `simulate_inputs.py` writes each OMC pair's hashes into `inputs-provenance.json` immediately after `simulate()`, and every sidecar is the pair record of its own outputs. `verify_provenance` now also requires every recorded file by default, so a partial list cannot stand in for the whole record.

## What was corrected

1. **Metadata.**
   - The writer now keeps **every native description, including OMC `[unit|displayUnit]` text**, and also native data, layout (`dataInfo`), parameters (`data_1`) and event rows. It checks all of these on readback.
   - New channels are labelled: glyph geometry is "Display only, not a physical quantity … [m]" (or `[1]`), and `plot()` channels are "Derived after simulation … [unit]". `plot()` now requires a description and a unit.
   - The comparative assembler previously wrote "Playback sample" for every channel. It now copies native descriptions, for example `rail.s` → "Elongation of the joint [m]". Variables missing in some cases are labelled with the zero-filling, for example `hinge2.phi` → "… zero-filled where the variable does not exist (cases [1])". The derived playback clock, the case index and display channels are labelled as such. Nothing is invented for unavailable inputs.
2. **Provenance.**
   - Every output pair has the hash sidecar described above.
   - All inputs are explicit, and the query core is hash-pinned.
   - The arrow template is selected **by identifier**: OMC's native `planarWorld.gravityArrow.arrowLine` / `arrowHead`, taken from a native scene. This replaces a derived scratch file, with identical resulting glyphs.

**Query-core link** (`examples.query_link`):
- It calls `subsystem_cut` on `{cylBody, cylSpin}` and draws each native record as it stands: the two exterior port cuts (`cylRail.frame_b`, `rope.frame_start`) and the cylinder's gravity, at the recorded world-XY application point.
- No pairwise sources are inferred from aggregate cuts.
- A resultant arrow is drawn only because the cut reports `complete_same_solve_closed`.

## Evidence (`evidence/`, from the committed code)

| Check | Result | Kind |
|---|---|---|
| Native descriptions in the CS2 overlay | 1461/1461 preserved, 899 of them with units; 77 added channels labelled | Round-trip |
| Playback descriptions | Native, zero-filled, derived and display channels labelled as above | Round-trip |
| Regenerated inputs versus the original scratch inputs | Data identical: CompareOne/Two/Three and CS2Native | Reproducibility |
| Playback, cart overlay, CS2 overlay versus the originals | Data identical over all common channels (96, 131, 1,481); scene shapes semantically identical (18, 24, 26); CS2 adds only the query-link glyphs (56 channels, 8 shapes) | Reproducibility |
| Cart spring arrow sign | Matches Hooke's law −c_x·(x − s_relx0) exactly. The flipped sign differs by up to 12 N | Constitutive cross-check on the same states |
| CS2 friction, slip phase | −4.905 N = −μk·m_c·g | **Independent** (parameters only) |
| Query-link rope record | (8.175, 3e−17) N = parameters-only slip-phase tension 8.175 N | **Independent** (parameters only) |
| Friction dissipation channel | Equals native `contact.lossPower` within 1e−12 W | Same-solve |
| Channel compatibility | Wrong scene, wrong instance and wrong template are all refused | Negative controls |
| Pairing provenance | Every input pair verifies against the hashes recorded at export (CS2, the three cases, and the playback's own sidecar). A CS2 scene with the same channels but a static shape offset moved 2.4 m is refused against the record. Without a record it is accepted and labelled `caller_supplied_unverified`. A pair checked against another case's record is refused | Negative controls |
| Event rows | A trail over CS2 (4 duplicate-time rows) is refused as ambiguous. `on_playback` refuses duplicate-time rows whose selected values differ. Where both rows hold the same value, the assembler and `on_playback` keep one of them | Kept safe refusals |
| Provenance | All 11 recorded files of the CS2 overlay and all 13 of the playback verify. A tampered output, an unrecorded file, an empty list and an outputs-only list are refused. The playback sidecar now describes its 94 derived and display channels | Negative controls |
| Reproducibility after this pass | Every regenerated input and output (playback, cart overlay, CS2 overlay) is byte-identical to the hashes recorded by the previous evidence. The two comparisons with the original scratch outputs above ran at `b0731bb` (`evidence/previous/controls-b0731bb.json`); those originals are no longer on this machine, so this pass carries them over through byte identity | Reproducibility |
| Other inputs | Missing channel, non-finite vector, negative scale, existing outputs and a plot without a description are refused | Negative controls |

## Remaining limits

- **Physical selection stays with the author.** The author picks which port or channel, which body, which application point and which validity mask. Examples: the CS2 friction direction and contact point rely on the horizontal-plank geometry, and the cart force sign relies on the native flow convention. The query-core link removes sign and point reasoning for **port cuts**, but not for class-internal quantities such as friction at the contact.
- **Event rows.** Trails refuse ambiguous duplicate-time rows. Comparative alignment refuses only duplicate rows whose selected values differ, and keeps one row where they agree. OMEdit seeking shows one side of an event; both sides remain in the MAT.
- **Pairing.** A verified pair means the result and scene match the hashes recorded when they were written (`simulate_inputs.py`, or a sidecar of this folder). It does not prove what OMC did inside that run. Results without such a record are kept and labelled `caller_supplied_unverified`.
- **OMEdit visual XML.** The output targets OMEdit's visual XML as produced by OMC 1.28-dev, and was played in OMEdit by the original study only. This pass opened no GUI.
- **Fixed glyph sizes.** Arrow head and width sizes are absolute (0.052, 0.013 and 0.042 m), and OMEdit interpolates glyph channels between samples.
- **The MAT v4 signature patch.** It copies the native 71-byte `Aclass` block, and is refused unless the matrix header layout is identical.
