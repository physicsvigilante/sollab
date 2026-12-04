# Exploratory force-provenance follow-ups

This source consolidation was run from Sollab main at
`d2d586e83a19677bcbc0d989442d90784886e955`. The scratch studies used
`7027fa385822f92ac5a21507cd2fc5061a90b40c`, which had the round-1
native_symbolic extractor. The Sollab classes and the repository rider and
guide fixtures are identical between those revisions. The pinned main
extractor returns the same requested relations and numeric residuals here.

The runtime was Windows OMC `v1.28.0-dev.2213+gc3316fef06.cmake` with the
isolated native-toolchain profile, MSL `4.1.0+maint.om`, and PlanarMechanics
1.7.0 at `8cfd91913caf663ee4b7918790165a266f477f95`. OMC 1.27.1 was
available as a separate runtime and was outside this reproduction.

## Reproduce from the repository root

Run each pair with the harness Python, using the same fresh temporary output
directory for both commands. The exporters resolve the libraries through
`tools/native_toolchain.py`.

| Study | Export | Audit | Result in the output directory |
| --- | --- | --- | --- |
| [Rope geometry](SYMBOLIC-ROPE.md) | `python experiments/force-provenance/symbolic_rope_export.py <out>` | `python experiments/force-provenance/symbolic_rope.py <out>` | `symbolic-results.json` |
| [Component laws](COMPONENT-LAWS.md) | `python experiments/force-provenance/component_laws_export.py <out>` | `python experiments/force-provenance/component_laws.py <out>` | `component-results.json` |
| [Regime witnesses](REGIMES.md) | `python experiments/force-provenance/regime_export.py <out>` | `python experiments/force-provenance/regime_audit.py <out>` | `regime-results.json` |

The exporter obtains each class listing with OMC `list()` from the loaded
library in the same session as the native exports. Both the exporter and
audit require the pinned SHA-256 of the UTF-8 listing with LF line endings.
Missing, unreadable, or changed listings cause refusal. For the mutation
control, a temporary copy of the PlanarRope listing had a comment inserted
into the model declaration. Running the rope audit with that directory
exited 1 with a class fingerprint mismatch and emitted no results JSON.

## Numeric reproduction

The comparison recursively matched JSON keys and array indices against the
preserved scratch results. Every numeric leaf was compared for exact equality
without a tolerance. Booleans were excluded from the numeric counts.

| JSON | Case | Identical numeric fields | Different numeric fields |
| --- | --- | ---: | ---: |
| Rope | RedirectedPulleySpring | 49 | 0 |
| Rope | TwoPulleyOblique | 78 | 0 |
| Rope | TwoPulleyShifted | 78 | 0 |
| Rope | ThreeMovablePulley | 101 | 0 |
| Component | Original | 28 | 0 |
| Component | Modified | 41 | 0 |
| Component | DamperMoved | 41 | 0 |
| Regime | Stock | 65 | 0 |
| Regime | NearStick | 65 | 0 |
| Regime | Breakaway | 107 | 0 |
| Regime | Retuned | 168 | 0 |
| Regime | Pushed | 158 | 0 |
| Regime | Smooth | 66 | 0 |
| Regime | LiftOffIndicatorGF | 29 | 0 |
| | **Total** | **1,074** | **0** |

All shared nonnumeric leaves also matched. The component JSON adds the
`rope_boundary.native_symbolic_refusal` string for the new RopeRest
control. MovingWedgeGF reproduced the original refusal string.

`SHA256SUMS` covers the source and reports added or edited by this follow-up.
The hashes are over LF-normalized UTF-8 bytes, as stored in Git. Native
outputs, binaries, installed class listings and scratch evidence are private.
The original scratch manifest predated the regime study and used CRLF. A
separate private LF manifest was generated from every file in the scratch
tree, including the regime study and its native output.
