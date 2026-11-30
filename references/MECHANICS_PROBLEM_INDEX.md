# Mechanics problem selection — rotational dynamics

## Reference

User-supplied local file: `02_mech.pdf`, 77 pages, extract of *JEE Advanced Physics: Mechanics – II*, Chapter 3 (printed pages 3.126–3.202).

SHA-256: `e5af7aff0aa4d2303d1f61bf734ccdf88d6a22bf922ee1dbbf18a43701360452`.

The source is not committed: this public repository stores references and original scientific investigations, not a copy of the textbook. Keep a lawful local copy for reading the questions and diagrams. PDF page numbers below are one-based; printed pages are supplied for disambiguation. Question numbering restarts by section. Answer keys at PDF pages 73–77 are secondary evidence only; derive independent references before consulting the key, where practical.

## Initial candidate pool

These are scientific directions inspired by selected exercises, not reproductions of their text. Selection is based on the new OpenModelica capability each investigation might expose, not exam difficulty. All are **unstarted**.

| ID | Source locator (PDF page; printed page; section/question) | Proposed experiment | Capability to explore |
| --- | --- | --- | --- |
| M01 | 32; 3.157; Linked comprehension 4, Q8–10 | Spin-to-roll transition on a freely moving support; momentum, heat and contact speed | Translational–rotational coupling with relative friction |
| M02 | 41–42; 3.166–3.167; Matrix match Q2 | Increase a disk's drive force until rolling fails; measure the mode transition | Static friction limit under time-varying forcing |
| M03 | 71; 3.196; Archive JEE Advanced, numerical Q1 (2020) | Two moving supports under a beam, alternating slip as load distribution changes | Load-dependent friction, coupled constraints, quasistatic limit |
| M04 | 38; 3.163; Linked comprehension 24, Q59–61 | Rolling body on a finite mobile platform; detect the end of contact | Geometric exit events, moving boundaries |
| M05 | 11; 3.136; Single correct Q76 | Spring-coupled rolling oscillator on an incline; friction reversal | Constraint reaction and energy transfer |
| M06 | 21; 3.146; Single correct Q160 (also Q81 on pp. 11–12) | Frictional synchronization of two rotors with differing radii | Rotational friction, coupling and energy loss |
| M07 | 35–36; 3.160–3.161; Linked comprehension 17, Q41–42 | Elastic collision followed by independent slip-to-roll motion | Impact/reset laws and subsequent frictional dynamics |
| M08 | 67; 3.192; Archive JEE Advanced, multiple correct Q2 (2019) and Q3 (2017) | Compare a rod falling with its base fixed versus a freely sliding base | Multibody joints, reaction forces and changing constraints |
| M09 | 70; 3.195; Archive JEE Advanced, linked comprehension 2, Q3–4 (2016) | Radial slider on a rotating mechanism; recover inertial and rotating-frame dynamics | Prismatic/revolute joints, frame transformations |
| M10 | 51; 3.176; Integer/numerical Q35 | Competing friction contacts on a cylinder at a corner | Simultaneous contact equilibrium and incipient motion |
| M11 | 37; 3.162; Linked comprehension 22, Q55–56 | Coupled rolling and sliding bodies on an incline | Multiple interacting contacts, coupled constraints |
| M12 | 50; 3.175; Integer/numerical Q28 | Two unwinding inertias with coupled linear and rotational motion | Kinematic transmission constraints |

## Suggested order

Start with M01, building on the validated SolLab stick-slip study. Next consider M02 and M03, then M04, M07 and the multibody candidates. This order is provisional. Native MSL support, exact idealizations, and numerical validity must be investigated; no capability is presumed demonstrated by the index.

For each selected problem: identify its source, write an original standalone experiment with explicit assumptions and chosen numerical parameters, derive a reference independently, exercise native OpenModelica, record results and failures, and extend the model beyond the original exercise when scientifically useful. Do not use the book as a limit on SolLab's scope.
