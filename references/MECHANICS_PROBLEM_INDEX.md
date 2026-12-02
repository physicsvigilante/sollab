# Mechanics problem selection — rotational dynamics

## Reference

The source exercises come from a privately held textbook. Source identifiers, page locators and question numbers are kept outside this public repository; this repository stores only original scientific investigations, our own parameters and generic descriptions.

## Initial candidate pool

These are scientific directions inspired by selected exercises, not reproductions of their text. Selection is based on the new OpenModelica capability each investigation might expose, not exam difficulty. All are **unstarted**.

| ID | Proposed experiment | Capability to explore |
| --- | --- | --- |
| M01 | Spin-to-roll transition on a freely moving support; momentum, heat and contact speed | Translational–rotational coupling with relative friction |
| M02 | Increase a disk's drive force until rolling fails; measure the mode transition | Static friction limit under time-varying forcing |
| M03 | Two moving supports under a beam, alternating slip as load distribution changes | Load-dependent friction, coupled constraints, quasistatic limit |
| M04 | Rolling body on a finite mobile platform; detect the end of contact | Geometric exit events, moving boundaries |
| M05 | Spring-coupled rolling oscillator on an incline; friction reversal | Constraint reaction and energy transfer |
| M06 | Frictional synchronization of two rotors with differing radii | Rotational friction, coupling and energy loss |
| M07 | Elastic collision followed by independent slip-to-roll motion | Impact/reset laws and subsequent frictional dynamics |
| M08 | Compare a rod falling with its base fixed versus a freely sliding base | Multibody joints, reaction forces and changing constraints |
| M09 | Radial slider on a rotating mechanism; recover inertial and rotating-frame dynamics | Prismatic/revolute joints, frame transformations |
| M10 | Competing friction contacts on a cylinder at a corner | Simultaneous contact equilibrium and incipient motion |
| M11 | Coupled rolling and sliding bodies on an incline | Multiple interacting contacts, coupled constraints |
| M12 | Two unwinding inertias with coupled linear and rotational motion | Kinematic transmission constraints |

## Suggested order

Start with M01, building on the validated SolLab stick-slip study. Next consider M02 and M03, then M04, M07 and the multibody candidates. This order is provisional. Native MSL support, exact idealizations, and numerical validity must be investigated; no capability is presumed demonstrated by the index.

For each selected problem: identify its (private) source, write an original standalone experiment with explicit assumptions and chosen numerical parameters, derive a reference independently, exercise native OpenModelica, record results and failures, and extend the model beyond the original exercise when scientifically useful. Do not use the book as a limit on SolLab's scope.
