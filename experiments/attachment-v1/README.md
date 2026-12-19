# V1 planar attachment

Use the physical frame as the visual datum. These are passive taps in the standard PlanarMechanics 1.7 XY world. They add zero force and torque. Existing BoxView, DiskView and RodView supply the meshes and styling.

```modelica
  import V = Sollab.Visualizers;
  V.MountedBox box(length=0.2, height=0.2);
  V.MountedDisk disk(radius=R);
  V.MountedRod rod(radius=0.01);
equation
  connect(bob.frame_a, box.frame);
  connect(wheel.frame_a, disk.frame);
  connect(pin.frame_b, rod.frame_a);
  connect(bob.frame_a, rod.frame_b);
```

Connect inside the assembly or expose a connector. Disable duplicate native animation when appropriate. Pose modifiers are final. A mounted rod draws between two points without constraining their distance. Box centerLocal is a deliberate rotating offset from its frame. For other material points use a native FixedTranslation. Avoid offsets for camera framing. Decorative and independently computed world points can still use the scalar views. Transformed 3D worlds are outside this qualification.

## Native checks

Run python -B experiments/attachment-v1/check.py from the library checkout within the viewer workspace. It uses the sibling shared environment helper and disposable builds. See [V1.mo](V1.mo).

* Compare uses a free horizontal cart with one pendulum, a reduced recoil test separate from the live two-bob experiment. Over 602 rows through 3 s the bare and displayed cart travel, pendulum angle and both bob reactions agreed exactly. Bob pose and link endpoints matched. The rotating rectangular link with a local offset had midpoint error below 6e-17 m. The rod and rectangular link represent the same span for checking, so choose one for display.
* Rolling extends RopePulledCylinderOnPlank. Through 0.6 s (606 rows) the disk center and spoke direction agreed exactly and the deck contact height error stayed below 3e-17 m. Initial slip exceeded 0.9 m/s and the last 200 rows stayed below 1e-8 m/s in magnitude.

These are numerical shape and physics checks. They do not guarantee correct choice of frame, dimensions, camera visibility or overlay force semantics.
