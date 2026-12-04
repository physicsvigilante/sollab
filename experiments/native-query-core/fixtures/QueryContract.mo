package QueryContract
  "Native witnesses for the inertia-inventory contract of native_query_core.subsystem_cut"
  import PM = PlanarMechanics;

  model FallingBody "A PlanarMechanics Body subclass that adds nothing"
    extends PM.Parts.Body;
  end FallingBody;

  model Holder "A wrapper whose only content is a Body subclass"
    PM.Interfaces.Frame_a frame_a;
    FallingBody body(m=0.5, I=0.02, animate=false);
  equation
    connect(frame_a, body.frame_a);
  end Holder;

  model FreeFall "Three free bodies: an exact Body, a Body subclass and a wrapped subclass"
    inner PM.PlanarWorld planarWorld(enableAnimation=false);
    PM.Parts.Body plain(m=1, I=0.1, animate=false,
      r(start={0, 0}, each fixed=true), v(start={0, 0}, each fixed=true),
      phi(start=0, fixed=true), w(start=0, fixed=true));
    FallingBody faller(m=1, I=0.1, animate=false,
      r(start={1, 0}, each fixed=true), v(start={0, 0}, each fixed=true),
      phi(start=0, fixed=true), w(start=0, fixed=true));
    Holder holder(body(
      r(start={2, 0}, each fixed=true), v(start={0, 0}, each fixed=true),
      phi(start=0, fixed=true), w(start=0, fixed=true)));
  end FreeFall;
end QueryContract;
