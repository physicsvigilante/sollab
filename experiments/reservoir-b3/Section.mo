within ;
model Section "Cumulative inventories at prescribed clearances"
  parameter Real fraction=.25;
  parameter Real base=.12, oil=.06, startZ=0;
  Real z=startZ+.4*time;
  Real wet=Sollab.Fluids.draftAt(base,fraction,.2,z);
  Real total=Sollab.Fluids.draftAt(base+oil,fraction,.2,z);
end Section;
