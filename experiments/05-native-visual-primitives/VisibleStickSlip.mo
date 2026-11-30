model VisibleStickSlip
  "Existing 1D mechanics with read-only native visualizers"
  extends StickSlip;
  import Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Modelica.Mechanics.MultiBody.Visualizers.Advanced.Vector;
  import Modelica.Mechanics.MultiBody.Types.VectorQuantity;
  parameter Real halfBlock(unit="m")=0.25;
  parameter Real displayRest(unit="m")=0.75;
  // Dimensions are schematic, not new physics. Driver is drawn with a fixed
  // offset so the zero-extension ideal spring has nonzero display length.
  Shape blockShape(shapeType="box",r={x-halfBlock,0.2,0},
    length=2*halfBlock,width=0.4,height=0.4,
    color=if frictionMode==1 then {230,145,35} else {35,145,220});
  Shape driverShape(shapeType="box",r={drive.s+halfBlock+displayRest,0.2,0},
    length=0.12,width=0.6,height=0.5,color={125,135,150});
  Shape springShape(shapeType="spring",r={x+halfBlock,0.2,0},
    length=displayRest+drive.s-x,width=0.16,height=0.04,extra=10,
    color={45,100,155});
  Shape floorShape(shapeType="box",r={-0.6,-0.04,0},
    length=7,width=0.08,height=0.8,color={120,130,140});
  Vector pullArrow(r={x,0.64,0},coordinates={pullForce,0,0},
    quantity=VectorQuantity.Force,color={30,150,80},headAtOrigin=false);
  Vector frictionArrow(r={x,0.88,0},coordinates={-frictionForce,0,0},
    quantity=VectorQuantity.Force,color={220,70,65},headAtOrigin=false);
end VisibleStickSlip;
