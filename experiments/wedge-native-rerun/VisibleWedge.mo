model VisibleWedge
  "Read-only native Modelica visual bindings; no additional physical constraints"
  extends ComponentWedge;
  import Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Modelica.Mechanics.MultiBody.Visualizers.Advanced.Vector;
  import Modelica.Mechanics.MultiBody.Types.VectorQuantity;
  parameter Real u[3]={cos(theta),sin(theta),0};
  parameter Real n[3]={-sin(theta),cos(theta),0};
  parameter Real z[3]={0,0,1};
  parameter Real eX[3]={1,0,0};
  parameter Real eY[3]={0,1,0};
  parameter Real tip[3]=4*u;
  parameter Real offset=0.20;
  parameter Real radius=0.23;
  parameter Real tangentA[3]=tip+offset*n;
  parameter Real center[3]=tangentA-radius*n;
  parameter Real tangentB[3]=center+radius*eX;
  parameter Real springAnchor[3]=0.25*u+offset*n;
  parameter Integer nArc=12;
  parameter Real delta=(theta+Modelica.Constants.pi/2)/nArc;
  Real p[3]=(1.5+q)*u+offset*n;
  Real hangingTop[3]=tangentB-(0.55+q)*eY;
  Real hangingCenter[3]=hangingTop-0.20*eY;
  Real phi=-q/radius;
  // Wedge is outlined using native box rails, rather than a custom triangle mesh.
  Shape inclineRail(shapeType="box",r=-0.06*n,lengthDirection=u,widthDirection=n,
    length=4,width=0.12,height=0.72,color={120,140,160});
  Shape baseRail(shapeType="box",r={0,-0.06,0},lengthDirection=eX,widthDirection=eY,
    length=tip[1],width=0.12,height=0.72,color={120,140,160});
  Shape upright(shapeType="box",r={tip[1],0,0},lengthDirection=eY,widthDirection=eX,
    length=tip[2],width=0.12,height=0.72,color={120,140,160});
  Shape anchorShape(shapeType="box",r=springAnchor-0.1*u,lengthDirection=u,widthDirection=n,
    length=0.10,width=0.34,height=0.45,color={150,160,170});
  Shape inclineBlock(shapeType="box",r=p-0.25*u,lengthDirection=u,widthDirection=n,
    length=0.50,width=0.32,height=0.40,color={80,160,240});
  Shape hangingBlock(shapeType="box",r=hangingTop-0.40*eY,lengthDirection=eY,widthDirection=eX,
    length=0.40,width=0.36,height=0.40,color={240,125,90});
  Shape springShape(shapeType="spring",r=springAnchor,lengthDirection=u,widthDirection=n,
    length=1+q,width=0.15,height=0.04,extra=12,color={245,190,70});
  Shape pulleyShape(shapeType="cylinder",r=center-0.10*z,lengthDirection=z,widthDirection=eX,
    length=0.20,width=2*radius,height=2*radius,color={160,180,200});
  Shape pulleyMarker(shapeType="box",r=center+0.112*z,lengthDirection={cos(phi),sin(phi),0},widthDirection=z,
    length=0.8*radius,width=0.022,height=0.028,color={45,100,200});
  Shape ropeIncline(shapeType="cylinder",r=p+0.25*u,lengthDirection=u,widthDirection=z,
    length=2.25-q,width=0.026,height=0.026,color={225,225,230});
  Shape ropeHanging(shapeType="cylinder",r=hangingTop,lengthDirection=eY,widthDirection=z,
    length=0.55+q,width=0.026,height=0.026,color={225,225,230});
  Shape ropeArc[nArc](each shapeType="cylinder",
    r={center+radius*{cos(theta+Modelica.Constants.pi/2-(i-1)*delta),sin(theta+Modelica.Constants.pi/2-(i-1)*delta),0} for i in 1:nArc},
    lengthDirection={{sin(theta+Modelica.Constants.pi/2-(i-0.5)*delta),-cos(theta+Modelica.Constants.pi/2-(i-0.5)*delta),0} for i in 1:nArc},
    each widthDirection=z,each length=2*radius*sin(delta/2),each width=0.026,each height=0.026,each color={225,225,230});
  Vector inclineTension(r=p+0.36*n,coordinates=tension*u,quantity=VectorQuantity.Force,
    color={75,220,145},headAtOrigin=false);
  Vector inclineSpring(r=p+0.52*n,coordinates=-springForce*u,quantity=VectorQuantity.Force,
    color={245,190,70},headAtOrigin=false);
  Vector inclineGravity(r=p+0.68*n,coordinates=-m1*g*sin(theta)*u,quantity=VectorQuantity.Force,
    color={235,90,100},headAtOrigin=false);
  Vector hangTension(r=hangingCenter+0.29*eX,coordinates=tension*eY,quantity=VectorQuantity.Force,
    color={75,220,145},headAtOrigin=false);
  Vector hangGravity(r=hangingCenter+0.45*eX,coordinates=-m2*g*eY,quantity=VectorQuantity.Force,
    color={235,90,100},headAtOrigin=false);
end VisibleWedge;
