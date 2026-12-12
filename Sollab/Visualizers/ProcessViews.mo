within Sollab.Visualizers;
package ProcessViews "Read-only sectional views, with coordinates in metres"
  import SI=Modelica.Units.SI;

  model Strip "Start at x,y and extend along +x or +y. Value is a normalized colour coordinate"
    parameter Boolean vertical=false;
    parameter SI.Length width=0.05;
    input SI.Position x,y;
    input SI.Length span;
    input Real value;
    Real clipResidual=value-q;
    Real q=noEvent(max(0,min(1,value)));
    Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape tile(
      shapeType="box",r={x,y,0},r_shape=zeros(3),
      lengthDirection=if vertical then {0,1,0} else {1,0,0},
      widthDirection=if vertical then {1,0,0} else {0,1,0},
      length=span,width=width,height=0.2*width,
      color={30+216*q,136-38*q,220-173*q});
  equation
    assert(noEvent(width>0 and span>=0),"Invalid strip size");
  end Strip;

  model Profile "Uniform cells. The caller supplies physical order and common temperature limits"
    parameter Integer n(min=1)=16;
    parameter SI.Position x=0,y=0;
    parameter SI.Length length=1,width=0.08;
    parameter SI.Temperature cold=293.15,hot=373.15;
    input SI.Temperature T[n];
    Strip tile[n](x={x+(i-1)*length/n for i in 1:n},each y=y,each width=width,
      each span=length/n,value={(T[i]-cold)/(hot-cold) for i in 1:n});
  equation
    assert(hot>cold and length>0,"Invalid profile scale");
  end Profile;

  model Gauge "Dimensionless fraction, never an inferred spatial phase boundary"
    parameter SI.Position x=0,y=0;
    parameter SI.Length height=0.4,width=0.08;
    input Real fraction;
    Strip fill(x=x,y=y,vertical=true,span=height*noEvent(min(1,max(0,fraction))),
      width=width,value=0.16);
    BoxView full(x=x,y=y+height+0.03*width,length=width,height=0.06*width,depth=width/4);
    BoxView zero(x=x,y=y-0.03*width,length=width,height=0.06*width,depth=width/4);
  equation
    assert(noEvent(height>0 and fraction>=-1e-8 and fraction<=1+1e-8),"Fraction outside gauge range");
  end Gauge;

  model Vessel "Constant-width section. Bind the level above the bottom explicitly"
    parameter SI.Position x=0,y=0;
    parameter SI.Length height=1,width=0.5,t=0.02;
    parameter SI.Temperature cold=293.15,hot=313.15;
    input SI.Length level;
    input SI.Temperature T;
    Strip liquid(x=x,y=y,vertical=true,span=level,width=width,value=(T-cold)/(hot-cold));
    BoxView left(x=x-(width+t)/2,y=y+height/2,length=t,height=height,depth=t);
    BoxView right(x=x+(width+t)/2,y=y+height/2,length=t,height=height,depth=t);
    BoxView floorPlate(x=x,y=y-t/2,length=width+2*t,height=t,depth=t);
  equation
    assert(noEvent(hot>cold and level<=height),"Invalid temperature scale or overflow");
  end Vessel;

  model Bore "Moving gas boundaries. Bind both faces using the model volume and area"
    parameter SI.Position y=0;
    parameter SI.Length width=0.32,t=0.04;
    parameter SI.Temperature cold=300,hot=600;
    input SI.Position left,right;
    input SI.Temperature T;
    Strip gas(x=left,y=y,span=right-left,width=width,value=(T-cold)/(hot-cold));
    BoxView back(x=left-t/2,y=y,length=t,height=width,depth=t);
    BoxView piston(x=right+t/2,y=y,length=t,height=width,depth=t,color={240,195,91});
  equation
    assert(noEvent(hot>cold and right>left),"Invalid bore limits");
  end Bore;
end ProcessViews;
