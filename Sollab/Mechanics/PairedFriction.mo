within Sollab.Mechanics;
package PairedFriction "Two coupled dry interfaces with explicit stick priority"
  function choosePair "Two coupled dry interfaces, fixed positive loads"
   input Modelica.Units.SI.Acceleration free1;
   input Modelica.Units.SI.Acceleration free2;
   input Real w11(unit="1/kg");
   input Real w12(unit="1/kg");
   input Real w22(unit="1/kg");
   input Modelica.Units.SI.Force S1;
   input Modelica.Units.SI.Force S2;
   input Modelica.Units.SI.Force K1;
   input Modelica.Units.SI.Force K2;
   input Integer moving1;
   input Integer moving2;
   output Integer a;
   output Integer b;
   output Integer count;
  protected
   Real det;
   Modelica.Units.SI.Force x,y;
   Modelica.Units.SI.Acceleration r,s;
   Real score,best;
  algorithm
   det:=w11*w22-w12*w12;
   assert(w11>0 and det>0 and S1>=K1 and S2>=K2 and min(K1,K2)>0,"Invalid contact mobility or friction bounds");
   best:=-1; a:=0; b:=0; count:=0;
   for i in {0,1,-1} loop
    for j in {0,1,-1} loop
     if (moving1==0 or i==moving1) and (moving2==0 or j==moving2) then
      x:=if i<>0 then i*K1 else if j<>0 then (free1-w12*j*K2)/w11 else (free1*w22-free2*w12)/det;
      y:=if j<>0 then j*K2 else (free2-w12*x)/w22;
      r:=free1-w11*x-w12*y;
      s:=free2-w12*x-w22*y;
      if (if i==0 then abs(x)<=S1*(1+1e-12) else moving1<>0 or i*r>1e-12*w11*S1) and
         (if j==0 then abs(y)<=S2*(1+1e-12) else moving2<>0 or j*s>1e-12*w22*S2) then
       count:=count+1;
       score:=(if i==0 then 3-abs(x)/S1 else 0)+(if j==0 then 3-abs(y)/S2 else 0);
       if score>best then best:=score; a:=i; b:=j; end if;
      end if;
     end if;
    end for;
   end for;
   assert(count>0,"No admissible continuation");
  end choosePair;
  model DryPair "Two coupled translational slip coordinates, piecewise constant loads, start at rest"
   import SI=Modelica.Units.SI;
   parameter Real W[2,2](each unit="1/kg") "Relative acceleration = free - W*reaction";
   parameter SI.Force S[2],K[2];
   parameter SI.Velocity zeroSpeed=1e-9;
   input SI.Acceleration free[2] "With both friction forces removed";
   input Integer stage(start=0,fixed=true) "Change this integer at each applied load change";
   Modelica.Mechanics.Translational.Interfaces.Flange_a port[2];
   SI.Velocity slip[2];
   SI.Force reaction[2];
   SI.Power loss[2];
   discrete Integer a(start=0,fixed=true),b(start=0,fixed=true),choices(start=0,fixed=true);
  initial equation
   assert(abs(W[1,2]-W[2,1])<=0 and zeroSpeed>0,"Symmetric mobility and positive event tolerance required");
   assert(max(abs(slip))<=zeroSpeed,"DryPair requires initial rest at both interfaces");
  equation
   for i in 1:2 loop
    slip[i]=der(port[i].s);
    reaction[i]=port[i].f;
    loss[i]=reaction[i]*slip[i];
    assert(noEvent(abs(reaction[i])<=S[i]*(1+1e-7)),"Static capacity exceeded");
    assert(noEvent(loss[i]>=-2*zeroSpeed*S[i]),"Friction driving resolved slip");
   end for;
   if a==0 then der(slip[1])=0; else reaction[1]=a*K[1]; end if;
   if b==0 then der(slip[2])=0; else reaction[2]=b*K[2]; end if;
   when {initial(),change(stage),slip[1]<=0,slip[1]>=0,slip[2]<=0,slip[2]>=0} then
    (a,b,choices)=choosePair(free[1],free[2],W[1,1],W[1,2],W[2,2],S[1],S[2],K[1],K[2],
      if pre(a)*slip[1]>zeroSpeed then pre(a) else 0,
      if pre(b)*slip[2]>zeroSpeed then pre(b) else 0);
   end when;
  end DryPair;




  partial model Probe
    import SI=Modelica.Units.SI;
    input SI.Force force1,force2,driveIn;
    parameter SI.Force d1=0,d2=0,d3=0;
    output SI.Velocity speed1,speed2;
    output SI.Acceleration acc1=der(speed1),acc2=der(speed2);
    SI.Force f1=force1+d1,f2=force2+d2,F=driveIn+d3;
    Modelica.Mechanics.Translational.Sources.Force test1,test2;
  equation
    test1.f=-f1;
    test2.f=-f2;
    speed1=der(test1.flange.s);
    speed2=der(test2.flange.s);
  end Probe;

  partial model Calibrated
    import SI=Modelica.Units.SI;
    parameter Real wA(unit="1/kg")=-1,wB(unit="1/kg")=0,wC(unit="1/kg")=-1;
    parameter Real bA(unit="1/kg")=0,bB(unit="1/kg")=0;
    parameter SI.Acceleration cA=0,cB=0;
    parameter SI.Force limits[2],sliding[2];
    parameter SI.Acceleration residualLimit=1e-7;
    SI.Force F;
    Integer stage;
    DryPair contact(W=[wA,wB;wB,wC],S=limits,K=sliding,
      free={cA+bA*F,cB+bB*F},stage=stage);
    SI.Force f1=contact.reaction[1],f2=contact.reaction[2];
    SI.Acceleration mismatch[2]=der(contact.slip)-contact.free+contact.W*contact.reaction;
    SI.Energy heat[2](each start=0,each fixed=true);
  equation
    der(heat)=contact.loss;
    assert(noEvent(max(abs(mismatch))<=residualLimit),"PairedFriction: invalid contact response for this state or load");
  end Calibrated;
  annotation(Documentation(info="<html><p>Fixed positive capacities, two independent translational slip coordinates initially at rest, constant symmetric positive definite mobility, piecewise constant applied loads. For each slip coordinate positive reaction opposes positive motion. Change stage on every load step.</p>
<p>At a decision preserve resolved slip signs. Prefer more sticking contacts, then greater normalized unused static capacity. Exact ties use traversal order. The policy selects one admissible branch. The choices output counts candidates at the last decision. Retained constraints and contact availability are the caller?s responsibility.</p>
<p>Use Probe and Calibrated on the same apparatus. See Sollab.Examples.SharedPlank.Motion. Recalibrate if the assembly or masses change. No varying normals, edge loss or impact.</p></html>"));
end PairedFriction;
