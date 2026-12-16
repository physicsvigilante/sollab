within Sollab.Mechanics;
package PairedFriction "One or two dry interfaces with explicit stick priority"
  function assess "Instantaneous friction candidates before external constraint checks"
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
   input Integer allowed=511 "Eligible mode bits supplied by the assembly";
   output Integer mask "All locally admissible modes, bit 3*(i+1)+j+1";
   output Integer eligible "After assembly exclusions";
   output Integer leaders "Most sticks then greatest remaining fractional reserve";
   output Integer count;
  protected
   Integer bit;
   Real det,score,best;
   Modelica.Units.SI.Force x,y;
   Modelica.Units.SI.Acceleration r,s;
  algorithm
   det:=w11*w22-w12*w12;
   assert(w11>0 and det>0 and S1>=K1 and S2>=K2 and min(K1,K2)>0,"Invalid mobility or capacity");
   assert(abs(moving1)<=1 and abs(moving2)<=1 and allowed>=0 and allowed<=511,"Invalid sign or mask");
   mask:=0; eligible:=0; leaders:=0; count:=0; best:=-1;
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
       bit:=integer(2.0^((i+1)*3+j+1));
       mask:=mask+bit;
       if mod(div(allowed,bit),2)==1 then
         eligible:=eligible+bit;
         if score>best+1e-11 then
           best:=score; leaders:=bit;
         elseif abs(score-best)<=1e-11 then
           leaders:=leaders+bit;
         end if;
       end if;
      end if;
     end if;
    end for;
   end for;
  end assess;

  function selectMode "Explicit convention on an already assessed set"
    input Integer eligible;
    input Integer leaders;
    input Integer prefer "0 refuse ties, 1 or 2 retain named port on tie, 3 explore double slip when feasible";
    output Integer a;
    output Integer b;
  protected
    Integer bit,hits,doubles;
  algorithm
    assert(eligible>0 and leaders>0,"No eligible friction mode");
    assert(prefer>=0 and prefer<=3,"Invalid friction policy");
    a:=0; b:=0; hits:=0; doubles:=0;
    for i in -1:1 loop
      for j in -1:1 loop
        bit:=integer(2.0^((i+1)*3+j+1));
        if mod(div(eligible,bit),2)==1 then
          if prefer==3 and i<>0 and j<>0 then
            doubles:=doubles+1; a:=i; b:=j;
          elseif doubles==0 and mod(div(leaders,bit),2)==1 then
            if leaders==bit or prefer==0 or prefer==3 or (prefer==1 and i==0) or (prefer==2 and j==0) then
              hits:=hits+1; a:=i; b:=j;
            end if;
          end if;
        end if;
      end for;
    end for;
    assert(doubles==1 or (doubles==0 and hits==1),"Unresolved friction tie. Specify a feasible physical preference");
  end selectMode;

  function decide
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
   input Integer preferred;
   input Integer allowed;
   output Integer mask,eligible,leaders,a,b,count;
  algorithm
   (mask,eligible,leaders,count):=assess(free1,free2,w11,w12,w22,S1,S2,K1,K2,moving1,moving2,allowed);
   (a,b):=selectMode(eligible,leaders,preferred);
  end decide;

  function choosePair "Two-port compatibility entry point with tie refusal"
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
   output Integer a,b,count;
  protected
   Integer mask,eligible,leaders;
  algorithm
   (mask,eligible,leaders,a,b,count):=decide(free1,free2,w11,w12,w22,S1,S2,K1,K2,moving1,moving2,0,511);
  end choosePair;

  model Contacts "One or two fixed-load slip ports with constant mobility and stepped loading"
    parameter Integer n(min=1,max=2)=2 annotation(Evaluate=true);
    parameter Real W[n,n](each unit="1/kg"), k[n]=fill(1,n);
    input Modelica.Units.SI.Acceleration free[n];
    input Integer stage(start=0,fixed=true) "Change on each step in free or allowed";
    input Integer allowed=511 "Assembly supplied eligibility in selector order";
    parameter Modelica.Units.SI.Acceleration residualLimit=1e-7;
    Modelica.Units.SI.Power loss[n];
    parameter Modelica.Units.SI.Force S[n],K[n];
    parameter Boolean swap=false;
    parameter Integer prefer(min=0,max=3)=0;
    final parameter Integer i=if swap and n==2 then 2 else 1;
    final parameter Integer j=if i==2 then 1 else n;
    parameter Modelica.Units.SI.Velocity zeroSpeed=1e-9 "Residual scale for checking contact validity, not a capture band";
    Modelica.Mechanics.Translational.Interfaces.Flange_a port[n];
    Modelica.Units.SI.Velocity slip[n];
    Modelica.Units.SI.Acceleration residual[n];
    Modelica.Units.SI.Force reaction[n];
    discrete Integer a(start=0,fixed=true),b(start=0,fixed=true),mask,eligible,leaders,choices;
    Integer mode[n];
  protected
    Boolean nonpositive[n], nonnegative[n];
    Integer incoming[n];
  initial equation
    assert(n>=1 and n<=2 and min(abs(k))>0 and zeroSpeed>0 and abs(W[i,j]-W[j,i])<=0 and ((prefer>=0 and prefer<=n) or (n==2 and prefer==3)),"Bad port calibration");
  equation
    for h in 1:n loop
      mode[h]=if h==i then a else b;
      slip[h]=der(port[h].s);
      nonpositive[h]=slip[h]<=0;
      nonnegative[h]=slip[h]>=0;
      reaction[h]=port[h].f;
      if mode[h]==0 then der(slip[h])=0; else reaction[h]=mode[h]*K[h]; end if;
      loss[h]=reaction[h]*slip[h];
      residual[h]=der(slip[h])-free[h]+sum(W[h,l]*reaction[l] for l in 1:n);
      assert(noEvent(abs(residual[h]/k[h])<=residualLimit),"Mobility mismatch");
      assert(noEvent(abs(reaction[h])<=S[h]*(1+1e-7) and
        (if mode[h]==0 then abs(slip[h]/k[h])<=5*zeroSpeed else mode[h]*slip[h]>=-5*zeroSpeed*abs(k[h]))),"Contact invalid");
    end for;
    // Unused scalar slot is algebraically decoupled and uniquely at rest.
    // Use the same located relations for the trigger and the incoming signs.
    // A stage or the other port's arrest must not erase ongoing sliding.
    when {initial(),change(stage),nonpositive[i],nonnegative[i],nonpositive[j],nonnegative[j]} then
      for h in 1:n loop
        incoming[h]=if initial() then sign(slip[h])
          else if pre(mode[h])>0 and not nonpositive[h] then 1
          else if pre(mode[h])<0 and not nonnegative[h] then -1
          else 0;
      end for;
      (mask,eligible,leaders,a,b,choices)=decide(free[i],if n==1 then 0 else free[j],
        W[i,i],if n==1 then 0 else W[i,j],if n==1 then 1 else W[j,j],
        S[i],if n==1 then 1 else S[j],K[i],if n==1 then 1 else K[j],
        incoming[i],if n==1 then 0 else incoming[j],
        if prefer==3 then 3 else if prefer==0 then 0 else if prefer==i then 1 else 2,allowed);
    end when;
  end Contacts;

  model DryPair "Two physical slip coordinates"
    extends Contacts(final n=2);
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
    DryPair contact(final residualLimit=residualLimit,W=[wA,wB;wB,wC],S=limits,K=sliding,
      free={cA+bA*F,cB+bB*F},stage=stage);
    SI.Force f1=contact.reaction[1],f2=contact.reaction[2];
    SI.Acceleration mismatch[2]=der(contact.slip)-contact.free+contact.W*contact.reaction;
    SI.Energy heat[2](each start=0,each fixed=true);
  equation
    der(heat)=contact.loss;
    assert(noEvent(max(abs(mismatch))<=residualLimit),"PairedFriction: invalid contact response for this state or load");
  end Calibrated;
  annotation(Documentation(info="<html><p>One or two independent scalar slip coordinates with constant symmetric positive definite mobility and fixed positive capacities. Positive reaction opposes positive slip. Supply free acceleration with friction removed. Advance stage on every load or eligibility change. Use a power conserving gear at rotational interfaces. k scales the physical speed tolerance and acceleration residual for signed port transformations.</p>
<p>At zero slip, assess both strict departures and closed static feasibility. The mask includes all instantaneous friction candidates. Intersect with the caller supplied allowed mask before comparing sticking count and normalized reserve. Exact priority ties require explicit choice. prefer=3 explores double sliding whenever feasible. This is a policy. The assembly owns support, rope and other constraints. A surviving instantaneous candidate does not prove a positive duration. No implicit topology changes or impact.</p>
<p>Bits are indexed by 3*(i+1)+j+1 for signs -1,0,1 in selector order. With one port the second sign is zero. See Sollab.Examples.SharedPlank.Motion.</p></html>"));
end PairedFriction;
