/* Narrow reusable ideal-pulley adapter. Geometry in metres, y up. */
(function(root){'use strict';
const TAU=2*Math.PI, EPS=1e-8, add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]], mul=(a,k)=>[a[0]*k,a[1]*k], dot=(a,b)=>a[0]*b[0]+a[1]*b[1], norm=a=>Math.hypot(...a), J=a=>[-a[1],a[0]], cross=(a,b)=>a[0]*b[1]-a[1]*b[0], mod=a=>((a%TAU)+TAU)%TAU;
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const num=(x)=>typeof x==='number'&&Number.isFinite(x), pair=p=>Array.isArray(p)&&p.length===2&&p.every(num);
function tangent(A,B){ // orientation +1 = CCW, -1 = CW
  const D=sub(B.c,A.c), L=norm(D), kA=-A.s*A.r,kB=-B.s*B.r;
  assert(L>Math.abs(kA-kB)+EPS,'No nondegenerate common tangent');
  const e=mul(D,1/L),h=(kA-kB)/L,n=add(mul(e,h),mul(J(e),Math.sqrt(1-h*h)));
  return [add(A.c,mul(n,kA)),add(B.c,mul(n,kB))];
}
function route(scene,q,freeQ=-2*q){
  const p=scene.pulleys.map((p,i)=>({...p,c:add(p.c,[0,i===0?q:0])}));
  const end=add(scene.free,[0,freeQ]);
  const nodes=[{c:scene.anchor,r:0,s:0},...p,{c:end,r:0,s:0}];
  const segments=nodes.slice(0,-1).map((n,i)=>tangent(n,nodes[i+1]));
  const arcs=p.map((p,i)=>{const a=sub(segments[i][1],p.c),b=sub(segments[i+1][0],p.c),start=Math.atan2(a[1],a[0]);const angle=mod(p.s*(Math.atan2(b[1],b[0])-start));return {...p,start,sweep:p.s*angle};});
  const loads=[{c:add(scene.load,[0,q]),mass:scene.M,id:'M'},{c:end,mass:scene.m,id:'m'}];
  return {pulleys:p,segments,arcs,loads,length:segments.reduce((a,[u,v])=>a+norm(sub(v,u)),0)+arcs.reduce((a,p)=>a+p.r*Math.abs(p.sweep),0)};
}
function distanceSegment(p,a,b){const v=sub(b,a);const t=Math.max(0,Math.min(1,dot(sub(p,a),v)/dot(v,v)));return norm(sub(p,add(a,mul(v,t))));}
function intersects(a,b,c,d){ // includes touching and collinear overlap
  const ab=sub(b,a),cd=sub(d,c),w=sub(c,a),den=cross(ab,cd);
  if(Math.abs(den)<EPS){if(Math.abs(cross(ab,w))>EPS)return false;const t=dot(w,ab)/dot(ab,ab),u=dot(sub(d,a),ab)/dot(ab,ab);return Math.max(0,Math.min(t,u))<=Math.min(1,Math.max(t,u))+EPS;}
  const t=cross(w,cd)/den,u=cross(w,ab)/den;return t>=-EPS&&t<=1+EPS&&u>=-EPS&&u<=1+EPS;
}
function rectDistance(p,load){const [x,y]=load.c;return Math.hypot(Math.max(0,Math.abs(p[0]-x)-0.34),Math.max(0,p[1]-y,y-0.62-p[1]));}
function validateFrame(scene,q){
  const g=route(scene,q), n=g.pulleys.length;
  for(let i=0;i<n;i++){
    for(let j=i+1;j<n;j++)assert(norm(sub(g.pulleys[i].c,g.pulleys[j].c))>g.pulleys[i].r+g.pulleys[j].r+0.025,'Pulleys overlap or lack clearance');
    const p=g.pulleys[i];assert(Math.abs(g.arcs[i].sweep)>EPS,'Degenerate pulley wrap');
    for(let k=0;k<g.segments.length;k++)assert(distanceSegment(p.c,...g.segments[k])>=p.r-1e-7,'Rope crosses a pulley');
    for(const l of g.loads)assert(rectDistance(p.c,l)>p.r+0.025,'Load reaches a pulley');
  }
  for(let i=0;i<g.segments.length;i++)for(let j=i+1;j<g.segments.length;j++)assert(!intersects(...g.segments[i],...g.segments[j]),'Rope crosses itself');
  // Fixed path plus exactly three vertical variable segments. No oblique load support allowed.
  for(const [i,sign] of [[0,-1],[1,1],[n,-1]]){const d=sub(g.segments[i][1],g.segments[i][0]);assert(Math.abs(d[0])<1e-7&&sign*d[1]>0.025,'Expected vertical rope leg');}
  const [a,b]=g.loads;assert(Math.abs(a.c[0]-b.c[0])>0.70||Math.abs(a.c[1]-b.c[1])>0.64,'Loads overlap');
  // Check straight rope segments against both load rectangles (free rope may end at m).
  for(let i=0;i<g.segments.length;i++)for(const [j,l] of g.loads.entries()){
    const [x,y]=l.c;const r=[[x-.34,y],[x+.34,y],[x+.34,y-.62],[x-.34,y-.62]];
    const [u,v]=g.segments[i]; if(i===n&&j===1)continue;
    const inside=p=>p[0]>=x-.34-EPS&&p[0]<=x+.34+EPS&&p[1]<=y+EPS&&p[1]>=y-.62-EPS;
    assert(!inside(u)&&!inside(v)&&!r.some((p,k)=>intersects(u,v,p,r[(k+1)%4])),'Rope crosses a load');
  }
  return g;
}
function compile(input){
  assert(input&&typeof input==='object','Input must be an object');
  const {M=3,m=2,radius:r=.35,movable,firstFixedY,redirects,side=1,travel=[-.6,.8],g=9.81,turns}=input;
  assert(num(M)&&M>0&&M<=100&&num(m)&&m>0&&m<=100,'Masses must be in (0,100] kg');
  assert(num(g)&&g>0&&g<=100,'Invalid gravity');assert(num(r)&&r>=.1&&r<=1,'Radius must be 0.1–1 m');
  assert(pair(movable)&&num(firstFixedY)&&[1,-1].includes(side),'Provide movable, firstFixedY and side (+1 or -1)');
  assert(Array.isArray(redirects)&&redirects.length<=5&&redirects.every(pair),'Provide 0–5 additional fixed pulley centers');
  assert(pair(travel)&&travel[0]<0&&travel[1]>0&&travel[1]-travel[0]<=5,'Travel must straddle zero and span at most 5 m');
  assert([movable,...redirects,[movable[0]+2*r*side,firstFixedY]].flat().every(x=>Math.abs(x)<=20),'Coordinates must be within ±20 m');
  if(turns!==undefined)assert(Array.isArray(turns)&&turns.length===redirects.length&&turns.every(s=>s===1||s===-1),'turns must provide +1 (CCW) or -1 (CW) for each redirect');
  const fixed=[[movable[0]+side*2*r,firstFixedY],...redirects];
  const anchor=[movable[0]-side*r,Math.max(...fixed.map(p=>p[1]),movable[1])+r+.6];
  const load=[movable[0],movable[1]-r-.28]; const candidates=[];const reasons=new Set();
  for(let mask=0;mask<(turns?1:2**redirects.length);mask++){
    const senses=turns||redirects.map((_,i)=>((mask>>i)&1)?1:-1);
    const pulleys=[movable,...fixed].map((c,i)=>({c:[...c],r,s:i===0?side:i===1?-side:senses[i-2],id:i===0?'P'+(fixed.length+1):'P'+i,moving:i===0}));
    const last=pulleys.at(-1),free=[last.c[0]-last.s*r,last.c[1]-Math.max(2.0,-2*travel[0]+r+.25)];
    const scene={M,m,g,r,anchor,load,free,pulleys,travel:[...travel],senses};
    try{const L=validateFrame(scene,0).length;for(let i=0;i<=100;i++){const q=travel[0]+(travel[1]-travel[0])*i/100;assert(Math.abs(validateFrame(scene,q).length-L)<1e-7,'Rope length is not invariant');}candidates.push({...scene,L});}catch(e){reasons.add(e.message);}
  }
  assert(candidates.length,`No admissible route in this prototype: ${[...reasons].join('; ')}`);
  candidates.sort((a,b)=>a.L-b.L);return {...candidates[0],validRoutes:candidates.length};
}
const presets={
  'Rectangular return':{M:3,m:2,radius:.35,movable:[-2.5,1],firstFixedY:3.8,redirects:[[2.8,3.8],[.95,3.1]]},
  'Angled return':{M:5,m:2,radius:.35,movable:[-2.5,1],firstFixedY:4.1,redirects:[[3.15,4.1],[1.2,2.8]]},
  'Mirrored layout':{M:4,m:2,radius:.35,movable:[2.5,1],firstFixedY:3.8,redirects:[[-2.8,3.8],[-.95,3.1]],side:-1},
  'Two pulleys (control)':{M:3,m:2,radius:.35,movable:[-1,1],firstFixedY:3.8,redirects:[]}
};
const api={compile,route,presets,validateFrame};if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.PulleyLab=api;
})(typeof globalThis!=='undefined'?globalThis:this);
