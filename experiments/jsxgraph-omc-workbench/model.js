/* Data-only mass attachment model, independent of renderer. */
(function(root){'use strict';
const E=typeof module==='object'&&module.exports?require('./geometry.js'):root.PulleyLab;
const SCENE=E.compile({...E.presets['Rectangular return']});
const CARRIER=0.5, LOC=['moving','free','rack'];
const defaults=[{id:'A',mass:3,attachment:'moving'},{id:'B',mass:2,attachment:'free'},{id:'C',mass:6,attachment:'rack'}];
const copy=x=>JSON.parse(JSON.stringify(x));
const defaultSpring={attachment:'off',stiffness:60};
function validateSpring(s){if(!s||!['off','moving','free'].includes(s.attachment)||!Number.isFinite(s.stiffness)||s.stiffness<1||s.stiffness>200)throw Error('Spring stiffness must be 1–200 N/m; choose a valid attachment');return {attachment:s.attachment,stiffness:s.stiffness};}
function validate(items){if(!Array.isArray(items)||items.length!==3||new Set(items.map(b=>b.id)).size!==3||items.some(b=>!['A','B','C'].includes(b.id)||!LOC.includes(b.attachment)||!Number.isFinite(b.mass)||b.mass<.5||b.mass>10))throw Error('Expected three distinct masses, 0.5–10 kg, on valid attachments');return items;}
function totals(items){validate(items);return {M:CARRIER+items.filter(x=>x.attachment==='moving').reduce((s,b)=>s+b.mass,0),m:CARRIER+items.filter(x=>x.attachment==='free').reduce((s,b)=>s+b.mass,0)};}
function attach(items,id,attachment){return validate(items.map(b=>b.id===id?{...b,attachment}:b));}
function setMass(items,id,mass){return validate(items.map(b=>b.id===id?{...b,mass}:b));}
const STEP=.53, HALF=.23, CARRIER_H=.24;
function frame(items,q,freeQ,spring=defaultSpring){const geom=E.route(SCENE,q,freeQ);const carriers={moving:geom.loads[0].c,free:geom.loads[1].c};const rank={moving:0,free:0};const blocks=items.map((b,i)=>{const a=b.attachment;if(a==='rack')return {...b,c:[4.65,.95-i*.91]};const [x,y]=carriers[a],j=rank[a]++;return {...b,c:[x,y-CARRIER_H-HALF-.07-j*STEP]};});const sockets=Object.fromEntries(['moving','free'].map(a=>{const [x,y]=carriers[a];return [a,[x,y-CARRIER_H-.045]];}));sockets.rack=[4.65,1.64];return {geom,carriers,blocks,sockets,length:geom.length,spring:springFrame(spring,carriers)};}
// Drawing only: fixed support and rigid lateral bracket; signed vertical deflection
// comes from the OMC carrier position. No spring dynamics are evaluated here.
function springFrame(spring,carriers){validateSpring(spring);const a=spring.attachment,active=a!=='off';const [cx,cy]=carriers[active?a:'moving'];const x=cx+(a==='free'?.83:-.83),y=cy-CARRIER_H/2,base=-3.05;
 const points=[[x,base],[x,base+(y-base)*.12]];for(let i=1;i<=12;i++)points.push([x+(i%2?.12:-.12),base+(y-base)*(.12+.76*i/13)]);points.push([x,base+(y-base)*.88],[x,y]);
 const segments=points.slice(1).map((p,i)=>[points[i],p]);segments.push([[x,y],[cx,y]],[[x-.26,base],[x+.26,base]]);
 for(let i=-1;i<=1;i++)segments.push([[x+i*.17,base],[x+i*.17-.1,base-.11]]);
 return {active,segments,label:[x,y+.2]};}

function targetAt(p,f){const [x,y]=p; if(x>=3.65&&x<=5.65&&y>=-1.65&&y<=1.95)return 'rack';let best=null,d=Infinity;for(const a of ['moving','free']){const candidates=[f.sockets[a],...f.blocks.filter(b=>b.attachment===a).map(b=>b.c)];for(const c of candidates){const dist=Math.hypot(x-c[0],y-c[1]);if(dist<.70&&dist<d){d=dist;best=a;}}}return best;}
const api={SCENE,CARRIER,CARRIER_H,HALF,STEP,LOC,defaults,defaultSpring,copy,validate,validateSpring,totals,attach,setMass,frame,targetAt};if(typeof module==='object'&&module.exports)module.exports=api;else root.Workbench=api;
})(typeof globalThis==='undefined'?this:globalThis);
