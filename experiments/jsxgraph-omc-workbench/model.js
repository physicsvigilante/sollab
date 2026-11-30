/* Data-only mass attachment model, independent of renderer. */
(function(root){'use strict';
const E=typeof module==='object'&&module.exports?require('./geometry.js'):root.PulleyLab;
const SCENE=E.compile({...E.presets['Rectangular return']});
const CARRIER=0.5, LOC=['moving','free','rack'];
const defaults=[{id:'A',mass:3,attachment:'moving'},{id:'B',mass:2,attachment:'free'},{id:'C',mass:6,attachment:'rack'}];
const copy=x=>JSON.parse(JSON.stringify(x));
function validate(items){if(!Array.isArray(items)||items.length!==3||new Set(items.map(b=>b.id)).size!==3||items.some(b=>!['A','B','C'].includes(b.id)||!LOC.includes(b.attachment)||!Number.isFinite(b.mass)||b.mass<.5||b.mass>10))throw Error('Expected three distinct masses, 0.5–10 kg, on valid attachments');return items;}
function totals(items){validate(items);return {M:CARRIER+items.filter(x=>x.attachment==='moving').reduce((s,b)=>s+b.mass,0),m:CARRIER+items.filter(x=>x.attachment==='free').reduce((s,b)=>s+b.mass,0)};}
function attach(items,id,attachment){return validate(items.map(b=>b.id===id?{...b,attachment}:b));}
function setMass(items,id,mass){return validate(items.map(b=>b.id===id?{...b,mass}:b));}
const STEP=.53, HALF=.23, CARRIER_H=.24;
function frame(items,q,freeQ){const geom=E.route(SCENE,q,freeQ);const carriers={moving:geom.loads[0].c,free:geom.loads[1].c};const rank={moving:0,free:0};const blocks=items.map((b,i)=>{const a=b.attachment;if(a==='rack')return {...b,c:[4.65,.95-i*.91]};const [x,y]=carriers[a],j=rank[a]++;return {...b,c:[x,y-CARRIER_H-HALF-.07-j*STEP]};});const sockets=Object.fromEntries(['moving','free'].map(a=>{const [x,y]=carriers[a];return [a,[x,y-CARRIER_H-.045]];}));sockets.rack=[4.65,1.64];return {geom,carriers,blocks,sockets,length:geom.length};}
function targetAt(p,f){const [x,y]=p; if(x>=3.65&&x<=5.65&&y>=-1.65&&y<=1.95)return 'rack';let best=null,d=Infinity;for(const a of ['moving','free']){const candidates=[f.sockets[a],...f.blocks.filter(b=>b.attachment===a).map(b=>b.c)];for(const c of candidates){const dist=Math.hypot(x-c[0],y-c[1]);if(dist<.70&&dist<d){d=dist;best=a;}}}return best;}
const api={SCENE,CARRIER,CARRIER_H,HALF,STEP,LOC,defaults,copy,validate,totals,attach,setMass,frame,targetAt};if(typeof module==='object'&&module.exports)module.exports=api;else root.Workbench=api;
})(typeof globalThis==='undefined'?this:globalThis);
