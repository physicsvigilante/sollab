/* Spring geometry only: no dynamics solved. Run with node test_geometry.js. */
'use strict';
const assert=require('node:assert/strict'), W=require('./model.js');
let n=0;
for (const a of ['off','moving','free']) for (let i=0;i<=1000;i++) {
 const q=-.6+1.4*i/1000, spring={attachment:a,stiffness:60};
 const f=W.frame(W.defaults,q,-2*q,spring), f0=W.frame(W.defaults,0,0,spring);
 assert.equal(f.spring.active,a!=='off');
 assert.equal(f.spring.segments.length,f0.spring.segments.length);
 assert(f.spring.segments.flat(2).every(Number.isFinite));
 assert(Math.abs(f.length-W.SCENE.L)<1e-8);
 if(a!=='off'){
  const [,top]=f.spring.segments[14], [,top0]=f0.spring.segments[14];
  assert(Math.abs(top[1]-top0[1]-(a==='moving'?q:-2*q))<1e-8);
  assert.deepEqual(f.spring.segments[0][0], f0.spring.segments[0][0]);
  assert.deepEqual(f.spring.segments[15][0],top);
  assert.deepEqual(f.spring.segments[15][1],[f.carriers[a][0],f.carriers[a][1]-W.CARRIER_H/2]);
 }
 n++;
}
console.log(`${n} geometry states passed`);
