'use strict';
const W=Workbench,$=id=>document.getElementById(id), COLORS={A:'#2e67ba',B:'#bc7325',C:'#8b52b5'}, NAMES={moving:'Movable carrier',free:'Rope-end carrier',rack:'Storage rack'};
const BB=[-3.9,5.35,5.95,-3.35], boardEl=$('board');
let shapes=[];
let items=W.copy(W.defaults),spring=W.copy(W.defaultSpring),sol=null,t=0,f=W.frame(items,0,0,spring),playing=false,last=null,raf=0,dragging=null,dragPos=null,board=null,nativePoints={},message='Connecting to OpenModelica…',requestId=0,pending=false,controller=null;
const rect=(x,y,w,h)=>[[x-w/2,y],[x+w/2,y],[x+w/2,y-h],[x-w/2,y-h]], pAdd=(p,x,y)=>[p[0]+x,p[1]+y];
function shapeData(){
 const d=[],line=(a,b,stroke='#6b7b8c',width=2)=>d.push({type:'line',a,b,stroke,width}),circle=(c,r,stroke,fill,width=2)=>d.push({type:'circle',c,r,stroke,fill,width}),poly=(points,stroke,fill,width=1.5)=>d.push({type:'poly',points,stroke,fill,width}),text=(p,text,color='#344a5e',size=12)=>d.push({type:'text',p,text,color,size});
 const g=f.geom,s=W.SCENE,rope='#b38135';
 line([-3.35,4.75],[3.5,4.75],'#93a4b6',5);
 for(const p of g.pulleys.slice(1))line(p.c,[p.c[0],4.75],'#93a4b6',3);
 for(const p of g.pulleys){circle(p.c,p.r,p.moving?'#2e67ba':'#69798b',p.moving?'#d8e9fc':'#e2e8f0');circle(p.c,.045,'#64748b','#64748b',1);text(pAdd(p.c,0,p.moving?.55:-.57),p.id+(p.moving?' · movable':''),'#40566e',12);}
 for(const [a,b] of g.segments)line(a,b,rope,3);
 for(const p of g.arcs)d.push({type:'arc',c:p.c,r:p.r,start:p.start,sweep:p.sweep,stroke:rope,width:3});
 line(g.pulleys[0].c,f.carriers.moving,'#526f8d',2);
 for(const a of ['moving','free']){const [x,y]=f.carriers[a],color=a==='moving'?'#2e67ba':'#a96929';poly(rect(x,y,.82,W.CARRIER_H),color,'#edf2f7');text([x,y+.15],a==='moving'?'M':'m',color,14);circle(f.sockets[a],.095,'#168448','#bbf7d0',2);}
 poly([[3.68,1.85],[5.6,1.85],[5.6,-1.65],[3.68,-1.65]],'#c6d2de','#f3f6fa',1);
 text([4.64,2.08],'STORAGE','#52657b',12);text([4.64,1.53],'Drop here','#64748b',11);
 for(const a of ['moving','free']){let prior=f.sockets[a];for(const b of f.blocks.filter(b=>b.attachment===a)){line(prior,pAdd(b.c,0,W.HALF),'#607488',2);prior=pAdd(b.c,0,-W.HALF);}}
 return d;
}
function blockPos(b){return dragging===b.id&&dragPos?dragPos:b.c;}
function stop(){playing=false;last=null;cancelAnimationFrame(raf);}
function sample(time){
 if(!sol)return Array(11).fill(0);
 const rows=sol.rows;let lo=0,hi=rows.length-1;
 while(hi-lo>1){const m=(hi+lo)>>1;if(rows[m][0]<=time)lo=m;else hi=m;}
 const a=rows[lo],b=rows[hi],u=Math.max(0,Math.min(1,(time-a[0])/(b[0]-a[0])));return a.map((v,i)=>v+u*(b[i]-v));
}
async function recompute(msg){
 stop();t=0;sol=null;f=W.frame(items,0,0,spring);const id=++requestId;pending=true;
 if(controller)controller.abort();controller=new AbortController();
 message=msg+' · Waiting for OMC…';$('backend').textContent='OpenModelica · calculating';$('source').textContent='';$('log').textContent='';syncControls();paint();
 try{
  const r=await fetch('/api/simulate',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({blocks:items,spring}),signal:controller.signal});const j=await r.json();if(id!==requestId)return;if(!r.ok)throw Error(j.error||'Simulation failed');
  if(j.backend!=='OpenModelica'||!Array.isArray(j.rows)||j.rows.length<2||j.fields.join(',')!=='time,qMoving,qFree,vMoving,vFree,aMoving,aFree,tension,springDeflection,springForce,springEnergy'||j.spring?.attachment!==spring.attachment||j.spring?.stiffness!==spring.stiffness)throw Error('Invalid simulation response');
  sol={...j,duration:j.rows.at(-1)[0]};pending=false;message='OMC results ready. Press Run.';$('backend').textContent=j.version+' · '+(j.elapsedMs/1000).toFixed(2)+' s solve';$('source').textContent=j.modelica;$('log').textContent=j.omcLog;paint();
 }catch(e){if(id!==requestId)return;pending=false;sol=null;message='Simulation unavailable. No physics results shown.';$('backend').textContent='OpenModelica · unavailable';$('log').textContent=e.message;paint();}
}
function syncControls(){for(const b of items){$('mass-'+b.id).value=b.mass;$('attach-'+b.id).value=b.attachment;} $('spring-attach').value=spring.attachment;$('spring-k').value=spring.stiffness;$('spring-k').disabled=spring.attachment==='off';$('data').textContent=JSON.stringify({carrierMassKg:W.CARRIER,blocks:items,spring},null,2);}
function finishDrop(id,p){const dest=W.targetAt(p,f),before=items.find(b=>b.id===id).attachment;dragging=null;dragPos=null;if(dest&&dest!==before){items=W.attach(items,id,dest);recompute(`Mass ${id} → ${NAMES[dest]}. Configuration updated.`);}else{message=dest?`Mass ${id} remains on ${NAMES[before]}.`:'No attachment nearby. Mass returned to its original position.';paint();}}
function refreshMetrics(){const totals=W.totals(items),row=sample(t);$('M').textContent=totals.M.toFixed(2)+' kg';$('m').textContent=totals.m.toFixed(2)+' kg';$('T').textContent=sol?row[7].toFixed(3)+' N':'—';$('a').textContent=sol?row[5].toFixed(3)+' m/s²':'—';$('b').textContent=sol?(-row[6]).toFixed(3)+' m/s²':'—';$('spring-deflection').textContent=sol&&spring.attachment!=='off'?row[8].toFixed(3)+' m':'—';$('spring-force').textContent=sol&&spring.attachment!=='off'?row[9].toFixed(3)+' N':'—';$('spring-energy').textContent=sol&&spring.attachment!=='off'?row[10].toFixed(3)+' J':'—';$('err').textContent=sol?(f.length-W.SCENE.L).toExponential(1)+' m':'—';$('tout').textContent=t.toFixed(2)+' s';$('time').max=sol?sol.duration:1;$('time').value=t;$('time').disabled=!sol||pending;$('play').textContent=playing?'Pause':sol&&t>=sol.duration-1e-10?'Replay':'Run';$('play').disabled=!sol||pending||dragging!==null;$('status').textContent=message;}
function paint(){const row=sample(t);f=W.frame(items,row[1],row[2],spring);if(board){shapes=shapeData();board.suspendUpdate();for(const b of f.blocks){if(dragging!==b.id)nativePoints[b.id].setPosition(JXG.COORDS_BY_USER,b.c);}board.unsuspendUpdate();}else drawSVG();refreshMetrics();}
function tick(now){if(!playing||!sol)return;if(last!==null)t=Math.min(sol.duration,t+(now-last)/2000);last=now;if(t>=sol.duration-1e-10){stop();message=sol.stopReason==='travel limit'?'Display travel limit reached (not a collision).':'OMC simulation time horizon reached.';}paint();if(playing)raf=requestAnimationFrame(tick);}
function beginDrag(id){if(dragging)return;stop();dragging=id;dragPos=f.blocks.find(b=>b.id===id).c;message=`Drag mass ${id} to a carrier or storage.`;refreshMetrics();}
function previewDrag(p){dragPos=p;const dest=W.targetAt(p,f);message=dest?`Drop on ${NAMES[dest]}`:'Move toward a green socket, attached mass, or storage';$('status').textContent=message;}
// Native JSXGraph: create the fixed set of geometric objects once. Their coordinates
// are callbacks into the current physical state. Free points are native draggable blocks.
function initNative(){
 boardEl.replaceChildren();board=JXG.JSXGraph.initBoard('board',{boundingbox:BB,axis:false,grid:false,keepaspectratio:true,showNavigation:false,showCopyright:false,pan:{enabled:false},zoom:{enabled:false},resize:{enabled:true}});board.suspendUpdate();
 const pt=fn=>board.create('point',[()=>fn()[0],()=>fn()[1]],{visible:false,withLabel:false,fixed:true});
 const attrs={fixed:true,highlight:false};
 const initial=shapes=shapeData(), get=i=>shapes[i];
 // The number of connector segments depends on mass attachment. Draw three always,
 // using invisible degenerate lines for parked masses. Rest of geometry is invariant.
 const baseCount=initial.length-items.filter(b=>b.attachment!=='rack').length;
 for(let i=0;i<baseCount;i++){
   const s=initial[i],sty={...attrs,strokeColor:s.stroke,strokeWidth:s.width};
   if(s.type==='line')board.create('segment',[pt(()=>get(i).a),pt(()=>get(i).b)],sty);
   else if(s.type==='circle')board.create('circle',[pt(()=>get(i).c),s.r],{...sty,fillColor:s.fill,fillOpacity:1});
   else if(s.type==='poly')board.create('polygon',s.points.map((_,j)=>pt(()=>get(i).points[j])),{...attrs,fillColor:s.fill,fillOpacity:1,vertices:{visible:false},borders:{strokeColor:s.stroke,strokeWidth:s.width,highlight:false}});
   else if(s.type==='arc')board.create('curve',[u=>{const v=get(i);return v.c[0]+v.r*Math.cos(v.start+v.sweep*u);},u=>{const v=get(i);return v.c[1]+v.r*Math.sin(v.start+v.sweep*u);},0,1],sty);
   else if(s.type==='text')board.create('text',[()=>get(i).p[0],()=>get(i).p[1],s.text],{...attrs,display:'internal',anchorX:'middle',anchorY:'middle',fontSize:s.size,strokeColor:s.color});
 }
 // Native spring drawing: one stable set of dependent segments; attaching changes data only.
 for(let i=0;i<f.spring.segments.length;i++)board.create('segment',[pt(()=>f.spring.segments[i][0]),pt(()=>f.spring.segments[i][1])],{...attrs,strokeColor:'#087f75',strokeWidth:2,visible:()=>f.spring.active});
 board.create('text',[()=>f.spring.label[0],()=>f.spring.label[1],'Spring'],{...attrs,strokeColor:'#087f75',display:'internal',fontSize:11,anchorX:'middle',visible:()=>f.spring.active});
 for(const b of items){const id=b.id, block=()=>f.blocks.find(x=>x.id===id),link=()=>{const a=block().attachment;if(a==='rack')return [block().c,block().c];const list=f.blocks.filter(x=>x.attachment===a),j=list.findIndex(x=>x.id===id);return [j===0?f.sockets[a]:pAdd(list[j-1].c,0,-W.HALF),pAdd(block().c,0,W.HALF)];};board.create('segment',[pt(()=>link()[0]),pt(()=>link()[1])],{...attrs,strokeColor:'#607488',strokeWidth:2,visible:()=>block().attachment!=='rack'});
 const p=board.create('point',block().c,{name:'',withLabel:false,face:'square',size:13,strokeColor:COLORS[id],fillColor:COLORS[id],strokeWidth:2,fillOpacity:1,highlightFillColor:COLORS[id],highlightStrokeColor:'#172b46',fixed:false,layer:9});nativePoints[id]=p;
 const label=board.create('text',[()=>p.X(),()=>p.Y(),()=>`${id} ${block().mass}kg`],{...attrs,display:'internal',anchorX:'middle',anchorY:'middle',fontSize:11,strokeColor:'#fff',layer:10});
 // Text must not intercept drags directed at the underlying native point.
 if(label.rendNode)label.rendNode.style.pointerEvents='none';
 p.on('down',()=>beginDrag(id));p.on('drag',()=>{if(dragging===id)previewDrag([p.X(),p.Y()]);});p.on('up',()=>{if(dragging===id){const pos=[p.X(),p.Y()];setTimeout(()=>{if(dragging===id)finishDrop(id,pos);},0);}});
 }
 board.unsuspendUpdate();$('renderer').textContent='Native JSXGraph · v'+(JXG.version||'1.12.2');
}
// Labeled SVG fallback uses precisely the same model and shapes; no JSXGraph claims.
const NS='http://www.w3.org/2000/svg';
function drawSVG(){const svg=document.createElementNS(NS,'svg');svg.setAttribute('viewBox',`${BB[0]} ${-BB[1]} ${BB[2]-BB[0]} ${BB[1]-BB[3]}`);svg.setAttribute('width','100%');svg.setAttribute('height','100%');svg.setAttribute('aria-label','Offline SVG pulley workbench');
 const el=(tag,attrs,txt)=>{const e=document.createElementNS(NS,tag);for(const [k,v] of Object.entries(attrs))e.setAttribute(k,v);if(txt!==undefined)e.textContent=txt;svg.appendChild(e);return e;};
 for(const s of shapeData()){
 if(s.type==='line')el('line',{x1:s.a[0],y1:-s.a[1],x2:s.b[0],y2:-s.b[1],stroke:s.stroke,'stroke-width':s.width,'vector-effect':'non-scaling-stroke','stroke-linecap':'round'});
 else if(s.type==='circle')el('circle',{cx:s.c[0],cy:-s.c[1],r:s.r,stroke:s.stroke,fill:s.fill,'stroke-width':s.width,'vector-effect':'non-scaling-stroke'});
 else if(s.type==='poly')el('polygon',{points:s.points.map(([x,y])=>`${x},${-y}`).join(' '),stroke:s.stroke,fill:s.fill,'stroke-width':s.width,'vector-effect':'non-scaling-stroke'});
 else if(s.type==='arc')el('polyline',{points:Array.from({length:81},(_,j)=>{const a=s.start+s.sweep*j/80;return `${s.c[0]+s.r*Math.cos(a)},${-s.c[1]-s.r*Math.sin(a)}`;}).join(' '),fill:'none',stroke:s.stroke,'stroke-width':s.width,'vector-effect':'non-scaling-stroke'});
 else if(s.type==='text')el('text',{x:s.p[0],y:-s.p[1],fill:s.color,'font-size':.18,'text-anchor':'middle','dominant-baseline':'middle'},s.text);
 }
 if(f.spring.active){for(const [a,b] of f.spring.segments)el('line',{x1:a[0],y1:-a[1],x2:b[0],y2:-b[1],stroke:'#087f75','stroke-width':2,'vector-effect':'non-scaling-stroke'});el('text',{x:f.spring.label[0],y:-f.spring.label[1],fill:'#087f75','font-size':.16,'text-anchor':'middle'},'Spring');}
 const ordered=[...f.blocks.filter(b=>b.id!==dragging),...f.blocks.filter(b=>b.id===dragging)];
 for(const b of ordered){const [x,y]=blockPos(b);el('rect',{x:x-.34,y:-y-W.HALF,width:.68,height:W.HALF*2,rx:.04,fill:COLORS[b.id],stroke:b.id===dragging?'#162a42':COLORS[b.id],'stroke-width':2,'vector-effect':'non-scaling-stroke','data-mass':b.id,style:'cursor:grab'});el('text',{x,y:-y,fill:'white','font-size':.16,'font-weight':'600','text-anchor':'middle','dominant-baseline':'middle','pointer-events':'none'},`${b.id} ${b.mass}kg`);}
 boardEl.replaceChildren(svg);
}
function svgCoords(ev){const svg=boardEl.querySelector('svg'),p=svg.createSVGPoint();p.x=ev.clientX;p.y=ev.clientY;const s=p.matrixTransform(svg.getScreenCTM().inverse());return [s.x,-s.y];}
let pointerId=null;
boardEl.addEventListener('pointerdown',ev=>{if(board||dragging||!ev.isPrimary||ev.button!==0)return;const id=ev.target.getAttribute('data-mass');if(!id)return;ev.preventDefault();pointerId=ev.pointerId;boardEl.setPointerCapture(pointerId);beginDrag(id);previewDrag(svgCoords(ev));drawSVG();});
boardEl.addEventListener('pointermove',ev=>{if(board||!dragging||pointerId!==ev.pointerId)return;ev.preventDefault();previewDrag(svgCoords(ev));drawSVG();});
boardEl.addEventListener('pointerup',ev=>{if(board||!dragging||pointerId!==ev.pointerId)return;const id=dragging,p=svgCoords(ev);pointerId=null;finishDrop(id,p);});
boardEl.addEventListener('pointercancel',ev=>{if(board||pointerId!==ev.pointerId)return;pointerId=null;dragging=null;dragPos=null;message='Drag cancelled.';paint();});
for(const b of items){const div=document.createElement('div');div.className='massrow';div.innerHTML=`<div class="masshead"><span class="dot" style="background:${COLORS[b.id]}"></span>Mass ${b.id}</div><div class="masscontrols"><div><label for="mass-${b.id}">kg</label><input type="number" min="0.5" max="10" step="0.5" id="mass-${b.id}"></div><div><label for="attach-${b.id}">Attachment</label><select id="attach-${b.id}">${W.LOC.map(a=>`<option value="${a}">${NAMES[a]}</option>`).join('')}</select></div></div>`;$('masses').appendChild(div);$('mass-'+b.id).onchange=()=>{try{items=W.setMass(items,b.id,Number($('mass-'+b.id).value));recompute(`Mass ${b.id} changed. Configuration updated.`);}catch(e){message=e.message;syncControls();paint();}};$('attach-'+b.id).onchange=()=>{items=W.attach(items,b.id,$('attach-'+b.id).value);recompute(`Mass ${b.id} → ${NAMES[items.find(x=>x.id===b.id).attachment]}. Configuration updated.`);};}
$('spring-attach').onchange=()=>{spring=W.validateSpring({...spring,attachment:$('spring-attach').value});recompute('Spring connection changed.');};
$('spring-k').onchange=()=>{try{spring=W.validateSpring({...spring,stiffness:Number($('spring-k').value)});recompute('Spring stiffness changed.');}catch(e){message=e.message;syncControls();paint();}};
$('play').onclick=()=>{if(dragging||!sol||pending)return;if(playing){stop();message='Paused';paint();return;}if(t>=sol.duration-1e-10)t=0;playing=true;last=null;message='Running at half speed';paint();raf=requestAnimationFrame(tick);};
$('rewind').onclick=()=>{if(!sol)return;stop();t=0;dragging=null;dragPos=null;message='Rewound; connections preserved.';paint();};
$('retry').onclick=()=>recompute('Retry simulation');
$('restore').onclick=()=>{dragging=null;dragPos=null;items=W.copy(W.defaults);spring=W.copy(W.defaultSpring);recompute('Original configuration restored.');};
$('time').oninput=()=>{if(dragging||!sol)return;stop();t=Number($('time').value);message='Time scrubber';paint();};
try{if(typeof JXG==='undefined')throw Error('JSXGraph unavailable');initNative();}catch(e){console.warn(e);if(board){try{JXG.JSXGraph.freeBoard(board);}catch{}board=null;}$('renderer').textContent='Offline SVG fallback · JSXGraph not loaded';}
syncControls();paint();recompute('Initial configuration');
