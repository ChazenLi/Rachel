/* View-only camera. It never edits structures, dependencies or review answers. */
(function(root){
  'use strict';
  function mount(map,{select,changed,initial}={}){
    const pane=map.querySelector('.graph-scroll'),svg=pane.querySelector('svg'),extent={width:svg.viewBox.baseVal.width,height:svg.viewBox.baseVal.height};
    const world=document.createElementNS('http://www.w3.org/2000/svg','g');world.classList.add('map-world');
    [...svg.children].filter(n=>n.tagName.toLowerCase()!=='defs').forEach(n=>world.append(n));svg.append(world);
    let w=pane.clientWidth||Math.max(320,map.clientWidth),h=pane.clientHeight||340,s=1,x=0,y=0,mode='fit',gesture=null,suppressClick=false;
    const pointers=new Map(),abort=new AbortController(),on=(el,type,fn,opts={})=>el.addEventListener(type,fn,{...opts,signal:abort.signal});
    const snapshot=()=>({scale:s,cx:(w/2-x)/s,cy:(h/2-y)/s,mode});
    function draw(){
      svg.setAttribute('width',w);svg.setAttribute('height',h);svg.setAttribute('viewBox',`0 0 ${w} ${h}`);world.setAttribute('transform',`translate(${x} ${y}) scale(${s})`);
      map.querySelector('[data-map-scale]').textContent=Math.round(s*100)+'%';
      const range=map.querySelector('[data-map-range]');if(range)range.value=Math.round(s*100);
      map.querySelector('[data-map-action="minus"]')?.toggleAttribute('disabled',s<=.02);
      map.querySelector('[data-map-action="plus"]')?.toggleAttribute('disabled',s>=4);
      changed?.(snapshot());
    }
    function fit(){mode='fit';s=Math.max(.02,Math.min(1,(w-24)/extent.width,(h-24)/extent.height));x=(w-extent.width*s)/2;y=(h-extent.height*s)/2;draw();}
    function zoom(scale,anchor={x:w/2,y:h/2}){const next=Math.max(.02,Math.min(4,scale));x=anchor.x-(anchor.x-x)*next/s;y=anchor.y-(anchor.y-y)*next/s;s=next;mode='manual';draw();}
    function center(id){const node=[...world.querySelectorAll('.node')].find(n=>n.dataset.selectNode===id);if(!node)return;const pos=node.transform.baseVal.consolidate().matrix,box=node.getBBox();x=w/2-(pos.e+box.x+box.width/2)*s;y=h/2-(pos.f+box.y+box.height/2)*s;mode='manual';draw();}
    function focus(ids){
      const nodes=[...world.querySelectorAll('.node')].filter(n=>ids.includes(n.dataset.selectNode));if(!nodes.length)return;
      const boxes=nodes.map(n=>{const p=n.transform.baseVal.consolidate().matrix;return {x:p.e-110,y:p.f,width:326,height:164};});
      const left=Math.min(...boxes.map(b=>b.x)),top=Math.min(...boxes.map(b=>b.y)),right=Math.max(...boxes.map(b=>b.x+b.width)),bottom=Math.max(...boxes.map(b=>b.y+b.height));
      s=Math.max(.02,Math.min(1,(w-24)/(right-left),(h-24)/(bottom-top)));x=w/2-(left+right)*s/2;y=h/2-(top+bottom)*s/2;mode='manual';draw();
    }
    function resize(){const nw=pane.clientWidth,nh=pane.clientHeight;if(!nw||!nh||nw===w&&nh===h)return;const dx=nw-w,dy=nh-h;w=nw;h=nh;if(mode==='fit')fit();else{x+=dx/2;y+=dy/2;draw();}}
    function restore(v){s=v.scale;mode=v.mode;x=w/2-v.cx*s;y=h/2-v.cy*s;draw();}
    const observer=new ResizeObserver(resize);observer.observe(pane);
    const local=e=>{const r=pane.getBoundingClientRect();return {x:e.clientX-r.left-pane.clientLeft,y:e.clientY-r.top-pane.clientTop};};
    on(pane,'wheel',e=>{e.preventDefault();const unit=e.deltaMode===1?16:e.deltaMode===2?h:1;zoom(s*Math.exp(-Math.max(-300,Math.min(300,e.deltaY*unit))*.0025),local(e));},{passive:false});
    on(pane,'pointerdown',e=>{
      if(e.button!==0)return;e.preventDefault();pane.focus({preventScroll:true});const point=local(e);pointers.set(e.pointerId,point);pane.setPointerCapture(e.pointerId);
      if(pointers.size===1)gesture={start:point,x,y,node:e.target.closest('[data-select-node]')?.dataset.selectNode,moved:false};
      if(pointers.size===2){const [a,b]=[...pointers.values()];gesture={pinch:true,moved:true,distance:Math.hypot(a.x-b.x,a.y-b.y),scale:s,center:{x:(a.x+b.x)/2,y:(a.y+b.y)/2},x,y};}
      pane.classList.add('panning');
    });
    on(pane,'pointermove',e=>{
      if(!pointers.has(e.pointerId)||!gesture)return;const p=local(e);pointers.set(e.pointerId,p);
      if(pointers.size>=2&&gesture.pinch){const [a,b]=[...pointers.values()],mid={x:(a.x+b.x)/2,y:(a.y+b.y)/2};const next=Math.max(.02,Math.min(4,gesture.scale*Math.hypot(a.x-b.x,a.y-b.y)/Math.max(1,gesture.distance)));x=mid.x-(gesture.center.x-gesture.x)*next/gesture.scale;y=mid.y-(gesture.center.y-gesture.y)*next/gesture.scale;s=next;mode='manual';draw();return;}
      if(gesture.pinch)return;const dx=p.x-gesture.start.x,dy=p.y-gesture.start.y;
      if(Math.hypot(dx,dy)>5)gesture.moved=true;
      if(gesture.moved){x=gesture.x+dx;y=gesture.y+dy;mode='manual';draw();}
    });
    function end(e){
      if(!pointers.has(e.pointerId))return;pointers.delete(e.pointerId);suppressClick=true;
      if(!pointers.size){if(e.type==='pointerup'&&gesture&&!gesture.moved&&gesture.node)select?.(gesture.node);gesture=null;pane.classList.remove('panning');}
      else{const p=[...pointers.values()][0];gesture={start:p,x,y,moved:true};}
    }
    on(pane,'pointerup',end);on(pane,'pointercancel',end);
    on(pane,'click',e=>{if(suppressClick&&e.detail!==0){e.preventDefault();e.stopImmediatePropagation();}suppressClick=false;},{capture:true});
    on(pane,'dblclick',e=>{e.preventDefault();zoom(s*1.5,local(e));});
    on(pane,'keydown',e=>{if(e.target!==pane)return;const moves={ArrowLeft:[70,0],ArrowRight:[-70,0],ArrowUp:[0,70],ArrowDown:[0,-70]};if(moves[e.key]){e.preventDefault();x+=moves[e.key][0];y+=moves[e.key][1];mode='manual';draw();}else if(['+','=','-','0'].includes(e.key)){e.preventDefault();e.key==='0'?fit():zoom(s*(e.key==='-'?1/1.25:1.25));}});
    if(initial)restore(initial);else fit();
    return {fit,zoom,center,focus,snapshot,restore,hold(){mode='manual';draw();},destroy(){abort.abort();observer.disconnect();}};
  }
  root.RF25ReaderCamera={mount};
})(globalThis);
