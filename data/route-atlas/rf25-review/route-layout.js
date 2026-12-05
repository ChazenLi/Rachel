/* Geometry only: preserve every frozen node/edge; never infer a reaction. */
(function(root){
  'use strict';
  function layout(graph){
    const nodes=graph.nodes, edges=graph.edges;
    const byId=new Map(nodes.map(n=>[n.id,n]));
    if(byId.size!==nodes.length)throw Error('Duplicate graph node');
    const incoming=new Map(nodes.map(n=>[n.id,[]])),outgoing=new Map(nodes.map(n=>[n.id,[]]));
    for(const e of edges){
      if(!byId.has(e.from)||!byId.has(e.to))throw Error('Missing graph endpoint');
      incoming.get(e.to).push(e.from);outgoing.get(e.from).push(e.to);
    }
    const pending=new Map(nodes.map(n=>[n.id,incoming.get(n.id).length]));
    const order=nodes.filter(n=>!pending.get(n.id)).map(n=>n.id);
    for(let i=0;i<order.length;i++)for(const id of outgoing.get(order[i])){
      pending.set(id,pending.get(id)-1);if(!pending.get(id))order.push(id);
    }
    if(order.length!==nodes.length)throw Error('Cyclic graph');
    // Latest possible layer places late inputs near their earliest consumer.
    const tail=new Map();
    for(const id of [...order].reverse())tail.set(id,Math.max(0,...outgoing.get(id).map(to=>tail.get(to)+1)));
    const last=Math.max(0,...tail.values()),rank=new Map(order.map(id=>[id,last-tail.get(id)]));
    const vertices=new Map(nodes.map(n=>[n.id,{id:n.id,rank:rank.get(n.id),real:true,before:[],after:[]}]));
    const paths=edges.map((e,i)=>{
      const ids=[e.from];
      for(let r=rank.get(e.from)+1;r<rank.get(e.to);r++){
        const id='__edge_'+i+'_'+r;vertices.set(id,{id,rank:r,real:false,before:[],after:[]});ids.push(id);
      }
      ids.push(e.to);
      for(let j=1;j<ids.length;j++){vertices.get(ids[j-1]).after.push(ids[j]);vertices.get(ids[j]).before.push(ids[j-1]);}
      return {...e,ids};
    });
    const layers=Array.from({length:last+1},()=>[]);
    for(const v of vertices.values())layers[v.rank].push(v);
    const ordinal=new Map();const index=()=>layers.forEach(layer=>layer.forEach((v,i)=>ordinal.set(v.id,i)));
    index();
    // Alternating barycentres group adjacent branches and reduce crossings.
    for(let pass=0;pass<12;pass++){
      const forward=pass%2===0;
      for(const layer of forward?layers:[...layers].reverse()){
        const bary=v=>{const ids=forward?v.before:v.after;return ids.length?ids.reduce((s,id)=>s+ordinal.get(id),0)/ids.length:ordinal.get(v.id);};
        layer.sort((a,b)=>bary(a)-bary(b)||ordinal.get(a.id)-ordinal.get(b.id));index();
      }
    }
    const half=v=>v.real?82:6,gap=24;
    for(const layer of layers){let y=0;for(const v of layer){v.y=y+half(v);y+=2*half(v)+gap;}}
    // Align connected structures, preserving ordering and nonoverlap per layer.
    for(let pass=0;pass<32;pass++)for(const layer of pass%2?layers:[...layers].reverse()){
      if(!layer.length)continue;
      const desired=layer.map(v=>{
        const ids=[...v.before,...v.after];return ids.length?ids.reduce((sum,id)=>sum+vertices.get(id).y,0)/ids.length:v.y;
      });
      for(let i=0;i<layer.length;i++)layer[i].y=Math.max(desired[i],i?layer[i-1].y+half(layer[i-1])+half(layer[i])+gap:-Infinity);
      const offset=layer.reduce((sum,v,i)=>sum+v.y-desired[i],0)/layer.length;
      for(const v of layer)v.y-=offset;
    }
    const top=Math.min(0,...[...vertices.values()].map(v=>v.y-half(v)));
    const positions={};
    for(const v of vertices.values()){v.x=32+v.rank*370;v.y=v.y-top+32;if(v.real)positions[v.id]={x:v.x,y:v.y-82,width:216,height:164,rank:v.rank};}
    const routed=paths.map(e=>{
      const first=vertices.get(e.from),end=vertices.get(e.to);
      const points=[{x:first.x+216,y:first.y},...e.ids.slice(1,-1).flatMap(id=>[{x:vertices.get(id).x-104,y:vertices.get(id).y},{x:vertices.get(id).x+216,y:vertices.get(id).y}]),{x:end.x-104,y:end.y}];
      return {from:e.from,to:e.to,points};
    });
    return {positions,edges:routed,width:32+last*370+248,height:Math.max(0,...[...vertices.values()].map(v=>v.y+half(v)))+32};
  }
  const api={layout};if(typeof module==='object'&&module.exports)module.exports=api;else root.RF25RouteLayout=api;
})(globalThis);
