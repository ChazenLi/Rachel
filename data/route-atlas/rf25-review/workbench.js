'use strict';
(async function() {
  const {cases,binding}=RF25_DATA, C=RF25, $=id=>document.getElementById(id);
  const key='RF25:workbench:'+binding.package_id, session=crypto.randomUUID();
  let response=C.fresh(cases,binding), locked=null, current=cases[0].case_id, candidate=cases[0].candidates[0]?.candidate_label;
  let lang='zh', blocked=false, lastRaw=null, folder=null, folderRaw=null, siOpen=false, siPinned=false, queue=Promise.resolve();
  const t=(zh,en)=>lang==='zh'?zh:en;
  const esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const policy=binding.review_policy,labels=Object.fromEntries(Object.entries(policy.dimensions).map(([k,v])=>[k,v.label]));
  const riskLabels={connectivity:['连接关系','Connectivity'],atom_source:['原子来源','Atom sources'],stereochemistry:['立体化学','Stereochemistry'],coordination:['配位表示','Coordination'],selectivity:['选择性','Selectivity'],compatibility:['官能团兼容','Compatibility'],protection:['保护策略','Protection'],isolation:['分离纯化','Isolation'],starting_material:['起始物','Starting materials'],missing_conditions:['条件缺失','Missing conditions'],other:['其他','Other']};
  const stepOptions=policy.step_assessment.options;
  const nativeFields={reagents:['试剂','Reagents'],catalysts:['催化剂','Catalysts'],solvents:['溶剂','Solvents'],temperature:['温度','Temperature'],time:['时间','Time'],equivalents:['当量','Equivalents'],atmosphere:['气氛','Atmosphere'],operations:['操作','Operations']};
  const dec={yes:['推进','Advance'],uncertain:['待确认','Uncertain'],no:['不推进','Do not advance']};
  const suff={sufficient:['信息充分','Sufficient'],partly_missing:['部分不足','Partly missing'],critically_missing:['关键不足','Critically missing']};
  const say=pair=>t(...pair), caseNow=()=>cases.find(c=>c.case_id===current), routeNow=()=>caseNow().candidates.find(x=>x.candidate_label===candidate);
  const review=()=>response.cases[current].candidate_reviews[candidate];
  function notify(message,error=false){$(error?'error':'status').textContent=message;if(error)$('error').hidden=false;}
  function fail(e){notify(e.message||String(e),true);}
  function enqueue(fn){queue=queue.then(fn).catch(fail);return queue;}
  function writable(){if(locked||blocked)throw Error(t('当前为只读：已锁定或存在保存冲突。','Read-only: locked or storage conflict.'));}
  function disable(){document.querySelectorAll('[data-edit]').forEach(el=>el.disabled=!!locked||blocked);$('assignment').disabled=!!locked||blocked;$('lock').textContent=locked?t('重新导出锁定答卷','Re-export locked answer'):t('最终锁定与导出','Lock & export');}
  function download(value,name){const a=document.createElement('a'),url=URL.createObjectURL(new Blob([JSON.stringify(value,null,2)],{type:'application/json'}));a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
  async function save(){
    if(blocked)throw Error('保存已停止，请先下载进度备份并重新打开 / Save blocked; download backup');
    const env=await C.progress(response,locked,cases,binding),raw=JSON.stringify(env);
    try {
      const existing=localStorage.getItem(key);
      if(existing!==lastRaw)throw Error('另一页面已修改本评审进度；已停止覆盖，请下载本页备份后重新打开。 / Another tab changed progress.');
      if(existing)localStorage.setItem(key+':previous',existing);
      localStorage.setItem(key,raw);lastRaw=raw;
    } catch(e){blocked=true;disable();throw e;}
    notify(t('已保存到此浏览器 · ','Saved in this browser · ')+new Date().toLocaleTimeString());
    for(const c of cases){const b=document.querySelector(`[data-case="${c.case_id}"]`);if(!b)continue;const row=response.cases[c.case_id],done=c.candidates.filter(x=>C.candidateComplete(c,row,x.candidate_label)).length;b.innerHTML=`${c.case_id}<br>${c.candidates.length?`${done}/${c.candidates.length} ${t('已填','filled')}`:t('仅覆盖','Coverage only')}`;}
    if(folder)await saveFolder(raw);
  }
  async function folderRead(name){try{return await (await folder.getFileHandle(name)).getFile().then(f=>f.text());}catch(e){if(e.name==='NotFoundError')return null;throw e;}}
  async function folderWrite(name,raw){const handle=await folder.getFileHandle(name,{create:true}),stream=await handle.createWritable();await stream.write(raw);await stream.close();}
  async function saveFolder(raw){
    if(await folder.queryPermission({mode:'readwrite'})!=='granted')throw Error('文件夹权限失效；浏览器备份已保存，请重新连接或下载进度。');
    const name=binding.package_id+'.current.json',existing=await folderRead(name);
    if(existing!==folderRaw){folder=null;throw Error('文件夹文件已被修改或删除，停止覆盖；本页浏览器备份仍保留。');}
    if(existing)await folderWrite(binding.package_id+'.previous.json',existing);
    await folderWrite(binding.package_id+'.session-'+session+'.json',raw);
    await folderWrite(name,raw);folderRaw=raw;notify(t('浏览器与评审文件夹均已保存','Saved to browser and review folder'));
  }
  async function rememberHandle(handle){
    const db=await new Promise((resolve,reject)=>{const r=indexedDB.open('RF25-workbench-folders',1);r.onupgradeneeded=()=>r.result.createObjectStore('handles');r.onsuccess=()=>resolve(r.result);r.onerror=()=>reject(r.error);});
    try {return await new Promise((resolve,reject)=>{const tx=db.transaction('handles',handle?'readwrite':'readonly'),s=tx.objectStore('handles'),r=handle?s.put(handle,binding.package_id):s.get(binding.package_id);r.onsuccess=()=>resolve(r.result);r.onerror=()=>reject(r.error);});}finally{db.close();}
  }
  function options(values,value){return '<option value="">'+t('未填写','Unanswered')+'</option>'+Object.entries(values).map(([k,v])=>`<option value="${k}" ${k===value?'selected':''}>${esc(say(v))}</option>`).join('');}
  function image(m,role=''){return `<figure class="molecule"><img src="${esc(m.image)}" data-zoom alt="${esc(role+' '+(m.molecule_id||''))}"><figcaption>${esc(m.molecule_id||'')} ${esc(role)}</figcaption></figure>`;}
  let graphSerial=0;
  const cameras=new Map(),readerViews=new Map(),siViews=new Map(),routeSelections=new Map(),reactionViews=new Map();
  let readerSI=false,readerReturn=null,readingFrame=null,pendingJump=null;
  const viewStorageKey=key+':view';
  let viewTimer=null,restoredScroll=0;
  function persistView(){
    clearTimeout(viewTimer);
    try{localStorage.setItem(viewStorageKey,JSON.stringify({current,candidate,lang,width:Number($('width').value),siOpen,siPinned,scrollY:window.scrollY,readerViews:[...readerViews],siViews:[...siViews],routeSelections:[...routeSelections],reactionViews:[...reactionViews]}));}catch(e){/* View preferences never block answer saving. */}
  }
  function scheduleView(){clearTimeout(viewTimer);viewTimer=setTimeout(persistView,180);}
  function restoreView(){
    try{
      const v=JSON.parse(localStorage.getItem(viewStorageKey)||'null');if(!v)return;
      if(cases.some(c=>c.case_id===v.current)){current=v.current;candidate=caseNow().candidates.some(x=>x.candidate_label===v.candidate)?v.candidate:undefined;}
      lang=v.lang==='en'?'en':'zh';
      if(Number.isFinite(v.width)&&v.width>=40&&v.width<=75){$('width').value=v.width;document.documentElement.style.setProperty('--route-width',v.width+'%');}
      for(const [k,r]of v.readerViews||[])if(typeof k==='string'&&r?.camera&&[r.camera.scale,r.camera.cx,r.camera.cy].every(Number.isFinite)&&r.camera.scale>=.02&&r.camera.scale<=4&&['fit','manual'].includes(r.camera.mode))readerViews.set(k,r);
      for(const [id,r]of v.siViews||[])if(cases.some(c=>c.case_id===id)&&r&&['route_pages','procedure_pages','characterization_pages'].includes(r.group))siViews.set(id,r);
      for(const [id,s]of v.routeSelections||[])if(typeof id==='string'&&typeof s==='string')routeSelections.set(id,s);
      for(const [id,s]of v.reactionViews||[])if(typeof id==='string'&&Number.isFinite(s)&&s>=.75&&s<=2.5)reactionViews.set(id,s);
      siOpen=!!v.siOpen;siPinned=!!v.siPinned;restoredScroll=Number.isFinite(v.scrollY)?Math.max(0,v.scrollY):0;
    }catch(e){/* Ignore damaged preferences; response validation remains independent. */}
  }
  window.addEventListener('pagehide',persistView);
  window.addEventListener('scroll',()=>{scheduleView();if(!readingFrame)readingFrame=requestAnimationFrame(()=>{readingFrame=null;updateReadingBar();});},{passive:true});
  function viewKey(map){return [map.dataset.mapCase,map.dataset.mapRoute,map.closest('#graph-dialog')?'reader':map.closest('#comparison')?'compare':'inline'].join(':');}
  const selectionKey=label=>current+':'+label;
  function selectedStep(x){const id=routeSelections.get(selectionKey(x.candidate_label));return id?x.steps.find(s=>s.step_id===id):x.steps[0];}
  function stepStatus(label,id){return response.cases[current].candidate_reviews[label].step_reviews[id].judgment;}
  function stepStatusText(value,compact=false){const o=stepOptions[value];return o?o.symbol+' '+say(compact?o.short:o.label):t('○ 未评价','○ Unreviewed');}
  function stepBadge(label,id){const value=stepStatus(label,id);return `<span class="step-judgment-badge" data-review-case="${current}" data-review-candidate="${label}" data-step-status="${id}" data-judgment="${value}">${esc(stepStatusText(value,true))}</span>`;}
  function stepCoverageText(label){const x=caseNow().candidates.find(x=>x.candidate_label===label),n=C.stepCoverage(x,response.cases[current].candidate_reviews[label]);return t(`步骤已评 ${n.reviewed}/${n.total} · 未评 ${n.unreviewed}`,`Steps reviewed ${n.reviewed}/${n.total} · unreviewed ${n.unreviewed}`);}
  function stepCoverageLabel(label){return `<span class="step-coverage" data-review-case="${current}" data-step-coverage="${label}">${esc(stepCoverageText(label))}</span>`;}
  function stepJudgmentButtons(label,id){const value=stepStatus(label,id);return `<div class="step-judgment-options">${C.stepJudgments.map(j=>`<button data-edit data-review-case="${current}" data-review-candidate="${label}" data-step-judgment="${id}" data-value="${j}" data-judgment="${j}" aria-pressed="${value===j}" title="${esc(say(stepOptions[j].guide))}">${esc(stepStatusText(j))}</button>`).join('')}<button class="step-clear" data-edit data-review-case="${current}" data-review-candidate="${label}" data-step-judgment="${id}" data-value="" ${value?'':'hidden'}>${t('清除简评','Clear judgment')}</button></div>`;}
  function stepAssessment(){
    const x=routeNow(),s=selectedStep(x),i=x.steps.indexOf(s),r=s&&review().step_reviews[s.step_id],issues=r&&(['needs_adjustment','chemical_issue'].includes(r.judgment)||review().risk_types[s.step_id]);
    return `<section id="step-assessment" data-current-step="${s?.step_id||''}"><div class="step-review-heading"><h2>${t('当前步骤简评','Current step review')}</h2><span>${t('选填','Optional')}</span></div>${stepCoverageLabel(candidate)}<div class="step-review-navigation"><button data-review-direction="-1" ${i<=0?'disabled':''}>${t('上一步','Previous')}</button><select id="step-review-pick" aria-label="${t('待评价步骤','Step to review')}"><option value="">${t('选择步骤','Select step')}</option>${x.steps.map(z=>`<option value="${z.step_id}" ${z===s?'selected':''}>${z.step_id} → ${z.product.molecule_id}</option>`).join('')}</select><button data-review-direction="1" ${i===x.steps.length-1?'disabled':''}>${t('下一步','Next')}</button></div>${s?`<p class="step-review-reaction">${esc(s.evidence.native.reaction_type||'')} · ${s.reactants.map(m=>esc(m.molecule_id)).join(' + ')} → ${esc(s.product.molecule_id)}</p>${stepJudgmentButtons(candidate,s.step_id)}${issues?`<label class="field step-problem-type">${t('问题类型（选填）','Issue type (optional)')}<select data-edit data-risk-type="${s.step_id}">${options(riskLabels,review().risk_types[s.step_id]||'')}</select></label>`:''}<details class="step-review-note" ${issues||r.note?'open':''}><summary>${t('步骤理由（选填）','Step reason (optional)')}</summary><textarea data-edit data-review-case="${current}" data-review-candidate="${candidate}" data-step-note="${s.step_id}" aria-label="${t('步骤理由','Step reason')}">${esc(r.note)}</textarea></details>`:`<p>${t('选择反应步骤后进行简评。','Select a reaction step to review.')}</p>`}<details class="step-review-overview"><summary>${t('查看逐步评价记录','Step review overview')}</summary>${x.steps.map(z=>`<button data-assess-step="${z.step_id}" data-review-candidate="${candidate}">${z.step_id} ${stepBadge(candidate,z.step_id)}</button>`).join('')}</details></section>`;
  }
  function refreshStepAssessment(){
    const panel=$('step-assessment');if(!panel||!routeNow())return;
    const priorScroll=document.querySelector('aside').scrollTop,overview=panel.querySelector('.step-review-overview')?.open,noteOpen=panel.querySelector('.step-review-note')?.open,oldId=panel.dataset.currentStep;
    panel.outerHTML=stepAssessment();if(overview)$('step-assessment').querySelector('.step-review-overview').open=true;
    if(noteOpen&&oldId===$('step-assessment').dataset.currentStep&&$('step-assessment').querySelector('.step-review-note'))$('step-assessment').querySelector('.step-review-note').open=true;
    document.querySelector('aside').scrollTop=priorScroll;disable();
  }
  function refreshStepReviews(caseId,label){
    const focused=document.activeElement?.closest('[data-step-judgment]'),focusValue=focused?.dataset.value,focusId=focused?.dataset.stepJudgment,focusInPanel=focused?.closest('#step-assessment');
    document.querySelectorAll('[data-step-status]').forEach(el=>{if(el.dataset.reviewCase!==caseId||el.dataset.reviewCandidate!==label)return;const value=response.cases[caseId].candidate_reviews[label].step_reviews[el.dataset.stepStatus].judgment;el.dataset.judgment=value;el.textContent=stepStatusText(value,true);});
    document.querySelectorAll('[data-step-judgment]').forEach(el=>{if(el.dataset.reviewCase!==caseId||el.dataset.reviewCandidate!==label)return;const value=response.cases[caseId].candidate_reviews[label].step_reviews[el.dataset.stepJudgment].judgment;el.setAttribute('aria-pressed',String(value===el.dataset.value));if(el.dataset.value==='')el.hidden=!value;});
    if(current===caseId){document.querySelectorAll('[data-step-coverage]').forEach(el=>{if(el.dataset.stepCoverage===label)el.textContent=stepCoverageText(label);});if(candidate===label)refreshStepAssessment();}
    if(focusInPanel)$('step-assessment')?.querySelector(`[data-step-judgment="${focusId}"][data-value="${focusValue}"]`)?.focus({preventScroll:true});
  }
  function rememberView(map){const camera=cameras.get(map);if(camera){const detail=map.querySelector('.map-detail'),frame=detail.querySelector('.reaction-frame');readerViews.set(viewKey(map),{camera:camera.snapshot(),selected:map.dataset.selected||'',detailHidden:detail.hidden,detailFocus:map.classList.contains('detail-focus'),local:map.classList.contains('local-view'),detailScroll:detail.scrollTop,reactionScroll:frame?.scrollLeft||0});scheduleView();}}
  document.addEventListener('scroll',e=>{const map=e.target.closest?.('.route-map'),dialog=map?.closest('dialog');if(map&&(!dialog||dialog.open)&&(e.target.matches('.map-detail,.reaction-frame')))rememberView(map);},true);
  function boundaryLabels(x){return Object.entries(x.boundary_evidence||{}).map(([mid,v])=>`<p class="source-boundary">${esc(mid)} · ${t('路线输入，历史供应登记：','Route input, historical supplier deposit: ')}${esc(v.supplier)} ${esc(v.catalogue_id)} · ${esc(v.deposit_date)} · <a href="${esc(v.source_url)}" target="_blank" rel="noopener">${t('来源','Source')}</a></p>`).join('');}
  function mapTools(x){return `${x.unresolved_input_ids?.length?`<p class="warning source-boundary">${esc(x.unresolved_input_ids.join('、'))}：${t('制备来源未闭合','Preparation source unresolved')}</p>`:''}<div class="map-tools"><button data-map-action="minus" aria-label="${t('缩小','Zoom out')}">−</button><input data-map-range type="range" min="2" max="400" step="1" value="100" aria-label="${t('路线缩放百分比','Route zoom percent')}"><button data-map-action="plus" aria-label="${t('放大','Zoom in')}">＋</button><span data-map-scale>100%</span><button data-map-action="fit">${t('全图','Fit all')}</button><button data-map-action="read">100%</button><button data-map-action="expand" disabled>${t('当前反应','Current reaction')}</button><button data-map-action="local" disabled aria-pressed="false">${t('局部连接','Local connections')}</button><details class="map-extra"><summary>${t('更多','More')}</summary><div><button data-map-action="center" disabled>${t('定位选中','Center selected')}</button><button data-map-action="detail" disabled>${t('显示/收起详情','Show/hide details')}</button><button data-map-action="clear" disabled>${t('取消选择','Clear selection')}</button>${boundaryLabels(x)}</div></details></div><div class="map-navigation"><button data-map-action="previous" disabled>${t('上一步','Previous step')}</button><label><span class="sr-only">${t('步骤定位','Step')}</span><select data-map-pick><option value="">${t('选择步骤…','Select step…')}</option>${x.steps.map(s=>`<option value="${s.step_id}">${s.step_id} → ${s.product.molecule_id}</option>`).join('')}</select></label><button data-map-action="next">${t('下一步','Next step')}</button></div>`;}
  function graph(x){
    let layout;try{layout=RF25RouteLayout.layout(x.graph);}catch(e){return `<p class="warning">${t('连接记录无法布局，请核查逐步结构。','Cannot lay out connection records; inspect the step structures.')} ${esc(e.message)}</p>`;}
    const marker='route-arrow-'+(++graphSerial),{positions,width,height}=layout;
    const curves=points=>points.slice(1).reduce((d,b,i)=>{const a=points[i],mid=(a.x+b.x)/2;return d+` C${mid},${a.y} ${mid},${b.y} ${b.x},${b.y}`;},`M${points[0].x},${points[0].y}`);
    return `<div class="route-map" data-map-case="${current}" data-map-route="${x.candidate_label}">${mapTools(x)}<p class="map-guide">${t('滚轮/双指捏合缩放 · 拖动任意位置平移 · 单击查看反应 · 双击放大。S 输入 / I 中间体 / T 目标；图外滚动页面。','Wheel/pinch to zoom · drag anywhere to pan · click for details · double-click to zoom. S input / I intermediate / T target. Scroll outside the map to move the page.')}</p><div class="graph-scroll" tabindex="0" aria-label="${t('可滚动路线图','Scrollable route map')}"><svg class="graph" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="group" aria-label="${t('完整路线连接图','Complete route connections')}"><defs><marker id="${marker}" markerWidth="8" markerHeight="8" refX="7" refY="3" orient="auto"><path d="M0,0 L7,3 L0,6" fill="#589589"/></marker></defs>${layout.edges.map(e=>`<path class="edge" data-from="${esc(e.from)}" data-to="${esc(e.to)}" d="${curves(e.points)}"/>`).join('')}${x.graph.nodes.map(n=>{const p=positions[n.id];return `${n.step_id?`<g class="reaction" data-select-node="${n.id}" tabindex="0" role="button" aria-label="${n.step_id}"><path class="reaction-arrow" d="M${p.x-104},${p.y+82} H${p.x-5}" marker-end="url(#${marker})"/><rect x="${p.x-104}" y="${p.y+50}" width="98" height="25" rx="5"/><text x="${p.x-55}" y="${p.y+67}" text-anchor="middle">${n.step_id}</text></g>`:''}<g class="node ${n.target?'target-node':''} ${n.step_id?'':'input-node'}" data-select-node="${esc(n.id)}" data-jump="${esc(n.step_id||'')}" tabindex="0" role="button" aria-label="${esc(n.product_id||n.id)}" transform="translate(${p.x},${p.y})"><title>${esc(n.product_id||n.id)}${n.step_id?' · '+n.step_id:''}</title><rect width="216" height="164" rx="8"/><text class="molecule-label" x="12" y="22">${esc(n.product_id||n.id)}</text><text x="204" y="22" text-anchor="end">${n.target?t('目标','Target'):n.step_id?t('中间体','Intermediate'):t('路线输入','Input')}</text><image href="${esc(n.image)}" x="8" y="29" width="200" height="127"/></g>`;}).join('')}</svg></div><div class="map-detail" aria-live="polite"><p class="muted">${t('选择结构或步骤后，此处显示反应式和已追回信息。图中颜色只用于定位，不表示化学质量。','Select a molecule or step for its reaction and recovered information. Colors indicate navigation, not chemical quality.')}</p></div></div>`;
  }
  function scaleMap(map,scale){cameras.get(map)?.zoom(scale);}
  function fitMap(map){map.classList.remove('local-view');map.querySelector('[data-map-action="local"]').setAttribute('aria-pressed','false');cameras.get(map)?.fit();rememberView(map);}
  function localMap(map){
    const x=caseNow().candidates.find(x=>x.candidate_label===map.dataset.mapRoute),id=map.dataset.selected,near=new Set([id]);
    for(const e of x.graph.edges)if(e.from===id||e.to===id){near.add(e.from);near.add(e.to);}
    map.querySelectorAll('[data-select-node]').forEach(el=>el.classList.toggle('local-excluded',!near.has(el.dataset.selectNode)));
    map.querySelectorAll('.edge').forEach(el=>el.classList.toggle('local-excluded',!near.has(el.dataset.from)||!near.has(el.dataset.to)));
    map.querySelector('[data-map-action="local"]').setAttribute('aria-pressed',String(map.classList.contains('local-view')));
    if(map.classList.contains('local-view'))cameras.get(map)?.focus([...near]);
  }
  function prepareMaps(container){
    requestAnimationFrame(()=>{
      for(const [map,camera]of cameras)if(!map.isConnected){camera.destroy();cameras.delete(map);}
      container.querySelectorAll('.route-map').forEach(map=>{
        map.querySelectorAll('.reaction').forEach(reaction=>{
          if(reaction.querySelector('[data-step-status]'))return;
          const caption=reaction.querySelector('text'),badge=document.createElementNS('http://www.w3.org/2000/svg','text'),id=reaction.dataset.selectNode,label=map.dataset.mapRoute,value=stepStatus(label,id);
          badge.setAttribute('x',caption.getAttribute('x'));badge.setAttribute('y',Number(caption.getAttribute('y'))+33);badge.setAttribute('text-anchor','middle');badge.setAttribute('class','step-graph-badge');
          Object.assign(badge.dataset,{reviewCase:current,reviewCandidate:label,stepStatus:id,judgment:value});badge.textContent=stepStatusText(value,true);reaction.append(badge);
        });
        if(cameras.has(map))return;
        const saved=readerViews.get(viewKey(map));
        // A selection made before the first layout frame takes precedence
        // over the remembered step from the previous reader session.
        const liveSelection=map.dataset.selected,selected=routeSelections.get(selectionKey(map.dataset.mapRoute))||saved?.selected;
        if(!liveSelection&&selected){selectNode(map,selected,false);map.querySelector('.map-detail').hidden=!!saved?.detailHidden;map.classList.toggle('has-selection',!saved?.detailHidden);if(saved?.detailFocus){map.classList.add('detail-focus');map.querySelector('[data-map-action="expand"]').textContent=t('返回连接图','Back to map');}}
        if(saved?.local&&map.dataset.selected)map.classList.add('local-view');
        const camera=RF25ReaderCamera.mount(map,{initial:saved?.camera,select:id=>selectNode(map,id),changed:()=>rememberView(map)});
        cameras.set(map,camera);if(liveSelection&&(!saved?.camera||saved.selected!==liveSelection))camera.center(liveSelection);if(map.classList.contains('local-view'))localMap(map);
        if(saved&&saved.selected===map.dataset.selected){map.querySelector('.map-detail').scrollTop=saved.detailScroll||0;const frame=map.querySelector('.reaction-frame');if(frame)frame.scrollLeft=saved.reactionScroll||0;}
        rememberView(map);
      });
    });
  }
  function selectNode(map,id,synchronize=true){
    const x=caseNow().candidates.find(x=>x.candidate_label===map.dataset.mapRoute),n=x.graph.nodes.find(n=>n.id===id);if(!n)return;
    cameras.get(map)?.hold();
    const near=new Set([id]),family=new Set([id]);
    for(const e of x.graph.edges)if(e.from===id||e.to===id){near.add(e.from);near.add(e.to);}
    for(const direction of ['up','down']){const pending=[id],seen=new Set([id]);while(pending.length){const at=pending.pop();for(const e of x.graph.edges){const other=direction==='up'?(e.to===at?e.from:null):(e.from===at?e.to:null);if(other&&!seen.has(other)){seen.add(other);family.add(other);pending.push(other);}}}}
    map.dataset.selected=id;
    routeSelections.set(selectionKey(x.candidate_label),id);
    map.classList.add('has-selection');
    map.querySelector('.map-detail').hidden=false;
    map.querySelector('[data-map-pick]').value=n.step_id||'';
    for(const action of ['center','clear','detail','expand','local'])map.querySelector(`[data-map-action="${action}"]`).disabled=false;
    const index=x.steps.findIndex(s=>s.step_id===id);map.querySelector('[data-map-action="previous"]').disabled=index<=0;map.querySelector('[data-map-action="next"]').disabled=index===x.steps.length-1;
    map.querySelectorAll('[data-select-node]').forEach(el=>{el.classList.toggle('selected',el.dataset.selectNode===id);el.classList.toggle('related',near.has(el.dataset.selectNode));el.classList.toggle('dimmed',!family.has(el.dataset.selectNode));});
    map.querySelectorAll('.edge').forEach(el=>{el.classList.toggle('related',el.dataset.from===id||el.dataset.to===id);el.classList.toggle('dimmed',!family.has(el.dataset.from)||!family.has(el.dataset.to));});
    const detail=map.querySelector('.map-detail');
    const links=(ids)=>ids.map(sid=>`<button data-select-node="${sid}">${sid}</button>`).join(' ');
    if(n.step_id){const s=x.steps.find(s=>s.step_id===n.step_id);detail.innerHTML=`<h3>${n.step_id}${s.evidence.native.reaction_type?` · ${esc(s.evidence.native.reaction_type)}`:''}</h3><p class="step-equation-label">${s.reactants.map(m=>esc(m.molecule_id)).join(' + ')} → ${esc(s.product.molecule_id)}</p><p>${t('上游','Upstream')}: ${links(x.graph.edges.filter(e=>e.to===id).map(e=>e.from))} · ${t('下游','Downstream')}: ${links(x.graph.edges.filter(e=>e.from===id).map(e=>e.to))||t('路线终点','Endpoint')}</p><div class="detail-actions"><button data-map-step="${id}">${t('定位完整步骤','Locate full step')}</button><button data-map-risk="${id}">${t('查看/记录此步风险','Review step risk')}</button><button data-assess-step="${id}" data-review-candidate="${x.candidate_label}">${t('详细简评','Step review')}</button></div>${step(s,true,x.candidate_label).replace('class="step"','class="graph-step"')}`;
    }else detail.innerHTML=`<h3>${esc(id)} · ${t('路线输入','Route input')}</h3>${image({image:n.image,molecule_id:id})}<p>${t('用于步骤：','Used in: ')}${links(x.graph.edges.filter(e=>e.from===id).map(e=>e.to))}</p>`;
    detail.querySelector('.step-links')?.remove();
    detail.scrollTop=0;prepareReactions(detail);localMap(map);rememberView(map);updateReadingBar(false);
    if(synchronize)document.querySelectorAll('.route-map').forEach(other=>{if(other!==map&&other.dataset.mapRoute===x.candidate_label&&other.dataset.mapCase===current&&other.dataset.selected!==id)selectNode(other,id,false);});
    if(x.candidate_label===candidate&&$('step-assessment')?.dataset.currentStep!==selectedStep(x)?.step_id)refreshStepAssessment();disable();
  }
  function evidence(s){
    const sc=s.evidence.structure_checks;
    return `<details class="evidence-details"><summary>${t('结构核查（按需展开）','Structure checks (expand when needed)')}</summary><table class="check-table"><thead><tr><th>${t('分子','Molecule')}</th><th>${t('分子式','Formula')}</th><th>${t('电荷 / 片段','Charge / fragments')}</th><th>${t('手性 / 配位键','Stereo / dative bonds')}</th></tr></thead><tbody>${sc.molecules.map((m,i)=>`<tr><td>${i<s.reactants.length?s.reactants[i].molecule_id:s.product.molecule_id}</td><td>${esc(m.formula||m.parse_status)}</td><td>${m.formal_charge??'?'} / ${m.fragments??'?'}</td><td>${esc(JSON.stringify(m.stereocenters||[]))} / ${m.dative_bonds??'?'}</td></tr>`).join('')}</tbody></table></details>`;
  }
  function conditionDisplay(value){
    return String(value??'')
      .replace(/沿用原文(?:指定的)?/g,'')
      .replace(/保留原文(?:指定的)?/g,'')
      .replace(/原文(?:仅写|指定|有|无|为|时|未定时)/g,'')
      .replace(/原文(?:包含|酸|介质|规定的|规定|中的|要求|允许|明确|已有|未定)/g,'')
      .replace(/原始条件|条件建议|Suggested conditions/gi,'')
      .replace(/原文/g,'')
      .replace(/[，,；;]\s*(?:仅有其中一种时不得把另一种写成|不得把另一种写成)原始条件/g,'')
      .replace(/原始说明缺失，只能按冻结结构提出N保护候选，不能归为原方法条件。/g,'')
      .replace(/不能视为等效/g,'')
      .replace(/不得互换而不记录/g,'')
      .replace(/\s{2,}/g,' ')
      .replace(/^\s*[；;、]/,'')
      .trim();
  }
  function mechanismReview(m){
    if(!m?.expert_visible||!m.mechanism_text?.[0])return '';
    return `<section class="mechanism-review"><p>${esc(say(m.mechanism_text))}</p></section>`;
  }
  function nativeExplanation(n,p,m){
    const texts=(n.narratives||[]).filter(x=>x.text?.trim()),status=n.narrative_status;
    const missing={
      source_unavailable_or_changed:['原始文件缺失，说明待补。','Source missing; explanation pending.'],
      original_step_not_uniquely_aligned:['说明与此步尚不能唯一对应。','Explanation not uniquely matched to this step.'],
      original_text_withheld_self_evaluation_only:['化学说明待补。','Chemical explanation pending.'],
      no_step_explanation_in_verified_source:['化学说明待补。','Chemical explanation pending.']
    };
    const kind={step_explanation:['化学说明','Chemical explanation'],selection_explanation:['步骤选择说明','Step selection'],method_caveat:['注意事项','Notes'],matching_run_proposal:['运行中提议（最终归属待确认）','Run proposal (final linkage unconfirmed)']};
    const render=x=>`<div class="native-excerpt"><blockquote>${esc(x.text)}</blockquote></div>`;
    const fields=Object.entries(n.fields).filter(([,v])=>v.value!==null&&v.value!=='');
    const hasReviewedConditions=Boolean(p);
    if(!texts.length&&!conditionSupplement(p)&&!(m?.expert_visible&&m.mechanism_text?.[0])&&(hasReviewedConditions||!fields.length&&!n.condition_text))return '';
    return `<section class="native-explanation"><h3>${t('方法说明','Method explanation')}</h3>${n.reaction_type?`<p class="native-reaction-type"><b>${t('反应类型','Transformation')}</b>：${esc(n.reaction_type)}</p>`:''}${mechanismReview(m)}${conditionSupplement(p)}${!hasReviewedConditions&&fields.length?`<div class="native-fields"><h4>${t('条件与用量','Conditions and amounts')}</h4><dl>${fields.map(([k,v])=>`<dt>${esc(say(nativeFields[k]||[k,k]))}</dt><dd>${esc(typeof v.value==='object'?JSON.stringify(v.value):v.value)}</dd>`).join('')}</dl></div>`:''}${!hasReviewedConditions&&n.condition_text?`<div class="condition"><h4>${t('操作说明','操作说明')}</h4>${esc(n.condition_text)}</div>`:''}${texts.length?`<div class="chemical-explanation"><h4>${esc(say(kind[texts[0].kind]||kind.step_explanation))}</h4>${n.narrative_matching==='connectivity_only_stereo_difference'?`<p>${t('说明中的立体标记与路线不同。','Stereochemical annotations differ from the route.')}</p>`:''}${render(texts[0])}${texts.length>1?`<details class="native-more"><summary>${t('更多说明','More explanations')} (${texts.length-1})</summary>${texts.slice(1).map(x=>`<h4>${esc(say(kind[x.kind]||kind.step_explanation))}</h4>${render(x)}`).join('')}</details>`:''}</div>`:''}</section>`;
  }
  function conditionSupplement(p){
    if(!p?.phases?.length)return '';
    const names={system:['试剂 / 催化剂','Reagents / catalysts'],solvent:['溶剂','Solvent'],temperature:['温度','Temperature'],time:['时间','Time'],amounts:['用量','Amounts'],equivalents:['当量','Equivalents'],operations:['操作要点','Operations']};
    const rows=(phase,keys)=>{
      const entries=keys.map(k=>[k,conditionDisplay(phase.fields[k])]).filter(([,v])=>v);
      return entries.length?`<dl class="condition-fields">${entries.map(([k,v])=>`<dt>${esc(say(names[k]))}</dt><dd>${esc(v)}</dd>`).join('')}</dl>`:'';
    };
    const phases=p.phases.map((phase,i)=>{const body=rows(phase,['system','solvent','temperature','amounts','equivalents','time','operations']);return body?`${p.phases.length>1?`<h4>${t('阶段','Phase ')} ${i+1}</h4>`:''}${body}`:''}).join('');
    return phases?`<section class="condition-supplement" data-supplement="${esc(p.supplement_id||'')}"><h4>${t('反应条件与操作','Conditions and operations')}</h4>${phases}</section>`:'';
  }
  function reactionEquation(s,zoomable){
    const equation=`<div class="equation"><div class="reactant-set">${s.reactants.map(m=>image(m,t('反应物','Reactant'))).join('<span class="plus">+</span>')}</div><span class="arrow">→</span><div class="product-set">${image(s.product,t('产物','Product'))}</div></div>`;
    return zoomable?`<section class="reaction-view" data-reaction-step="${s.step_id}"><div class="reaction-tools"><span>${t('反应式','Reaction')}</span><button data-reaction-action="minus" aria-label="${t('缩小整步反应','Zoom reaction out')}">−</button><input data-reaction-scale type="range" min="75" max="250" step="5" value="100" aria-label="${t('整步反应缩放','Reaction zoom')}"><button data-reaction-action="plus" aria-label="${t('放大整步反应','Zoom reaction in')}">＋</button><span data-reaction-percent>100%</span><button data-reaction-action="fit">${t('适应宽度','Fit width')}</button></div><div class="reaction-frame" tabindex="0" aria-label="${t('整步反应，可横向滚动','Reaction, horizontally scrollable')}">${equation}</div></section>`:equation;
  }
  function reactionKey(block){return [current,block.closest('.route-map')?.dataset.mapRoute||candidate,block.dataset.reactionStep].join(':');}
  function scaleReaction(block,value,save=true){
    const scale=Math.max(.75,Math.min(2.5,value)),frame=block.querySelector('.reaction-frame'),old=Number(block.dataset.scale)||1,left=frame.scrollLeft;
    block.dataset.scale=scale;block.style.setProperty('--reaction-scale',scale);block.querySelector('[data-reaction-scale]').value=Math.round(scale*100);block.querySelector('[data-reaction-percent]').textContent=Math.round(scale*100)+'%';
    frame.scrollLeft=(left+frame.clientWidth/2)*scale/old-frame.clientWidth/2;
    if(save){reactionViews.set(reactionKey(block),scale);scheduleView();}
  }
  function prepareReactions(container){container.querySelectorAll('.reaction-view').forEach(block=>scaleReaction(block,reactionViews.get(reactionKey(block))||1,false));}
  function step(s,comparison=false,label=candidate){
    const e=s.evidence,n=e.native;
    const upstream=[...new Set(s.reactants.flatMap(m=>m.produced_by||[]))];
    return `<article class="step" ${comparison?'':`id="${s.step_id}"`}><h3>${esc(s.step_id)}${n.reaction_type?` · ${esc(n.reaction_type)}`:''} <span class="pill">${esc(s.product.molecule_id)}</span> ${stepBadge(label,s.step_id)}</h3><div class="step-links">${t('上游：','Upstream: ')}${upstream.length?upstream.map(id=>`<button data-jump="${id}">${id}</button>`).join(' '):t('路线输入','Route inputs')} · ${t('去向：','Downstream: ')}${s.product.consumed_by.length?s.product.consumed_by.map(id=>`<button data-jump="${id}">${id}</button>`).join(' '):t('路线终点','Route endpoint')} <button data-reaction-view="${s.step_id}">${t('放大整步反应','Enlarge reaction')}</button></div>${reactionEquation(s,comparison)}${comparison?`<section class="reader-step-review"><b>${t('步骤简评（选填）','Step review (optional)')}</b>${stepJudgmentButtons(label,s.step_id)}</section>`:''}${nativeExplanation(n,e.condition_supplement,e.mechanism_review)}${s.reagent_images.length?`<section class="reagent-details"><h4>${t('试剂结构','Reagent structures')} (${s.reagent_images.length})</h4><div class="reagents">${s.reagent_images.map(m=>image(m,m.smiles)).join('')}</div></section>`:''}${evidence(s)}${comparison?'':`<p class="step-actions"><button data-assess-step="${s.step_id}" data-review-candidate="${label}">${t('评价此步','Review this step')}</button><button data-risk-jump="${s.step_id}">${t('标记风险','Mark risk')}</button></p>`}</article>`;
  }
  function route(x,comparison=false){
    const inputs=x.graph.nodes.filter(n=>!n.step_id).length;
    return `<section class="card"><div class="route-heading"><span>${t('连接总览','Route overview')} · ${inputs} ${t('个输入','inputs')}</span><button data-graph="${x.candidate_label}">${t('全屏阅读','Route reader')}</button></div>${stepCoverageLabel(x.candidate_label)}${graph(x)}<details><summary>${t('读图说明','Map guide')}</summary><p>${t('箭头连接反应物与产物，旁边为稳定步骤号。S 为路线输入，I 为中间体，T 为目标；历史编号保留时，路线输入另有标注。选择步骤查看方法说明。','Arrows connect reactants and products; labels are stable step IDs. S: inputs, I: intermediates, T: target; an input retaining its historical ID is identified separately. Select a step for its method explanation.')}</p><p>${t('供应记录显示来源和日期，不代表实时库存。','Supplier records show their source and date, not live stock.')}</p></details></section>${x.steps.map(s=>step(s,comparison,x.candidate_label)).join('')}`;
  }
  let comparisonPair=[];
  function renderComparison(){
    const c=caseNow();
    if(comparisonPair.length!==2||comparisonPair.some(l=>!c.candidates.some(x=>x.candidate_label===l)))comparisonPair=c.candidates.slice(0,2).map(x=>x.candidate_label);
    $('comparison-choices').innerHTML=comparisonPair.map((label,i)=>`<label>${t(i?'右侧':'左侧',i?'Right':'Left')} <select data-compare-side="${i}">${c.candidates.map(x=>`<option value="${x.candidate_label}" ${label===x.candidate_label?'selected':''}>${t('候选','Candidate')} ${x.candidate_label} · ${x.steps.length} ${t('步','steps')}</option>`).join('')}</select></label>`).join('');
    $('comparison-content').innerHTML=comparisonPair.map(label=>{const x=c.candidates.find(x=>x.candidate_label===label);return `<section class="compare-column"><div class="route-heading"><b>${t('候选','Candidate')} ${label} · ${x.steps.length} ${t('步','steps')}</b><button data-graph="${label}">${t('全屏阅读','Route reader')}</button></div>${graph(x)}</section>`;}).join('');
    $('comparison-content').querySelectorAll('.route-map').forEach(map=>{
      const x=c.candidates.find(x=>x.candidate_label===map.dataset.mapRoute),saved=readerViews.get(viewKey(map)),id=routeSelections.get(selectionKey(x.candidate_label))||saved?.selected||x.steps[0]?.step_id;
      if(id)selectNode(map,id,false);
      if(saved?.detailFocus!==false){map.classList.add('detail-focus');map.querySelector('[data-map-action="expand"]').textContent=t('返回连接图','Back to map');}
    });
    prepareMaps($('comparison'));
  }
  function openReader(label,id,focus){
    $('graph-content').innerHTML=graph(caseNow().candidates.find(x=>x.candidate_label===label));
    $('reader-context').textContent=current+' · '+t('候选 ','Candidate ')+label;$('graph-dialog').showModal();
    const map=$('graph-content').querySelector('.route-map'),saved=readerViews.get(viewKey(map));
    id=id||routeSelections.get(selectionKey(label))||saved?.selected;
    if(id){selectNode(map,id);if(focus??saved?.detailFocus){map.classList.add('detail-focus');map.querySelector('[data-map-action="expand"]').textContent=t('返回连接图','Back to map');}}
    prepareMaps($('graph-content'));
    if(siPinned)setReaderSI(true);
  }
  function setReaderSI(open){
    readerSI=!!open;$('graph-dialog').classList.toggle('reader-si-open',readerSI);
    $('reader-si-toggle').textContent=readerSI?(innerWidth<=1000?t('返回反应','Back to reaction'):t('收起 SI','Hide SI')):t('SI 对照','Compare SI');$('reader-si-toggle').setAttribute('aria-pressed',String(readerSI));
    if(readerSI){const map=$('graph-content').querySelector('.route-map');if(map){map.classList.add('detail-focus');map.querySelector('[data-map-action="expand"]').textContent=t('返回连接图','Back to map');rememberView(map);}}
    if(readerSI){const map=$('graph-content').querySelector('.route-map');if(map&&!map.dataset.selected){const x=caseNow().candidates.find(x=>x.candidate_label===map.dataset.mapRoute);if(x.steps[0])selectNode(map,x.steps[0].step_id);}if($('si').dataset.siCase!==current)renderSI();enqueue(()=>siEvent('panel_open'));}
    updateLayout();
  }
  function rememberReturn(map){
    if(!map.closest('#graph-dialog,#comparison'))return;
    rememberView(map);readerReturn={caseId:current,label:map.dataset.mapRoute,id:map.dataset.selected,focus:map.classList.contains('detail-focus'),si:readerSI,kind:map.closest('#comparison')?'comparison':'reader'};updateReturn();
  }
  function updateReturn(){const available=readerReturn?.caseId===current;$('return-reader').hidden=!available;$('return-reader').textContent=t('继续阅读','Resume reading')+(available?' · '+readerReturn.label+' / '+readerReturn.id:'');}
  function closeReader(){readerSI=false;$('graph-dialog').classList.remove('reader-si-open');$('graph-dialog').close();updateLayout();}
  $('graph-dialog').addEventListener('close',()=>{readerSI=false;$('graph-dialog').classList.remove('reader-si-open');updateLayout();});
  function impressions(){
    const r=review(),imp=r.optional_initial_impression,seen=response.si_events.some(ev=>ev.case_id===current);
    if(imp)return `<details><summary>${t('已保存的可选初判（非正式评分）','Saved optional initial impression (not a formal score)')}</summary><p>${esc(imp.recorded_at)}</p><p>${esc(say(dec[imp.advance_decision]||['未填','Unanswered']))} · ${esc(say(suff[imp.information_sufficiency]||['未填','Unanswered']))}</p><p>${esc(imp.note)}</p></details>`;
    if(seen)return `<p class="muted">${t('本案例已打开 SI，不再补填“SI 前”初判；最终评分不受影响。','SI has been opened for this case; a pre-SI impression can no longer be recorded. Final scoring is unaffected.')}</p>`;
    return `<details><summary>${t('可选：查看 SI 前快速印象（非正式评分）','Optional: pre-SI impression (not a formal score)')}</summary><p>${t('可跳过。不计入完成条件，也不覆盖最终评分。','May be skipped. Does not affect completion or final scores.')}</p><select id="initial-advance" data-edit>${options(dec,'')}</select><select id="initial-suff" data-edit>${options(suff,'')}</select><textarea id="initial-note" data-edit placeholder="${t('简短印象（可选）','Optional note')}"></textarea><button id="save-initial" data-edit>${t('保存初判','Save impression')}</button></details>`;
  }
  function rankingControls(c,row){
    if(c.candidates.length<=1)return `<p class="ranking-na">${t('单候选：只评价路线，无需排名。','Single candidate: assess the route; ranking is not applicable.')}</p>`;
    return `<h3>${t('本案例排名（允许并列）','Case ranking (ties allowed)')}</h3>${c.candidates.map(z=>{const i=row.ranking.findIndex(g=>g.includes(z.candidate_label)),v=i>=0?String(i+1):row.unrankable_candidates.includes(z.candidate_label)?'unrankable':'';return `<label class="field">${t('候选','Candidate')} ${z.candidate_label}<select data-edit data-rank="${z.candidate_label}"><option value="">${t('未填写','Unanswered')}</option>${c.candidates.map((_,i)=>`<option value="${i+1}" ${v===String(i+1)?'selected':''}>${i+1}</option>`).join('')}<option value="unrankable" ${v==='unrankable'?'selected':''}>${t('暂无法排名','Unrankable')}</option></select></label>`;}).join('')}`;
  }
  function assessment(){
    const priorScroll=document.querySelector('aside').scrollTop,riskOpen=$('risk-details')?.open;
    const focused=document.activeElement?.closest('#assessment [data-edit]'),focusSelector=focused&&['score','risk','riskType','field','rank'].find(k=>focused.dataset[k])||null;
    const focusQuery=focusSelector?'[data-'+focusSelector.replace(/[A-Z]/g,m=>'-'+m.toLowerCase())+'="'+focused.dataset[focusSelector]+'"]'+(focusSelector==='score'?'[data-value="'+focused.dataset.value+'"]':''):null;
    const c=caseNow(),x=routeNow();if(!x){$('assessment').innerHTML=`<p>${t('无候选路线，仅记录覆盖；无需评分。','No candidate route. Coverage only; no assessment required.')}</p>`;return;}
    const r=review(),row=response.cases[current];
    $('assessment').innerHTML=stepAssessment()+`<section class="route-assessment"><h2>${t('候选','Candidate')} ${candidate} · ${t('全路线最终评价','Final route assessment')}</h2><details class="scoring-guide"><summary>${t('评分参考','Scoring guide')}</summary><p>${esc(say(policy.basis))}</p><p>${esc(say(policy.anchors))}</p><p>${esc(say(policy.interpretation))}</p><p>${esc(say(policy.step_assessment.interpretation))}</p>${C.stepJudgments.map(j=>`<p><b>${esc(say(stepOptions[j].label))}</b>：${esc(say(stepOptions[j].guide))}</p>`).join('')}</details>${C.fields.map(f=>`<div class="score"><b>${esc(say(labels[f]))}</b><p class="score-guidance">${esc(say(policy.dimensions[f].guide))}</p><div class="score-options">${Array.from({length:10},(_,i)=>i+1).map(n=>`<button data-edit data-score="${f}" data-value="${n}" class="${r.scores[f]===n?'active':''}" aria-pressed="${r.scores[f]===n}">${n}</button>`).join('')}<button data-edit class="unknown ${r.scores[f]==='insufficient_evidence'?'active':''}" data-score="${f}" data-value="insufficient_evidence">${t('证据不足，无法判断','Insufficient evidence / unable to judge')}</button></div></div>`).join('')}<label class="field">${t('推进决定','Advance decision')}<select data-edit data-field="advance_decision">${options(dec,r.advance_decision)}</select></label><label class="field">${t('信息充分性（与质量分开）','Information sufficiency (separate from quality)')}<select data-edit data-field="information_sufficiency">${options(suff,r.information_sufficiency)}</select></label><details id="risk-details"><summary>${t('可选：风险步骤、类型及路线理由','Optional: risk steps, types and route reasons')}</summary>${x.steps.map(s=>`<div class="risk-row" id="risk-${s.step_id}"><label><input type="checkbox" data-edit data-risk="${s.step_id}" ${r.key_risk_step_ids.includes(s.step_id)?'checked':''}>${s.step_id}</label><button data-jump="${s.step_id}">${t('看结构','Structure')}</button><select data-edit data-risk-type="${s.step_id}">${options(riskLabels,r.risk_types[s.step_id]||'')}</select></div>`).join('')}${C.fields.map(f=>`<label class="field">${esc(say(labels[f]))} · ${t('路线理由（选填）','optional route reason')}<textarea data-edit data-reason="${f}">${esc(r.rationales[f])}</textarea></label>`).join('')}</details>${rankingControls(c,row)}${impressions()}</section>`;disable();if(riskOpen&&$('risk-details'))$('risk-details').open=true;if(focusQuery)$('assessment').querySelector(focusQuery)?.focus({preventScroll:true});document.querySelector('aside').scrollTop=priorScroll;
  }
  function render(){
    const c=caseNow();if(!c.candidates.some(x=>x.candidate_label===candidate))candidate=c.candidates[0]?.candidate_label;
    $('cases').innerHTML=cases.map(z=>{const row=response.cases[z.case_id],done=z.candidates.filter(x=>C.candidateComplete(z,row,x.candidate_label)).length;return `<button data-case="${z.case_id}" class="${z.case_id===current?'active':''}">${z.case_id}<br>${z.candidates.length?`${done}/${z.candidates.length} ${t('已填','filled')}`:t('仅覆盖','Coverage only')}</button>`;}).join('');
    $('target').innerHTML=`<img class="target-img" data-zoom src="${esc(c.target.image)}" alt="${t('目标结构','Target structure')}"><div><h1>${c.case_id}</h1><span>${c.candidates.length} ${t('条匿名候选','anonymous candidates')}</span><details class="version-info"><summary>${t('版本','Version')}</summary><small>${binding.package_id}</small></details></div>`;
    $('candidate-tabs').innerHTML=c.candidates.map(x=>`<button data-candidate="${x.candidate_label}" aria-selected="${candidate===x.candidate_label}">${t('候选','Candidate')} ${x.candidate_label} · ${x.steps.length} ${t('步','steps')}</button>`).join('');
    $('route').innerHTML=routeNow()?route(routeNow()):`<div class="card"><h2>${t('本案例未产生候选路线','No candidate route for this case')}</h2><p>${t('仅作目标覆盖记录。仍可在右侧自由查看 SI。','Coverage record only. SI remains freely accessible on the right.')}</p></div>`;
    assessment();if(siOpen||siPinned)renderSI();disable();prepareMaps($('route'));updateLayout();scheduleView();updateReturn();
    const x=routeNow();$('reading-bar').innerHTML=x?`<b>${current} · ${t('候选','Candidate')} ${candidate}</b><button data-bar-direction="-1">${t('上一步','Previous step')}</button><select id="reading-step" aria-label="${t('当前步骤','Current step')}">${x.steps.map(s=>`<option value="${s.step_id}">${s.step_id} → ${s.product.molecule_id}</option>`).join('')}</select><button data-bar-direction="1">${t('下一步','Next step')}</button><button data-bar-reader>${t('放大反应','Enlarge reaction')}</button><button id="bar-score">${t('评分','Assessment')}</button>`:'';
    updateReadingBar(false);
    $('backup').textContent=t('下载进度','Download progress');$('restore').textContent=t('恢复文件','Restore file');$('compare').textContent=t('比较候选','Compare routes');$('compare').hidden=c.candidates.length<2;$('si-tab').textContent=t('SI 原页','SI pages');$('assessment-tab').textContent=t('评分','Assessment');$('folder').textContent=t('连接保存文件夹','Connect review folder');$('language').textContent=lang==='zh'?'English':'中文';$('usage-guide').textContent=t('使用说明','Instructions (中文)');
    $('focus').textContent=document.body.classList.contains('focus')?t('恢复评分区','Show assessment'):t('路线专注','Route focus');
    $('quick-score').textContent=t('评分 · 候选 ','Assess · candidate ')+(candidate||'');$('close-assessment').textContent=t('收起评分','Close assessment');
    $('comparison-title').textContent=t('候选比较','Candidate comparison');$('close-comparison').textContent=t('关闭','Close');$('close-graph').textContent=t('关闭','Close');$('reader-score').textContent=t('返回评分','Assessment');
    $('graph-dialog').querySelector('h2').textContent=t('路线阅读器','Route reader');
    $('width').parentElement.firstChild.textContent=t('路线区宽度 ','Route width ');$('assignment').parentElement.firstChild.textContent=t('评审标识 ','Reviewer ID ');
    $('assignment').placeholder=t('例如 R01','e.g. R01');$('close-zoom').textContent=t('关闭','Close');document.querySelector('[data-image-scale="fit"]').textContent=t('适应窗口','Fit window');
    $('zoom').querySelector('.image-tools span').textContent=t('滚轮滚动 · Ctrl+滚轮缩放','Scroll · Ctrl+wheel zoom');
    $('lock-confirm').querySelector('h2').textContent=t('最终锁定','Final lock');$('lock-confirm').querySelector('p').textContent=t('锁定后路线评分、步骤简评、排名和初判不可修改。步骤简评选填，只需交回一个最终答卷。','Route scores, step reviews, ranks and initial impressions become read-only. Step reviews are optional. Return one final answer.');
    $('cancel-lock').textContent=t('返回检查','Back to review');$('confirm-lock').textContent=t('确认锁定并导出','Lock and export');
    $('reader-si-toggle').textContent=t('SI 对照','Compare SI');
  }
  function updateReadingBar(track=true){
    const bar=$('reading-bar'),x=routeNow();bar.hidden=!x||document.querySelector('.case-header').getBoundingClientRect().bottom>=0;
    if(bar.hidden)return;
    if(pendingJump&&(performance.now()>pendingJump.until||Math.abs(document.getElementById(pendingJump.id)?.getBoundingClientRect().top-58)<4))pendingJump=null;
    if(track&&!pendingJump&&!$('graph-dialog').open&&!$('comparison').open){const article=[...$('route').querySelectorAll('.step')].find(el=>{const r=el.getBoundingClientRect();return r.bottom>55&&r.top<innerHeight;});if(article){const prior=routeSelections.get(selectionKey(candidate));routeSelections.set(selectionKey(candidate),article.id);if(prior!==article.id)refreshStepAssessment();scheduleView();}}
    const id=routeSelections.get(selectionKey(candidate)),index=x.steps.findIndex(s=>s.step_id===id);$('reading-step').value=index>=0?id:x.steps[0]?.step_id||'';
    bar.querySelector('[data-bar-direction="-1"]').disabled=index<=0;bar.querySelector('[data-bar-direction="1"]').disabled=index===x.steps.length-1;
    const rect=$('route').getBoundingClientRect();bar.style.left=rect.left+'px';bar.style.right=Math.max(8,innerWidth-rect.right)+'px';
  }
  function updateLayout(){
    document.body.classList.toggle('si-pinned',siPinned);
    $('si-reference').hidden=!siPinned;
    $('reader-si').hidden=!readerSI;
    const parent=readerSI?$('reader-si'):siPinned?$('si-reference'):document.querySelector('aside');if($('si').parentElement!==parent)parent.append($('si'));
    $('si').hidden=!(siOpen||siPinned||readerSI);$('assessment').hidden=siOpen&&!siPinned;
    $('assessment-tab').setAttribute('aria-selected',String(!siOpen||siPinned));$('si-tab').setAttribute('aria-selected',String(siOpen&&!siPinned));
    $('quick-score').hidden=false;
    $('close-assessment').hidden=!document.body.classList.contains('assessment-open');
  }
  async function siEvent(kind,page){
    if(locked||blocked)return;
    if(response.si_events.some(e=>e.case_id===current&&e.kind===kind&&e.page===page))return;
    response.si_events.push({case_id:current,kind,...(page?{page}:{}),at:new Date().toISOString()});await save();assessment();
  }
  function renderSI(group=siViews.get(current)?.group||'route_pages'){
    $('si').dataset.siCase=current;
    const si=caseNow().si,groups={route_pages:['路线与结构页','Route & structure'],procedure_pages:['实验操作页','Procedures'],characterization_pages:['表征页','Characterization']};
    if(!si.groups[group].length)group=Object.keys(groups).find(k=>si.groups[k].length)||group;
    const coverage={partial_route:['部分路线','Partial route'],reported_boundary_route:['报告起始物边界内的路线','Route within reported input boundary'],scheme_only:['仅图示','Scheme only'],characterization_only:['仅表征','Characterization only']};
    $('si').innerHTML=`<div class="route-heading"><h2>${t('SI 原页','SI pages')}</h2><button id="pin-si" aria-pressed="${siPinned}">${siPinned?t('返回侧栏','Unpin SI'):t('并排对照','Pin alongside route')}</button></div><p class="si-coverage">${esc(si.compound)} · ${esc(si.scheme)} · ${esc(say(coverage[si.coverage]||[si.coverage,si.coverage]))}</p><div class="si-links"><a data-si-link="excerpt_open" href="${esc(si.excerpt.pdf_path)}" target="_blank" rel="noopener">${t('摘选 PDF','Selected PDF')}</a><a data-si-link="full_pdf_open" href="${esc(si.pdf_path)}" target="_blank" rel="noopener">${t('完整 SI','Complete SI')}</a></div><div class="tabs">${Object.entries(groups).map(([k,v])=>`<button data-si-group="${k}" class="${group===k?'active':''}">${say(v)} (${si.groups[k].length})</button>`).join('')}</div><div id="si-page-area"></div><details class="si-source"><summary>${t('来源与结构对应状态','Source and structural correspondence')}</summary><p>${t('SI 为文献参考；文献收率不代表候选路线收率。','SI is a literature reference; its yields are not candidate-route yields.')}</p><ul>${si.notes.map(n=>`<li>${esc(n)}</li>`).join('')}</ul><p>${esc(si.identity_status)}</p><small>SHA-256: ${si.file_sha256}</small></details>`;
    const identity=si.identity_status==='Page selection checked; full frozen/SI graph equivalence not certified'?t('结构对应未确认','Structural correspondence unconfirmed'):si.identity_status;
    $('si').querySelector('.si-coverage').insertAdjacentHTML('beforeend',`<span class="si-identity">${esc(identity)}</span>`);
    showPageGroup(group);
    if(routeNow()){
      const names={key_disconnections:['关键断键','Key disconnections'],construction_order:['构建顺序','Construction order'],protection_state:['保护状态','Protection state'],selectivity:['选择性','Selectivity'],operation_granularity:['操作粒度','Operation granularity']},values={similar:['相近','Similar'],different:['不同','Different'],unclear:['无法比较','Unclear']},r=review().si_comparison;
      $('si').insertAdjacentHTML('beforeend',`<details class="si-comparison"><summary>${t('可选：候选','Optional comparison: candidate')} ${candidate} · ${t('与文献路线对照','vs. literature route')}</summary><p>${t('不同不等于错误；本记录不替代四项最终评分。','Different does not mean incorrect. These notes do not replace final scores.')}</p>${C.comparisonFields.map(f=>`<label class="field">${say(names[f])}<select data-edit data-comparison="${f}">${options(values,r.dimensions[f])}</select></label>`).join('')}<textarea data-edit data-comparison-note placeholder="${t('对照说明（选填）','Optional comparison note')}">${esc(r.note)}</textarea></details>`);disable();
    }
  }
  function showPageGroup(group){const si=caseNow().si,ns=si.groups[group],saved=siViews.get(current);siViews.set(current,{...saved,group,page:saved?.pages?.[group]??null});$('si-page-area').innerHTML=ns.length?`<div class="si-page-tools"><button id="si-prev">${t('上一页','Previous page')}</button><label>${t('PDF 页序','PDF page')} <select id="si-page">${ns.map(n=>`<option value="${n}">${n}</option>`).join('')}</select> / ${si.page_count}</label><button id="si-next">${t('下一页','Next page')}</button><label>${t('缩放','Zoom')} <input id="si-scale" type="range" min="100" max="300" step="10" value="${saved?.scale||100}"></label><button id="si-fit">${t('整页','Fit page')}</button></div><div class="si-page-frame"><img id="si-image" class="si-image" data-zoom alt="${t('SI 原始整页，点击放大','Original SI page, click to enlarge')}" style="width:${saved?.scale||100}%"></div>`:`<p class="warning">${t('此类页面尚未定位，不表示不存在。','This page category has not been located; absence is not established.')}</p>`;if(ns.length){$('si-page').onchange=()=>showPage(Number($('si-page').value));const n=ns.includes(siViews.get(current)?.page)?siViews.get(current).page:ns[0];$('si-page').value=String(n);showPage(n);}}
  function showPage(n){const state=siViews.get(current);siViews.set(current,{...state,page:n,pages:{...state?.pages,[state.group]:n}});scheduleView();$('si-page').value=String(n);$('si-prev').disabled=$('si-page').selectedIndex===0;$('si-next').disabled=$('si-page').selectedIndex===$('si-page').options.length-1;const si=caseNow().si,p=si.pages.find(p=>p.pdf_page===n),caseId=current,img=$('si-image');img.onload=()=>{if(current===caseId)enqueue(()=>current===caseId?siEvent('page_loaded',n):undefined);};img.onerror=()=>fail(Error('SI 页图缺失 / Missing page: '+p.image_path));img.src=p.image_path;}
  function showAssessment(){siOpen=false;document.body.classList.remove('focus');$('focus').textContent=t('路线专注','Route focus');updateLayout();scheduleView();}
  function accessAssessment(){showAssessment();if(siPinned||innerWidth<=1000)document.body.classList.add('assessment-open');updateLayout();document.querySelector('aside').scrollIntoView({block:'nearest'});}
  let imageTouched=false;
  function scaleImage(width,point,automatic=false){
    if(!automatic)imageTouched=true;
    const img=$('zoom-image'),pane=img.parentElement,box=pane.getBoundingClientRect(),old=img.getBoundingClientRect().width;
    const a=point||{x:pane.clientWidth/2,y:pane.clientHeight/2},next=Math.max(200,Math.min(3600,width)),ratio=next/Math.max(1,old),sx=pane.scrollLeft,sy=pane.scrollTop;
    img.style.width=next+'px';$('zoom-size').value=next;pane.scrollLeft=(sx+a.x)*ratio-a.x;pane.scrollTop=(sy+a.y)*ratio-a.y;
  }
  function fitImage(automatic=false){if(automatic&&imageTouched)return;const img=$('zoom-image'),pane=img.parentElement;if(img.naturalWidth){scaleImage(Math.min(pane.clientWidth-20,(pane.clientHeight-20)*img.naturalWidth/img.naturalHeight),null,automatic);pane.scrollLeft=0;pane.scrollTop=0;}}
  $('zoom-image').onload=()=>fitImage(true);
  $('zoom').querySelector('.zoom-scroll').addEventListener('wheel',e=>{if(!e.ctrlKey)return;e.preventDefault();const pane=e.currentTarget,b=pane.getBoundingClientRect();scaleImage($('zoom-image').getBoundingClientRect().width*Math.exp(-e.deltaY*.0025),{x:e.clientX-b.left,y:e.clientY-b.top});},{passive:false});
  function goStep(id){if(!id)return;const el=document.getElementById(id);if(el){pendingJump={id,until:performance.now()+1800};const map=$('route').querySelector('.route-map');if(map)selectNode(map,id);el.scrollIntoView({behavior:'smooth',block:'start'});el.classList.add('highlight');setTimeout(()=>el.classList.remove('highlight'),2200);}}
  async function restoreFile(file){
    const raw=await file.text(),value=JSON.parse(raw),p=await C.restore(value,cases,binding);
    if(locked && (!p.lock||!C.same(locked,p.lock)))throw Error('不能覆盖已有锁定答卷 / Existing lock is immutable');
    if(!locked && !window.confirm(t('以此文件恢复进度？当前浏览器进度会保留为前次备份。','Restore this file? Current browser state will be retained as previous.')))return;
    response=p.response;locked=p.lock;blocked=false;
    lastRaw=localStorage.getItem(key);if(lastRaw)localStorage.setItem(key+':recovery-'+session,lastRaw);
    if(locked)localStorage.setItem(key+':lock',JSON.stringify(locked));
    await save();$('assignment').value=response.assignment_id;render();notify(t('已恢复并验证文件','File restored and verified'));
  }
  function showMissing(){
    const missing=[];
    if(!/^[A-Z0-9]{1,16}$/.test(response.assignment_id))missing.push({kind:'assignment',text:t('填写评审标识（1–16 位字母或数字）','Enter assignment ID (1–16 letters/digits)')});
    for(const c of cases){
      const row=response.cases[c.case_id];
      for(const x of c.candidates){
        const r=row.candidate_reviews[x.candidate_label],fields=C.fields.filter(f=>!(Number.isInteger(r.scores[f])&&r.scores[f]>=1&&r.scores[f]<=10)&&r.scores[f]!=='insufficient_evidence');
        const required=fields.map(f=>say(labels[f]));
        if(!r.advance_decision)required.push(t('推进决定','Advance decision'));
        if(!r.information_sufficiency)required.push(t('信息充分性','Information sufficiency'));
        if(required.length)missing.push({caseId:c.case_id,label:x.candidate_label,kind:fields.length?'score':'field',field:fields[0]||(!r.advance_decision?'advance_decision':'information_sufficiency'),text:`${c.case_id} · ${x.candidate_label}: ${required.join('、')}`});
      }
      if(c.candidates.length>1){const unfilled=c.candidates.filter(x=>!row.ranking.flat().includes(x.candidate_label)&&!row.unrankable_candidates.includes(x.candidate_label));if(unfilled.length)missing.push({caseId:c.case_id,label:unfilled[0].candidate_label,kind:'rank',field:unfilled[0].candidate_label,text:`${c.case_id}: ${t('排名 / 无法排名','Ranking / unrankable')} ${unfilled.map(x=>x.candidate_label).join('、')}`});}
    }
    if(!missing.length)return false;
    $('completion-title').textContent=t('尚未完成','Incomplete')+` (${missing.length})`;
    $('close-completion').textContent=t('返回评审','Back to review');
    $('completion-items').innerHTML=missing.map(m=>`<button data-missing-case="${m.caseId||''}" data-missing-label="${m.label||''}" data-missing-kind="${m.kind}" data-missing-field="${m.field||''}">${esc(m.text)} →</button>`).join('');
    $('completion-check').showModal();return true;
  }
  document.addEventListener('click',e=>{
    document.querySelectorAll('.map-extra[open]').forEach(menu=>{if(!menu.contains(e.target))menu.open=false;});
    const el=e.target.closest('button,[data-zoom],[data-si-link],[data-select-node]');if(!el)return;
    if(el.dataset.imageScale){if(el.dataset.imageScale==='fit')fitImage();else scaleImage($('zoom-image').getBoundingClientRect().width*(el.dataset.imageScale==='plus'?1.25:1/1.25));return;}
    if(el.dataset.selectNode){selectNode(el.closest('.route-map'),el.dataset.selectNode);return;}
    if(el.dataset.reactionAction){const block=el.closest('.reaction-view'),scale=Number(block.dataset.scale)||1;scaleReaction(block,el.dataset.reactionAction==='fit'?1:scale+(el.dataset.reactionAction==='plus'?.25:-.25));return;}
    if(el.dataset.barDirection){const x=routeNow(),i=x.steps.findIndex(s=>s.step_id===$('reading-step').value),s=x.steps[i+Number(el.dataset.barDirection)];if(s)goStep(s.step_id);return;}
    if(el.dataset.reviewDirection){const x=routeNow(),i=x.steps.indexOf(selectedStep(x)),s=x.steps[i+Number(el.dataset.reviewDirection)];if(s)goStep(s.step_id);return;}
    if(el.hasAttribute('data-bar-reader')){openReader(candidate,$('reading-step').value,true);return;}
    if(el.dataset.mapAction){
      const map=el.closest('.route-map'),camera=cameras.get(map),action=el.dataset.mapAction;if(!camera)return;
      if(action==='fit')fitMap(map);
      if(action==='read'){scaleMap(map,1);camera.center(map.dataset.selected);}
      if(action==='plus'||action==='minus')scaleMap(map,camera.snapshot().scale*(action==='plus'?1.25:1/1.25));
      if(action==='center')camera.center(map.dataset.selected);
      if(action==='local'){map.classList.toggle('local-view');localMap(map);if(!map.classList.contains('local-view'))camera.fit();rememberView(map);}
      if(action==='expand'){if(readerSI)setReaderSI(false);map.classList.toggle('detail-focus');map.querySelector('.map-detail').hidden=false;map.classList.add('has-selection');el.textContent=map.classList.contains('detail-focus')?t('返回连接图','Back to map'):t('当前反应','Current reaction');rememberView(map);}
      if(action==='detail'){const detail=map.querySelector('.map-detail');detail.hidden=!detail.hidden;map.classList.toggle('has-selection',!detail.hidden);if(detail.hidden)map.classList.remove('detail-focus');rememberView(map);}
      if(action==='previous'||action==='next'){const x=caseNow().candidates.find(x=>x.candidate_label===map.dataset.mapRoute),i=x.steps.findIndex(s=>s.step_id===map.dataset.selected),s=x.steps[i+(action==='next'?1:-1)];if(s){selectNode(map,s.step_id);camera.center(s.step_id);}}
      if(action==='clear'){delete map.dataset.selected;routeSelections.delete(selectionKey(map.dataset.mapRoute));for(const [k,v]of readerViews)if(k.startsWith(selectionKey(map.dataset.mapRoute)+':'))readerViews.set(k,{...v,selected:''});map.classList.remove('has-selection','detail-focus','local-view');map.querySelector('[data-map-action="expand"]').textContent=t('当前反应','Current reaction');map.querySelectorAll('.selected,.related,.dimmed').forEach(n=>n.classList.remove('selected','related','dimmed'));map.querySelector('.map-detail').innerHTML='';map.querySelector('.map-detail').hidden=false;map.querySelector('[data-map-pick]').value='';for(const name of ['clear','center','detail','expand','previous','local'])map.querySelector('[data-map-action="'+name+'"]').disabled=true;map.querySelector('[data-map-action="next"]').disabled=false;rememberView(map);}
      if(action==='clear'&&map.dataset.mapRoute===candidate)refreshStepAssessment();
      if(el.closest('.map-extra'))el.closest('.map-extra').open=false;
      return;
    }
    if(el.dataset.mapRisk){const map=el.closest('.route-map'),label=map.dataset.mapRoute,id=el.dataset.mapRisk;rememberReturn(map);if($('graph-dialog').open)closeReader();if($('comparison').open)$('comparison').close();if(candidate!==label){candidate=label;render();}accessAssessment();$('risk-details').open=true;$('risk-'+id).scrollIntoView({block:'center'});return;}
    if(el.dataset.mapStep){const map=el.closest('.route-map'),label=map.dataset.mapRoute;rememberReturn(map);if($('graph-dialog').open)closeReader();if($('comparison').open)$('comparison').close();if(candidate!==label){candidate=label;render();}goStep(el.dataset.mapStep);return;}
    if(el.hasAttribute('data-zoom')){imageTouched=false;$('zoom-image').src=el.src;$('zoom-image').style.width='1200px';$('zoom-size').value=1200;$('zoom').showModal();if($('zoom-image').complete)fitImage(true);return;}
    if(el.dataset.siLink){enqueue(()=>siEvent(el.dataset.siLink));return;}
    if(el.dataset.jump){const label=el.closest('.compare-column')?.querySelector('.route-map')?.dataset.mapRoute;if(label){$('comparison').close();if(candidate!==label){candidate=label;render();}}if($('graph-dialog').open)$('graph-dialog').close();goStep(el.dataset.jump);return;}
    if(el.dataset.assessStep){
      const map=el.closest('.route-map'),label=el.dataset.reviewCandidate,id=el.dataset.assessStep;
      if(map)rememberReturn(map);if($('graph-dialog').open)closeReader();if($('comparison').open)$('comparison').close();
      if(candidate!==label){candidate=label;render();}routeSelections.set(selectionKey(label),id);const inline=$('route').querySelector('.route-map');if(inline)selectNode(inline,id);refreshStepAssessment();accessAssessment();$('step-assessment').scrollIntoView({block:'start'});return;
    }
    if(el.hasAttribute('data-step-judgment')){
      const caseId=el.dataset.reviewCase,label=el.dataset.reviewCandidate,id=el.dataset.stepJudgment,value=el.dataset.value;
      enqueue(async()=>{writable();const r=response.cases[caseId].candidate_reviews[label].step_reviews[id];r.judgment=value;r.updated_at=new Date().toISOString();await save();refreshStepReviews(caseId,label);});return;
    }
    enqueue(async()=>{
      if(el.hasAttribute('data-missing-kind')){
        $('completion-check').close();
        if(el.dataset.missingKind==='assignment'){$('assignment').scrollIntoView({block:'center'});$('assignment').focus();return;}
        current=el.dataset.missingCase;candidate=el.dataset.missingLabel;render();accessAssessment();
        const control=$('assessment').querySelector(`[data-${el.dataset.missingKind}="${el.dataset.missingField}"]`);control?.scrollIntoView({block:'center'});control?.focus();return;
      }
      if(el.dataset.case){current=el.dataset.case;candidate=undefined;siOpen=false;readerReturn=null;document.body.classList.remove('assessment-open');render();if(siPinned)await siEvent('panel_open');return;}
      if(el.dataset.candidate){candidate=el.dataset.candidate;render();return;}
      if(el.dataset.score){writable();const v=el.dataset.value;review().scores[el.dataset.score]=v==='insufficient_evidence'?v:Number(v);await save();assessment();return;}
      if(el.dataset.riskJump){writable();const r=review(),id=el.dataset.riskJump;if(!r.key_risk_step_ids.includes(id))r.key_risk_step_ids.push(id);await save();showAssessment();assessment();$('risk-details').open=true;$('risk-'+id).scrollIntoView({block:'center'});return;}
      if(el.dataset.siGroup){document.querySelectorAll('[data-si-group]').forEach(b=>b.classList.toggle('active',b===el));showPageGroup(el.dataset.siGroup);return;}
      if(el.dataset.graph){openReader(el.dataset.graph);return;}
      if(el.dataset.reactionView){openReader(candidate,el.dataset.reactionView,true);return;}
      switch(el.id){
        case 'language':lang=lang==='zh'?'en':'zh';render();break;
        case 'save-initial':{writable();if(response.si_events.some(ev=>ev.case_id===current))throw Error('已查看 SI，不能补填前测');review().optional_initial_impression={advance_decision:$('initial-advance').value,information_sufficiency:$('initial-suff').value,note:$('initial-note').value,recorded_at:new Date().toISOString()};await save();assessment();break;}
        case 'assessment-tab':showAssessment();break;
        case 'quick-score':case 'bar-score':accessAssessment();break;
        case 'return-reader':{const r=readerReturn;if(!r||r.caseId!==current)break;if(candidate!==r.label){candidate=r.label;render();}document.body.classList.remove('assessment-open');if(r.kind==='comparison'){renderComparison();$('comparison').showModal();}else{openReader(r.label,r.id,r.focus);setReaderSI(r.si);}break;}
        case 'reader-si-toggle':setReaderSI(!readerSI);break;
        case 'close-assessment':document.body.classList.remove('assessment-open');updateLayout();break;
        case 'si-tab':await siEvent('panel_open');siOpen=true;renderSI();updateLayout();scheduleView();if(siPinned){document.body.classList.remove('assessment-open');updateLayout();$('si-reference').scrollIntoView({block:'nearest'});}break;
        case 'pin-si':if(readerSI){setReaderSI(false);break;}siPinned=!siPinned;siOpen=!siPinned;document.body.classList.remove('focus','assessment-open');renderSI();updateLayout();scheduleView();break;
        case 'si-fit':$('si-scale').value=100;$('si-scale').dispatchEvent(new Event('input',{bubbles:true}));break;
        case 'compare':comparisonPair=[];$('comparison').showModal();renderComparison();break;
        case 'focus':document.body.classList.toggle('focus');el.textContent=document.body.classList.contains('focus')?t('恢复路线与评分','Show route & scoring'):t('路线专注模式','Focus on route');break;
        case 'close-comparison':$('comparison').close();break;
        case 'close-zoom':$('zoom').close();break;
        case 'close-graph':closeReader();break;
        case 'si-prev':case 'si-next':{const control=$('si-page'),i=control.selectedIndex+(el.id==='si-next'?1:-1);if(i>=0&&i<control.options.length)showPage(Number(control.options[i].value));break;}
        case 'reader-score':{const map=$('graph-content').querySelector('.route-map');if(map)rememberReturn(map);closeReader();if(map&&candidate!==map.dataset.mapRoute){candidate=map.dataset.mapRoute;render();}if($('comparison').open)$('comparison').close();accessAssessment();break;}
        case 'backup':download(await C.progress(response,locked,cases,binding),binding.package_id+'_'+(response.assignment_id||'DRAFT')+'_progress.json');break;
        case 'restore':$('restore-file').click();break;
        case 'folder':{
          if(!window.showDirectoryPicker)throw Error('浏览器不支持文件夹保存，请使用下载进度 / Use progress download in this browser');
          const remembered=await rememberHandle().catch(()=>null);folder=remembered&&window.confirm('使用上次评审文件夹？ / Use previous folder?')?remembered:await window.showDirectoryPicker();
          if(await folder.requestPermission({mode:'readwrite'})!=='granted'){folder=null;throw Error('未获得文件夹权限');}
          await rememberHandle(folder);folderRaw=await folderRead(binding.package_id+'.current.json');
          if(folderRaw){const restored=await C.restore(JSON.parse(folderRaw),cases,binding);if(!C.same(restored.response,response)){folder=null;throw Error('文件夹已有不同进度，请先用“恢复文件”导入 current.json；未覆盖。');}}
          await save();break;
        }
        case 'lock':if(locked){download(locked,'RF25_'+response.assignment_id+'_final.json');break;}writable();if(showMissing())break;C.validate(response,cases,binding,true);$('lock-confirm').showModal();break;
        case 'close-completion':$('completion-check').close();break;
        case 'cancel-lock':$('lock-confirm').close();break;
        case 'confirm-lock':{
          writable();const env=await C.lock(response,cases,binding);const p=await C.validateLock(env,cases,binding);
          // Persist the immutable lock separately before replacing the editable progress.
          if(localStorage.getItem(key)!==lastRaw)throw Error('锁定前发现另一页面修改；请重新打开');
          localStorage.setItem(key+':lock',JSON.stringify(env));locked=env;response=p;$('lock-confirm').close();disable();
          await save();download(locked,'RF25_'+response.assignment_id+'_final.json');render();notify(t('已锁定；可重新导出同一答卷','Locked; re-export returns the same answer'));break;
        }
      }
    });
  });
  document.addEventListener('keydown',e=>{if((e.key==='Enter'||e.key===' ')&&e.target.matches('g[data-select-node]')){e.preventDefault();e.target.dispatchEvent(new MouseEvent('click',{bubbles:true}));}});
  document.addEventListener('keydown',e=>{if(e.key==='Escape'&&!document.querySelector('dialog[open]')&&document.body.classList.contains('assessment-open')){document.body.classList.remove('assessment-open');updateLayout();$('quick-score').focus();}});
  document.addEventListener('change',e=>{
    const el=e.target;
    if(el.hasAttribute('data-compare-side')){const side=Number(el.dataset.compareSide),prior=comparisonPair[side];comparisonPair[side]=el.value;if(comparisonPair[1-side]===el.value)comparisonPair[1-side]=prior;renderComparison();return;}
    if(el.id==='restore-file'){if(el.files[0])enqueue(()=>restoreFile(el.files[0]));return;}
    if(el.id==='width'){document.documentElement.style.setProperty('--route-width',el.value+'%');scheduleView();return;}
    if(el.id==='reading-step'){goStep(el.value);return;}
    if(el.id==='step-review-pick'){if(el.value)goStep(el.value);return;}
    if(el.id==='zoom-size'){scaleImage(Number(el.value));return;}
    if(el.hasAttribute('data-map-pick')){if(el.value){const map=el.closest('.route-map');selectNode(map,el.value);cameras.get(map)?.center(el.value);}return;}
    if(el.id==='assignment'||el.dataset.field||el.dataset.risk||el.dataset.riskType||el.dataset.rank||el.dataset.comparison)enqueue(async()=>{
      writable();
      if(el.id==='assignment')response.assignment_id=el.value.trim().toUpperCase();
      if(el.dataset.field)review()[el.dataset.field]=el.value;
      if(el.dataset.comparison)review().si_comparison.dimensions[el.dataset.comparison]=el.value;
      if(el.dataset.risk){const r=review(),id=el.dataset.risk;r.key_risk_step_ids=r.key_risk_step_ids.filter(z=>z!==id);if(el.checked)r.key_risk_step_ids.push(id);else delete r.risk_types[id];}
      if(el.dataset.riskType){const r=review(),id=el.dataset.riskType;if(el.value){if(!r.key_risk_step_ids.includes(id))r.key_risk_step_ids.push(id);r.risk_types[id]=el.value;}else delete r.risk_types[id];}
      if(el.dataset.rank){const row=response.cases[current],values=Object.fromEntries([...document.querySelectorAll('[data-rank]')].map(s=>[s.dataset.rank,s.value]));const nums=[...new Set(Object.values(values).filter(v=>/^\d+$/.test(v)))].sort((a,b)=>Number(a)-Number(b));row.ranking=nums.map(v=>Object.keys(values).filter(k=>values[k]===v));row.unrankable_candidates=Object.keys(values).filter(k=>values[k]==='unrankable');}
      await save();if(el.dataset.risk||el.dataset.riskType){const open=$('risk-details').open;assessment();$('risk-details').open=open;}
    });
  });
  document.addEventListener('input',e=>{const input=e.target;if(input.hasAttribute('data-reaction-scale')){scaleReaction(input.closest('.reaction-view'),Number(input.value)/100);return;}if(input.hasAttribute('data-map-range')){scaleMap(input.closest('.route-map'),Number(input.value)/100);return;}if(input.id==='zoom-size'){scaleImage(Number(input.value));return;}if(input.id==='si-scale'){$('si-image').style.width=input.value+'%';siViews.set(current,{...siViews.get(current),scale:Number(input.value)});scheduleView();return;}if(input.id==='width'){document.documentElement.style.setProperty('--route-width',input.value+'%');scheduleView();return;}if(input.hasAttribute('data-step-note')){const caseId=input.dataset.reviewCase,label=input.dataset.reviewCandidate,id=input.dataset.stepNote,value=input.value;enqueue(async()=>{writable();const r=response.cases[caseId].candidate_reviews[label].step_reviews[id];r.note=value;r.updated_at=new Date().toISOString();await save();});return;}if(e.target.dataset.reason||e.target.hasAttribute('data-comparison-note')){const el=e.target,caseId=current,label=candidate;enqueue(async()=>{writable();const r=response.cases[caseId].candidate_reviews[label];if(el.dataset.reason)r.rationales[el.dataset.reason]=el.value;else r.si_comparison.note=el.value;await save();});}});
  window.addEventListener('storage',e=>{if(e.key===key&&e.newValue!==lastRaw||e.key===key+':lock'){blocked=true;disable();fail(Error('另一页面更改了进度。已暂停编辑；可下载本页备份后重新打开。'));}});
  try {
    lastRaw=localStorage.getItem(key);const immutable=localStorage.getItem(key+':lock');
    if(lastRaw){const p=await C.restore(JSON.parse(lastRaw),cases,binding);response=p.response;locked=p.lock;localStorage.setItem(key+':session-'+session,lastRaw);}
    if(immutable){const env=JSON.parse(immutable);response=await C.validateLock(env,cases,binding);locked=env;}
  }catch(e){blocked=true;fail(Error('本地进度损坏或不可访问，已停止覆盖。请保留文件并恢复有效备份。 '+e.message));}
  restoreView();$('assignment').value=response.assignment_id;render();requestAnimationFrame(()=>requestAnimationFrame(()=>window.scrollTo(0,restoredScroll)));
  if(!blocked)notify(locked?t('已恢复锁定答卷（只读）','Restored locked answer (read-only)'):t('候选路线已展开；点击结构可放大。SI 可随时查看。','Route ready. Click structures to zoom. SI is freely accessible.'));
})();
