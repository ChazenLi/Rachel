/* The same response rules are used by the workbench and the researcher collector. */
(function(root) {
  'use strict';
  const SCHEMA = 'rf25-integrated-review-';
  const fields = ['step_chemical_plausibility','route_strategy_coherence','selectivity_compatibility_manageability','overall_advancement_score'];
  const risks = ['connectivity','atom_source','stereochemistry','coordination','selectivity','compatibility','protection','isolation','starting_material','missing_conditions','other'];
  const stepJudgments = ['plausible','needs_adjustment','chemical_issue','insufficient_evidence'];
  const comparisonFields = ['key_disconnections','construction_order','protection_state','selectivity','operation_granularity'];
  const obj = v => v !== null && typeof v === 'object' && !Array.isArray(v);
  const assert = (v, m) => { if (!v) throw Error(m); };
  const clone = v => JSON.parse(JSON.stringify(v));
  const canonical = v => Array.isArray(v) ? v.map(canonical) : obj(v) ? Object.fromEntries(Object.keys(v).sort().map(k => [k,canonical(v[k])])) : v;
  const same = (a,b) => JSON.stringify(canonical(a)) === JSON.stringify(canonical(b));
  const time = v => typeof v === 'string' && Number.isFinite(Date.parse(v));
  const score = v => v === 'insufficient_evidence' || Number.isInteger(v) && v >= 1 && v <= 10;
  const enumOrBlank = (v, values, complete) => values.includes(v) || !complete && v === '';
  const hash = async text => Array.from(new Uint8Array(await root.crypto.subtle.digest('SHA-256',new TextEncoder().encode(text))), b => b.toString(16).padStart(2,'0')).join('');
  function fresh(cases, binding) {
    return {schema_version:SCHEMA+'response/v4',package_id:binding.package_id,package_hash:binding.package_hash,
      evidence_version:binding.evidence_sha256,review_basis:binding.review_policy.policy_id,assignment_id:'',si_events:[],final_locked_at:null,
      cases:Object.fromEntries(cases.map(c => [c.case_id,{case_id:c.case_id,case_outcome:c.case_outcome,ranking_applicability:c.candidates.length>1?'within_case':'not_applicable',
        candidate_reviews:Object.fromEntries(c.candidates.map(x => [x.candidate_label,{candidate_label:x.candidate_label,
          scores:Object.fromEntries(fields.map(f=>[f,''])),advance_decision:'',information_sufficiency:'',
          key_risk_step_ids:[],risk_types:{},rationales:Object.fromEntries(fields.map(f=>[f,''])),
          step_reviews:Object.fromEntries(x.steps.map(s=>[s.step_id,{judgment:'',note:'',updated_at:null}])),
          optional_initial_impression:null,si_comparison:{dimensions:Object.fromEntries(comparisonFields.map(f=>[f,''])),note:''}}])),ranking:[],unrankable_candidates:[]}]))};
  }
  function validate(v,cases,binding,complete=true) {
    assert(obj(v) && v.schema_version===SCHEMA+'response/v4','旧版或不支持的答卷协议 / Unsupported response');
    assert(v.package_id===binding.package_id && v.package_hash===binding.package_hash && v.evidence_version===binding.evidence_sha256,'包或证据版本不匹配 / Package mismatch');
    assert(v.review_basis===binding.review_policy.policy_id,'评价口径不匹配 / Review basis mismatch');
    assert(typeof v.assignment_id==='string' && (/^[A-Z0-9]{1,16}$/.test(v.assignment_id) || !complete && v.assignment_id===''),'评审标识须为 1–16 位大写字母或数字');
    assert(obj(v.cases) && same(Object.keys(v.cases).sort(),cases.map(c=>c.case_id).sort()),'案例集合不完整');
    assert(Array.isArray(v.si_events),'SI 浏览记录缺失');
    for(const ev of v.si_events) {
      const c=cases.find(c=>c.case_id===ev.case_id);
      assert(c && time(ev.at) && ['panel_open','page_loaded','excerpt_open','full_pdf_open'].includes(ev.kind),'无效 SI 浏览记录');
      if(ev.kind==='page_loaded') assert(c.si.pages.some(p=>p.pdf_page===ev.page),'SI 页码不属于本案例');
    }
    for(const c of cases) {
      const row=v.cases[c.case_id], labels=c.candidates.map(x=>x.candidate_label);
      assert(obj(row) && row.case_id===c.case_id && row.case_outcome===c.case_outcome,'案例标识不一致');
      assert(obj(row.candidate_reviews) && same(Object.keys(row.candidate_reviews).sort(),labels.slice().sort()),'候选集合不完整');
      for(const x of c.candidates) {
        const r=row.candidate_reviews[x.candidate_label], prefix=c.case_id+' / '+x.candidate_label+': ';
        assert(obj(r) && r.candidate_label===x.candidate_label,prefix+'候选标识错误');
        assert(obj(r.scores) && same(Object.keys(r.scores).sort(),fields.slice().sort()) && fields.every(f=>score(r.scores[f]) || !complete && r.scores[f]===''),prefix+'四项评分未完成');
        assert(enumOrBlank(r.advance_decision,['yes','uncertain','no'],complete),prefix+'推进决定未完成');
        assert(enumOrBlank(r.information_sufficiency,['sufficient','partly_missing','critically_missing'],complete),prefix+'信息充分性未完成');
        const ids=x.steps.map(s=>s.step_id);
        assert(obj(r.step_reviews)&&same(Object.keys(r.step_reviews).sort(),ids.slice().sort()),prefix+'步骤简评集合不一致');
        for(const id of ids){
          const s=r.step_reviews[id];
          assert(obj(s)&&enumOrBlank(s.judgment,stepJudgments,false)&&typeof s.note==='string',prefix+id+': 步骤简评格式错误');
          assert(s.updated_at===null||time(s.updated_at),prefix+id+': 步骤简评时间错误');
          assert((!s.judgment&&!s.note)||time(s.updated_at),prefix+id+': 步骤简评缺少记录时间');
        }
        assert(Array.isArray(r.key_risk_step_ids) && new Set(r.key_risk_step_ids).size===r.key_risk_step_ids.length && r.key_risk_step_ids.every(id=>ids.includes(id)),prefix+'风险步骤错误');
        assert(obj(r.risk_types) && Object.entries(r.risk_types).every(([id,t])=>r.key_risk_step_ids.includes(id)&&risks.includes(t)),prefix+'风险类型与步骤不一致');
        assert(obj(r.rationales)&&fields.every(f=>typeof r.rationales[f]==='string'),prefix+'理由格式错误');
        assert(obj(r.si_comparison)&&obj(r.si_comparison.dimensions)&&comparisonFields.every(f=>['','similar','different','unclear'].includes(r.si_comparison.dimensions[f]))&&typeof r.si_comparison.note==='string',prefix+'SI 对照记录格式错误');
        const imp=r.optional_initial_impression;
        if(imp!==null) {
          assert(obj(imp)&&time(imp.recorded_at)&&typeof imp.note==='string'&&enumOrBlank(imp.advance_decision,['yes','uncertain','no'],false)&&enumOrBlank(imp.information_sufficiency,['sufficient','partly_missing','critically_missing'],false),prefix+'初判格式错误');
          assert(!v.si_events.some(ev=>ev.case_id===c.case_id && Date.parse(ev.at)<=Date.parse(imp.recorded_at)),prefix+'初判并非在本案例首次打开 SI 前保存');
        }
      }
      assert(Array.isArray(row.ranking)&&row.ranking.every(g=>Array.isArray(g)&&g.length>0)&&Array.isArray(row.unrankable_candidates),'排名格式错误');
      const comparative=labels.length>1;
      assert(row.ranking_applicability===(comparative?'within_case':'not_applicable'),c.case_id+': 排名适用状态错误');
      const all=row.ranking.flat().concat(row.unrankable_candidates);
      if(!comparative)assert(all.length===0,c.case_id+': 单候选或无路线案例不填写排名');
      else assert(new Set(all).size===all.length && all.every(l=>labels.includes(l)) && (!complete || all.length===labels.length),c.case_id+': 排名/无法排名须互斥且覆盖全部候选');
    }
    assert(v.final_locked_at===null || time(v.final_locked_at),'无效锁定时间');
    return v;
  }
  async function lock(v,cases,binding) {
    const p=clone(v); p.final_locked_at=new Date().toISOString(); validate(p,cases,binding,true);
    const payload_json=JSON.stringify(p);
    return {schema_version:SCHEMA+'lock/v4',payload_json,sha256:await hash(payload_json)};
  }
  async function validateLock(env,cases,binding) {
    assert(obj(env)&&env.schema_version===SCHEMA+'lock/v4'&&typeof env.payload_json==='string','仅接受新版一体化锁定答卷 / Legacy answer rejected');
    assert(await hash(env.payload_json)===env.sha256,'锁定答卷校验失败');
    const p=JSON.parse(env.payload_json);validate(p,cases,binding,true);assert(time(p.final_locked_at),'缺少最终锁定时间');return p;
  }
  async function progress(response,env,cases,binding) {
    validate(response,cases,binding,false);
    if(env) assert(same(await validateLock(env,cases,binding),response),'锁定快照与进度不一致');
    else assert(response.final_locked_at===null,'缺少锁定快照');
    const payload_json=JSON.stringify({response,lock:env||null});
    return {schema_version:SCHEMA+'progress/v4',package_id:binding.package_id,payload_json,sha256:await hash(payload_json)};
  }
  async function restore(v,cases,binding) {
    if(v.schema_version===SCHEMA+'lock/v4')return {response:await validateLock(v,cases,binding),lock:v};
    assert(v.schema_version===SCHEMA+'progress/v4'&&v.package_id===binding.package_id&&typeof v.payload_json==='string','旧版/其他版本进度不可导入');
    assert(await hash(v.payload_json)===v.sha256,'进度文件损坏');
    const p=JSON.parse(v.payload_json);await progress(p.response,p.lock,cases,binding);return p;
  }
  function candidateComplete(c,row,label) {
    const r=row.candidate_reviews[label];
    return !!r && fields.every(f=>score(r.scores[f])) && ['yes','uncertain','no'].includes(r.advance_decision)
      && ['sufficient','partly_missing','critically_missing'].includes(r.information_sufficiency)
      && (c.candidates.length<=1 || row.ranking.flat().includes(label) || row.unrankable_candidates.includes(label));
  }
  function stepCoverage(x,r){
    const judgments=Object.fromEntries(stepJudgments.map(j=>[j,0]));
    for(const s of x.steps){const value=r.step_reviews[s.step_id].judgment;if(stepJudgments.includes(value))judgments[value]++;}
    const reviewed=Object.values(judgments).reduce((n,v)=>n+v,0);
    return {total:x.steps.length,reviewed,unreviewed:x.steps.length-reviewed,judgments};
  }
  root.RF25={candidateComplete,stepCoverage,stepJudgments,fields,risks,comparisonFields,clone,same,hash,fresh,validate,lock,validateLock,progress,restore};
  if(typeof module!=='undefined')module.exports=root.RF25;
})(globalThis);
