/* Subgingival — dental biofilm IC + keystone explorer (no network canvas) */
(function(){
const O = DATA.organisms;            // [{code,name,role,color}]
const NORG = O.length;
const koOrg = DATA.koOrg;            // bitmask per KO
const rxnKos = DATA.rxnKos;          // [[koIdx,...], ...] reactions linking >=2 KOs
const codeIdx = {}; O.forEach((o,i)=>codeIdx[o.code]=i);

const state = { active: new Set() };

// ---------- palette ----------
const groups = [];
{ const seen={};
  O.forEach((o,i)=>{ (seen[o.role] ||= (groups.push([o.role,[]]),groups[groups.length-1][1])).push(i); });
}
const palette = document.getElementById('palette');
groups.forEach(([role,idxs])=>{
  const gl=document.createElement('div'); gl.className='group-label'; gl.textContent=role;
  palette.appendChild(gl);
  idxs.forEach(i=>{
    const o=O[i];
    const c=document.createElement('div'); c.className='chip'; c.dataset.i=i;
    c.style.color=o.color;
    const n=countKOs(i);
    c.innerHTML=`<span class="dot" style="background:${o.color}"></span>
      <span class="meta"><div class="nm">${o.name}</div><div class="role">${o.role}</div></span>
      <span class="kos">${n}</span><span class="check"></span>`;
    c.onclick=()=>toggle(i);
    palette.appendChild(c);
  });
});
function countKOs(b){ let n=0; const bit=1<<b; for(let i=0;i<koOrg.length;i++) if(koOrg[i]&bit) n++; return n; }

// ---------- presets ----------
const PRESETS=[
  ["Pioneers", ["sgo","ssa","sor","aos"]],
  ["+ acidogenic & bridges", ["sgo","ssa","sor","aos","smu","vpr","fnu"]],
  ["+ orange / aggressive", ["sgo","ssa","sor","aos","smu","vpr","fnu","pit","aat"]],
  ["Full plaque (12)", O.map(o=>o.code)],
  ["Reset", []],
];
const presetWrap=document.getElementById('presets');
PRESETS.forEach(([label,codes])=>{
  const b=document.createElement('button'); b.className='preset'; b.textContent=label;
  b.onclick=()=>{ state.active=new Set(codes.map(c=>codeIdx[c])); syncChips(); recompute(); };
  presetWrap.appendChild(b);
});

function toggle(i){ state.active.has(i)?state.active.delete(i):state.active.add(i); syncChips(); recompute(); }
function syncChips(){
  document.querySelectorAll('.chip').forEach(c=>{
    c.classList.toggle('on', state.active.has(+c.dataset.i));
  });
  document.getElementById('activecount').textContent=`${state.active.size} / ${NORG}`;
}

// ---------- IC core (power iteration on reaction projection) ----------
function activeMask(){ let m=0; state.active.forEach(b=>m|=(1<<b)); return m; }
function activeKOset(mask){ const s=new Set(); for(let i=0;i<koOrg.length;i++) if(koOrg[i]&mask) s.add(i); return s; }

// IC over an allowed Set of KO indices, using reaction incidences.
// Returns {ic, core, edges}. Edge count computed only when wantEdges.
function computeIC(allowed, wantEdges){
  const n=allowed.size; if(n<2) return {ic:NaN, core:0, edges:0};
  const local=new Map(), coreGlobal=[], inc=[];
  for(const v of rxnKos){
    let a=null;
    for(const g of v){ if(allowed.has(g)){ (a||=[]).push(g); } }
    if(a && a.length>=2){
      const la=a.map(g=>{ let l=local.get(g); if(l===undefined){l=coreGlobal.length; local.set(g,l); coreGlobal.push(g);} return l; });
      inc.push(la);
    }
  }
  const m=coreGlobal.length;
  if(m<2) return {ic:0, core:0, edges:0};
  let x=new Float64Array(m).fill(1/Math.sqrt(m));
  for(let it=0; it<160; it++){
    const y=new Float64Array(m);
    for(const a of inc){ let s=0; for(const i of a) s+=x[i]; for(const i of a) y[i]+=s-x[i]; }
    let nrm=0; for(let i=0;i<m;i++) nrm+=y[i]*y[i]; nrm=Math.sqrt(nrm);
    if(nrm===0) break;
    let diff=0; for(let i=0;i<m;i++){ const ny=y[i]/nrm; diff=Math.max(diff,Math.abs(ny-x[i])); x[i]=ny; }
    if(diff<1e-10) break;
  }
  let sum=0; for(let i=0;i<m;i++){ x[i]=Math.abs(x[i]); sum+=x[i]; }
  let H=0; if(sum>0){ for(let i=0;i<m;i++){ const p=x[i]/sum; if(p>0) H-=p*Math.log(p); } }
  const ic=H/Math.log(n);     // normalise by TOTAL allowed KOs (incl. isolated)
  let edges=0;
  if(wantEdges){
    const eset=new Set();
    for(const a of inc){ for(let p=0;p<a.length;p++) for(let q=p+1;q<a.length;q++){
      const i=coreGlobal[a[p]], j=coreGlobal[a[q]];
      eset.add(i<j?i+'-'+j:j+'-'+i);
    }}
    edges=eset.size;
  }
  return {ic, core:m, edges};
}

// ---------- main recompute ----------
let lastIC=0;
function recompute(){
  const mask=activeMask();
  const allowed=activeKOset(mask);
  const res=computeIC(allowed, true);
  const activeOrgs=[...state.active];

  let shared=0; allowed.forEach(i=>{ const m=koOrg[i]&mask; if(m&(m-1)) shared++; });
  setText('s_kos', allowed.size);
  setText('s_core', res.core);
  setText('s_edges', res.edges);
  setText('s_shared', shared);

  const icEl=document.getElementById('icval'), subEl=document.getElementById('icsub');
  if(isNaN(res.ic)){ icEl.textContent='—'; subEl.textContent='add ≥1 species'; lastIC=0; }
  else { animateNum(icEl,lastIC,res.ic); lastIC=res.ic;
    subEl.textContent=`${allowed.size.toLocaleString()} KOs · ${activeOrgs.length} species`; }

  // keystones: leave-one-out removing each org's UNIQUE active KOs
  const rows=[];
  for(const b of activeOrgs){
    const bit=1<<b;
    const allow2=new Set(); allowed.forEach(i=>{ if((koOrg[i]&mask)!==bit) allow2.add(i); });
    const d = isNaN(res.ic) ? NaN : res.ic - computeIC(allow2, false).ic;
    rows.push({b, delta:d, abs:Math.abs(d)});
  }
  rows.sort((p,q)=>q.abs-p.abs);
  renderKeystones(rows);
}
function setText(id,v){ document.getElementById(id).textContent = (+v).toLocaleString(); }
function animateNum(el,from,to){
  const t0=performance.now(), dur=520;
  function f(t){ const k=Math.min(1,(t-t0)/dur); const e=1-Math.pow(1-k,3);
    el.textContent=(from+(to-from)*e).toFixed(3); if(k<1) requestAnimationFrame(f); }
  requestAnimationFrame(f);
}

// ---------- keystone bars ----------
function renderKeystones(rows){
  const wrap=document.getElementById('keystones'); wrap.innerHTML='';
  if(!rows.length){ wrap.innerHTML='<div style="color:var(--ink-faint);font-size:11px;margin:6px 0">no species selected</div>'; return; }
  const max=Math.max(1e-9,...rows.map(r=>r.abs));
  rows.forEach((r,k)=>{
    const o=O[r.b];
    const row=document.createElement('div'); row.className='ks-row'+(k===0&&r.abs>1e-6?' top':'');
    const pct=Math.max(2,(r.abs/max)*100);
    const sign=r.delta>=0?'+':'−';
    row.innerHTML=`<div class="ks-name">${o.name}${k===0&&r.abs>1e-6?' <span class="crown">★</span>':''}</div>
      <div class="ks-bar-wrap"><div class="ks-bar" style="width:${pct}%;background:linear-gradient(90deg,${o.color}cc,${o.color})"></div>
      <div class="ks-val">${sign}${r.abs.toFixed(4)}</div></div>`;
    wrap.appendChild(row);
  });
}

// ---------- boot ----------
state.active=new Set(["sgo","ssa","sor","aos"].map(c=>codeIdx[c]));   // start with pioneers
syncChips(); recompute();
})();
