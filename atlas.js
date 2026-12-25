'use strict';
const $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)];
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const SUP_MAP={'-':'\u207b','0':'\u2070','1':'\u00b9','2':'\u00b2','3':'\u00b3','4':'\u2074','5':'\u2075','6':'\u2076','7':'\u2077','8':'\u2078','9':'\u2079'};
const fmt=n=>n==null||Number.isNaN(Number(n))?'\u2014':Number(n).toLocaleString('en-US');
function cleanZero(v,d=2){const n=Number(v);return Math.abs(n)<0.5*Math.pow(10,-d)?0:n;}
function round(v,d=2){
 if(v==null||Number.isNaN(Number(v)))return '\u2014';
 const n=cleanZero(v,d);
 return n<0?'\u2212'+Math.abs(n).toFixed(d):n.toFixed(d);
}
function fmtSigned(v,d=3){
 if(v==null||Number.isNaN(Number(v)))return '\u2014';
 const n=cleanZero(v,d);
 if(n===0)return (0).toFixed(d);
 return (n>0?'+':'\u2212')+Math.abs(n).toFixed(d);
}
function fmtSci(n){
 const [m,e]=n.toExponential(2).split('e');
 const exp=String(parseInt(e,10)).replace(/[-0-9]/g,ch=>SUP_MAP[ch]||ch);
 return `${m}\u00d710${exp}`;
}
function dec(v){
 if(v==null||Number.isNaN(Number(v)))return '\u2014';
 const n=Number(v);
 if(n===0)return '< 1\u00d710\u207b\u2074';
 if(n<0.001)return fmtSci(n);
 if(n<0.01)return n.toFixed(4);
 return n.toFixed(3);
}
const maskVisR=v=>(v==null||Number(v)===-9||Number.isNaN(Number(v)))?'\u2014':fmtSigned(v,3);

const peptide=DATA.peptides, pairs=DATA.organ_pairs, meta=DATA.meta, loops=DATA.feedback_loops, byID=new Map(peptide.map(p=>[p.ensg,p]));
const bySymbol=new Map();
for(const p of peptide){if(!bySymbol.has(p.symbol))bySymbol.set(p.symbol,[]);bySymbol.get(p.symbol).push(p);}
const cv=[...new Set(pairs.map(x=>x.cv))], gi=[...new Set(pairs.map(x=>x.gi))], organs=[...cv,...gi,'Whole_Blood'];
const orgNames={
 Heart_LV:['Left ventricle','\u5de6\u5fc3\u5ba4'],Heart_AA:['Atrial appendage','\u5fc3\u8033'],Artery_Coronary:['Coronary artery','\u51a0\u72b6\u52a8\u8109'],Artery_Aorta:['Aorta','\u4e3b\u52a8\u8109'],
 Esophagus_Mucosa:['Esophageal mucosa','\u98df\u7ba1\u9ecf\u819c'],Esophagus_Muscularis:['Esophageal muscle','\u98df\u7ba1\u808c\u5c42'],Esophagus_GEJ:['Gastroesophageal junction','\u80c3\u98df\u7ba1\u4ea4\u754c\u5904'],Stomach:['Stomach','\u80c3'],Small_Intestine_Ileum:['Ileum','\u56de\u80a0'],Colon_Transverse:['Transverse colon','\u6a2a\u7ed3\u80a0'],Colon_Sigmoid:['Sigmoid colon','\u4e59\u72b6\u7ed3\u80a0'],Liver:['Liver','\u809d\u810f'],Pancreas:['Pancreas','\u80f0\u817a'],Whole_Blood:['Whole blood','\u5168\u8840']
};
const organ=o=>orgNames[o]?L(...orgNames[o]):o, gold=p=>Boolean(p&&(p.is_goldA||p.is_goldB));
const loopActiveOrgans=new Set(loops.flatMap(l=>[l.cardio_organ,l.digestive_organ]));
const repoURL='https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io', original='https://evocardiogi-pepatlas.github.io/';
const contactEmail='yzyyu66@gmail.com';
const conceptDOI='10.5281/zenodo.25224068', versionDOI='10.5281/zenodo.25233980';
const resources=window.localAtlasResources||'./';

const icons={
 glass:'<circle cx="10.5" cy="10.5" r="7.5"/><path d="m16.2 16.2 5.2 5.2"/>',
 globe:'<circle cx="12" cy="12" r="9.5"/><ellipse cx="12" cy="12" rx="4.2" ry="9.5"/><path d="M2.5 12h19"/>',
 chev:'<path d="m6 9 6 6 6-6"/>',menu:'<path d="M3 6h18M3 12h18M3 18h18"/>',
 close:'<path d="M5 5l14 14M19 5 5 19"/>',copy:'<rect x="8" y="8" width="13" height="13" rx="2"/><path d="M15 5V3H4a1 1 0 0 0-1 1v11h2"/>',
 link:'<path d="M10 13a5 5 0 0 0 7.54.54l3-3a5 5 0 0 0-7.07-7.07l-1.72 1.71"/><path d="M14 11a5 5 0 0 0-7.54-.54l-3 3a5 5 0 0 0 7.07 7.07l1.71-1.71"/>',
 dl:'<path d="M12 3v12m0 0-4-4m4 4 4-4M4 19h16"/>',
 left:'<path d="m15 18-6-6 6-6"/>',right:'<path d="m9 18 6-6-6-6"/>',
 sliders:'<path d="M4 6h16M7 12h10M10 18h4"/>',
 zoom:'<circle cx="11" cy="11" r="7"/><path d="m20 20-4.35-4.35M11 8v6M8 11h6"/>',
 git:'<path fill="currentColor" stroke="none" d="M12 1a11 11 0 0 0-3.48 21.44c.55.1.75-.24.75-.53v-2.05c-3.06.67-3.7-1.3-3.7-1.3-.5-1.27-1.23-1.61-1.23-1.61-1-.68.08-.67.08-.67 1.1.08 1.68 1.14 1.68 1.14.98 1.68 2.57 1.2 3.2.92.1-.71.38-1.2.7-1.47-2.44-.28-5.01-1.22-5.01-5.44 0-1.2.43-2.18 1.13-2.95-.11-.27-.49-1.39.11-2.9 0 0 .93-.3 3.03 1.13a10.62 10.62 0 0 1 5.51 0c2.1-1.43 3.03-1.13 3.03-1.13.6 1.51.22 2.63.11 2.9.71.77 1.14 1.75 1.14 2.95 0 4.23-2.57 5.16-5.03 5.43.4.35.75 1.01.75 2.04v3.01c0 .3.2.64.75.53A11 11 0 0 0 12 1Z"/>'
};
const icon=(id,w=20)=>`<svg aria-hidden="true" width="${w}" height="${w}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.75" stroke-linecap="round" stroke-linejoin="round">${icons[id]}</svg>`;
const brand=()=>`<a class="brand" href="#home"><span class="brand-emblem"><img width="24" height="24" alt="" src="assets/mark.svg"></span><span class="brand-text"><b>EvoCardioGI</b><span class="brand-sub">PepAtlas</span></span></a>`;
const labels=()=>({
 home:L('Overview','\u6982\u89c8'),
 search:L('Peptide explorer','\u5fae\u80bd\u68c0\u7d22'),
 map:L('Organ atlas','\u5668\u5b98\u56fe\u8c31'),
 feedback:L('Feedback loops','\u53cd\u9988\u73af'),
 kinome:L('Kinome & scanner','\u6fc0\u9176\u4e0e\u5e8f\u5217\u626b\u63cf'),
 convergence:L('Convergence & RPPA','\u529f\u80fd\u8d8b\u540c\u4e0e RPPA'),
 plasma:L('Population plasma & pQTL','\u4eba\u7fa4\u8840\u6d46\u86cb\u767d\u4e0e pQTL'),
 evoregen:L('EvoRegen & chromatin','\u8de8\u7269\u79cd\u518d\u751f\u4e0e\u67d3\u8272\u8d28\u9501'),
 wetlab:L('Validation & PRM','\u5b9e\u9a8c\u9a8c\u8bc1\u4e0e PRM'),
 resources:L('Resources','\u8d44\u6e90\u4e0e\u6587\u6863')
});
const sections=['feedback','kinome','convergence','plasma','evoregen','wetlab'];
const dropdownSections=['feedback','kinome','convergence','wetlab'];
let route='home',selCV='Heart_LV',selGI='Liver',focusDir='both',loopOrg='',loopGold=false,loopQ='',loopSort='',loopOrder='desc',pageNo=0,feature='PPP1R14B-AS1',tpmLogScale=false,homeTab='peptides',filtersCollapsed=false;
const emptyFilter=()=>({q:'',scope:'',dir:'',tier:'',proof:'',organ:'',pair:'',sort:'max_score',order:''});
let filters=emptyFilter();

let _toastTimer=null,_toastHideTimer=null,_lastFocus=null,_dlgWired=false,_lbIndex=-1,_resizeBound=false;
function showToast(msg){
 const t=$('#toast');if(!t)return;
 if(typeof clearTimeout==='function'){if(_toastTimer)clearTimeout(_toastTimer);if(_toastHideTimer)clearTimeout(_toastHideTimer);}
 t.classList?.toggle?.('toast-hide',false);
 t.textContent=String(msg||'');
 t.hidden=false;
 _toastTimer=setTimeout(()=>{
  t.classList?.toggle?.('toast-hide',true);
  _toastHideTimer=setTimeout(()=>{t.hidden=true;t.textContent='';t.classList?.toggle?.('toast-hide',false);},200);
 },2300);
}
async function copyText(str,b,toastMsg){
 let ok=false;
 try{
  if(typeof navigator!=='undefined'&&navigator.clipboard&&typeof navigator.clipboard.writeText==='function'){
   await navigator.clipboard.writeText(str);ok=true;
  }
 }catch{}
 if(!ok){
  try{
   const ta=document.createElement('textarea');
   ta.value=str;ta.setAttribute('readonly','');
   ta.style.cssText='position:fixed;top:-9999px;left:-9999px;opacity:0;';
   document.body.appendChild(ta);ta.focus();ta.select();
   ok=Boolean(document.execCommand&&document.execCommand('copy'));
   ta.remove();
  }catch{}
 }
 if(b){
  if(b.dataset&&!b.dataset.origHtml)b.dataset.origHtml=b.innerHTML;
  b.textContent=ok?L('Copied \u2713','\u5df2\u590d\u5236 \u2713'):L('Select & copy','\u9009\u4e2d\u540e\u590d\u5236');
  if(typeof clearTimeout==='function'&&b._copyTimer)clearTimeout(b._copyTimer);
  b._copyTimer=setTimeout(()=>{if(b.dataset&&b.dataset.origHtml!=null)b.innerHTML=b.dataset.origHtml;},1700);
 }
 showToast(toastMsg||(ok?L('Copied to clipboard','\u5df2\u590d\u5236\u5230\u526a\u8d34\u677f'):L('Copy failed \u2014 select manually','\u590d\u5236\u5931\u8d25\uff0c\u8bf7\u624b\u52a8\u9009\u4e2d')));
 return ok;
}
window.showToast=showToast;
window.copyText=copyText;

function syncUrl(hashStr,langVal){
 if(typeof history==='undefined'||typeof history.replaceState!=='function')return;
 try{
  const sp=new URLSearchParams(location.search||'');
  if(langVal)sp.set('lang',langVal);
  const qs=sp.toString();
  const path=(location.pathname||'')+(qs?'?'+qs:'')+(hashStr!=null?(hashStr?'#'+hashStr:''):(location.hash||''));
  history.replaceState(null,'',path);
 }catch{}
}
function buildSearchHash(){
 const p=new URLSearchParams();
 if(filters.q.trim())p.set('q',filters.q.trim());
 if(filters.scope)p.set('scope',filters.scope);
 if(filters.dir)p.set('dir',filters.dir);
 if(filters.tier)p.set('tier',filters.tier);
 if(filters.proof)p.set('proof',filters.proof);
 if(filters.organ)p.set('organ',filters.organ);
 if(filters.pair)p.set('pair',filters.pair);
 if(filters.sort&&filters.sort!=='max_score')p.set('sort',filters.sort);
 if(filters.order)p.set('order',filters.order);
 if(pageNo>0)p.set('page',String(pageNo+1));
 const qs=p.toString();
 return qs?'search?'+qs:'search';
}
function buildMapHash(){
 const p=new URLSearchParams();
 p.set('cv',selCV);p.set('gi',selGI);
 if(focusDir!=='both')p.set('dir',focusDir);
 return 'map?'+p.toString();
}
function buildFeedbackHash(){
 const p=new URLSearchParams();
 if(loopQ.trim())p.set('q',loopQ.trim());
 if(loopOrg)p.set('organ',loopOrg);
 if(loopGold)p.set('gold','1');
 if(loopSort)p.set('sort',loopSort);
 if(loopSort&&loopOrder)p.set('order',loopOrder);
 if(pageNo>0)p.set('page',String(pageNo+1));
 const qs=p.toString();
 return qs?'feedback?'+qs:'feedback';
}

function idx(x,ensg){
 if(ensg&&byID.has(ensg))return byID.get(ensg);
 if(!x)return null;
 if(byID.has(x))return byID.get(x);
 const hits=bySymbol.get(x);
 if(!hits||!hits.length)return null;
 if(hits.length===1)return hits[0];
 return [...hits].sort((a,b)=>(Number(gold(b))-Number(gold(a)))||((b.max_score||0)-(a.max_score||0)))[0];
}
function getM14Info(p){
 const lut=window.MOD14_DATA?.dossier_lookup;
 if(!lut||!p)return null;
 if(lut[p.ensg])return lut[p.ensg];
 const bySym=lut[p.symbol];
 if(!bySym)return null;
 if(bySym.ensg&&bySym.ensg!==p.ensg)return null;
 if(bySym.track&&bySym.track!==p.host_track)return null;
 return bySym;
}
function getM15Info(p){
 const lut=window.MOD15_DATA?.dossier_lookup;
 if(!lut||!p)return null;
 if(lut[p.ensg])return lut[p.ensg];
 const bySym=lut[p.symbol];
 if(!bySym)return null;
 if(bySym.ensg&&bySym.ensg!==p.ensg)return null;
 if(bySym.track&&bySym.track!==p.host_track)return null;
 const hits=bySymbol.get(p.symbol)||[];
 if(hits.length>1&&idx(p.symbol)?.ensg!==p.ensg)return null;
 return bySym;
}

function translateStaticNodes(){
 $$('[data-en][data-zh]').forEach(el=>{
  const txt=L(el.getAttribute('data-en'),el.getAttribute('data-zh'));
  if(txt!=null)el.textContent=txt;
 });
 $$('[data-aria-en][data-aria-zh]').forEach(el=>{
  const txt=L(el.getAttribute('data-aria-en'),el.getAttribute('data-aria-zh'));
  if(txt!=null)el.setAttribute('aria-label',txt);
 });
 $$('[data-en-placeholder][data-zh-placeholder],[data-ph-en][data-ph-zh]').forEach(el=>{
  const enPh=el.getAttribute('data-en-placeholder')??el.getAttribute('data-ph-en');
  const zhPh=el.getAttribute('data-zh-placeholder')??el.getAttribute('data-ph-zh');
  const txt=L(enPh,zhPh);
  if(txt!=null)el.setAttribute('placeholder',txt);
 });
}

function navigation(){
 const names=labels();
 const navShort={
  home:L('Overview','\u6982\u89c8'),
  search:L('Peptides','\u5fae\u80bd\u68c0\u7d22'),
  map:L('Organ Atlas','\u5668\u5b98\u56fe\u8c31'),
  plasma:L('Plasma pQTL','\u8840\u6d46 pQTL'),
  evoregen:L('EvoRegen','\u518d\u751f\u67d3\u8272\u8d28'),
  resources:L('API & Docs','\u63a5\u53e3\u4e0e\u6587\u6863')
 };
 const topLink=(k,badge='')=>`<a href="#${k}" ${k===route?'aria-current="page"':''}><span>${navShort[k]||names[k]}</span>${badge}</a>`;
 const subLink=k=>`<a href="#${k}" ${k===route?'aria-current="page"':''}>${names[k]}</a>`;
 $('#mast').innerHTML=`<div class="cxg-header-inner">${brand()}<nav id="primary" aria-label="${L('Primary navigation','\u4e3b\u5bfc\u822a')}">
  <div class="cxg-nav-group">
   <span class="cxg-nav-eyebrow">${L('ATLAS','\u6838\u5fc3\u56fe\u8c31')}</span>
   <div class="cxg-nav-items">
    ${topLink('home')}${topLink('search')}${topLink('map')}${topLink('plasma')}${topLink('evoregen','<span class="cxg-new">NEW</span>')}
   </div>
  </div>
  <span class="cxg-nav-sep" aria-hidden="true"></span>
  <div class="cxg-nav-group">
   <span class="cxg-nav-eyebrow">${L('ANALYSIS & API','\u5206\u6790\u4e0e\u63a5\u53e3')}</span>
   <div class="cxg-nav-items">
    <div class="dropdown"><button type="button" id="analysisBtn" aria-expanded="false" aria-haspopup="true" aria-controls="analysisMenu" class="${dropdownSections.includes(route)?'active':''}">${L('Analysis','\u5206\u6790\u5de5\u5177')}${icon('chev',14)}</button>
    <div class="submenu" id="analysisMenu" hidden>${sections.map(subLink).join('')}</div></div>
    ${topLink('resources')}
   </div>
  </div>
 </nav>
 <div class="utilities"><button type="button" id="quickSearchBtn" class="cxg-cmd-trigger" aria-label="${L('Quick search peptides or pages (Cmd+K)','\u5feb\u901f\u68c0\u7d22\u5fae\u80bd\u6216\u9875\u9762 (Cmd+K)')}">${icon('glass',14)}<span class="cxg-cmd-label">${L('Search\u2026','\u5feb\u901f\u68c0\u7d22\u2026')}</span><kbd class="cxg-kbd">\u2318K</kbd></button><button type="button" id="language" aria-label="${L('Switch language to Chinese','\u5207\u6362\u8bed\u8a00\u4e3a\u82f1\u6587')}">${icon('globe',15)}${L('\u4e2d\u6587','EN')}</button><a aria-label="GitHub" title="GitHub" target="_blank" rel="noopener" href="${repoURL}">${icon('git',19)}</a><button type="button" id="hamburger" aria-expanded="false" aria-controls="primary" aria-label="${L('Menu','\u83dc\u5355')}">${icon('menu',20)}</button></div></div>`;
 if($('#quickSearchBtn'))$('#quickSearchBtn').onclick=()=>openQuickSearch();
 const ab=$('#analysisBtn'), sm=$('#analysisMenu'), dd=$('.dropdown'), hb=$('#hamburger'), pri=$('#primary');
 if(ab&&sm)ab.onclick=()=>{sm.hidden=!sm.hidden;ab.setAttribute?.('aria-expanded',String(!sm.hidden));};
 if(dd&&sm&&dd.addEventListener)dd.addEventListener('focusout',e=>{
  if(!sm.hidden&&(!e.relatedTarget||!dd.contains(e.relatedTarget))){sm.hidden=true;ab?.setAttribute?.('aria-expanded','false');}
 });
 if(hb&&pri)hb.onclick=()=>hb.setAttribute?.('aria-expanded',String(pri.classList.toggle('open')));
 if($('#language'))$('#language').onclick=()=>{
  const q=$('#homeQ')?.value;
  currentLang=L('zh','en');
  try{localStorage.setItem('pepLanguage',currentLang);}catch{}
  syncUrl(null,currentLang);
  if(typeof initWetlabStudio==='function'){
   const prevWet=$('#wetlabSelect')?.value;
   initWetlabStudio();
   if(prevWet&&$('#wetlabSelect'))$('#wetlabSelect').value=prevWet;
  }
  render();
  if(q!=null&&$('#homeQ'))$('#homeQ').value=q;
 };
 $('footer').innerHTML=`<div class="cxg-foot-wrap"><div class="cxg-foot-top">${brand()}<div class="cxg-foot-links"><a href="#home">${navShort.home}</a><a href="#search">${navShort.search}</a><a href="#map">${navShort.map}</a><a href="#plasma">${navShort.plasma}</a><a href="#evoregen">${navShort.evoregen}</a><a href="#resources">${navShort.resources}</a><a href="${repoURL}" target="_blank" rel="noopener">GitHub</a></div></div><div class="cxg-foot-bottom"><p>\u00a9 2026 EvoCardioGI-PepAtlas \u00b7 ${L('Zhangyi Yu et al.','\u4e8e\u7ae0\u6bc5\u7b49')} \u00b7 v2.3.0</p><div class="cxg-foot-legal"><a href="https://doi.org/${versionDOI}" target="_blank" rel="noopener">DOI ${versionDOI}</a><a href="${assetPath('LICENSE')}" target="_blank" rel="noopener">MIT / CC BY 4.0</a><a href="${repoURL}/issues/new" target="_blank" rel="noopener">${L('Report issue','\u53cd\u9988\u95ee\u9898')}</a></div></div></div>`;
}

const examples=['PPP1R14B-AS1','DLEU1','HOTAIRM1','S1PR1-DT','EIF2AK3'];

function matchPeptidesQuick(rawQ,limit=6){
 const q=(rawQ||'').trim().toUpperCase();
 if(!q)return [];
 const hits=[];
 for(const p of peptide){
  const sym=String(p.symbol||'').toUpperCase(), orf=String(p.orf_id||'').toUpperCase(), ensg=String(p.ensg||'').toUpperCase(), seq=String(p.aa_seq||'').toUpperCase();
  let rank=0;
  if(sym===q||orf===q||ensg===q)rank=100;
  else if(sym.startsWith(q))rank=80;
  else if(sym.includes(q))rank=60;
  else if(orf.includes(q)||ensg.includes(q))rank=40;
  else if(q.length>=4&&seq.includes(q))rank=20;
  if(rank)hits.push({p,rank:rank+(gold(p)?10:0)+(p.max_score||0)/1000});
 }
 hits.sort((a,b)=>b.rank-a.rank);
 return {total:hits.length,items:hits.slice(0,limit).map(x=>x.p)};
}

function openQuickSearch(initialQ=''){
 const names=labels();
 const routeItems=Object.keys(names).map(k=>({key:k,title:names[k],href:'#'+k}));
 showDialog(`<div class="cxg-cmd-box">
  <div class="cxg-cmd-inputrow">${icon('glass',18)}<input id="cmdInput" type="search" autocomplete="off" spellcheck="false" value="${esc(initialQ)}" aria-label="${L('Search peptides, ORFs, or pages','\u68c0\u7d22\u5fae\u80bd\u3001ORF \u6216\u9875\u9762')}" placeholder="${L('Jump to gene, ORF, Ensembl ID, sequence, or module\u2026','\u8f93\u5165\u57fa\u56e0\u3001ORF ID\u3001Ensembl ID\u3001\u5e8f\u5217\u6216\u5206\u6790\u6a21\u5757\u2026')}"></div>
  <div id="cmdResults" class="cxg-cmd-results" role="listbox"></div>
  <div class="cxg-cmd-foot"><span><kbd>\u2191</kbd><kbd>\u2193</kbd> ${L('Select','\u9009\u62e9')}</span><span><kbd>\u21b5</kbd> ${L('Open','\u6253\u5f00')}</span><span><kbd>Esc</kbd> ${L('Close','\u5173\u95ed')}</span></div>
 </div>`,false,`<span id="detailTitle" class="lb-title cxg-cmd-hdr">${L('Quick Search','\u5168\u7ad9\u5feb\u901f\u68c0\u7d22')}</span>`);
 const dlg=$('#detail');
 dlg?.classList?.add?.('cxg-cmd-dlg');
 dlg?.addEventListener?.('close',()=>dlg?.classList?.remove?.('cxg-cmd-dlg'),{once:true});
 const inp=$('#cmdInput'), box=$('#cmdResults');
 let activeIdx=0, entries=[];
 const drawCmd=()=>{
  const q=(inp?.value||'').trim(), up=q.toUpperCase();
  entries=[];
  const parts=[];
  if(q){
   const res=matchPeptidesQuick(q,8);
   if(res.items.length){
    parts.push(`<div class="cxg-cmd-sec">${L('Micropeptide Hosts','\u5fae\u80bd\u5bbf\u4e3b')} (${fmt(res.total)})</div>`);
    res.items.forEach(p=>{
     const idxNo=entries.length;
     entries.push({type:'pep',p});
     parts.push(`<button type="button" class="cxg-cmd-row" data-cmd-idx="${idxNo}" role="option"><div><b><i>${esc(p.symbol)}</i></b>${gold(p)?` <span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<small>${esc(p.orf_id)} \u00b7 ${esc(p.ensg)}</small></div><span class="cxg-cmd-meta"><span class="cxg-tag">${esc(p.evo_tier.split(':')[0])}</span><span class="mono-num">${p.mature_len} aa</span></span></button>`);
    });
    if(res.total>res.items.length){
     const idxNo=entries.length;
     entries.push({type:'search',q});
     parts.push(`<button type="button" class="cxg-cmd-row cxg-cmd-all" data-cmd-idx="${idxNo}" role="option"><span>${L(`View all ${fmt(res.total)} matches for "${esc(q)}" in Peptide Explorer`,`\u5728\u5fae\u80bd\u68c0\u7d22\u4e2d\u67e5\u770b\u201c${esc(q)}\u201d\u7684\u5168\u90e8 ${fmt(res.total)} \u6761\u7ed3\u679c`)} \u2192</span></button>`);
    }
   }
   const rHits=routeItems.filter(r=>r.title.toUpperCase().includes(up)||r.key.toUpperCase().includes(up));
   if(rHits.length){
    parts.push(`<div class="cxg-cmd-sec">${L('Portal Modules','\u5e73\u53f0\u6a21\u5757')}</div>`);
    rHits.forEach(r=>{
     const idxNo=entries.length;
     entries.push({type:'route',href:r.href});
     parts.push(`<button type="button" class="cxg-cmd-row" data-cmd-idx="${idxNo}" role="option"><span>${esc(r.title)}</span><span class="cxg-cmd-meta mono-num">${esc(r.href)}</span></button>`);
    });
   }
   if(!entries.length){
    parts.push(`<div class="cxg-cmd-empty">${L('No matching micropeptides or modules. Try PPP1R14B-AS1, S1PR1-DT, LINC02987, or GAS1.','\u672a\u627e\u5230\u5339\u914d\u9879\uff0c\u53ef\u5c1d\u8bd5 PPP1R14B-AS1\u3001S1PR1-DT\u3001LINC02987 \u6216 GAS1\u3002')}</div>`);
   }
  }else{
   parts.push(`<div class="cxg-cmd-sec">${L('Flagship Gold Micropeptides','\u65d7\u8230 Gold \u5fae\u80bd')}</div>`);
   ['PPP1R14B-AS1','S1PR1-DT','CCDC144NL-AS1','LINC02987','DLEU1'].forEach(sym=>{
    const p=idx(sym);if(!p)return;
    const idxNo=entries.length;
    entries.push({type:'pep',p});
    parts.push(`<button type="button" class="cxg-cmd-row" data-cmd-idx="${idxNo}" role="option"><div><b><i>${esc(p.symbol)}</i></b>${gold(p)?` <span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<small>${esc(p.orf_id)} \u00b7 ${esc(p.host_track)}</small></div><span class="cxg-cmd-meta"><span class="mono-num">${p.mature_len} aa</span></span></button>`);
   });
   parts.push(`<div class="cxg-cmd-sec">${L('Jump to Module','\u5feb\u901f\u8df3\u8f6c\u6a21\u5757')}</div>`);
   routeItems.slice(1).forEach(r=>{
    const idxNo=entries.length;
    entries.push({type:'route',href:r.href});
    parts.push(`<button type="button" class="cxg-cmd-row" data-cmd-idx="${idxNo}" role="option"><span>${esc(r.title)}</span><span class="cxg-cmd-meta mono-num">${esc(r.href)}</span></button>`);
   });
  }
  activeIdx=0;
  if(box)box.innerHTML=parts.join('');
  const syncAct=()=>$$('#cmdResults .cxg-cmd-row').forEach((el,i)=>el.classList?.toggle?.('is-active',i===activeIdx));
  syncAct();
  const runEntry=it=>{
   if(!it)return;
   if(it.type==='pep'){dlg?.classList?.remove?.('cxg-cmd-dlg');profile(it.p);}
   else if(it.type==='search'){dlg?.close?.();searchFor({q:it.q});}
   else if(it.type==='route'){dlg?.close?.();location.hash=it.href;}
  };
  $$('#cmdResults .cxg-cmd-row').forEach(el=>{
   el.onmouseenter=()=>{activeIdx=Number(el.dataset.cmdIdx);syncAct();};
   el.onclick=()=>runEntry(entries[Number(el.dataset.cmdIdx)]);
  });
  if(inp)inp.onkeydown=e=>{
   if(!entries.length)return;
   if(e.key==='ArrowDown'){e.preventDefault();activeIdx=(activeIdx+1)%entries.length;syncAct();$$('#cmdResults .cxg-cmd-row')[activeIdx]?.scrollIntoView?.({block:'nearest'});}
   else if(e.key==='ArrowUp'){e.preventDefault();activeIdx=(activeIdx-1+entries.length)%entries.length;syncAct();$$('#cmdResults .cxg-cmd-row')[activeIdx]?.scrollIntoView?.({block:'nearest'});}
   else if(e.key==='Enter'){e.preventDefault();runEntry(entries[activeIdx]);}
  };
 };
 if(inp){inp.oninput=drawCmd;inp.focus?.();}
 drawCmd();
}

function renderHomeShowcase(){
 const panel=$('#cxgShowcasePanel');
 if(!panel)return;
 const figObj=(idxVal,fallbackFn)=>((typeof figs!=='undefined'&&figs[idxVal])?figs[idxVal]:{fn:fallbackFn,en_t:'Figure',zh_t:'\u56fe\u8868',en_d:'',zh_d:''});
 const fGA=figObj(0,'Graphical_Abstract_EvoCardioGI_PepAtlas_450DPI.png');
 const f3=figObj(3,'Fig3_54Tissue_Specificity_and_Coupled_Feedback_Loops.png');
 const f18=figObj(18,'Fig18_UKBPPP_54k_Population_Plasma_Proteome_and_pQTL_Atlas_450DPI.png');
 const f19=figObj(19,'Fig19_EvoRegen_ENCODE_ChromatinLock_x_EvoCardioGI_x_UKBPPP_450DPI.png');
 const tabs={
  peptides:{
   eyebrow:L('PEPTIDE EXPLORER \u00b7 4-GATE TRIAGE','\u5fae\u80bd\u68c0\u7d22 \u00b7 \u56db\u91cd\u5916\u6ccc\u95e8\u63a7'),
   title:L('Filter 1,258 secreted micropeptide hosts with biophysical & MS proof','\u591a\u7ef4\u7b5b\u9009 1,258 \u4e2a\u5206\u6ccc\u5fae\u80bd\u5bbf\u4e3b\u4e0e\u8d28\u8c31\u8bc1\u636e'),
   desc:L('Screen 265 non-coding Track-A hosts (362 translated sORFs) and 993 conservation-control Track-B hosts by evolutionary age, Yanai \u03c4 specificity, mature peptide length, Kyte\u2013Doolittle hydropathy, and clinical cohort fold change.','\u652f\u6301\u6309\u6f14\u5316\u5206\u5c42\u300154 \u7ec4\u7ec7 Yanai \u03c4 \u7279\u5f02\u6027\u3001\u6210\u719f\u80bd\u957f\u5ea6\u3001\u758f\u6c34\u6027\u66f2\u7ebf\u4e0e\u4e34\u5e8a\u961f\u5217 log\u2082FC\uff0c\u7cbe\u51c6\u68c0\u7d22 265 \u4e2a Track-A \u975e\u7f16\u7801\u5bbf\u4e3b\uff08362 sORFs\uff09\u4e0e 993 \u4e2a Track-B \u4fdd\u5b88\u5185\u53c2\u3002'),
   chips:[L('110 Unique Gold Leads','110 \u552f\u4e00 Gold \u5bbf\u4e3b'),L('13 MS+ Peptideins','13 \u4e2a\u8d28\u8c31\u786e\u8bc1'),L('CSV & FASTA Export','CSV / FASTA \u5bfc\u51fa')],
   ctaHref:'#search',ctaLbl:L('Explore Peptides','\u8fdb\u5165\u5fae\u80bd\u68c0\u7d22'),
   secHref:'#wetlab',secLbl:L('5+1 Validation Studio','5+1 \u5b9e\u9a8c\u9a8c\u8bc1'),
   figIdx:0,fig:fGA
  },
  organmap:{
   eyebrow:L('ORGAN ATLAS \u00b7 GTEX V8 SAME-DONOR','\u5668\u5b98\u56fe\u8c31 \u00b7 GTEx v8 \u540c\u4f9b\u4f53'),
   title:L('Map bidirectional heart \u21c4 gut\u2013liver endocrine axes across 36 tissue pairs','\u89e3\u6790 36 \u5bf9\u5fc3\u810f \u21c4 \u80c3\u80a0\u809d\u53cc\u5411\u5185\u5206\u6ccc\u901a\u8baf\u8f74'),
   desc:L('Interactively inspect 4-covariate residualized partial correlations across 919 matched GTEx v8 donors (5,612 biopsies), synchronized between a 4\u00d79 heatmap matrix, an exportable SVG signaling arc diagram, and 10,259 reciprocal feedback loops.','\u57fa\u4e8e 919 \u4f4d\u540c\u4f9b\u4f53\uff085,612 \u4efd\u7ec4\u7ec7\u6d3b\u68c0\uff09\u56db\u534f\u53d8\u91cf\u6b8b\u5dee\u504f\u76f8\u5173\uff0c\u8054\u52a8\u5c55\u793a 4\u00d79 \u5668\u5b98\u70ed\u56fe\u3001\u53ef\u5bfc\u51fa\u77e2\u91cf SVG \u901a\u8baf\u6d41\u56fe\u4e0e 10,259 \u6761\u53cc\u5411\u53cd\u9988\u73af\u3002'),
   chips:[L('4 CV \u00d7 9 GI/Liver','4 \u5fc3\u8840\u7ba1 \u00d7 9 \u80c3\u80a0\u809d'),L('10,259 Feedback Loops','10,259 \u53cd\u9988\u73af'),L('Vector SVG Export','\u77e2\u91cf SVG \u5bfc\u51fa')],
   ctaHref:'#map',ctaLbl:L('Open Organ Atlas','\u6253\u5f00\u5668\u5b98\u56fe\u8c31'),
   secHref:'#feedback',secLbl:L('Feedback Loops','\u67e5\u770b\u53cd\u9988\u73af'),
   figIdx:3,fig:f3
  },
  plasma:{
   eyebrow:L('MODULE 14 \u00b7 UKB-PPP 54,219 ADULTS','\u6a21\u5757 14 \u00b7 UKB-PPP 54,219 \u4eba\u7fa4'),
   title:L('Population plasma blind-spot audit & 56 isolated Tier-1 genetic pQTLs','\u4eba\u7fa4\u8840\u6d46\u86cb\u767d\u76f2\u533a\u5ba1\u8ba1\u4e0e 56 \u6761 Tier-1 \u9057\u4f20 pQTL'),
   desc:L('Audited across 13 landmark 2023\u20132026 plasma cohorts (717.9 MB). Quantifies the 98.9%\u2013100% commercial affinity blind spot on non-coding SEPs (0/110 Gold) and isolates 56 non-pleiotropic Tier-1 pQTL bridges linking micropeptide loci to circulating proteins like GIP.','\u6574\u5408 13 \u9879 2023\u20132026 \u8840\u6d46\u86cb\u767d\u961f\u5217\uff08717.9 MB\uff09\uff0c\u5b9e\u8bc1\u5546\u4e1a\u4eb2\u548c\u5e73\u53f0\u5bf9 Track-A \u5fae\u80bd\u7684 98.9%\u2013100% \u76f2\u533a\uff080/110 Gold\uff09\uff0c\u5e76\u7b5b\u51fa 56 \u6761\u96f6\u8d85\u7ea7\u591a\u6548\u6027 Tier-1 pQTL \u6865\u6881\u3002'),
   chips:[L('0/110 Gold Affinity','0/110 Gold \u4eb2\u548c\u68c0\u51fa'),L('56 Tier-1 pQTLs','56 \u6761 Tier-1 pQTL'),L('0/56 Pleiotropy','0/56 \u8d85\u7ea7\u591a\u6548\u6027')],
   ctaHref:'#plasma',ctaLbl:L('Explore Plasma pQTLs','\u8fdb\u5165\u8840\u6d46\u4e0e pQTL'),
   secHref:'#convergence',secLbl:L('RPPA & Survival','RPPA \u4e0e\u751f\u5b58'),
   figIdx:18,fig:f18
  },
  evoregen:{
   eyebrow:L('MODULE 15 \u00b7 NEW IN v2.3.0','\u6a21\u5757 15 \u00b7 v2.3.0 \u65b0\u589e'),
   title:L('Human ENCODE chromatin lock & 29 Three-Way regeneration bridges','\u4eba\u7c7b ENCODE \u67d3\u8272\u8d28\u9501\u4e0e 29 \u6761\u4e09\u7ef4\u518d\u751f\u6865\u6881'),
   desc:L('Synthesizes 46 hg38 ENCODE Fetal vs. Adult DNase tracks with 1,614 PRC2 BivProm2 bivalent promoters, revealing a 48.2\u00d7 postnatal heart-closed vs. liver-open accessibility asymmetry and 27/56 Tier-1 pQTLs hitting human open chromatin peaks.','\u6574\u5408 46 \u5957\u4eba\u7c7b ENCODE \u80ce\u671f/\u6210\u4eba DNase \u8f68\u9053\u4e0e 1,614 \u4e2a PRC2 \u53cc\u4ef7\u542f\u52a8\u5b50\uff0c\u63ed\u793a\u5fc3\u810f\u51fa\u751f\u540e\u95ed\u9501 vs \u809d\u810f\u5f00\u653e 48.2\u00d7 \u4e0d\u5bf9\u79f0\u4e0e 29 \u6761\u4e09\u7ef4\u6865\u6881\u3002'),
   chips:[L('48.2\u00d7 Heart Lock OR','\u5fc3\u810f\u95ed\u9501 OR 48.2\u00d7'),L('46 ENCODE Tracks','46 \u5957 ENCODE \u8f68\u9053'),L('29 Three-Way Bridges','29 \u6761\u4e09\u7ef4\u6865\u6881')],
   ctaHref:'#evoregen',ctaLbl:L('Inspect EvoRegen','\u8fdb\u5165\u518d\u751f\u67d3\u8272\u8d28\u9501'),
   secHref:'#resources',secLbl:L('Download SQLite','\u4e0b\u8f7d SQLite'),
   figIdx:19,fig:f19
  },
  api:{
   eyebrow:L('KINOME SCANNER & OPEN API','\u6fc0\u9176\u626b\u63cf\u4e0e\u5f00\u653e\u63a5\u53e3'),
   title:L('Run zero-upload sequence triage or query 17-table SQLite & JSON APIs','\u96f6\u4e0a\u4f20\u6d4f\u89c8\u5668\u5e8f\u5217\u626b\u63cf\u4e0e 17 \u8868 SQLite / JSON \u63a5\u53e3'),
   desc:L('Paste DNA, RNA, or amino-acid FASTA locally in browser RAM for 4-gate secretome + FAM20C/MAPK/CDK motif scoring across 15,991 AlphaFold Kinome triads, or pull CORS-open JSON bundles and pepatlas.sqlite programmatically in Python, R, or SQL.','\u5728\u6d4f\u89c8\u5668\u672c\u5730\u5185\u5b58\u6267\u884c\u56db\u91cd\u5916\u6ccc\u95e8\u63a7\u4e0e 15,991 \u6761 AlphaFold \u6fc0\u9176\u4e09\u5143\u7ec4\u57fa\u5e8f\u626b\u63cf\uff0c\u6216\u901a\u8fc7 Python / R / SQL \u514d\u9274\u6743\u8c03\u7528 12 \u4e2a JSON \u6570\u636e\u5305\u4e0e 17 \u8868 SQLite \u6570\u636e\u5e93\u3002'),
   chips:[L('15,991 Kinome Triads','15,991 \u6fc0\u9176\u4e09\u5143\u7ec4'),L('17-Table SQLite','17 \u8868 SQLite'),L('Zero Auth \u00b7 CORS *','\u514d\u9274\u6743 \u00b7 CORS *')],
   ctaHref:'#kinome',ctaLbl:L('Launch Sequence Scanner','\u6253\u5f00\u5e8f\u5217\u626b\u63cf\u5668'),
   secHref:'#resources',secLbl:L('API & SQLite Docs','API \u4e0e SQLite \u6587\u6863'),
   code:true
  }
 };
 const t=tabs[homeTab]||tabs.peptides;
 const fmts=t.fig?figFormats(t.fig):{pdf:false,svg:false};
 const rightHtml=t.code
  ? `<div class="cxg-code-card"><div class="cxg-code-hdr"><span>Python \u00b7 CORS-Open HTTPS &amp; SQLite</span><button type="button" class="cxg-code-copy" id="homeCopyApi">${icon('copy',13)} ${L('Copy','\u590d\u5236')}</button></div><pre><code>${esc(API_SNIPPETS.python)}</code></pre></div>`
  : `<div class="cxg-preview-card"><div class="cxg-preview-top"><span>${L('450-DPI Publication Plate','450-DPI \u51fa\u7248\u7ea7\u56fe\u7248')}</span><div class="cxg-preview-tools">${fmts.pdf?`<a class="cxg-mini-pill" href="${assetPath('figures/'+t.fig.fn.replace('.png','.pdf'))}" target="_blank" rel="noopener">Vector PDF \u2197</a>`:''}${fmts.svg?`<a class="cxg-mini-pill" href="${assetPath('figures/'+t.fig.fn.replace('.png','.svg'))}" target="_blank" rel="noopener">SVG \u2197</a>`:''}</div></div><button type="button" class="cxg-preview-fig" data-home-fig="${t.figIdx}" aria-label="${esc(L(t.fig.en_t,t.fig.zh_t))}"><img loading="lazy" src="${assetPath('figures/'+t.fig.fn)}" alt="${esc(L(t.fig.en_t,t.fig.zh_t))}"><span class="cxg-preview-cap"><span>${esc(L(t.fig.en_t,t.fig.zh_t))}</span><b>${L('Zoom 450-DPI \u2197','\u653e\u5927 450-DPI \u2197')}</b></span></button></div>`;
 panel.innerHTML=`<div class="cxg-showcase-grid cxg-fade">
  <div class="cxg-showcase-copy">
   <span class="cxg-kicker">${t.eyebrow}</span>
   <h2>${t.title}</h2>
   <p>${t.desc}</p>
   <div class="cxg-chip-row">${t.chips.map(ch=>`<span class="cxg-metric-pill">${ch}</span>`).join('')}</div>
   <div class="cxg-cta-row"><a class="mainbtn" href="${t.ctaHref}">${t.ctaLbl} \u2192</a><a class="outline" href="${t.secHref}">${t.secLbl}</a></div>
  </div>
  ${rightHtml}
 </div>`;
 const figBtn=$('[data-home-fig]');
 if(figBtn)figBtn.onclick=()=>openLightbox(Number(figBtn.dataset.homeFig));
 const cp=$('#homeCopyApi');
 if(cp)cp.onclick=()=>copyText(API_SNIPPETS.python,cp,L('Copied Python API recipe','\u5df2\u590d\u5236 Python \u63a5\u53e3\u793a\u4f8b'));
}

function home(){
 const pHL=pairs.find(x=>x.cv==='Heart_LV'&&x.gi==='Liver')||{n_dirA:0,n_dirB:0};
 const pHI=pairs.find(x=>x.cv==='Heart_LV'&&x.gi==='Small_Intestine_Ileum')||{n_dirA:0,n_dirB:0};
 const kpis=[
  [fmt(meta.total_translated_orfs),L('Translated sORFs','\u5df2\u7ffb\u8bd1 sORF')],
  [fmt(peptide.length),L('Searchable Hosts','\u53ef\u68c0\u7d22\u5bbf\u4e3b')],
  [fmt(meta.gtex_14organ_samples),L('GTEx Biopsies','GTEx \u7ec4\u7ec7\u6837\u672c')],
  ['54,219',L('UKB-PPP Adults','UKB-PPP \u4eba\u7fa4\u8840\u6d46')]
 ];
 const spots=[
  ['heart','Heart_LV','Liver','A',L('Heart LV','\u5de6\u5fc3\u5ba4'),`${organ('Heart_LV')} \u2192 ${organ('Liver')} (${pHL.n_dirA})`],
  ['liver','Heart_LV','Liver','B',L('Liver','\u809d\u810f'),`${organ('Liver')} \u2192 ${organ('Heart_LV')} (${pHL.n_dirB})`],
  ['gut','Heart_LV','Small_Intestine_Ileum','B',L('Ileum','\u56de\u80a0'),`${organ('Small_Intestine_Ileum')} \u2192 ${organ('Heart_LV')} (${pHI.n_dirB})`]
 ];
 const tabDefs=[
  ['peptides',L('Peptide Explorer','\u5fae\u80bd\u68c0\u7d22'),''],
  ['organmap',L('Organ Atlas','\u5668\u5b98\u56fe\u8c31'),''],
  ['plasma',L('Plasma pQTL','\u8840\u6d46 pQTL'),''],
  ['evoregen',L('EvoRegen','\u518d\u751f\u67d3\u8272\u8d28'),'<span class="cxg-new">NEW</span>'],
  ['api',L('Kinome & API','\u6fc0\u9176\u4e0e\u63a5\u53e3'),'']
 ];
 $('#page').innerHTML=`
 <section class="cxg-hero-band">
  <div class="cxg-hero-inner">
   <div class="cxg-hero-visual">
    <div class="cxg-hero-frame">
     <div class="cxg-frame-bar">
      <span class="cxg-frame-dots" aria-hidden="true"><i></i><i></i><i></i></span>
      <span class="cxg-frame-title">${L('Heart \u21c4 Gut \u21c4 Liver Interactive Axis','\u5fc3\u810f \u21c4 \u80a0\u9053 \u21c4 \u809d\u810f\u4ea4\u4e92\u56fe\u8c31')}</span>
      <a class="cxg-frame-link" href="#map">${L('Open Map \u2197','\u6253\u5f00\u56fe\u8c31 \u2197')}</a>
     </div>
     <div class="cxg-frame-canvas">
      <img alt="${L('Engraved heart, liver and intestine linked by circulating peptides','\u5fc3\u810f\u3001\u809d\u810f\u4e0e\u80a0\u9053\u4e4b\u95f4\u7684\u5fae\u80bd\u4ea4\u6d41\u79d1\u5b66\u63d2\u56fe')}" src="assets/axis.jpg" width="1374" height="1145" fetchpriority="high">
      ${spots.map(([key,c,g,dir,shortLbl,lbl])=>`<button type="button" class="spot ${key}" data-pick="${key}" data-cv="${c}" data-gi="${g}" data-dir="${dir}" aria-label="${esc(lbl)} (${dir==='A'?L('Cardio to GI','\u5fc3\u8840\u7ba1\u2192\u80c3\u80a0\u809d'):L('GI to Cardio','\u80c3\u80a0\u809d\u2192\u5fc3\u8840\u7ba1')})"><i class="spot-pin" aria-hidden="true"></i><em class="spot-tag">${esc(shortLbl)}</em><span class="spot-tip">${esc(lbl)}</span></button>`).join('')}
     </div>
     <div class="cxg-frame-foot">
      <div class="cxg-frame-pills">
       <button type="button" class="cxg-frame-pill" data-jump-cv="Heart_LV" data-jump-gi="Liver" data-jump-dir="A">${L('Heart \u2192 Liver','\u5fc3\u810f \u2192 \u809d\u810f')} (${pHL.n_dirA})</button>
       <button type="button" class="cxg-frame-pill" data-jump-cv="Heart_LV" data-jump-gi="Liver" data-jump-dir="B">${L('Liver \u2192 Heart','\u809d\u810f \u2192 \u5fc3\u810f')} (${pHL.n_dirB})</button>
       <button type="button" class="cxg-frame-pill" data-jump-cv="Heart_LV" data-jump-gi="Small_Intestine_Ileum" data-jump-dir="B">${L('Ileum \u2192 Heart','\u56de\u80a0 \u2192 \u5fc3\u810f')} (${pHI.n_dirB})</button>
      </div>
      <span class="mono-num">110 Gold \u00b7 36 Pairs</span>
     </div>
    </div>
   </div>
   <div class="cxg-hero-copy">
    <div class="cxg-hero-kicker"><span>EVOCARDIOGI-PEPATLAS</span><span class="cxg-new">v2.3.0</span><span class="cxg-hero-subtag">${L('Human & Primate Multi-Omics','\u4eba\u7c7b\u4e0e\u7075\u957f\u7c7b\u591a\u7ec4\u5b66')}</span></div>
    <h1>${L('Discover secreted micropeptides across the heart\u2013gut\u2013liver axis','\u63a2\u7d22\u4eba\u7c7b<span style="white-space:nowrap;">\u5fc3\u2013\u80a0\u2013\u809d\u8f74</span><br>\u53cc\u5411\u5206\u6ccc\u5fae\u80bd\u56fe\u8c31')}</h1>
    <p class="cxg-hero-lead">${L('Open-access atlas integrating 1,554 soluble secreted micropeptides, 15,991 AlphaFold Kinome triads, 56 isolated UKB-PPP 54k plasma pQTLs, and 46 human ENCODE chromatin tracks.','\u5f00\u653e\u83b7\u53d6\u591a\u7ec4\u5b66\u56fe\u8c31\uff0c\u6574\u5408 1,554 \u4e2a\u53ef\u6eb6\u5206\u6ccc\u5fae\u80bd\u300115,991 \u6761 AlphaFold \u6fc0\u9176\u4e09\u5143\u7ec4\u300156 \u6761 UKB-PPP 54k \u8840\u6d46 pQTL \u4e0e 46 \u5957\u4eba\u7c7b ENCODE \u67d3\u8272\u8d28\u8f68\u9053\u3002')}</p>
    <div class="cxg-search-wrap">
     <form id="query" class="searchbar cxg-hero-search">${icon('glass',19)}<input id="homeQ" aria-label="${L('Search the atlas','\u68c0\u7d22\u56fe\u8c31')}" type="search" placeholder="${L('Gene, ORF, Ensembl ID or sequence','\u8f93\u5165\u57fa\u56e0\u3001ORF ID\u3001Ensembl ID \u6216\u5e8f\u5217')}" autocomplete="off"><button class="mainbtn" type="submit">${L('Search','\u68c0\u7d22')}</button></form>
     <div id="homeSuggest" class="cxg-suggest" role="listbox" hidden></div>
    </div>
    <div class="examples cxg-hero-examples"><span>${L('Try:','\u793a\u4f8b\uff1a')}</span>${examples.map(s=>`<button type="button" class="cxg-dark-chip" data-gene="${esc(s)}">${esc(s)}</button>`).join('')}<a class="cxg-dark-chip" href="#kinome">FAM20C</a></div>
    <div class="cxg-kpi-bar">${kpis.map(([v,lbl])=>`<div class="cxg-kpi-item"><strong class="mono-num">${v}</strong><span>${lbl}</span></div>`).join('')}</div>
   </div>
  </div>
 </section>

 <nav class="cxg-tool-tabs-wrap" aria-label="${L('Platform modules','\u5e73\u53f0\u6838\u5fc3\u6a21\u5757')}">
  <div class="cxg-tool-tabs" role="tablist">
   ${tabDefs.map(([id,lbl,badge])=>`<button type="button" role="tab" class="cxg-tool-tab" data-hometab="${id}" aria-selected="${id===homeTab}">${lbl}${badge}</button>`).join('')}
  </div>
 </nav>

 <section class="cxg-showcase-band">
  <div class="wrap" id="cxgShowcasePanel"></div>
 </section>

 <section class="cxg-expr-band">
  <div class="wrap">
   <div class="cxg-section-head">
    <div><span class="cxg-kicker">${L('LIVE GTEX V8 EXPRESSION','\u5b9e\u65f6 GTEx v8 \u8868\u8fbe\u8c31')}</span><h2>${L('Featured secreted micropeptides','\u91cd\u70b9\u5206\u6ccc\u5fae\u80bd\u591a\u5668\u5b98\u8868\u8fbe')}</h2></div>
    <a class="outline" href="#search">${L('Browse all','\u67e5\u770b\u5168\u90e8')} ${fmt(peptide.length)} \u2192</a>
   </div>
   <div id="featurebox"></div>
  </div>
 </section>

 <section class="cxg-ice-band">
  <div class="wrap cxg-ice-inner">
   <div class="cxg-ice-copy">
    <span class="cxg-kicker">${L('OPEN SCIENCE & FAIR DATA','\u5f00\u653e\u79d1\u5b66\u4e0e FAIR \u6570\u636e')}</span>
    <h2>${L('Built for reproducible computational & wet-lab discovery','\u9762\u5411\u53ef\u590d\u73b0\u8ba1\u7b97\u4e0e\u6e7f\u5b9e\u9a8c\u9a8c\u8bc1\u7684\u5f00\u653e\u6570\u636e\u5e93')}</h2>
    <p>${L('All 12 strict JSON bundles, the normalized 17-table pepatlas.sqlite database, 20 450-DPI figures (17 editable Arial vector PDFs), and codon-matched 5+1 construct blueprints are freely available under CC BY 4.0 / MIT with zero login required.','\u5168\u90e8 12 \u4e2a JSON \u6570\u636e\u5305\u300117 \u8868\u89c4\u8303\u5316 pepatlas.sqlite \u6570\u636e\u5e93\u300120 \u5e45 450-DPI \u56fe\u8868\uff0817 \u4efd\u53ef\u7f16\u8f91 Arial \u77e2\u91cf PDF\uff09\u4e0e 5+1 \u6784\u5efa\u4f53\u84dd\u56fe\u5747\u4ee5 CC BY 4.0 / MIT \u514d\u767b\u5f55\u5f00\u653e\u83b7\u53d6\u3002')}</p>
   </div>
   <div class="cxg-ice-actions">
    <a class="mainbtn" href="#resources">${L('Downloads, Citation & API','\u4e0b\u8f7d\u3001\u5f15\u7528\u4e0e API')} \u2192</a>
    <a class="outline" href="${assetPath('pepatlas.sqlite')}" download="pepatlas.sqlite">${icon('dl',15)} SQLite (6.0 MiB)</a>
    <a class="outline" href="${repoURL}" target="_blank" rel="noopener">GitHub \u2197</a>
   </div>
  </div>
 </section>`;
 const compact=()=>{
  const el=$('#homeQ');if(!el)return;
  el.placeholder=(typeof window!=='undefined'&&window.innerWidth&&window.innerWidth<500)?L('Gene, ORF or sequence','\u57fa\u56e0\u3001ORF \u6216\u5e8f\u5217'):L('Gene, ORF, Ensembl ID or sequence','\u8f93\u5165\u57fa\u56e0\u3001ORF ID\u3001Ensembl ID \u6216\u5e8f\u5217');
 };
 compact();
 if(!_resizeBound&&typeof window!=='undefined'&&typeof window.addEventListener==='function'){
  _resizeBound=true;
  window.addEventListener('resize',()=>{if(route==='home')compact();});
 }
 $('#query').onsubmit=e=>{e.preventDefault();if($('#homeSuggest'))$('#homeSuggest').hidden=true;searchFor({q:$('#homeQ').value.trim()});};
 const hq=$('#homeQ'), hs=$('#homeSuggest');
 if(hq&&hs){
  let sIdx=-1, sEntries=[];
  const drawSuggest=()=>{
   const q=hq.value.trim();
   if(!q){hs.hidden=true;hs.innerHTML='';sEntries=[];return;}
   const res=matchPeptidesQuick(q,6);
   sEntries=res.items;sIdx=-1;
   if(!res.items.length){
    hs.innerHTML=`<div class="cxg-suggest-empty">${L('No direct match \u2014 press Enter to search full atlas','\u65e0\u76f4\u63a5\u5339\u914d\uff0c\u6309 Enter \u5728\u5168\u5e93\u4e2d\u68c0\u7d22')}</div>`;
    hs.hidden=false;return;
   }
   hs.innerHTML=res.items.map((p,i)=>`<button type="button" class="cxg-suggest-item" data-sidx="${i}" role="option"><div><b><i>${esc(p.symbol)}</i></b>${gold(p)?` <span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<small>${esc(p.orf_id)} \u00b7 ${esc(p.host_track)}</small></div><span class="cxg-cmd-meta"><span class="cxg-tag">${esc(p.evo_tier.split(':')[0])}</span><span class="mono-num">${p.mature_len} aa</span></span></button>`).join('')+
    `<button type="button" class="cxg-suggest-all" id="homeSuggestAll">${L(`View all ${fmt(res.total)} matches in Peptide Explorer`,`\u5728\u5fae\u80bd\u68c0\u7d22\u4e2d\u67e5\u770b\u5168\u90e8 ${fmt(res.total)} \u6761\u7ed3\u679c`)} \u2192</button>`;
   hs.hidden=false;
   $$('#homeSuggest .cxg-suggest-item').forEach(btn=>btn.onclick=()=>{hs.hidden=true;profile(sEntries[Number(btn.dataset.sidx)]);});
   if($('#homeSuggestAll'))$('#homeSuggestAll').onclick=()=>{hs.hidden=true;searchFor({q});};
  };
  hq.oninput=drawSuggest;
  hq.onkeydown=e=>{
   if(hs.hidden||!sEntries.length)return;
   const rows=$$('#homeSuggest .cxg-suggest-item');
   if(e.key==='ArrowDown'){e.preventDefault();sIdx=(sIdx+1)%rows.length;rows.forEach((r,i)=>r.classList?.toggle?.('is-active',i===sIdx));}
   else if(e.key==='ArrowUp'){e.preventDefault();sIdx=(sIdx-1+rows.length)%rows.length;rows.forEach((r,i)=>r.classList?.toggle?.('is-active',i===sIdx));}
   else if(e.key==='Enter'&&sIdx>=0){e.preventDefault();hs.hidden=true;profile(sEntries[sIdx]);}
   else if(e.key==='Escape'){hs.hidden=true;}
  };
 }
 $$('.spot').forEach(b=>b.onclick=()=>{
  selCV=b.dataset.cv||'Heart_LV';selGI=b.dataset.gi||'Liver';focusDir=b.dataset.dir||'A';
  location.hash=buildMapHash();
 });
 $$('[data-jump-cv]').forEach(b=>b.onclick=()=>{
  selCV=b.dataset.jumpCv||'Heart_LV';selGI=b.dataset.jumpGi||'Liver';focusDir=b.dataset.jumpDir||'A';
  location.hash=buildMapHash();
 });
 $$('[data-hometab]').forEach(btn=>btn.onclick=()=>{
  homeTab=btn.dataset.hometab;
  $$('[data-hometab]').forEach(x=>x.setAttribute?.('aria-selected',String(x===btn)));
  renderHomeShowcase();
 });
 renderHomeShowcase();
 drawFeature();
}

function fmtTpm(v){
 const n=Number(v);
 if(!Number.isFinite(n)||n===0)return '0.00';
 if(n>=1000)return n.toLocaleString('en-US',{maximumFractionDigits:1,minimumFractionDigits:1});
 if(n>=100)return n.toFixed(1);
 if(n>=10)return n.toFixed(2);
 return n.toFixed(3);
}
function expression(p,useLog=false){
 const vals=organs.map(o=>Number(p.org_tpm?.[o]||0));
 const rawMax=Math.max(...vals,0);
 const scaled=useLog?vals.map(v=>Math.log2(v+1)):vals;
 const denom=Math.max(...scaled,0.001);
 const legend=`<div class="expr-legend">
  <span><i style="display:inline-block;width:10px;height:10px;border-radius:3px;background:#b53812;margin-right:4px;vertical-align:-1px;"></i>${L('Cardiovascular (4)','\u5fc3\u8840\u7ba1 (4)')}</span>
  <span><i style="display:inline-block;width:10px;height:10px;border-radius:3px;background:#0a5c66;margin-right:4px;vertical-align:-1px;"></i>${L('Digestive & Liver (9)','\u80c3\u80a0\u809d\u80f0 (9)')}</span>
  <span><i style="display:inline-block;width:10px;height:10px;border-radius:3px;background:#52666d;margin-right:4px;vertical-align:-1px;"></i>${L('Whole blood (ref)','\u5168\u8840 (\u53c2\u7167)')}</span>
 </div>`;
 if(rawMax===0){
  return `${legend}<p class="nar-note note" style="margin:6px 0 8px;">${L('Median GTEx v8 TPM is 0 across all 14 adult organs for this locus.','\u8be5\u4f4d\u70b9\u5728\u5168\u90e8 14 \u7c7b\u6210\u4eba GTEx v8 \u7ec4\u7ec7\u4e2d\u7684\u4e2d\u4f4d TPM \u5747\u4e3a 0\u3002')}</p><div class="expression">${organs.map(o=>`<div><span>${esc(organ(o))}</span><div class="track"><div style="width:0%"></div></div><code class="num nowrap">0.00</code></div>`).join('')}</div>`;
 }
 return `${legend}<div class="expression">${organs.map((o,i)=>{
  const fill=cv.includes(o)?'linear-gradient(90deg,#b53812,#d4572c)':o==='Whole_Blood'?'#52666d':'linear-gradient(90deg,#0a5c66,#0d7a85)';
  const pct=Math.max(vals[i]>0?1.2:0,100*scaled[i]/denom);
  const valStr=useLog?scaled[i].toFixed(2):fmtTpm(vals[i]);
  return `<div><span>${esc(organ(o))}</span><div class="track"><div style="width:${pct.toFixed(2)}%;background:${fill}"></div></div><code class="num nowrap" title="${vals[i].toFixed(3)} TPM">${valStr}</code></div>`;
 }).join('')}</div>`;
}
function drawFeature(){
 const p=idx(feature)||peptide[0];
 const bestDir=(p.dirA_fdr!=null&&p.dirA_fdr<.05&&(!p.dirB_fdr||p.dirB_fdr>=.05||(p.scoreA||0)>=(p.scoreB||0)))?'A':(p.dirB_fdr!=null&&p.dirB_fdr<.05?'B':null);
 const axisBadge=bestDir?`<span class="cxg-feat-axis">${esc(organ(p['dir'+bestDir+'_src']))} \u2192 ${esc(organ(p['dir'+bestDir+'_tgt']))} \u00b7 <b class="${Number(p['dir'+bestDir+'_r'])>=0?'val-pos':'val-neg'}">r ${fmtSigned(p['dir'+bestDir+'_r'],3)}</b></span>`:'';
 $('#featurebox').innerHTML=`<div class="features">${['PPP1R14B-AS1','CCDC144NL-AS1','DLEU1','ZBTB11-AS1','TRAF3IP2-AS1','HOTAIRM1'].map(s=>{
  const item=idx(s);return `<button type="button" data-feature="${s}" aria-pressed="${s===feature}"><b><i>${esc(s)}</i></b><small>${esc(item?.orf_id||'')}${item&&gold(item)?` \u00b7 Gold ${item.is_goldA?'A':''}${item.is_goldB?'B':''}`:''}</small></button>`;
 }).join('')}</div><div class="profile"><div class="row" style="align-items:flex-start;gap:12px;"><div><div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;"><h3><i>${esc(p.symbol)}</i></h3>${gold(p)?`<span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<span class="cxg-tag">${esc(p.evo_tier.split(':')[0])}</span>${p.is_ms_peptidein?'<span class="cxg-tag cxg-tag-ms">MS+</span>':''}</div><div class="cxg-feat-meta mono-num"><span>${esc(p.orf_id)}</span><span>${p.mature_len} aa</span><span>\u03c4 ${round(p.tau54,2)}</span><span>SEP ${round(p.sep_score,1)}</span>${axisBadge}</div></div><div class="actions"><button type="button" id="homeTpmScale" class="outline btn-sm" aria-pressed="${tpmLogScale}">${tpmLogScale?'log\u2082(TPM+1)':'Linear TPM'}</button><button type="button" class="cxg-explore-btn" data-id="${esc(p.ensg)}">${L('Open dossier','\u67e5\u770b\u6863\u6848')} \u2192</button></div></div>
 <p style="margin:8px 0 12px;">${L('Median expression across 14 tissues','14 \u7c7b\u7ec4\u7ec7\u7684\u4e2d\u4f4d\u8868\u8fbe\u91cf')} \u00b7 GTEx v8 \u00b7 ${tpmLogScale?'log\u2082(TPM+1)':'TPM'}</p>${expression(p,tpmLogScale)}</div>`;
 if($('#homeTpmScale'))$('#homeTpmScale').onclick=()=>{tpmLogScale=!tpmLogScale;drawFeature();};
}

function pageTitle(desc='',title=labels()[route]){
 return `<div class="pagehead"><div class="over">EvoCardioGI\u2013PepAtlas</div><h1>${title}</h1>${desc?`<p>${desc}</p>`:''}</div>`;
}
function searchFor(params){
 filters={...emptyFilter(),...params};pageNo=0;
 const nextHash=buildSearchHash();
 if(route==='search'){
  syncUrl(nextHash);searchPage();window.scrollTo?.(0,0);
 }else{
  location.hash=nextHash;
 }
}
function selector(label,id,options,val){
 return `<label>${label}<select id="${id}">${options.map(([v,k])=>`<option value="${esc(v)}" ${v===val?'selected':''}>${esc(k)}</option>`).join('')}</select></label>`;
}
function queryBox(id,value,placeholder){
 return `<div class="searchbar small">${icon('glass')}<input type="search" id="${id}" value="${esc(value)}" aria-label="${esc(placeholder)}" placeholder="${esc(placeholder)}" autocomplete="off"></div>`;
}
function optionsOrg(onlyLoopActive=false){
 const list=onlyLoopActive?organs.slice(0,13).filter(o=>loopActiveOrgans.has(o)):organs.slice(0,13);
 return [['',L('All tissues','\u6240\u6709\u7ec4\u7ec7')],...list.map(o=>[o,organ(o)])];
}
function sortDirFor(col,curCol,curOrder){
 if(col!==curCol)return 'none';
 const eff=curOrder||(['symbol','evo_tier','cardio_organ','cardio_sep_symbol','digestive_organ','digestive_sep_symbol'].includes(col)?'asc':'desc');
 return eff==='asc'?'ascending':'descending';
}

function searchPage(){
 const f=filters;
 const searchChips=[
  {q:'PPP1R14B-AS1',lbl:'PPP1R14B-AS1'},
  {q:'S1PR1-DT',lbl:'S1PR1-DT'},
  {q:'EIF2AK3',lbl:'EIF2AK3 (2 loci)'},
  {q:'c1riboseqorf1648',lbl:'c1riboseqorf1648'},
  {q:'QSLVALRSHPG',lbl:'QSLVALRSHPG'},
  {q:'ENSG00000225938',lbl:'ENSG00000225938'}
 ];
 $('#page').innerHTML=`<div class="cxg-workspace${filtersCollapsed?' is-collapsed':''}">
  <aside class="cxg-sidebar" aria-label="${L('Peptide filters','\u5fae\u80bd\u7b5b\u9009\u680f')}">
   <div class="cxg-sidebar-hdr">
    <span class="cxg-sidebar-title">${L('Filters','\u7b5b\u9009\u6761\u4ef6')}<span id="filterBadge" class="cxg-filter-badge" hidden></span></span>
    <button type="button" id="toggleFilters" class="cxg-collapse-btn" aria-expanded="${!filtersCollapsed}" aria-label="${L('Toggle filters sidebar','\u6298\u53e0\u6216\u5c55\u5f00\u7b5b\u9009\u680f')}">${icon('left',16)}</button>
   </div>
   <div class="cxg-sidebar-body">
    ${selector(L('Collection','\u6570\u636e\u96c6\u5408'),'scope',[['',L('All hosts (1,258)','\u6240\u6709\u5bbf\u4e3b (1,258)')],['gold',L('Gold candidates (110)','Gold \u5019\u9009 (110)')],['track',L('Track-A non-coding (265)','Track-A \u975e\u7f16\u7801 (265)')],['trackB',L('Track-B coding (993)','Track-B \u7f16\u7801 (993)')]],f.scope)}
    ${selector(L('Direction','\u5173\u8054\u65b9\u5411'),'dir',[['',L('Both directions','\u65b9\u5411\u4e0d\u9650')],['A',L('Cardio \u2192 GI/Liver','\u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d')],['B',L('GI/Liver \u2192 Cardio','\u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1')]],f.dir)}
    ${selector(L('Evolution','\u6f14\u5316\u5206\u5c42'),'tier',[['',L('All tiers','\u6240\u6709\u5c42\u7ea7')],['Tier-1',L('Tier-1 \u00b7 Mammalian','Tier-1 \u00b7 \u54fa\u4e73\u7c7b\u4fdd\u5b88')],['Tier-2',L('Tier-2 \u00b7 Primate','Tier-2 \u00b7 \u7075\u957f\u7c7b\u65b0\u751f')]],f.tier)}
    ${selector(L('Evidence','\u5b9e\u9a8c\u8bc1\u636e'),'proof',[['',L('All evidence','\u8bc1\u636e\u4e0d\u9650')],['ms',L('MS-confirmed peptideins (13 / 16 ORFs)','\u8d28\u8c31\u786e\u8bc1\u80bd\u6bb5\uff0813 \u5bbf\u4e3b / 16 ORF\uff09')],['ribo',L('Primary Ribo-seq > 0.2 CPM','\u539f\u4ee3 Ribo-seq > 0.2 CPM')]],f.proof)}
    ${selector(L('Tissue','\u5668\u5b98\u7ec4\u7ec7'),'organ',optionsOrg(false),f.organ)}
    <div class="cxg-sidebar-div"></div>
    ${selector(L('Sort by','\u6392\u5e8f\u65b9\u5f0f'),'sort',[['max_score',L('Priority','\u4f18\u5148\u7ea7')],['symbol',L('Gene A\u2013Z','\u57fa\u56e0 A\u2013Z')],['sep_score',L('SEP score','SEP \u8bc4\u5206')],['mature_len',L('Mature length','\u6210\u719f\u80bd\u957f\u5ea6')],['tau54',L('Specificity \u03c4','\u7ec4\u7ec7\u7279\u5f02\u6027 \u03c4')]],['max_score','symbol','sep_score','mature_len','tau54'].includes(f.sort)?f.sort:'max_score')}
    ${f.pair?`<button type="button" id="clearPair" class="outline btn-sm" style="width:100%;justify-content:space-between;"><span>${f.pair.split('|').map(organ).join(' \u00d7 ')}</span>${icon('close',14)}</button>`:''}
    <button type="button" id="reset" class="cxg-clear-btn">${L('Clear all filters','\u6e05\u7a7a\u5168\u90e8\u7b5b\u9009')}</button>
   </div>
  </aside>
  <div class="cxg-main">
   <div class="cxg-main-head">
    <div class="cxg-main-title-row">
     <button type="button" id="expandFilters" class="outline btn-sm cxg-expand-btn" aria-label="${L('Show filters sidebar','\u5c55\u5f00\u7b5b\u9009\u680f')}">${icon('sliders',14)} ${L('Show filters','\u5c55\u5f00\u7b5b\u9009')}</button>
     <h1>${labels().search}</h1>
     <div id="total" class="cxg-count-pill" aria-live="polite"></div>
    </div>
    <p class="cxg-main-sub">${L('Search 1,258 host records (265 Track-A non-coding hosts covering 362 sORFs; 993 Track-B hosts) by gene, ORF, Ensembl ID or amino acid sequence.','\u6309\u57fa\u56e0\u3001ORF\u3001Ensembl ID \u6216\u6c28\u57fa\u9178\u5e8f\u5217\u68c0\u7d22 1,258 \u6761\u5bbf\u4e3b\u8bb0\u5f55\uff08265 \u4e2a Track-A \u975e\u7f16\u7801\u5bbf\u4e3b\u5bf9\u5e94 362 \u4e2a sORF\uff1b993 \u4e2a Track-B \u5bbf\u4e3b\uff09\u3002')}</p>
   </div>
   <div class="cxg-toolbar">
    ${queryBox('keyword',f.q,L('Search gene, ORF, Ensembl ID or sequence','\u68c0\u7d22\u57fa\u56e0\u3001ORF ID\u3001Ensembl ID \u6216\u5e8f\u5217'))}
    <div class="actions"><button type="button" class="outline" id="csv">${icon('dl',14)} ${L('Export CSV','\u5bfc\u51fa CSV')}</button><button type="button" class="outline" id="fasta">${icon('dl',14)} ${L('Mature FASTA','\u6210\u719f\u80bd FASTA')}</button></div>
   </div>
   <div class="examples example-bar cxg-examples-inline"><span>${L('Quick queries:','\u5feb\u6377\u793a\u4f8b\uff1a')}</span>${searchChips.map(c=>`<button type="button" class="chip-example" data-gene="${esc(c.q)}">${esc(c.lbl)}</button>`).join('')}<button type="button" class="chip-example" data-preset="goldA">${L('Gold Cardio \u2192 GI (49)','Gold \u5fc3\u2192\u80c3\u80a0\u809d (49)')}</button><button type="button" class="chip-example" data-preset="ms">${L('MS+ Peptideins (13)','\u8d28\u8c31\u786e\u8bc1 (13)')}</button><a class="chip-example" href="#kinome">FAM20C \u00b7 ${L('Kinome','\u6fc0\u9176\u7ec4')}</a></div>
   <div id="activeFilterChips" class="cxg-active-chips" hidden></div>
   <p class="note cxg-search-note">${L('Tissue and direction filters match the same top association (BH-FDR < 0.05). 110 unique Gold hosts span 111 directional leads (49 Cardio \u2192 GI + 62 GI \u2192 Cardio; ENSG00000247934 qualifies in both). BH-FDR values rounded to zero in source tables are shown as < 1\u00d710\u207b\u2074. Click any column header to sort.','\u7ec4\u7ec7\u4e0e\u65b9\u5411\u7b5b\u9009\u987b\u5339\u914d\u540c\u4e00\u6761\u6700\u5f3a\u5173\u8054\uff08BH-FDR < 0.05\uff09\u3002110 \u4e2a\u552f\u4e00 Gold \u5bbf\u4e3b\u5bf9\u5e94 111 \u6761\u65b9\u5411\u9886\u5148\u8f74\uff0849 \u5fc3\u2192\u80c3\u80a0\u809d + 62 \u80c3\u80a0\u809d\u2192\u5fc3\uff1bENSG00000247934 \u53cc\u5411\u5747\u5165\u9009\uff09\u3002\u539f\u8868\u4e2d\u820d\u5165\u4e3a 0 \u7684 BH-FDR \u663e\u793a\u4e3a < 1\u00d710\u207b\u2074\u3002\u70b9\u51fb\u5217\u6807\u9898\u53ef\u5347/\u964d\u5e8f\u6392\u5e8f\u3002')}</p>
   <div id="results"></div><div id="pages"></div>
  </div>
 </div>`;
 const syncSidebar=()=>{
  const ws=$('.cxg-workspace');
  if(ws)ws.classList.toggle('is-collapsed',filtersCollapsed);
  $('#toggleFilters')?.setAttribute?.('aria-expanded',String(!filtersCollapsed));
 };
 if($('#toggleFilters'))$('#toggleFilters').onclick=()=>{filtersCollapsed=!filtersCollapsed;syncSidebar();};
 if($('#expandFilters'))$('#expandFilters').onclick=()=>{filtersCollapsed=false;syncSidebar();};
 $('#keyword').oninput=e=>{filters.q=e.target.value;pageNo=0;syncUrl(buildSearchHash());renderRows();};
 $$('#page select').forEach(el=>el.onchange=()=>{filters[el.id]=el.value;if(el.id==='sort')filters.order='';pageNo=0;syncUrl(buildSearchHash());renderRows();});
 $$('[data-preset]').forEach(b=>b.onclick=()=>{
  if(b.dataset.preset==='goldA')searchFor({scope:'gold',dir:'A'});
  if(b.dataset.preset==='ms')searchFor({proof:'ms'});
 });
 $('#reset').onclick=()=>searchFor({});
 if($('#clearPair'))$('#clearPair').onclick=()=>searchFor({...f,pair:''});
 $('#csv').onclick=()=>exportCSV(filtered(),['symbol','ensg','orf_id','host_track','evo_tier','sep_class','is_goldA','is_goldB','is_ms_peptidein','aa_len','cleavage_site','mature_len','sep_score','tau54','dirA_src','dirA_tgt','dirA_r','dirA_fdr','dirB_src','dirB_tgt','dirB_r','dirB_fdr','max_score','mature_seq'],'pepatlas');
 $('#fasta').onclick=()=>download('pepatlas-mature.faa',filtered().map(p=>`>${p.symbol}|${p.orf_id}|${p.ensg}|mature_${p.mature_len}aa\n${p.mature_seq}\n`).join(''));
 renderRows();
}

function onAxis(p,d,f){
 const field=k=>p['dir'+d+'_'+k],a=field('src'),b=field('tgt');
 if(f.scope==='gold'&&!p['is_gold'+d])return false;
 if(f.dir&&d!==f.dir)return false;
 if(!f.organ&&!f.pair&&!f.dir)return true;
 if(field('fdr')==null||field('fdr')>=.05||!a||!b)return false;
 return (!f.organ||[a,b].includes(f.organ))&&(!f.pair||f.pair===(d==='A'?a+'|'+b:b+'|'+a));
}
function filtered(f=filters){
 const q=(f.q||'').trim().toUpperCase();
 const sortKey=f.sort||'max_score';
 const textSort=(sortKey==='symbol'||sortKey==='evo_tier');
 const dir=(f.order||(textSort?'asc':'desc'))==='asc'?1:-1;
 const valOf=(p,k)=>{
  if(k==='dirA_r')return (p.dirA_fdr!=null&&p.dirA_fdr<.05)?Math.abs(p.dirA_r||0):-1;
  if(k==='dirB_r')return (p.dirB_fdr!=null&&p.dirB_fdr<.05)?Math.abs(p.dirB_r||0):-1;
  return Number(p[k]??-Infinity);
 };
 return peptide.filter(p=>{
  if(q&&![p.symbol,p.orf_id,p.ensg,p.aa_seq].some(s=>String(s||'').toUpperCase().includes(q)))return false;
  if(f.scope==='track'&&p.host_track!=='Track-A')return false;
  if(f.scope==='trackB'&&p.host_track!=='Track-B')return false;
  if(f.tier&&!p.evo_tier.startsWith(f.tier))return false;
  if(f.proof==='ms'&&!p.is_ms_peptidein)return false;
  if(f.proof==='ribo'&&!(Math.max(p.heart_ribo||0,p.cf_ribo||0,p.liver_ribo||0)>.2))return false;
  return onAxis(p,'A',f)||onAxis(p,'B',f);
 }).sort((a,b)=>{
  if(sortKey==='symbol')return dir*a.symbol.localeCompare(b.symbol);
  if(sortKey==='evo_tier')return dir*a.evo_tier.localeCompare(b.evo_tier);
  return dir*(valOf(a,sortKey)-valOf(b,sortKey));
 });
}
function axis(p,d){
 const field=k=>p['dir'+d+'_'+k];
 if(!field('src')||!field('tgt')||field('fdr')==null||field('fdr')>=.05)return '\u2014';
 const rVal=Number(field('r'));
 const rCls=rVal>=0?'val-pos':'val-neg';
 return `<span>${esc(organ(field('src')))} \u2192 ${esc(organ(field('tgt')))}</span><small class="mono-num"><span class="${rCls}">r ${fmtSigned(rVal,3)}</span> \u00b7 FDR ${dec(field('fdr'))}</small>`;
}
function nameCell(p){
 if(!p)return '\u2014';
 return `<button type="button" class="gene" data-id="${esc(p.ensg)}"><i>${esc(p.symbol)}</i></button>${gold(p)?` <span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<small class="nowrap">${esc(p.orf_id)}</small>`;
}
function buildTable(cols,rows,curSort,curOrder,emptyMsg){
 if(!rows.length)return `<div class="empty nar-empty">${emptyMsg||L('No matching records. Try a shorter term or reset the filters.','\u6ca1\u6709\u5339\u914d\u8bb0\u5f55\u3002\u8bf7\u7f29\u77ed\u641c\u7d22\u8bcd\u6216\u91cd\u7f6e\u7b5b\u9009\u6761\u4ef6\u3002')}</div>`;
 const ths=cols.map(c=>{
  const cls=[c.num?'num':'',c.sort?'sortable':''].filter(Boolean).join(' ');
  const dirState=c.sort?sortDirFor(c.sort,curSort,curOrder):'none';
  const as=c.sort?` aria-sort="${dirState}" data-sortcol="${esc(c.sort)}"`:'';
  const arrow=c.sort?(dirState==='ascending'?'\u25b2':dirState==='descending'?'\u25bc':'\u21c5'):'';
  const label=c.sort?`<button type="button">${c.label}<span class="sort-ind" aria-hidden="true" style="opacity:${c.sort===curSort?1:0.45};">${arrow}</span></button>`:c.label;
  return `<th${cls?` class="${cls}"`:''}${as}>${label}</th>`;
 }).join('');
 return `<div class="tablebox" tabindex="0" role="region" aria-label="${L('Data results table','\u6570\u636e\u68c0\u7d22\u7ed3\u679c\u8868')}"><table><thead><tr>${ths}</tr></thead><tbody>${rows.join('')}</tbody></table></div>`;
}
const countStr=n=>`<strong>${fmt(n)}</strong> ${L(n===1?'record':'records','\u6761\u8bb0\u5f55')}`;

function renderActiveChips(){
 const wrap=$('#activeFilterChips');
 if(!wrap)return;
 const chips=[];
 const scopeLbl={gold:L('Gold (110)','Gold \u5019\u9009'),track:'Track-A',trackB:'Track-B'};
 const dirLbl={A:L('Cardio \u2192 GI','\u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d'),B:L('GI \u2192 Cardio','\u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1')};
 const proofLbl={ms:L('MS+ Peptideins','\u8d28\u8c31\u786e\u8bc1'),ribo:'Ribo-seq > 0.2'};
 if(filters.q.trim())chips.push(['q',`${L('Query','\u68c0\u7d22')}: "${filters.q.trim()}"`]);
 if(filters.scope)chips.push(['scope',`${L('Collection','\u96c6\u5408')}: ${scopeLbl[filters.scope]||filters.scope}`]);
 if(filters.dir)chips.push(['dir',`${L('Direction','\u65b9\u5411')}: ${dirLbl[filters.dir]||filters.dir}`]);
 if(filters.tier)chips.push(['tier',`${L('Evolution','\u6f14\u5316')}: ${filters.tier}`]);
 if(filters.proof)chips.push(['proof',`${L('Evidence','\u8bc1\u636e')}: ${proofLbl[filters.proof]||filters.proof}`]);
 if(filters.organ)chips.push(['organ',`${L('Tissue','\u7ec4\u7ec7')}: ${organ(filters.organ)}`]);
 if(filters.pair)chips.push(['pair',`${L('Pair','\u914d\u5bf9')}: ${filters.pair.split('|').map(organ).join(' \u00d7 ')}`]);
 if(!chips.length){wrap.hidden=true;wrap.innerHTML='';return;}
 wrap.hidden=false;
 wrap.innerHTML=`<span class="cxg-active-lbl">${L('Active filters:','\u5df2\u5e94\u7528\u7b5b\u9009\uff1a')}</span>`+
  chips.map(([k,lbl])=>`<button type="button" class="cxg-filter-chip" data-clear-filter="${k}" aria-label="${L('Remove','\u79fb\u9664')} ${esc(lbl)}"><span>${esc(lbl)}</span><span aria-hidden="true">\u00d7</span></button>`).join('')+
  `<button type="button" class="cxg-chip-reset" id="chipsReset">${L('Clear all','\u5168\u90e8\u6e05\u7a7a')}</button>`;
 $$('#activeFilterChips [data-clear-filter]').forEach(btn=>btn.onclick=()=>{
  const k=btn.dataset.clearFilter;
  filters[k]='';
  if(k==='q'&&$('#keyword'))$('#keyword').value='';
  if($('#'+k))$('#'+k).value='';
  pageNo=0;syncUrl(buildSearchHash());renderRows();
 });
 if($('#chipsReset'))$('#chipsReset').onclick=()=>searchFor({});
}

function renderRows(){
 const fb=$('#filterBadge');
 if(fb){
  const activeCount=[filters.scope,filters.dir,filters.tier,filters.proof,filters.organ,filters.pair].filter(Boolean).length;
  fb.textContent=activeCount?String(activeCount):'';
  fb.hidden=!activeCount;
 }
 renderActiveChips();
 const items=filtered(),maxPage=Math.max(0,Math.ceil(items.length/20)-1);
 if(pageNo>maxPage)pageNo=maxPage;
 const list=items.slice(pageNo*20,pageNo*20+20);
 const startIdx=items.length?pageNo*20+1:0,endIdx=Math.min(items.length,(pageNo+1)*20);
 $('#total').innerHTML=items.length?`${countStr(items.length)} <span class="cxg-range">(${startIdx}\u2013${endIdx})</span>`:countStr(0);
 $('#csv').disabled=$('#fasta').disabled=!list.length;
 const cols=[
  {label:L('Host / ORF','\u5bbf\u4e3b / ORF'),sort:'symbol'},
  {label:L('Evolution','\u6f14\u5316\u5206\u5c42'),sort:'evo_tier'},
  {label:L('Mature','\u6210\u719f\u80bd'),sort:'mature_len',num:true},
  {label:L('SEP / \u03c4','\u8bc4\u5206 / \u03c4'),sort:'sep_score',num:true},
  {label:L('A \u00b7 Cardio \u2192 GI','A \u00b7 \u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d'),sort:'dirA_r'},
  {label:L('B \u00b7 GI \u2192 Cardio','B \u00b7 \u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1'),sort:'dirB_r'},
  {label:L('Priority','\u4f18\u5148\u7ea7'),sort:'max_score',num:true},
  {label:'',num:true}
 ];
 $('#results').innerHTML=buildTable(cols,list.map(p=>{
  const pct=Math.max(0,Math.min(100,Number(p.max_score||0)));
  return `<tr data-open="${esc(p.ensg)}"><td>${nameCell(p)}</td><td><span class="cxg-tag">${esc(p.evo_tier.split(':')[0])}</span>${p.is_ms_peptidein?' <span class="cxg-tag cxg-tag-ms">MS+</span>':''}</td><td class="num">${p.mature_len} aa</td><td class="num">${round(p.sep_score,1)}<small>\u03c4 ${round(p.tau54,2)}</small></td><td>${axis(p,'A')}</td><td>${axis(p,'B')}</td><td class="num"><span class="cxg-prio"><b>${round(p.max_score,1)}</b><span class="cxg-prio-bar" aria-hidden="true"><i style="width:${pct.toFixed(0)}%"></i></span></span></td><td class="num nowrap"><button type="button" class="cxg-explore-btn" data-id="${esc(p.ensg)}">${L('Explore','\u67e5\u770b')}</button></td></tr>`;
 }),filters.sort,filters.order);
 $$('#results th[data-sortcol]').forEach(th=>th.onclick=()=>{
  const col=th.dataset.sortcol;
  const curDir=sortDirFor(col,filters.sort,filters.order);
  filters.sort=col;
  filters.order=curDir==='descending'?'asc':curDir==='ascending'?'desc':((col==='symbol'||col==='evo_tier')?'asc':'desc');
  if($('#sort')&&['max_score','symbol','sep_score','mature_len','tau54'].includes(col))$('#sort').value=col;
  pageNo=0;syncUrl(buildSearchHash());renderRows();
 });
 paginate(items.length,()=>{syncUrl(buildSearchHash());renderRows();});
}

function paginate(n,redraw){
 const last=Math.ceil(n/20)-1;
 if(last<=0){$('#pages').innerHTML='';return;}
 const nums=[];
 const pushRange=(a,b)=>{for(let i=a;i<=b;i++)nums.push(i);};
 if(last<=6){pushRange(0,last);}
 else{
  nums.push(0);
  if(pageNo>2)nums.push(-1);
  pushRange(Math.max(1,pageNo-1),Math.min(last-1,pageNo+1));
  if(pageNo<last-2)nums.push(-1);
  nums.push(last);
 }
 const pageBtns=nums.map(i=>i<0?'<span class="cxg-pg-ell" aria-hidden="true">\u2026</span>':`<button type="button" class="cxg-pg-num${i===pageNo?' is-current':''}" data-pgno="${i}" ${i===pageNo?'aria-current="page"':''}>${i+1}</button>`).join('');
 $('#pages').innerHTML=`<button type="button" class="outline btn-sm" data-pg="prev" ${pageNo===0?'disabled':''}>${icon('left',14)} ${L('Previous','\u4e0a\u4e00\u9875')}</button><div class="cxg-pg-nums">${pageBtns}</div><button type="button" class="outline btn-sm" data-pg="next" ${pageNo===last?'disabled':''}>${L('Next','\u4e0b\u4e00\u9875')} ${icon('right',14)}</button>`;
 $$('#pages button').forEach(b=>b.onclick=()=>{
  if(b.dataset.pg==='next')pageNo=Math.min(last,pageNo+1);
  else if(b.dataset.pg==='prev')pageNo=Math.max(0,pageNo-1);
  else if(b.dataset.pgno!=null)pageNo=Number(b.dataset.pgno);
  redraw();($('.cxg-main-head')||$('.tabletop'))?.scrollIntoView?.({behavior:'smooth',block:'start'});
 });
}
function download(filename,body,mime='text/plain;charset=utf-8'){
 const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([body],{type:mime}));a.download=filename;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
}
function exportCSV(rows,columns,name){
 const encode=v=>'"'+String(v??'').replaceAll('"','""')+'"';
 download(name+'.csv','\uFEFF'+[columns.join(','),...rows.map(p=>columns.map(k=>encode(p[k])).join(','))].join('\r\n'),'text/csv;charset=utf-8');
}

function loopList(){
 const q=(loopQ||'').trim().toUpperCase();
 const list=loops.filter(f=>(!loopGold||f.is_gold_pair)&&(!loopOrg||[f.cardio_organ,f.digestive_organ].includes(loopOrg))&&(!q||[f.cardio_sep_symbol,f.digestive_sep_symbol,f.cardio_sep_orf,f.digestive_sep_orf,f.cardio_sep_ensg,f.digestive_sep_ensg].some(s=>String(s||'').toUpperCase().includes(q))));
 if(!loopSort)return list;
 const textCols=['cardio_organ','cardio_sep_symbol','digestive_organ','digestive_sep_symbol'];
 const dir=(loopOrder||(textCols.includes(loopSort)?'asc':'desc'))==='asc'?1:-1;
 return [...list].sort((a,b)=>{
  if(textCols.includes(loopSort))return dir*String(a[loopSort]||'').localeCompare(String(b[loopSort]||''));
  return dir*(Number(a[loopSort]??0)-Number(b[loopSort]??0));
 });
}

function analysisSubnav(){
 return `<div class="switches" role="navigation" aria-label="${L('Analysis sections','\u5206\u6790\u6a21\u5757\u5bfc\u822a')}">${sections.map(x=>`<a href="#${x}"${x===route?' aria-current="page"':''}>${labels()[x]}</a>`).join('')}</div>`;
}

function feedback(){
 $('#page').innerHTML=pageTitle(L('Same-donor reciprocal Cardio-SEP \u21c4 GI-SEP feedback loops (10,259 study-wide; 350 detailed paired records in public release, 180 Gold pairs across 7 active organs).','\u540c\u4f9b\u4f53\u5fc3\u8840\u7ba1\u5fae\u80bd \u21c4 \u80c3\u80a0\u809d\u5fae\u80bd\u53cc\u5411\u4e92\u9988\u73af\uff08\u539f\u7814\u7a76\u5171 10,259 \u6761\uff1b\u516c\u5f00\u5305\u6536\u5f55 350 \u6761\u660e\u7ec6\uff0c\u5176\u4e2d 180 \u6761\u4e3a Gold \u914d\u5bf9\uff0c\u8986\u76d6 7 \u7c7b\u6d3b\u8dc3\u7ec4\u7ec7\uff09\u3002'))+
 analysisSubnav()+
 `<div class="row">${queryBox('lq',loopQ,L('Search either host or ORF','\u68c0\u7d22\u4efb\u4e00\u5bbf\u4e3b\u6216 ORF'))}<div class="actions">${selector(L('Active tissue (7)','\u6d3b\u8dc3\u7ec4\u7ec7 (7)'),'loopOrgan',optionsOrg(true),loopOrg)}<label style="display:inline-flex;align-items:center;gap:6px;min-height:36px;cursor:pointer;"><input type="checkbox" id="lgold" style="accent-color:var(--gi);width:16px;height:16px;" ${loopGold?'checked':''}> ${L('Gold pairs (180)','Gold \u914d\u5bf9 (180)')}</label><button type="button" id="lcsv" class="outline">${L('Export CSV','\u5bfc\u51fa CSV')}</button></div></div>
 <p class="note">${L('Reciprocal polarity: positive partial r (+, crimson) indicates concordant co-variation; negative partial r (\u2212, sapphire) indicates antagonistic counter-regulation. Only the 7 tissues with \u22651 public feedback pair are listed.','\u53cc\u5411\u6781\u6027\uff1a\u6b63\u504f\u76f8\u5173 r\uff08+\uff0c\u6df1\u7ea2\uff09\u8868\u793a\u534f\u540c\u5171\u53d8\uff1b\u8d1f\u504f\u76f8\u5173 r\uff08\u2212\uff0c\u6df1\u84dd\uff09\u8868\u793a\u62ee\u6297\u8d1f\u53cd\u9988\u3002\u4e0b\u62c9\u83dc\u5355\u4ec5\u5217\u51fa\u542b \u22651 \u6761\u516c\u5f00\u53cd\u9988\u73af\u7684 7 \u7c7b\u7ec4\u7ec7\u3002')}</p>
 <div class="tabletop" id="total" aria-live="polite"></div><div id="results"></div><div id="pages"></div>`;
 const cols=[
  {label:L('Cardiovascular tissue','\u5fc3\u8840\u7ba1\u7ec4\u7ec7'),sort:'cardio_organ'},
  {label:L('Cardio-SEP','\u5fc3\u8840\u7ba1\u5fae\u80bd'),sort:'cardio_sep_symbol'},
  {label:L('Digestive / Liver tissue','\u80c3\u80a0\u809d\u7ec4\u7ec7'),sort:'digestive_organ'},
  {label:L('GI-SEP','\u80c3\u80a0\u809d\u5fae\u80bd'),sort:'digestive_sep_symbol'},
  {label:L('Donors','\u4f9b\u4f53\u6570'),sort:'n_same_donors',num:true},
  {label:L('Reciprocal r','\u4e92\u9988\u504f\u76f8\u5173 r'),sort:'r_coupled_partial',num:true},
  {label:'BH-FDR',sort:'fdr_bh',num:true}
 ];
 function rows(){
  const list=loopList();
  const maxPage=Math.max(0,Math.ceil(list.length/20)-1);
  if(pageNo>maxPage)pageNo=maxPage;
  $('#total').innerHTML=countStr(list.length);
  $('#lcsv').disabled=list.length===0;
  $('#results').innerHTML=buildTable(cols,list.slice(pageNo*20,pageNo*20+20).map(x=>{
   const rVal=Number(x.r_coupled_partial);
   const rCol=rVal>=0?'var(--cardio,#b53812)':'var(--sapphire,#035388)';
   const polTag=rVal>=0?L('Concordant \u21c4','\u534f\u540c \u21c4'):L('Antagonistic \u21c4','\u62ee\u6297 \u21c4');
   return `<tr><td>${esc(organ(x.cardio_organ))}</td><td>${nameCell(byID.get(x.cardio_sep_ensg))}</td><td>${esc(organ(x.digestive_organ))}</td><td>${nameCell(byID.get(x.digestive_sep_ensg))}</td><td class="num">${fmt(x.n_same_donors)}</td><td class="num"><b style="color:${rCol};">${fmtSigned(rVal,4)}</b><small style="color:${rCol};display:block;">${polTag}</small></td><td class="num">${dec(x.fdr_bh)}</td></tr>`;
  }),loopSort,loopOrder);
  $$('#results th[data-sortcol]').forEach(th=>th.onclick=()=>{
   const col=th.dataset.sortcol;
   const curDir=sortDirFor(col,loopSort,loopOrder);
   loopSort=col;
   loopOrder=curDir==='descending'?'asc':curDir==='ascending'?'desc':(['cardio_organ','cardio_sep_symbol','digestive_organ','digestive_sep_symbol'].includes(col)?'asc':'desc');
   pageNo=0;syncUrl(buildFeedbackHash());rows();
  });
  paginate(list.length,()=>{syncUrl(buildFeedbackHash());rows();});
 }
 $('#lq').oninput=e=>{loopQ=e.target.value;pageNo=0;syncUrl(buildFeedbackHash());rows();};
 $('#lgold').onchange=e=>{loopGold=e.target.checked;pageNo=0;syncUrl(buildFeedbackHash());rows();};
 $('#loopOrgan').onchange=e=>{loopOrg=e.target.value;pageNo=0;syncUrl(buildFeedbackHash());rows();};
 $('#lcsv').onclick=()=>exportCSV(loopList(),Object.keys(loops[0]),'feedback');
 rows();
}

const HEAT_RAMPS={
 both:['#edf2f7','#cbd9e9','#9cb7d4','#395b87','#1e3a63','#0f2240'],
 A:['#fdf0ec','#f8cab9','#eb9a82','#a83022','#821d14','#58100a'],
 B:['#eaf6f5','#bde2df','#81c1be','#0f616a','#0a4a54','#053139']
};
function tileStyle(val,peak,mode){
 if(!val||!peak)return 'background:#f5f4f0;color:#475569;border:1px dashed rgba(15,23,42,0.22);';
 const t=Math.sqrt(val/peak);
 const bin=Math.min(5,Math.floor(t*6));
 const bg=HEAT_RAMPS[mode][bin];
 const fg=bin>=3?'#ffffff':'#0f172a';
 return `background:${bg};color:${fg};`;
}
function heatColorbar(peak,mode){
 const ramp=HEAT_RAMPS[mode];
 const marks=[0,1,2,3,4,5].map(i=>Math.max(1,Math.round(peak*Math.pow((i+1)/6,2))));
 const modeLbl=mode==='A'?L('Dir A \u00b7 Cardio \u2192 GI/Liver','\u65b9\u5411 A \u00b7 \u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d'):mode==='B'?L('Dir B \u00b7 GI/Liver \u2192 Cardio','\u65b9\u5411 B \u00b7 \u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1'):L('All significant Track-A axes','\u5168\u90e8\u663e\u8457 Track-A \u5173\u8054');
 return `<div class="map-colorbar" role="img" aria-label="${esc(modeLbl)}: 0 ${L('to','\u81f3')} ${peak}"><span>${esc(modeLbl)} (\u221a-${L('scale','\u5e73\u65b9\u6839\u5206\u6bb5')})</span><div class="map-colorbar-swatches"><span class="map-legend-item"><i class="map-colorbar-swatch" style="background:#f5f4f0;border:1px dashed rgba(15,23,42,0.28);"></i>0</span>${ramp.map((bg,i)=>{
  const lo=i===0?1:Math.min(peak,marks[i-1]+1), hi=i===5?peak:marks[i];
  const txt=lo>=hi?String(hi):`${lo}\u2013${hi}`;
  return `<span class="map-legend-item mono-num"><i class="map-colorbar-swatch" style="background:${bg};"></i>${txt}</span>`;
 }).join('')}</div></div>`;
}

function organArcSVG(item,current,peak){
 const W=800,H=428,xL=14,wL=174,xR=578,wR=208,xMid=Math.round((xL+wL+xR)/2);
 const yCV=Object.fromEntries(cv.map((o,i)=>[o,92+i*80]));
 const yGI=Object.fromEntries(gi.map((o,i)=>[o,60+i*42]));
 const bgPaths=[],adjPaths=[],activePaths=[];
 const curveD=(y1,y2,dy=0)=>`M ${xL+wL} ${y1+dy} C ${xL+wL+136} ${y1+dy}, ${xR-136} ${y2+dy}, ${xR} ${y2+dy}`;

 for(const x of pairs){
  const v=x[current];
  const isAct=(x===item);
  if(!v&&!isAct)continue;
  const y1=yCV[x.cv], y2=yGI[x.gi];
  const tip=`${esc(organ(x.cv))} \u00d7 ${esc(organ(x.gi))} \u00b7 A: ${x.n_dirA} \u00b7 B: ${x.n_dirB} (${L('Total','\u5408\u8ba1')}: ${x.total})`;

  if(isAct){
   if(!v){
    activePaths.push(`<path class="arc-guide" d="${curveD(y1,y2)}" fill="none" stroke="#94a3b8" stroke-width="1.6" stroke-dasharray="5 5" pointer-events="none"/>`);
   }else if(focusDir==='both'&&x.n_dirA>0&&x.n_dirB>0){
    const swA=1.2+Math.sqrt(x.n_dirA/peak)*4.4, swB=1.2+Math.sqrt(x.n_dirB/peak)*4.4;
    activePaths.push(`<path d="${curveD(y1,y2,-5)}" fill="none" stroke="#ffffff" stroke-width="${(swA+3.6).toFixed(1)}" stroke-linecap="round" pointer-events="none"/>`);
    activePaths.push(`<path class="arc-path arc-active" data-cv="${x.cv}" data-gi="${x.gi}" d="${curveD(y1,y2,-5)}" fill="none" stroke="url(#arcGradA)" stroke-width="${swA.toFixed(1)}" stroke-opacity="0.96" stroke-linecap="round" marker-end="url(#arcArrowA)" style="cursor:pointer;"><title>${tip}</title></path>`);
    activePaths.push(`<path d="${curveD(y1,y2,5)}" fill="none" stroke="#ffffff" stroke-width="${(swB+3.6).toFixed(1)}" stroke-linecap="round" pointer-events="none"/>`);
    activePaths.push(`<path class="arc-path arc-active" data-cv="${x.cv}" data-gi="${x.gi}" d="${curveD(y1,y2,5)}" fill="none" stroke="url(#arcGradB)" stroke-width="${swB.toFixed(1)}" stroke-opacity="0.96" stroke-dasharray="7 3.5" stroke-linecap="round" marker-start="url(#arcArrowB)" style="cursor:pointer;"><title>${tip}</title></path>`);
   }else{
    const isA=focusDir==='A'||(focusDir==='both'&&x.n_dirA>=x.n_dirB);
    const sw=1.2+Math.sqrt(v/peak)*4.6;
    const dash=isA?'':' stroke-dasharray="7 3.5"';
    const mk=isA?' marker-end="url(#arcArrowA)"':' marker-start="url(#arcArrowB)"';
    activePaths.push(`<path d="${curveD(y1,y2)}" fill="none" stroke="#ffffff" stroke-width="${(sw+3.6).toFixed(1)}" stroke-linecap="round" pointer-events="none"/>`);
    activePaths.push(`<path class="arc-path arc-active" data-cv="${x.cv}" data-gi="${x.gi}" d="${curveD(y1,y2)}" fill="none" stroke="${isA?'url(#arcGradA)':'url(#arcGradB)'}" stroke-width="${sw.toFixed(1)}" stroke-opacity="0.96"${dash} stroke-linecap="round"${mk} style="cursor:pointer;"><title>${tip}</title></path>`);
   }
  }else{
   const w=v/peak;
   const isA=focusDir==='A'?true:focusDir==='B'?false:(x.n_dirA>=x.n_dirB);
   const sw=1.1+Math.sqrt(w)*4.5;
   const adj=(x.cv===selCV||x.gi===selGI);
   const op=adj?0.42:0.16;
   const dash=isA?'':' stroke-dasharray="5 3"';
   const pStr=`<path class="arc-path" data-cv="${x.cv}" data-gi="${x.gi}" d="${curveD(y1,y2)}" fill="none" stroke="${isA?'#b53812':'#046c4e'}" stroke-width="${sw.toFixed(1)}" stroke-opacity="${op.toFixed(2)}"${dash} stroke-linecap="round" style="cursor:pointer;"><title>${tip}</title></path>`;
   (adj?adjPaths:bgPaths).push(pStr);
  }
 }

 const ym=(yCV[item.cv]+yGI[item.gi])/2;
 const colA=focusDir==='B'?'#64748b':'#b53812';
 const colB=focusDir==='A'?'#64748b':'#046c4e';
 const pillSvg=item[current]>0?`<g filter="url(#arcPillShadow)" pointer-events="none"><rect x="${xMid-76}" y="${ym-14}" width="152" height="28" rx="14" fill="#ffffff" stroke="#0f172a" stroke-width="1.3"/><text x="${xMid}" y="${ym+1}" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="700" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif"><tspan fill="${colA}">A: ${item.n_dirA}</tspan><tspan fill="#64748b"> \u00b7 </tspan><tspan fill="${colB}">B: ${item.n_dirB}</tspan></text></g>`:'';

 const cvNodes=cv.map(o=>{
  const y=yCV[o],act=o===selCV;
  return `<g class="arc-node" data-tissue="${o}" role="button" tabindex="0" aria-pressed="${act}" aria-label="${esc(organ(o))} (${L('Cardiovascular','\u5fc3\u8840\u7ba1')})" style="cursor:pointer;" ${act?'filter="url(#arcPillShadow)"':''}><rect x="${xL}" y="${y-16}" width="${wL}" height="32" rx="10" fill="${act?'#b53812':'#fdf2ee'}" stroke="#b53812" stroke-width="${act?2:1.1}"/><text x="${xL+wL/2}" y="${y+1}" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="700" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif" fill="${act?'#ffffff':'#7c2208'}">${esc(organ(o))}</text></g>`;
 }).join('');

 const giNodes=gi.map(o=>{
  const y=yGI[o],act=o===selGI;
  return `<g class="arc-node" data-tissue="${o}" role="button" tabindex="0" aria-pressed="${act}" aria-label="${esc(organ(o))} (${L('Digestive & Liver','\u80c3\u80a0\u809d\u80f0')})" style="cursor:pointer;" ${act?'filter="url(#arcPillShadow)"':''}><rect x="${xR}" y="${y-14}" width="${wR}" height="28" rx="8" fill="${act?'#046c4e':'#ecf8f4'}" stroke="#046c4e" stroke-width="${act?2:1.1}"/><text x="${xR+wR/2}" y="${y+1}" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif" fill="${act?'#ffffff':'#044e39'}">${esc(organ(o))}</text></g>`;
 }).join('');

 const svgMarkup=`<svg id="organFlowSvg" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" role="img" aria-labelledby="arcSvgTitle arcSvgDesc" style="width:100%;height:auto;display:block;">
  <title id="arcSvgTitle">${L('Cross-Organ Track-A Micropeptide Signaling Flow','\u8de8\u5668\u5b98 Track-A \u5fae\u80bd\u901a\u8baf\u6d41\u56fe')}</title>
  <desc id="arcSvgDesc">${esc(organ(selCV))} \u00d7 ${esc(organ(selGI))}: Dir A ${item.n_dirA}, Dir B ${item.n_dirB}, Total ${item.total}</desc>
  <defs>
   <linearGradient id="arcGradA" x1="0%" y1="0%" x2="100%" y2="0%"><stop offset="0%" stop-color="#8a230b"/><stop offset="100%" stop-color="#d4572c"/></linearGradient>
   <linearGradient id="arcGradB" x1="100%" y1="0%" x2="0%" y2="0%"><stop offset="0%" stop-color="#044e39"/><stop offset="100%" stop-color="#0d8a72"/></linearGradient>
   <marker id="arcArrowA" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto"><path d="M 1 1.5 L 8.5 5 L 1 8.5 z" fill="#b53812"/></marker>
   <marker id="arcArrowB" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M 1 1.5 L 8.5 5 L 1 8.5 z" fill="#046c4e"/></marker>
   <filter id="arcPillShadow" x="-20%" y="-30%" width="140%" height="180%"><feDropShadow dx="0" dy="3" stdDeviation="4" flood-color="#0f172a" flood-opacity="0.14"/></filter>
  </defs>
  <g><rect x="${xL}" y="8" width="${wL}" height="24" rx="12" fill="#fdf2ee" stroke="rgba(181,56,18,0.22)"/><text x="${xL+wL/2}" y="21" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif" fill="#8a230b">${L('Cardiovascular (4)','\u5fc3\u8840\u7ba1\u5668\u5b98 (4)')}</text></g>
  <g><rect x="${xR}" y="8" width="${wR}" height="24" rx="12" fill="#ecf8f4" stroke="rgba(4,108,78,0.22)"/><text x="${xR+wR/2}" y="21" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" font-family="-apple-system,BlinkMacSystemFont,Segoe UI,sans-serif" fill="#044e39">${L('Digestive & Liver (9)','\u80c3\u80a0\u809d\u80f0\u5668\u5b98 (9)')}</text></g>
  ${bgPaths.join('')}${adjPaths.join('')}${activePaths.join('')}${pillSvg}${cvNodes}${giNodes}
 </svg>`;

 return `<div class="arcwrap"><div class="arcwrap-title"><span>${L('Interactive Cross-Organ Signaling Flow','\u4ea4\u4e92\u5f0f\u53cc\u5411\u8de8\u5668\u5b98\u901a\u8baf\u6d41\u56fe')}</span><div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;"><span class="arcwrap-hint">${item[current]===0?L('0 significant axes in current filter','\u5f53\u524d\u65b9\u5411\u4e0b\u65e0\u663e\u8457\u5173\u8054'):L('Click or press Enter on any organ node to synchronize','\u70b9\u51fb\u6216\u6309 Enter \u9009\u4e2d\u5668\u5b98\u8282\u70b9\u5373\u53ef\u540c\u6b65')}</span><button type="button" id="downloadMapSvg" class="outline btn-sm">${icon('dl',14)} ${L('Download SVG','\u4e0b\u8f7d SVG')}</button></div></div>
 <div class="arc-legend map-legend" aria-label="${L('Flow diagram legend','\u6d41\u56fe\u56fe\u4f8b')}">
  <span class="map-legend-item"><i class="leg-line"></i>${L('Dir A \u00b7 Cardio \u2192 GI/Liver (solid)','\u65b9\u5411 A \u00b7 \u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d\uff08\u5b9e\u7ebf\uff09')}</span>
  <span class="map-legend-item"><i class="leg-line leg-b"></i>${L('Dir B \u00b7 GI/Liver \u2192 Cardio (dashed)','\u65b9\u5411 B \u00b7 \u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1\uff08\u865a\u7ebf\uff09')}</span>
  <span class="map-legend-item">${L('Stroke width \u221d \u221a(significant axes, BH-FDR < 0.05)','\u7ebf\u5bbd \u221d \u221a\uff08\u663e\u8457\u5173\u8054\u6570\uff0cBH-FDR < 0.05\uff09')}</span>
 </div>
 <div class="arc-scroll">${svgMarkup}</div></div>`;
}

function organMap(restoreSelector=null){
 const item=pairs.find(x=>x.cv===selCV&&x.gi===selGI)||pairs[0];
 selCV=item.cv;selGI=item.gi;
 const current=focusDir==='both'?'total':'n_dir'+focusDir;
 const peak=Math.max(...pairs.map(x=>x[current]),1);
 const dirUnit=focusDir==='A'?L('Cardio to GI axes','\u6761\u5fc3\u2192\u80c3\u80a0\u809d\u5173\u8054'):focusDir==='B'?L('GI to Cardio axes','\u6761\u80c3\u80a0\u809d\u2192\u5fc3\u5173\u8054'):L('total significant axes','\u6761\u663e\u8457\u5173\u8054');
 const choose=(o,isCv)=>`<button type="button" data-tissue="${o}" data-axis="${isCv?'cv':'gi'}" class="tissue" aria-pressed="${o===(isCv?selCV:selGI)}">${esc(organ(o))}</button>`;
 const values=gi.map(o=>choose(o,false)+cv.map(c=>{
  const x=pairs.find(v=>v.cv===c&&v.gi===o);
  const v=x[current];
  return `<button type="button" class="tile" data-cv="${c}" data-gi="${o}" data-zero="${v===0}" aria-pressed="${x===item}" aria-label="${esc(organ(c))} \u00d7 ${esc(organ(o))}, ${v} ${esc(dirUnit)}" style="${tileStyle(v,peak,focusDir)}">${v}</button>`;
 }).join('')).join('');

 const sortField=focusDir==='A'?'scoreA':focusDir==='B'?'scoreB':'max_score';
 const filter={...emptyFilter(),scope:'track',dir:focusDir==='both'?'':focusDir,pair:selCV+'|'+selGI,sort:sortField,order:'desc'};
 const list=filtered(filter);
 const pairLoops=loops.filter(l=>l.cardio_organ===selCV&&l.digestive_organ===selGI);
 const leadLine=p=>{
  const d=focusDir!=='both'?focusDir:(onAxis(p,'A',filter)&&(!onAxis(p,'B',filter)||(p.scoreA||0)>=(p.scoreB||0))?'A':'B');
  return `<div class="leadrow" data-open="${esc(p.ensg)}" style="cursor:pointer;">${nameCell(p)}<span class="lead-meta"><span class="dir-tag dir-${d}">Dir ${d}</span> r ${fmtSigned(p['dir'+d+'_r'],3)} \u00b7 FDR ${dec(p['dir'+d+'_fdr'])} \u00b7 ${L('Score','\u8bc4\u5206')} ${round(p['score'+d],1)}</span></div>`;
 };

 $('#page').innerHTML=pageTitle(L('Select a tissue pair to compare significant Track-A associations (BH-FDR < 0.05). Whole blood is a reference compartment and is excluded from the 4 \u00d7 9 solid-organ matrix.','\u70b9\u51fb\u7ec4\u7ec7\u7ec4\u5408\uff0c\u67e5\u770b Track-A \u663e\u8457\u5173\u8054\uff08BH-FDR < 0.05\uff09\u3002\u7b2c 14 \u7c7b\u7ec4\u7ec7\u4e3a\u5168\u8840\u53c2\u7167\uff0c\u4e0d\u8ba1\u5165 4 \u00d7 9 \u5b9e\u4f53\u5668\u5b98\u914d\u5bf9\u77e9\u9635\u3002'))+
 `<div class="maplayout"><div><div class="switches" role="group" aria-label="${L('Direction mode','\u65b9\u5411\u6a21\u5f0f')}">${[['both',L('All axes','\u5168\u90e8\u5173\u8054')],['A',L('Cardio \u2192 GI/Liver','\u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d')],['B',L('GI/Liver \u2192 Cardio','\u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1')]].map(([k,name])=>`<button type="button" data-dir="${k}" aria-pressed="${k===focusDir}">${name}</button>`).join('')}</div>
 <div class="matrix-scroll"><div class="matrix"><span></span>${cv.map(o=>choose(o,true)).join('')}${values}</div></div>
 ${heatColorbar(peak,focusDir)}
 ${organArcSVG(item,current,peak)}
 <p class="note">${L('High-contrast 6-bin \u221a-scaled palette (BH-FDR < 0.05, WCAG AA \u2265 6.75:1). Zero cells are neutral dashed.','\u9ad8\u5bf9\u6bd4\u5ea6 6 \u6bb5\u5e73\u65b9\u6839\u8272\u9636\uff08BH-FDR < 0.05\uff0cWCAG AA \u2265 6.75:1\uff09\uff0c\u96f6\u503c\u4e3a\u4e2d\u6027\u865a\u7ebf\u683c\u3002')} GTEx v8 \u00b7 ${fmt(meta.gtex_unique_donors)} ${L('donors','\u4f4d\u4f9b\u4f53')}</p></div>
 <aside class="selected"><div class="over">${L('Tissue pair','\u7ec4\u7ec7\u914d\u5bf9')}</div><h3>${esc(organ(selCV))} \u00d7 ${esc(organ(selGI))}</h3>
 <div class="dual"><div data-dir="A" role="button" tabindex="0" class="${focusDir==='A'?'is-active':focusDir==='B'?'is-dim':''}" style="cursor:pointer;"><strong>${item.n_dirA}</strong>${L('Dir A \u00b7 Cardio \u2192 GI','\u65b9\u5411 A \u00b7 \u5fc3 \u2192 \u80c3\u80a0\u809d')}</div><div data-dir="B" role="button" tabindex="0" class="${focusDir==='B'?'is-active':focusDir==='A'?'is-dim':''}" style="cursor:pointer;"><strong>${item.n_dirB}</strong>${L('Dir B \u00b7 GI \u2192 Cardio','\u65b9\u5411 B \u00b7 \u80c3\u80a0\u809d \u2192 \u5fc3')}</div></div>
 <p>${L('Hosts with this pair as their #1 strongest axis','\u4ee5\u6b64\u914d\u5bf9\u4e3a #1 \u6700\u5f3a\u8f74\u7684\u5bbf\u4e3b')} (<b>${list.length}</b> ${L('of','/')} ${item[current]} ${L('axes','\u6761\u663e\u8457\u8f74')})</p>
 ${list.slice(0,5).map(leadLine).join('')}
 ${list.length?`<button type="button" class="mainbtn" id="showPair">${L('Explore matched hosts','\u68c0\u7d22\u5339\u914d\u5bbf\u4e3b')} (${list.length})</button>`:`<div class="nar-note note" style="margin-top:10px;">${item[current]>0?L('All significant axes for this pair rank below each host\u2019s #1 strongest tissue pair in the summary table.','\u8be5\u7ec4\u5408\u7684\u663e\u8457\u5173\u8054\u5747\u4f4d\u4e8e\u5404\u5bbf\u4e3b\u6700\u5f3a\u7ec4\u7ec7\u5bf9\u4e4b\u540e\uff0c\u672a\u4f5c\u4e3a\u9996\u9009\u4ee3\u8868\u8f74\u5217\u51fa\u3002'):L('No BH-FDR < 0.05 Track-A axes in this direction.','\u5f53\u524d\u65b9\u5411\u4e0b\u65e0 BH-FDR < 0.05 \u7684 Track-A \u663e\u8457\u5173\u8054\u3002')}</div>
 <div class="actions" style="margin-top:10px;display:flex;gap:8px;flex-wrap:wrap;"><button type="button" class="outline btn-sm" id="fallbackCv">${esc(organ(selCV))}</button><button type="button" class="outline btn-sm" id="fallbackGi">${esc(organ(selGI))}</button>${pairLoops.length?`<a class="outline btn-sm" href="#feedback?organ=${encodeURIComponent(selGI)}">${L('Feedback loops','\u53cd\u9988\u73af')} (${pairLoops.length})</a>`:''}</div>`}
 </aside></div><p class="note">${L('Direction refers to source and target tissues in the residualized partial-correlation model. Partial correlations are observational and do not establish causal signaling. Each host record stores at most one #1 top association per direction.','\u65b9\u5411\u8868\u793a\u6b8b\u5dee\u504f\u76f8\u5173\u6a21\u578b\u4e2d\u7684\u6765\u6e90\u4e0e\u76ee\u6807\u7ec4\u7ec7\u3002\u504f\u76f8\u5173\u4e3a\u89c2\u5bdf\u6027\u5173\u8054\uff0c\u4e0d\u7b49\u540c\u4e8e\u56e0\u679c\u8bc1\u660e\u3002\u6bcf\u4e2a\u5bbf\u4e3b\u5728\u6bcf\u4e2a\u65b9\u5411\u6700\u591a\u4fdd\u7559\u4e00\u6761 #1 \u6700\u5f3a\u5173\u8054\u3002')}</p>`;

 const activate=el=>{
  const d=el.dataset;
  let sel=null;
  if(d.dir){
   focusDir=(el.closest?.('.dual')&&focusDir===d.dir)?'both':d.dir;
   sel=`.switches [data-dir="${focusDir}"]`;
  }
  if(d.cv){selCV=d.cv;selGI=d.gi;sel=`.tile[data-cv="${d.cv}"][data-gi="${d.gi}"]`;}
  if(d.tissue){
   if(cv.includes(d.tissue))selCV=d.tissue;else selGI=d.tissue;
   sel=`${el.closest?.('.arcwrap')?'.arcwrap':'.matrix'} [data-tissue="${d.tissue}"]`;
  }
  syncUrl(buildMapHash());
  organMap(sel);
 };
 $$('.matrix button,.switches button,.dual [data-dir],.arcwrap [data-tissue],.arcwrap [data-cv]').forEach(el=>{
  el.onclick=()=>activate(el);
  if(el.getAttribute?.('role')==='button'&&el.addEventListener){
   el.addEventListener('keydown',e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();activate(el);}});
  }
 });
 if($('#downloadMapSvg'))$('#downloadMapSvg').onclick=()=>{
  const svg=$('#organFlowSvg');
  if(!svg)return;
  const header='<?xml version="1.0" encoding="UTF-8"?>\n';
  download(`evocardiogi-organ-flow-${selCV}-${selGI}-${focusDir}.svg`,header+svg.outerHTML,'image/svg+xml;charset=utf-8');
  showToast(L('Downloaded Organ Flow SVG','\u5df2\u4e0b\u8f7d\u5668\u5b98\u901a\u8baf\u6d41\u56fe SVG'));
 };
 if($('#showPair'))$('#showPair').onclick=()=>searchFor(filter);
 if($('#fallbackCv'))$('#fallbackCv').onclick=()=>searchFor({scope:'track',organ:selCV});
 if($('#fallbackGi'))$('#fallbackGi').onclick=()=>searchFor({scope:'track',organ:selGI});
 if(restoreSelector){const el=$(restoreSelector);el?.focus?.({preventScroll:true});}
}

function wireDialogOnce(){
 const dlg=$('#detail');
 if(!dlg||_dlgWired)return;
 _dlgWired=true;
 dlg.addEventListener?.('close',()=>{
  _lbIndex=-1;
  const target=_lastFocus;_lastFocus=null;
  if(target&&target.isConnected)target.focus?.({preventScroll:true});
 });
}
function showDialog(content,wide=false,barExtra=''){
 wireDialogOnce();
 const dlg=$('#detail');
 if(!dlg.open&&typeof document!=='undefined'&&document.activeElement&&document.activeElement!==dlg&&!dlg.contains?.(document.activeElement)){
  _lastFocus=document.activeElement;
 }
 dlg.classList.toggle('wide',wide);
 dlg.setAttribute?.('aria-labelledby','detailTitle');
 dlg.innerHTML=`<div class="closebar">${barExtra}<button type="button" class="close" aria-label="${L('Close','\u5173\u95ed')}">${icon('close',22)}</button></div>${content}`;
 const cBtn=$('.close');if(cBtn)cBtn.onclick=()=>dlg.close?.();
 if(!dlg.open)dlg.showModal();
 dlg.scrollTop=0;
}
function openBySymbol(sym,ensg){
 const hit=idx(sym,ensg);
 if(hit)profile(hit);else searchFor({q:sym});
}
window.openBySymbol=openBySymbol;

const PDF_FIG_RE=/^Fig1[2-9]_/;
const SVG_FIG_RE=/^Fig1[89]_/;
function figFormats(f){
 const hasPdf=typeof f.pdf==='boolean'?f.pdf:PDF_FIG_RE.test(f.fn||'');
 const hasSvg=typeof f.svg==='boolean'?f.svg:SVG_FIG_RE.test(f.fn||'');
 return {pdf:hasPdf,svg:hasSvg};
}
function findFigIndex(arg,optTitle=''){
 if(typeof arg==='number'&&arg>=0&&arg<figs.length)return arg;
 if(typeof arg==='string'){
  const byFn=figs.findIndex(f=>arg.includes(f.fn));
  if(byFn>=0)return byFn;
 }
 if(optTitle){
  const m=/Figure\s+(\d+)/i.exec(optTitle);
  if(m){
   const byNum=figs.findIndex(f=>f.fn.startsWith(`Fig${m[1]}_`));
   if(byNum>=0)return byNum;
  }
  const byTitle=figs.findIndex(f=>f.en_t===optTitle||f.zh_t===optTitle);
  if(byTitle>=0)return byTitle;
 }
 return -1;
}
function openLightbox(srcOrIdx,optTitle='',optDesc='',figIdx=null){
 const idxFound=(typeof figIdx==='number'&&figIdx>=0&&figIdx<figs.length)?figIdx:findFigIndex(srcOrIdx,optTitle);
 _lbIndex=idxFound;
 const f=idxFound>=0?figs[idxFound]:null;
 const src=f?assetPath('figures/'+f.fn):String(srcOrIdx||'');
 const title=optTitle||(f?L(f.en_t,f.zh_t):L('Research figure','\u7814\u7a76\u56fe\u8868'));
 const desc=optDesc||(f?L(f.en_d,f.zh_d):'');
 const fmts=f?figFormats(f):{pdf:false,svg:false};
 const navHtml=f?`<div class="lb-nav">
  <button type="button" id="lbPrev" class="lb-btn" aria-label="${L('Previous figure','\u4e0a\u4e00\u5e45\u56fe')}">${icon('left',16)}</button>
  <span class="lb-counter">${idxFound+1} / ${figs.length}</span>
  <button type="button" id="lbNext" class="lb-btn" aria-label="${L('Next figure','\u4e0b\u4e00\u5e45\u56fe')}">${icon('right',16)}</button>
 </div><div class="lb-controls">
  <button type="button" id="lbZoom" class="lb-btn" aria-pressed="false">${icon('zoom',15)} ${L('Zoom 180%','\u653e\u5927 180%')}</button>
  <a class="lb-btn" href="${esc(src)}" target="_blank" rel="noopener">PNG</a>
  ${fmts.pdf?`<a class="lb-btn" href="${esc(assetPath('figures/'+f.fn.replace('.png','.pdf')))}" target="_blank" rel="noopener">PDF</a>`:''}
  ${fmts.svg?`<a class="lb-btn" href="${esc(assetPath('figures/'+f.fn.replace('.png','.svg')))}" target="_blank" rel="noopener">SVG</a>`:''}
 </div>`:`<div class="lb-controls"><button type="button" id="lbZoom" class="lb-btn" aria-pressed="false">${icon('zoom',15)} ${L('Zoom 180%','\u653e\u5927 180%')}</button></div>`;

 showDialog(`<div class="plate"><div class="plate-scroll"><img id="lbImg" alt="${esc(title)}" src="${esc(src)}" style="min-height:140px;"></div><div class="lb-caption"><h3 id="detailTitle">${esc(title)}</h3>${desc?`<p class="sub" style="margin:0;">${esc(desc)}</p>`:''}</div></div>`,true,navHtml);

 const toggleZoom=()=>{
  const img=$('#lbImg'),zb=$('#lbZoom');
  if(!img)return;
  const on=img.classList.toggle('zoom');
  if(zb){zb.setAttribute?.('aria-pressed',String(on));zb.innerHTML=`${icon('zoom',15)} ${on?L('Fit 100%','\u9002\u914d 100%'):L('Zoom 180%','\u653e\u5927 180%')}`;}
 };
 if($('#lbImg'))$('#lbImg').onclick=toggleZoom;
 if($('#lbZoom'))$('#lbZoom').onclick=toggleZoom;
 if($('#lbPrev'))$('#lbPrev').onclick=()=>openLightbox((idxFound+figs.length-1)%figs.length);
 if($('#lbNext'))$('#lbNext').onclick=()=>openLightbox((idxFound+1)%figs.length);
}
window.openLightbox=openLightbox;

function profile(p){
 if(!p)return;
 const clin=Object.entries(p.clin||{}).filter(([,v])=>v!=null&&!Number.isNaN(Number(v)));
 const isPro=p.sep_class==='Prohormone_Cleaved_SEP';
 const segLabel=isPro?L('Precursor cleavage segment','\u524d\u4f53\u5207\u5272\u7247\u6bb5'):L('Signal peptide','\u4fe1\u53f7\u80bd');
 const m14Info=getM14Info(p);
 const renderPqtlLi=q=>{
  const cx=[q.ir!=null?`IR r=${fmtSigned(q.ir,3)}`:'',q.sema!=null?`Sema=${fmtSigned(q.sema,3)} SD`:'',q.cd_hr!=null?`CD16yr HR=${round(q.cd_hr,2)}`:'',q.clock?`${q.clock} Clock`:''].filter(Boolean).join(' \u00b7 ');
  const sepDist=q.d_sep===0?L('in-gene','\u57fa\u56e0\u5185'):`${Math.round(q.d_sep/1000)} kb`;
  const pcDist=q.d_pc>=1e6?`${(q.d_pc/1e6).toFixed(2)} Mb`:`${Math.round(q.d_pc/1000)} kb`;
  return `<li><code>${esc(q.rsID)}</code> (${esc(sepDist)} \u00b7 PC <i>${esc(q.pc_gene)}</i> ${esc(pcDist)}) \u2192 <b>${esc(q.target)}</b> (${esc(q.type)}, \u03b2=${fmtSigned(q.beta,3)} SD, \u2212log\u2081\u2080<i>P</i>=${round(q.nlp,2)})${cx?' \u00b7 <small>'+esc(cx)+'</small>':''}</li>`;
 };
 const m14Block=(()=>{
  if(!m14Info)return '';
  const bits=[];
  if(m14Info.ms_proof)bits.push(`<p style="margin:4px 0;color:#065f46;font-weight:600;">${esc(m14Info.ms_proof)}</p>`);
  if(m14Info.tier1_pqtls&&m14Info.tier1_pqtls.length){
   const allQ=m14Info.tier1_pqtls, first5=allQ.slice(0,5), extra=allQ.slice(5);
   bits.push(`<p style="margin:4px 0;font-weight:700;">${L(`Tier-1 Isolated UKB-PPP 54k Genetic pQTL Bridges (${allQ.length}; \u226525 kb from nearest coding gene, 0 Eldjarn ST36 pleiotropy):`,`Tier-1 \u5b64\u7acb UKB-PPP 54k \u4eba\u7fa4 pQTL \u9057\u4f20\u5173\u8054\u6865\uff08\u5171 ${allQ.length} \u6761\uff1b\u8ddd\u6700\u8fd1\u7f16\u7801\u57fa\u56e0 \u226525 kb\uff0c0 \u8d85\u7ea7\u591a\u6548\u6027\uff09\uff1a`)}</p><ul class="mono-num" style="margin:4px 0 6px 18px;padding:0;font-size:0.84rem;line-height:1.55;">${first5.map(renderPqtlLi).join('')}</ul>`+
    (extra.length?`<details style="margin:4px 0 8px;"><summary>${L(`Show all ${allQ.length} Tier-1 pQTLs (+${extra.length} more)`,`\u5c55\u5f00\u5168\u90e8 ${allQ.length} \u6761 Tier-1 pQTL\uff08\u53e6\u542b ${extra.length} \u6761\uff09`)}</summary><ul class="mono-num" style="margin:6px 0 4px 18px;padding:0;font-size:0.84rem;line-height:1.55;">${extra.map(renderPqtlLi).join('')}</ul></details>`:''));
  }
  if(m14Info.platforms&&m14Info.platforms.length){
   const cx=[m14Info.ir_r!=null?`IR r=${fmtSigned(m14Info.ir_r,3)}`:'',m14Info.sema_eff!=null?`Sema STEP1=${fmtSigned(m14Info.sema_eff,3)} SD`:'',m14Info.sema_wtind!=null?`Sema Wt-Indep=${fmtSigned(m14Info.sema_wtind,3)} SD`:'',m14Info.cd_hr!=null?`CD16yr HR=${round(m14Info.cd_hr,2)}`:'',m14Info.cz67_n?`UKB67=${m14Info.cz67_n} ${L('diseases','\u79cd\u75be\u75c5')}`:'',m14Info.protage?'ProtAge204':'',m14Info.clock?`${m14Info.clock} Clock`:''].filter(Boolean).join(' \u00b7 ');
   bits.push(`<p style="margin:4px 0;"><b>${L('Detected plasma platforms','\u5b9e\u6d4b\u68c0\u51fa\u8840\u6d46\u86cb\u767d\u5e73\u53f0')}:</b> ${esc(m14Info.platforms.join(', '))}${m14Info.n_domains?` \u00b7 <b>${m14Info.n_domains}/6 ${L('population domains','\u4eba\u7fa4\u8868\u578b\u57df')}</b>`:''}</p>`+(cx?`<p class="mono-num" style="margin:4px 0;font-size:0.84rem;color:#046c4e;">${esc(cx)}</p>`:''));
  }
  if(!bits.length)return '';
  return `<div class="dossier-callout"><h3>${L('Population Plasma Proteome & UKB-PPP 54k pQTLs (Module 14 \u00b7 v2.2.0)','\u4eba\u7fa4\u8840\u6d46\u86cb\u767d\u7ec4\u4e0e UKB-PPP 54k pQTL \u8bc1\u636e\uff08\u6a21\u5757 14 \u00b7 v2.2.0\uff09')}</h3>${bits.join('')}</div>`;
 })();

 const m15Info=getM15Info(p);
 const m15Block=(()=>{
  if(!m15Info)return '';
  const bivHtml=(m15Info.bivprom2&&m15Info.bivprom2.length)?`<p style="margin:6px 0 0;color:var(--violet,#6b21a8);font-weight:700;">${L('EvoRegen PRC2 BivProm2 Regeneration Lock','EvoRegen PRC2 BivProm2 \u518d\u751f\u9501\u5b9a\u5c42\u7ea7')}: ${esc(m15Info.bivprom2.join(' \u00b7 '))}</p>`:'';
  const stMap=s=>({'Fetal_Locked_Postnatal_Closed':L('Fetal-Open / Postnatal Closed','\u80ce\u671f\u5f00\u653e\u00b7\u51fa\u751f\u540e\u95ed\u9501'),'Adult_Gained_Postnatal_Open':L('Adult-Gained / Postnatal Open','\u6210\u4eba\u5f00\u542f\u00b7\u51fa\u751f\u540e\u5f00\u653e'),'Constitutive_Open':L('Constitutive Open','\u6301\u7eed\u5f00\u653e'),'Constitutive_Closed':L('Constitutive Closed','\u6301\u7eed\u5173\u95ed')}[s]||s);
  return `<div class="dossier-callout callout-evoregen"><h3>${L('Human ENCODE Chromatin & EvoRegen PRC2 Lock (Module 15 \u00b7 v2.3.0)','\u4eba\u7c7b ENCODE \u67d3\u8272\u8d28\u4e0e EvoRegen PRC2 \u518d\u751f\u9501\uff08\u6a21\u5757 15 \u00b7 v2.3.0\uff09')}</h3><p style="margin:6px 0 0;font-size:0.86rem;"><b>${L('Human Heart DNase (\u00b12.5 kb)','\u4eba\u7c7b\u5fc3\u810f DNase (\u00b12.5 kb)')}:</b> ${esc(stMap(m15Info.heart_state))} &nbsp;\u00b7&nbsp; <b>${L('Human Liver DNase','\u4eba\u7c7b\u809d\u810f DNase')}:</b> ${esc(stMap(m15Info.liver_state))}</p>${bivHtml}</div>`;
 })();

 const metric=(k,v)=>`<div><small>${k}</small><b class="mono-num">${v}</b></div>`;
 const axes=['A','B'].map(d=>`<div><b>${d==='A'?L('Cardio \u2192 GI/Liver','\u5fc3\u8840\u7ba1 \u2192 \u80c3\u80a0\u809d'):L('GI/Liver \u2192 Cardio','\u80c3\u80a0\u809d \u2192 \u5fc3\u8840\u7ba1')}</b> ${p['is_gold'+d]?'<span class="gold">Gold</span>':''}<p>${axis(p,d)}</p>${p['dir'+d+'_fdr']!=null&&p['dir'+d+'_fdr']<.05?`<small>${esc(String(p['dir'+d+'_prog']||'').replaceAll('_',' '))} \u00b7 <i>n</i> = ${fmt(p['dir'+d+'_n'])}</small>`:''}</div>`).join('');
 const evoDesc=(p.evo_tier.split(':')[1]||'').trim();
 const visNicheClean=(p.vis_niche&&String(p.vis_niche).trim())?`<p>${L('Spatial niche','\u7a7a\u95f4\u533a\u57df')} \u00b7 ${esc(p.vis_niche)}${maskVisR(p.vis_r)!=='\u2014'?` (r ${maskVisR(p.vis_r)})`:''}</p>`:'';
 const clinMax=clin.length?Math.max(0.5,...clin.map(([,v])=>Math.abs(Number(v)))):1;
 const clinScaleLbl=clinMax.toFixed(1);
 const fmtRibo=v=>v==null?'\u2014':(Number(v)>=1000?Number(v).toLocaleString('en-US',{maximumFractionDigits:1}):round(v,2));
 const ensemblUrl=`https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=${encodeURIComponent(p.ensg)}`;
 const gtexUrl=`https://gtexportal.org/home/gene/${encodeURIComponent(p.ensg)}`;
 const uniprotUrl=`https://www.uniprot.org/uniprotkb?query=${encodeURIComponent(p.symbol)}+AND+organism_id:9606`;

 const dossierBar=`<div class="lb-title cxg-dossier-bar"><b><i>${esc(p.symbol)}</i></b>${gold(p)?`<span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<span class="cxg-dossier-sub mono-num">${esc(p.orf_id)} \u00b7 ${p.mature_len} aa</span><button type="button" id="barCopySeq" class="lb-btn">${icon('copy',13)} ${L('Copy AA','\u590d\u5236\u5e8f\u5217')}</button></div>`;
 showDialog(`<div class="dossier"><div class="over">${esc(p.host_track)} \u00b7 ${esc(p.evo_tier.split(':')[0])}${p.is_ms_peptidein?' \u00b7 MS+':''}${isPro?' \u00b7 '+L('Prohormone-Cleaved','\u524d\u6fc0\u7d20\u5207\u5272'):''}</div>
 <h2 id="detailTitle"><i>${esc(p.symbol)}</i></h2>
 <p class="sub">${esc(p.ensg)} \u00b7 ${esc(p.orf_id)} \u00b7 ${esc(String(p.host_biotype||'').replaceAll('_',' '))}<br>${esc(p.chrom)}:${fmt(p.start)}\u2013${fmt(p.end)} (${esc(p.strand)})${evoDesc?' \u00b7 '+esc(evoDesc):''}</p>
 <div class="ext-links">
  <a class="outline btn-sm" href="${ensemblUrl}" target="_blank" rel="noopener">Ensembl \u2197</a>
  <a class="outline btn-sm" href="${uniprotUrl}" target="_blank" rel="noopener">UniProt \u2197</a>
  <a class="outline btn-sm" href="${gtexUrl}" target="_blank" rel="noopener">GTEx \u2197</a>
  <button type="button" id="copyPermalink" class="outline btn-sm">${icon('link',14)} ${L('Copy permalink','\u590d\u5236\u6c38\u4e45\u94fe\u63a5')}</button>
 </div>
 <div class="facts">${metric(L('Precursor','\u524d\u4f53'),p.aa_len+' aa')}${metric(L('Mature','\u6210\u719f\u80bd'),p.mature_len+' aa')}${metric(L('SEP score (0\u2013100)','SEP \u8bc4\u5206 (0\u2013100)'),round(p.sep_score,1))}${metric(L('Specificity \u03c4 [0\u20131]','\u7ec4\u7ec7\u7279\u5f02\u6027 \u03c4 [0\u20131]'),round(p.tau54,2))}${metric(L('Priority (0\u2013100)','\u4f18\u5148\u7ea7 (0\u2013100)'),round(p.max_score,1))}</div>
 <div class="row"><p><span class="sp">${esc(segLabel)} 1\u2013${p.cleavage_site}</span> \u2702 <span class="mat">${L('Mature peptide','\u6210\u719f\u80bd')} (${p.mature_len} aa)</span></p><button type="button" id="copySeq" class="outline">${icon('copy',16)}${L('Copy mature sequence','\u590d\u5236\u6210\u719f\u80bd')}</button></div>
 <div class="sequence"><span class="sp">${esc(p.aa_seq.slice(0,p.cleavage_site))}</span><span aria-hidden="true" style="color:var(--ink);font-weight:700;padding:0 3px;">\u2702</span><span class="mat">${esc(p.mature_seq)}</span></div>
 <div class="duo axes">${axes}</div>${p.dirA_fdr===0||p.dirB_fdr===0?`<p class="note">${L('BH-FDR values reported as 0 after 4-decimal rounding in source tables are displayed as < 1\u00d710\u207b\u2074.','\u539f\u8868\u4e2d\u4fdd\u7559 4 \u4f4d\u5c0f\u6570\u820d\u5165\u4e3a 0 \u7684 BH-FDR \u663e\u793a\u4e3a < 1\u00d710\u207b\u2074\u3002')}</p>`:''}
 <div class="duo"><div><div class="expr-controls"><h3 style="margin:0;">${L('Tissue expression','\u7ec4\u7ec7\u8868\u8fbe')}</h3><button type="button" id="tpmScaleBtn" class="outline btn-sm" aria-pressed="${tpmLogScale}">${tpmLogScale?'log\u2082(TPM+1) \u2192 Linear':'Linear \u2192 log\u2082(TPM+1)'}</button></div><p class="note" id="tpmScaleNote">GTEx v8 \u00b7 ${tpmLogScale?L('log\u2082(Median TPM + 1)','log\u2082(\u4e2d\u4f4d TPM + 1)'):L('Median TPM','\u4e2d\u4f4d TPM')}</p><div id="dossierExpr">${expression(p,tpmLogScale)}</div></div>
 <div><h3>${L('Hydropathy','\u758f\u6c34\u6027')}</h3><p class="note">Kyte\u2013Doolittle \u00b7 ${L('5-residue window','5 \u4e2a\u6b8b\u57fa\u6ed1\u52a8\u7a97\u53e3')}${isPro?' \u00b7 '+L('Prohormone cleavage track','\u524d\u6fc0\u7d20\u5207\u5272\u901a\u9053'):''}</p>
 <canvas id="kdCanvas" width="480" height="176" role="img" aria-label="${esc(L(`Kyte-Doolittle hydropathy profile for ${p.symbol}, ${p.aa_len} residues, cleavage at residue ${p.cleavage_site}, mature length ${p.mature_len} aa`,`${p.symbol} Kyte-Doolittle \u758f\u6c34\u6027\u66f2\u7ebf\uff0c\u5168\u957f ${p.aa_len} \u6b8b\u57fa\uff0c\u5207\u5272\u4f4d\u70b9 ${p.cleavage_site}\uff0c\u6210\u719f\u80bd ${p.mature_len} aa`))}"></canvas>
 <p class="sub mono-num">Ribo-seq (CPM) \u00b7 ${L('Heart','\u5fc3\u810f')} ${fmtRibo(p.heart_ribo)} \u00b7 ${L('Cardiac fibroblast','\u5fc3\u810f\u6210\u7ea4\u7ef4\u7ec6\u80de')} ${fmtRibo(p.cf_ribo)} \u00b7 ${L('Liver','\u809d\u810f')} ${fmtRibo(p.liver_ribo)}</p>
 <p>${L('Cardiac cell type','\u5fc3\u810f\u7ec6\u80de\u7c7b\u578b')} \u00b7 ${p.sc_ct?`${esc(p.sc_ct)} (${round(p.sc_pct,1)}%)`:'\u2014'}</p>
 ${visNicheClean}
 <p>${L('Mouse ortholog','\u5c0f\u9f20\u76f4\u7cfb\u540c\u6e90\u57fa\u56e0')} \u00b7 ${p.mouse_ortholog?`<i>${esc(p.mouse_ortholog)}</i>`:'\u2014'}</p>
 <p class="note" style="margin-top:4px;">${L('Post-MI 10x Visium spatial polarization summary is audited at cohort level in Module 12 (#convergence).','\u5fc3\u6897 10x Visium \u7a7a\u95f4\u53cc\u6781\u5316\u6c47\u603b\u89c1\u6a21\u5757 12\uff08#convergence\uff09\u3002')}</p></div></div>
 <h3>${L('Clinical cohorts','\u4e34\u5e8a\u961f\u5217')}</h3>
 <p class="note" style="margin:0 0 6px;">${L('Disease vs. control effect size (log\u2082 fold change)','\u75be\u75c5\u7ec4\u5bf9\u6bd4\u5bf9\u7167\u7ec4\u6548\u5e94\u91cf\uff08log\u2082FC\uff09')} \u00b7 <span style="color:var(--cardio,#b53812);font-weight:600;">+ ${L('Up','\u4e0a\u8c03')}</span> / <span style="color:var(--gi,#046c4e);font-weight:600;">\u2212 ${L('Down','\u4e0b\u8c03')}</span></p>
 ${clin.length?`<div class="clinical-axis"><span>${L('Cohort','\u961f\u5217')}</span><div class="clinical-axis-ticks"><span>\u2212${clinScaleLbl}</span><span>0.0</span><span>+${clinScaleLbl}</span></div><span style="text-align:right;">log\u2082FC</span></div>`+clin.map(([key,rawVal])=>{
  const n=Number(rawVal), absW=Math.min(49,Math.abs(n)*48/clinMax);
  const wPx=Math.abs(cleanZero(n,3))>0?Math.max(absW,1.2):0;
  const barStyle=n<0?`width:${wPx.toFixed(2)}%;right:50%;background:var(--gi,#046c4e);border-radius:99px 0 0 99px;`:`width:${wPx.toFixed(2)}%;left:50%;background:var(--cardio,#b53812);border-radius:0 99px 99px 0;`;
  return `<div class="clinical"><small>${esc(key.replaceAll('_',' '))}</small><div><span style="${barStyle}"></span></div><code class="num nowrap">${fmtSigned(n,3)}</code></div>`;
 }).join(''):`<p>${L('No cohort values in this record.','\u6b64\u8bb0\u5f55\u6ca1\u6709\u961f\u5217\u6570\u636e\u3002')}</p>`}
 ${m14Block}${m15Block}
 ${p.construct?`<button type="button" class="outline" id="validation" style="margin-top:16px;">${L('View validation constructs','\u67e5\u770b\u5b9e\u9a8c\u9a8c\u8bc1\u6784\u5efa\u4f53')}</button>`:''}</div>`,false,dossierBar);

 if(typeof drawHydropathyCanvas==='function')drawHydropathyCanvas('kdCanvas',p.aa_seq,p.cleavage_site,{isProhormone:isPro,kd8:p.kd8});
 if($('#barCopySeq'))$('#barCopySeq').onclick=()=>copyText(p.mature_seq,$('#barCopySeq'),L(`Copied ${p.symbol} mature peptide (${p.mature_len} aa)`,`\u5df2\u590d\u5236 ${p.symbol} \u6210\u719f\u80bd\uff08${p.mature_len} aa\uff09`));
 if($('#copySeq'))$('#copySeq').onclick=()=>copyText(p.mature_seq,$('#copySeq'),L(`Copied ${p.symbol} mature peptide (${p.mature_len} aa)`,`\u5df2\u590d\u5236 ${p.symbol} \u6210\u719f\u80bd\uff08${p.mature_len} aa\uff09`));
 if($('#copyPermalink'))$('#copyPermalink').onclick=()=>{
  const base=(typeof location!=='undefined'&&location.origin&&location.origin!=='null')?`${location.origin}${location.pathname}`:original;
  const link=`${base}#peptide=${p.ensg}`;
  copyText(link,$('#copyPermalink'),L(`Copied permalink for ${p.symbol} (${p.ensg})`,`\u5df2\u590d\u5236 ${p.symbol} (${p.ensg}) \u6c38\u4e45\u94fe\u63a5`));
 };
 if($('#tpmScaleBtn'))$('#tpmScaleBtn').onclick=()=>{
  tpmLogScale=!tpmLogScale;
  $('#tpmScaleBtn').setAttribute?.('aria-pressed',String(tpmLogScale));
  $('#tpmScaleBtn').textContent=tpmLogScale?'log\u2082(TPM+1) \u2192 Linear':'Linear \u2192 log\u2082(TPM+1)';
  if($('#tpmScaleNote'))$('#tpmScaleNote').textContent=`GTEx v8 \u00b7 ${tpmLogScale?L('log\u2082(Median TPM + 1)','log\u2082(\u4e2d\u4f4d TPM + 1)'):L('Median TPM','\u4e2d\u4f4d TPM')}`;
  if($('#dossierExpr'))$('#dossierExpr').innerHTML=expression(p,tpmLogScale);
 };
 if($('#validation'))$('#validation').onclick=()=>{
  $('#detail').close?.();
  if($('#wetlabSelect'))$('#wetlabSelect').value=p.orf_uid;
  if(route==='wetlab'){renderWetlabStudio();window.scrollTo?.(0,0);}
  else location.hash=`wetlab?orf=${encodeURIComponent(p.orf_uid)}`;
 };
}

const bundles=[
 'evocardiogi_atlas_v1',
 'mod5_kinome_v1_1',
 'mod6_convergence_rppa_v1_2',
 'mod7_causal_firewalls_v1_5',
 'mod8_epistasis_prm_v1_6',
 'mod9_stoich_skyline_v1_7',
 'mod10_network_sop_v1_8',
 'mod11_firewall_eat_qpcr_v1_9',
 'mod12_spatial_hippo_96well_v2_0',
 'mod13_chamber_pancreas_translation_invivo_v2_1',
 'mod14_ukbppp_plasma_pqtl_v2_2',
 'mod15_evoregen_chromatin_v2_3'
];
const bundleMeta={
 evocardiogi_atlas_v1:['2.81 MiB','Core 14-organ atlas (1,258 hosts, 36 pairs, 350 loops, 61 constructs)','\u6838\u5fc3 14 \u5668\u5b98\u56fe\u8c31\uff081,258 \u5bbf\u4e3b\u300136 \u7ec4\u5408\u3001350 \u53cd\u9988\u73af\u300161 \u6784\u5efa\u4f53\uff09'],
 mod5_kinome_v1_1:['91 KiB','Module 5 \u00b7 Clinical ROC & 15,991 AlphaFold Kinome triads','\u6a21\u5757 5 \u00b7 \u4e34\u5e8a ROC \u4e0e 15,991 \u6fc0\u9176\u7ec4\u4e09\u5143\u7ec4'],
 mod6_convergence_rppa_v1_2:['107 KiB','Module 6 \u00b7 Evolutionary convergence, XGBoost & TCGA RPPA/Cox','\u6a21\u5757 6 \u00b7 \u6f14\u5316\u8d8b\u540c\u3001XGBoost \u4e0e TCGA RPPA/Cox'],
 mod7_causal_firewalls_v1_5:['29 KiB','Module 7 \u00b7 6-covariate purity firewall & ABI DeLong gain','\u6a21\u5757 7 \u00b7 \u516d\u534f\u53d8\u91cf\u7eaf\u5ea6\u9632\u706b\u5899\u4e0e ABI \u589e\u91cf\u8bca\u65ad'],
 mod8_epistasis_prm_v1_6:['33 KiB','Module 8 \u00b7 Primate ontogeny, 7,303 RPPA epistasis & Orbitrap PRM','\u6a21\u5757 8 \u00b7 \u7075\u957f\u7c7b\u53d1\u80b2\u8c31\u3001RPPA \u4e0a\u4f4d\u6027\u4e0e Orbitrap PRM'],
 mod9_stoich_skyline_v1_7:['99 KiB','Module 9 \u00b7 sORF birth/CRISPR, stoichiometry & 80-row Skyline PRM','\u6a21\u5757 9 \u00b7 sORF \u8d77\u6e90/CRISPR\u3001\u5316\u5b66\u8ba1\u91cf\u4e0e Skyline PRM'],
 mod10_network_sop_v1_8:['45 KiB','Module 10 \u00b7 10,259-loop rewiring, Eisenberg phase & 24-step SOP','\u6a21\u5757 10 \u00b7 \u53cd\u9988\u73af\u91cd\u7f16\u7a0b\u3001\u6210\u836f\u6027\u4e0e 24 \u6b65 SOP'],
 mod11_firewall_eat_qpcr_v1_9:['24 KiB','Module 11 \u00b7 Whole-blood firewall, EAT niche & 16-pair RT-qPCR','\u6a21\u5757 11 \u00b7 \u5168\u8840\u9632\u706b\u5899\u3001EAT \u751f\u6001\u4f4d\u4e0e 16 \u5bf9 RT-qPCR'],
 mod12_spatial_hippo_96well_v2_0:['43 KiB','Module 12 \u00b7 Post-MI Visium bipolarity, Hippo/NF-\u03baB & 96-well map','\u6a21\u5757 12 \u00b7 \u5fc3\u6897 Visium \u53cc\u6781\u5316\u3001Hippo/NF-\u03baB \u4e0e 96 \u5b54\u677f\u56fe'],
 mod13_chamber_pancreas_translation_invivo_v2_1:['4.2 KiB','Module 13 \u00b7 Chamber/pancreas translation & in vivo summary JSON','\u6a21\u5757 13 \u00b7 \u5fc3\u8154/\u80f0\u817a\u7ffb\u8bd1\u4e0e\u4f53\u5185\u6458\u8981 JSON'],
 mod14_ukbppp_plasma_pqtl_v2_2:['435 KiB','Module 14 \u00b7 13-cohort plasma proteome & 56 Tier-1 UKB-PPP pQTLs','\u6a21\u5757 14 \u00b7 13 \u961f\u5217\u8840\u6d46\u86cb\u767d\u7ec4\u4e0e 56 \u6761 Tier-1 pQTL'],
 mod15_evoregen_chromatin_v2_3:['247 KiB','Module 15 \u00b7 46 ENCODE Fetal/Adult DNase tracks & 29 Three-Way bridges','\u6a21\u5757 15 \u00b7 46 \u5957 ENCODE \u67d3\u8272\u8d28\u8f68\u9053\u4e0e 29 \u6761\u4e09\u7ef4\u6865\u6881']
};
const sqliteTables=[
 ['host','1,258','Unique host genes (Track-A: 265, Track-B: 993)','\u552f\u4e00\u5bbf\u4e3b\u57fa\u56e0\uff08Track-A: 265, Track-B: 993\uff09'],
 ['peptide','1,258','Representative soluble secreted sORF per host','\u6bcf\u4e2a\u5bbf\u4e3b\u7684\u4ee3\u8868\u6027\u53ef\u6eb6\u5206\u6ccc sORF'],
 ['tissue','14','GTEx v8 tissues (4 CV + 9 GI/Liver + Whole Blood)','GTEx v8 \u7ec4\u7ec7\uff084 \u5fc3\u8840\u7ba1 + 9 \u80c3\u80a0\u809d + \u5168\u8840\uff09'],
 ['expression','17,612','1,258 hosts \u00d7 14-tissue median GTEx v8 TPM','1,258 \u5bbf\u4e3b \u00d7 14 \u7ec4\u7ec7\u4e2d\u4f4d GTEx v8 TPM'],
 ['organ_pair','36','4 \u00d7 9 solid-organ Track-A significant axis counts','4 \u00d7 9 \u5b9e\u4f53\u5668\u5b98 Track-A \u663e\u8457\u5173\u8054\u8ba1\u6570'],
 ['top_axis','2,516','1,258 hosts \u00d7 2 directions (#1 top association)','1,258 \u5bbf\u4e3b \u00d7 2 \u65b9\u5411\uff08#1 \u6700\u5f3a\u5173\u8054\uff09'],
 ['clinical','11,322','1,258 hosts \u00d7 9 clinical biopsy cohort log\u2082FCs','1,258 \u5bbf\u4e3b \u00d7 9 \u4e34\u5e8a\u961f\u5217 log\u2082FC'],
 ['cell_profile','7,284','1,214 hosts \u00d7 6 cardiac single-cell lineages','1,214 \u5bbf\u4e3b \u00d7 6 \u5fc3\u810f\u5355\u7ec6\u80de\u8c31\u7cfb'],
 ['feedback','350','Public same-donor coupled feedback loops (180 Gold)','\u516c\u5f00\u540c\u4f9b\u4f53\u53cd\u9988\u73af\uff08180 \u4e3a Gold\uff09'],
 ['validation','61','5+1 uncoupling CDS constructs & PRM peptides','5+1 \u89e3\u8026\u6784\u5efa\u4f53\u4e0e PRM \u9776\u80bd'],
 ['plasma_platform_audit','7','Module 14 cross-platform detection audit','\u6a21\u5757 14 \u8de8\u5e73\u53f0\u68c0\u51fa\u5ba1\u8ba1'],
 ['plasma_convergent_protein','50','Module 14 multi-cohort convergent plasma hubs','\u6a21\u5757 14 \u591a\u961f\u5217\u6c47\u805a\u8840\u6d46\u86cb\u767d\u67a2\u7ebd'],
 ['ukbppp_tier1_pqtl','56','Module 14 Tier-1 isolated UKB-PPP 54k pQTLs','\u6a21\u5757 14 Tier-1 \u5b64\u7acb UKB-PPP 54k pQTL'],
 ['evoregen_encode_chromatin_summary','18','Module 15 6-organ Fetal vs. Adult DNase dynamics','\u6a21\u5757 15 \u516d\u5668\u5b98\u80ce/\u6210\u4eba DNase \u52a8\u6001'],
 ['evoregen_threeway_bridge','29','Module 15 Three-Way BivProm2 \u00d7 SEP \u00d7 Plasma bridges','\u6a21\u5757 15 \u4e09\u7ef4\u518d\u751f\u9501\u00d7\u5fae\u80bd\u00d7\u8840\u6d46\u6865\u6881'],
 ['metadata','29','Release metadata & study summary metrics','\u7248\u672c\u5143\u6570\u636e\u4e0e\u7814\u7a76\u6c47\u603b\u6307\u6807'],
 ['provenance','3','SHA-256 checksums of source JSON bundles','\u6e90 JSON \u6570\u636e\u5305 SHA-256 \u6821\u9a8c\u548c'],
 ['gold_candidates (view)','111','Directional Gold leads across 110 unique hosts','110 \u4e2a\u552f\u4e00\u5bbf\u4e3b\u7684 111 \u6761\u65b9\u5411\u6027 Gold \u9886\u5148\u8f74'],
 ['feedback_details (view)','350','Joined Cardio-SEP \u21c4 GI-SEP feedback view','\u5173\u8054\u5fc3\u8840\u7ba1\u21c4\u80c3\u80a0\u809d\u53cd\u9988\u73af\u89c6\u56fe']
];

const CITATIONS={
 bibtex:`@dataset{yu2026_evocardiogi_pepatlas,\n  author       = {Yu, Zhangyi},\n  title        = {{EvoCardioGI-PepAtlas v2.3.0: Human and Primate Heart-Gut-Liver Secreted Micropeptide, Kinome, UKB-PPP 54k pQTL, and ENCODE Chromatin Lock Atlas}},\n  year         = 2026,\n  publisher    = {Zenodo},\n  version      = {v2.3.0},\n  doi          = {${versionDOI}},\n  url          = {https://doi.org/${versionDOI}}\n}`,
 apa:`Yu, Z. (2026). EvoCardioGI-PepAtlas (Version 2.3.0) [Data set]. Zenodo. https://doi.org/${versionDOI} (Concept DOI: https://doi.org/${conceptDOI}; Web portal: ${original})`,
 ris:`TY  - DATA\nAU  - Yu, Zhangyi\nTI  - EvoCardioGI-PepAtlas v2.3.0: Human and Primate Heart-Gut-Liver Secreted Micropeptide, Kinome, UKB-PPP 54k pQTL, and ENCODE Chromatin Lock Atlas\nPY  - 2026\nPB  - Zenodo\nDO  - ${versionDOI}\nUR  - ${original}\nER  -`
};
const API_SNIPPETS={
 python:`import json, sqlite3, urllib.request\n\n# 1. Fetch Module 14 Tier-1 pQTLs directly via HTTPS JSON (CORS-open, zero auth)\nurl = "${original}data/mod14_ukbppp_plasma_pqtl_v2_2.json"\nwith urllib.request.urlopen(url) as resp:\n    mod14 = json.load(resp)\nprint("Tier-1 isolated pQTLs:", len(mod14["pillar3_pqtl_firewall"]["tier1_isolated_pqtls"]))\n\n# 2. Query the normalized 17-table SQLite database locally\ncon = sqlite3.connect("pepatlas.sqlite")\nrows = con.execute("""\n  SELECT symbol, ensg, direction, src, tgt, partial_r, bh_fdr\n  FROM gold_candidates ORDER BY ABS(partial_r) DESC LIMIT 5\n""").fetchall()\nprint(rows)`,
 r:`library(jsonlite)\nlibrary(DBI)\nlibrary(RSQLite)\n\n# 1. Load Module 15 Three-Way Chromatin-Plasma Bridges directly from GitHub Pages\nmod15 <- fromJSON("${original}data/mod15_evoregen_chromatin_v2_3.json")\nhead(mod15$pillar4_threeway_bivprom2_plasma_bridges[, c("symbol", "bivprom2_tiers", "sema_step1_eff")])\n\n# 2. Query local pepatlas.sqlite (17 tables, 2 views)\ncon <- dbConnect(SQLite(), "pepatlas.sqlite")\ndbGetQuery(con, "SELECT * FROM ukbppp_tier1_pqtl ORDER BY neg_log10_p DESC LIMIT 10")\ndbDisconnect(con)`,
 sqlite:`# Download and inspect the 17-table, 2-view SQLite database\ncurl -fsSLO ${original}pepatlas.sqlite\nsqlite3 pepatlas.sqlite ".tables"\nsqlite3 -header -column pepatlas.sqlite \\\n  "SELECT symbol, ensg, direction, mature_len, partial_r, bh_fdr FROM gold_candidates ORDER BY ABS(partial_r) DESC LIMIT 10;"`,
 curl:`# Fetch core atlas, Module 5 Kinome, or Module 14/15 JSON bundles (zero auth, ACAO: *)\ncurl -fsSL ${original}data/evocardiogi_atlas_v1.json | jq '.peptides | length'\ncurl -fsSL ${original}data/mod5_kinome_v1_1.json | jq 'keys'\ncurl -fsSL ${original}data/mod14_ukbppp_plasma_pqtl_v2_2.json | jq '.pillar3_pqtl_firewall.tier1_isolated_pqtls | length'`
};

function assetPath(name){return window.embeddedURL?window.embeddedURL(name):resources+name;}
function files(){
 $('#page').innerHTML=pageTitle(L('Open-access downloads, quick-start tutorial, statistical glossary, release history, citation export, programmatic API recipes, and 20 publication-grade figures.','\u5f00\u653e\u83b7\u53d6\u6570\u636e\u4e0b\u8f7d\u3001\u5feb\u901f\u4e0a\u624b\u6559\u7a0b\u3001\u672f\u8bed\u8868\u3001\u7248\u672c\u6f14\u8fdb\u3001\u4e00\u952e\u5f15\u7528\u5bfc\u51fa\u3001\u7a0b\u5e8f\u5316\u8bbf\u95ee\u793a\u4f8b\u53ca 20 \u5e45\u51fa\u7248\u7ea7\u7814\u7a76\u56fe\u8868\u3002'))+
 `<div class="downloads">
  <div>
   <h3>${L('Atlas data & open downloads','\u56fe\u8c31\u6570\u636e\u4e0e\u5f00\u653e\u4e0b\u8f7d')}</h3>
   <p class="sub">${L('1,258 hosts \u00b7 36 tissue pairs \u00b7 56 Tier-1 pQTLs \u00b7 46 human ENCODE chromatin tracks \u00b7 17-table SQLite (6.0 MiB)','1,258 \u4e2a\u5bbf\u4e3b \u00b7 36 \u4e2a\u7ec4\u7ec7\u7ec4\u5408 \u00b7 56 \u6761 Tier-1 pQTL \u00b7 46 \u5957\u4eba\u7c7b ENCODE \u67d3\u8272\u8d28\u8f68\u9053 \u00b7 17 \u8868 SQLite\uff086.0 MiB\uff09')}</p>
   <div class="actions">
    <a class="mainbtn" id="core" href="${assetPath('data/evocardiogi_atlas_v1.json')}" download="evocardiogi_atlas_v1.json">${icon('dl',15)} JSON (2.8 MiB)</a>
    <button type="button" class="outline" id="allCsv">${icon('dl',15)} CSV (1,258)</button>
    <a class="outline" href="${assetPath('pepatlas.sqlite')}" download="pepatlas.sqlite">${icon('dl',15)} SQLite (6.0 MiB)</a>
   </div>
   <details open><summary>${L(`All ${bundles.length} open JSON bundles (incl. Module 5 Kinome)`,`\u5168\u90e8 ${bundles.length} \u4e2a\u5f00\u653e JSON \u6570\u636e\u5305\uff08\u542b\u6a21\u5757 5 \u6fc0\u9176\u7ec4\uff09`)}</summary>
    ${bundles.map(x=>{
     const m=bundleMeta[x]||['',x,x];
     return `<a class="link" href="${assetPath('data/'+x+'.json')}" download="${x}.json">${x}.json <span style="color:var(--muted);font-family:var(--sans);font-size:0.78rem;">(${m[0]} \u2014 ${esc(L(m[1],m[2]))})</span></a>`;
    }).join('')}
   </details>
  </div>
  <div>
   <h3>${L('Citation & licensing','\u5f15\u7528\u4e0e\u8bb8\u53ef\u534f\u8bae')}</h3>
   <p class="sub">Yu, Z. (<a class="link" href="https://orcid.org/0009-0009-6697-2279" target="_blank" rel="noopener">ORCID</a>, 2026). EvoCardioGI-PepAtlas, v2.3.0. <a class="link" href="https://doi.org/${versionDOI}" target="_blank" rel="noopener">v2.3.0 DOI: ${versionDOI}</a> \u00b7 <a class="link" href="https://doi.org/${conceptDOI}" target="_blank" rel="noopener">${L('Concept DOI','\u6982\u5ff5 DOI')}: ${conceptDOI}</a></p>
   <p>${L('Curated data & figures','\u6570\u636e\u4e0e\u56fe\u8868')} \u00b7 <b>CC BY 4.0</b> &nbsp;|&nbsp; ${L('Portal & pipeline code','\u4ee3\u7801')} \u00b7 <b>MIT</b></p>
   <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;margin:10px 0 8px;">
    <div class="cite-tabs" role="tablist" aria-label="${L('Citation format','\u5f15\u7528\u683c\u5f0f')}" style="margin:0;">
     <button type="button" role="tab" data-cite="bibtex" aria-selected="true">BibTeX</button>
     <button type="button" role="tab" data-cite="apa" aria-selected="false">APA</button>
     <button type="button" role="tab" data-cite="ris" aria-selected="false">RIS</button>
    </div>
    <button type="button" id="copyCite" class="outline btn-sm">${icon('copy',14)} ${L('Copy','\u590d\u5236')}</button>
    <button type="button" id="dlBib" class="outline btn-sm">.bib</button>
    <button type="button" id="dlRis" class="outline btn-sm">.ris</button>
   </div>
   <pre id="citeBox" class="code-snippet" style="white-space:pre-wrap;margin-bottom:12px;">${esc(CITATIONS.bibtex)}</pre>
   <p class="note" style="margin:0 0 10px;">${L('Modular zero-backend atlas and normalized SQLite release (17 tables, 2 views, 23 indexes) integrating Module 14 UKB-PPP 54k pQTLs and Module 15 EvoRegen human ENCODE chromatin lock tables.','\u6a21\u5757\u5316\u96f6\u540e\u7aef\u4ea4\u4e92\u56fe\u8c31\u4e0e\u89c4\u8303\u5316 SQLite \u516c\u5f00\u6570\u636e\u5e93\uff0817 \u8868 2 \u89c6\u56fe 23 \u7d22\u5f15\uff09\uff0c\u96c6\u6210\u6a21\u5757 14 UKB-PPP 54k pQTL \u4e0e\u6a21\u5757 15 EvoRegen \u4eba\u7c7b ENCODE \u518d\u751f\u67d3\u8272\u8d28\u9501\u8868\u3002')}</p>
   <div style="display:flex;gap:12px;flex-wrap:wrap;font-size:0.86rem;">
    <a class="link" href="${assetPath('CITATION.cff')}" download="CITATION.cff">CITATION.cff</a>
    <a class="link" href="${assetPath('LICENSE')}" target="_blank" rel="noopener">${L('License','\u8bb8\u53ef\u534f\u8bae')}</a>
    <a class="link" href="${original}" target="_blank" rel="noopener">${L('Canonical portal','\u5b98\u65b9\u4e3b\u7ad9')}</a>
    <a class="link" href="${repoURL}/issues/new" target="_blank" rel="noopener">${L('Report issue / Bug','\u95ee\u9898\u53cd\u9988')}</a>
    <a class="link" href="mailto:${contactEmail}">${L('Contact','\u8054\u7cfb\u4f5c\u8005')}: ${contactEmail}</a>
   </div>
  </div>
 </div>

 <section class="nar-help-grid">
  <div>
   <h3>${L('Quick-Start Tutorial','\u5feb\u901f\u4e0a\u624b\u6559\u7a0b')}</h3>
   <ol>
    <li><b>${L('Query & deep-link','\u68c0\u7d22\u4e0e\u6c38\u4e45\u94fe\u63a5')}:</b> ${L('Press / anywhere to focus search. Filter by Gold, Track-A/B, evolutionary tier, or MS peptidein status, and copy shareable #peptide=ENSG... permalinks inside any dossier.','\u5728\u4efb\u610f\u9875\u9762\u6309 / \u5feb\u901f\u805a\u7126\u641c\u7d22\uff0c\u6309 Gold\u3001Track-A/B\u3001\u6f14\u5316\u5c42\u7ea7\u6216\u8d28\u8c31\u8bc1\u636e\u7b5b\u9009\uff0c\u5e76\u5728\u5fae\u80bd\u6863\u6848\u4e2d\u4e00\u952e\u590d\u5236 #peptide=ENSG... \u6c38\u4e45\u94fe\u63a5\u3002')}</li>
    <li><b>${L('Organ Atlas (#map)','\u5668\u5b98\u56fe\u8c31 (#map)')}:</b> ${L('Switch between All axes, Dir A (Cardio \u2192 GI/Liver), and Dir B (GI/Liver \u2192 Cardio). Click matrix tiles or SVG organ nodes to inspect top leads and export publication SVG figures.','\u5207\u6362\u5168\u90e8\u5173\u8054\u3001\u65b9\u5411 A\uff08\u5fc3\u2192\u80c3\u80a0\u809d\uff09\u4e0e\u65b9\u5411 B\uff08\u80c3\u80a0\u809d\u2192\u5fc3\uff09\uff0c\u70b9\u51fb\u77e9\u9635\u6216\u5668\u5b98\u8282\u70b9\u67e5\u770b\u9886\u5148\u5019\u9009\u5e76\u4e00\u952e\u5bfc\u51fa\u77e2\u91cf SVG\u3002')}</li>
    <li><b>${L('Plasma pQTLs & Chromatin Lock','\u8840\u6d46 pQTL \u4e0e\u67d3\u8272\u8d28\u9501')}:</b> ${L('Explore 56 isolated UKB-PPP 54k genetic pQTLs in #plasma (Module 14) and 46 human ENCODE Fetal/Adult DNase tracks + 29 Three-Way bridges in #evoregen (Module 15).','\u5728 #plasma\uff08\u6a21\u5757 14\uff09\u67e5\u770b 56 \u6761\u5b64\u7acb UKB-PPP 54k \u9057\u4f20 pQTL\uff0c\u5728 #evoregen\uff08\u6a21\u5757 15\uff09\u63a2\u7d22 46 \u5957 ENCODE \u80ce/\u6210\u4eba DNase \u8f68\u9053\u4e0e 29 \u6761\u4e09\u7ef4\u6865\u6881\u3002')}</li>
    <li><b>${L('Local Sequence Scanner & 5+1 Validation','\u672c\u5730\u5e8f\u5217\u626b\u63cf\u4e0e 5+1 \u9a8c\u8bc1')}:</b> ${L('Paste DNA/RNA/AA FASTA in #kinome for zero-upload 4-gate secretome triage, and export codon-matched 5+1 RNA/peptide uncoupling constructs in #wetlab.','\u5728 #kinome \u7c98\u8d34 DNA/RNA/AA FASTA \u8fdb\u884c\u96f6\u4e0a\u4f20\u56db\u91cd\u5916\u6ccc\u95e8\u63a7\u626b\u63cf\uff0c\u5728 #wetlab \u5bfc\u51fa 5+1 RNA/\u5fae\u80bd\u89e3\u8026\u6784\u5efa\u4f53\u3002')}</li>
   </ol>
  </div>
  <div>
   <h3>${L('Glossary of Key Terms','\u6838\u5fc3\u672f\u8bed\u8868')}</h3>
   <dl class="glossary-grid">
    <div><dt>SEP / Peptidein</dt><dd>${L('sORF-encoded micropeptide passing 4-gate soluble secretion triage (Mature TM = 0); peptideins denote MS-validated non-canonical microproteins (TransCODE, Nature 2026).','\u901a\u8fc7\u56db\u91cd\u53ef\u6eb6\u5916\u6ccc\u95e8\u63a7\uff08\u6210\u719f\u533a\u96f6\u8de8\u819c\uff09\u7684 sORF \u7f16\u7801\u5fae\u80bd\uff1bPeptidein \u6307\u7ecf\u8d28\u8c31\u786e\u8bc1\u7684\u975e\u7ecf\u5178\u5fae\u86cb\u767d\uff08TransCODE, Nature 2026\uff09\u3002')}</dd></div>
    <div><dt>Track-A vs. Track-B</dt><dd>${L('Track-A: 265 independent non-coding/lncRNA hosts (362 sORFs). Track-B: 993 protein-coding hosts harboring dual-coding sORFs (conservation control).','Track-A\uff1a265 \u4e2a\u72ec\u7acb\u975e\u7f16\u7801/lncRNA \u5bbf\u4e3b\uff08362 \u4e2a sORF\uff09\uff1bTrack-B\uff1a993 \u4e2a\u53cc\u7f16\u7801\u86cb\u767d\u7f16\u7801\u5bbf\u4e3b\uff08\u4fdd\u5b88\u5185\u53c2\uff09\u3002')}</dd></div>
    <div><dt>Gold A / Gold B &amp; Yanai \u03c4</dt><dd>${L('Organ-enriched Track-A endocrine SEPs with 54-tissue Yanai \u03c4 \u2265 0.35 (49 Dir A + 62 Dir B = 111 directional leads across 110 unique hosts).','54 \u7ec4\u7ec7 Yanai \u03c4 \u2265 0.35 \u7684\u5668\u5b98\u5bcc\u96c6 Track-A \u5185\u5206\u6ccc\u5fae\u80bd\uff0849 \u65b9\u5411 A + 62 \u65b9\u5411 B = 111 \u6761\u65b9\u5411\u9886\u5148\u8f74\uff0c\u5bf9\u5e94 110 \u4e2a\u552f\u4e00\u5bbf\u4e3b\uff09\u3002')}</dd></div>
    <div><dt>KD8 / KD19 &amp; SLiM</dt><dd>${L('Kyte\u2013Doolittle 8-aa SP h-core (\u22651.48) and 19-aa mature TM ceiling (<1.60); SLiMs are kinase docking/phospho motifs (FAM20C S-x-E/D, MAPK, CDK).','Kyte\u2013Doolittle 8 \u6b8b\u57fa\u4fe1\u53f7\u80bd\u758f\u6c34\u6838\uff08\u22651.48\uff09\u4e0e 19 \u6b8b\u57fa\u6210\u719f\u533a\u8de8\u819c\u9608\u503c\uff08<1.60\uff09\uff1bSLiM \u4e3a\u6fc0\u9176\u8bc6\u522b/\u78f7\u9178\u5316\u77ed\u7ebf\u6027\u57fa\u5e8f\u3002')}</dd></div>
    <div><dt>BivProm2 &amp; &lt; 1\u00d710\u207b\u2074</dt><dd>${L('PRC2 bivalent promoters closing postnatally in human heart vs. remaining open in liver; < 1\u00d710\u207b\u2074 denotes BH-FDR values rounded to zero at 4 decimal places in source tables.','\u5728\u4eba\u7c7b\u5fc3\u810f\u51fa\u751f\u540e\u95ed\u9501\u3001\u809d\u810f\u4fdd\u6301\u5f00\u653e\u7684 PRC2 \u53cc\u4ef7\u542f\u52a8\u5b50\uff1b< 1\u00d710\u207b\u2074 \u8868\u793a\u539f\u6c47\u603b\u8868\u4e2d\u56db\u4f4d\u5c0f\u6570\u820d\u5165\u4e3a 0 \u7684 BH-FDR\u3002')}</dd></div>
   </dl>
  </div>
 </section>

 <section class="nar-help-grid">
  <div>
   <h3>${L('Database Statistics & Count Reconciliation','\u6570\u636e\u5e93\u7edf\u8ba1\u4e0e\u53e3\u5f84\u5bf9\u8d26')}</h3>
   <div class="tablebox" tabindex="0" style="margin-top:10px;"><table><thead><tr><th>${L('Entity / Metric','\u6570\u636e\u5b9e\u4f53 / \u6307\u6807')}</th><th class="num">${L('Count','\u6570\u91cf')}</th><th>${L('Definition & Reconciliation','\u5b9a\u4e49\u4e0e\u53e3\u5f84\u8bf4\u660e')}</th></tr></thead><tbody>
    <tr><td>${L('Translated sORFs \u2192 Soluble SEPs','\u7ffb\u8bd1 sORF \u2192 \u53ef\u6eb6\u5206\u6ccc SEPs')}</td><td class="num">28,540 \u2192 1,554</td><td>${L('4-gate biophysical triage (Mature TM = 0)','\u56db\u91cd\u751f\u7269\u7269\u7406\u5916\u6ccc\u95e8\u63a7\uff08\u6210\u719f\u533a\u96f6\u8de8\u819c\uff09')}</td></tr>
    <tr><td>${L('Unique Representative Hosts','\u552f\u4e00\u4ee3\u8868\u6027\u5bbf\u4e3b\u8bb0\u5f55')}</td><td class="num">1,258</td><td>${L('265 Track-A hosts (362 sORFs) + 993 Track-B hosts','265 \u4e2a Track-A \u5bbf\u4e3b\uff08362 sORFs\uff09+ 993 \u4e2a Track-B \u5bbf\u4e3b')}</td></tr>
    <tr><td>${L('Gold Endocrine Leads','Gold \u5185\u5206\u6ccc\u9886\u5148\u5019\u9009')}</td><td class="num">111 / 110</td><td>${L('49 Dir A + 62 Dir B = 111 directional leads across 110 unique hosts (ENSG00000247934 in both)','49 \u65b9\u5411 A + 62 \u65b9\u5411 B = 111 \u6761\u65b9\u5411\u9886\u5148\u8f74\uff0c\u5bf9\u5e94 110 \u4e2a\u552f\u4e00\u5bbf\u4e3b\uff08ENSG00000247934 \u53cc\u5411\u5165\u9009\uff09')}</td></tr>
    <tr><td>${L('MS-Confirmed Peptideins','\u8d28\u8c31\u786e\u8bc1 Peptidein')}</td><td class="num">16 / 13</td><td>${L('16 MS-supported sORFs mapped to 13 unique host loci','16 \u4e2a\u8d28\u8c31\u652f\u6301 sORF \u6620\u5c04\u81f3 13 \u4e2a\u552f\u4e00\u5bbf\u4e3b\u4f4d\u70b9')}</td></tr>
    <tr><td>${L('Coupled Feedback Loops','\u540c\u4f9b\u4f53\u53cd\u9988\u73af')}</td><td class="num">10,259 / 350</td><td>${L('10,259 study-wide; 350 paired details in public release (180 Gold)','\u5168\u7814\u7a76 10,259 \u6761\uff1b\u516c\u5f00\u8868\u5305\u542b 350 \u6761\u660e\u7ec6\uff08180 Gold\uff09')}</td></tr>
    <tr><td>${L('UKB-PPP 54k pQTLs & Three-Way Bridges','UKB-PPP 54k pQTL \u4e0e\u4e09\u7ef4\u6865\u6881')}</td><td class="num">56 / 29</td><td>${L('56 Tier-1 isolated pQTLs (0/56 pleiotropy); 29 BivProm2 \u00d7 SEP \u00d7 Plasma bridges','56 \u6761 Tier-1 \u5b64\u7acb pQTL\uff080/56 \u591a\u6548\u6027\uff09\uff1b29 \u6761\u4e09\u7ef4\u6865\u6881')}</td></tr>
    <tr><td>${L('SQLite Schema & Figures','SQLite \u67b6\u6784\u4e0e\u7814\u7a76\u56fe\u8868')}</td><td class="num">17 + 2 / 20</td><td>${L('17 tables + 2 views (23 indexes) in pepatlas.sqlite; 20 450-DPI figures (17 Arial Type-42 PDF, 2 SVG)','pepatlas.sqlite \u542b 17 \u8868 + 2 \u89c6\u56fe\uff0823 \u7d22\u5f15\uff09\uff1b20 \u5e45 450-DPI \u56fe\u8868\uff0817 \u4efd Arial \u77e2\u91cf PDF, 2 SVG\uff09')}</td></tr>
   </tbody></table></div>
  </div>
  <div>
   <h3>${L('Release History (v1.0 \u2192 v2.3.0)','\u7248\u672c\u6f14\u8fdb\u5386\u53f2\uff08v1.0 \u2192 v2.3.0\uff09')}</h3>
   <ul>
    <li><b>v2.3.0 (2026)</b> \u2014 ${L('Module 15 human ENCODE Fetal/Adult DNase chromatin lock (46 tracks, 1,614 PRC2 BivProm2 promoters, 29 Three-Way bridges), NAR Database Issue UX/a11y/FAIR hub, Module 5 open JSON export & indexed SQLite.','\u65b0\u589e\u6a21\u5757 15 \u4eba\u7c7b ENCODE \u80ce/\u6210\u4eba\u67d3\u8272\u8d28\u9501\uff0846 \u8f68\u9053\u30011,614 PRC2 \u542f\u52a8\u5b50\u300129 \u4e09\u7ef4\u6865\u6881\uff09\u3001NAR \u6570\u636e\u5e93\u4e13\u520a\u7ea7\u4ea4\u4e92\u4e0e FAIR \u4e2d\u5fc3\u3001\u6a21\u5757 5 \u5f00\u653e JSON \u4e0e\u7d22\u5f15 SQLite\u3002')}</li>
    <li><b>v2.2.0</b> \u2014 ${L('Module 14 multi-cohort human plasma proteome audit (13 cohorts, 717.9 MB) & UKB-PPP 54k coding-firewall Tier-1 pQTL atlas (56 bridges).','\u65b0\u589e\u6a21\u5757 14 \u591a\u961f\u5217\u4eba\u7fa4\u8840\u6d46\u86cb\u767d\u7ec4\u5ba1\u8ba1\uff0813 \u961f\u5217\uff09\u4e0e UKB-PPP 54k Tier-1 pQTL \u56fe\u8c31\uff0856 \u6761\u6865\u6881\uff09\u3002')}</li>
    <li><b>v2.0\u2013v2.1</b> \u2014 ${L('Modules 11\u201313: whole-blood firewall, 1.56M cardiac EAT niche, 14,976-spot post-MI Visium spatial bipolarity, 32-item 96-well blueprint & normalized SQLite.','\u6a21\u5757 11\u201313\uff1a\u5168\u8840\u9632\u706b\u5899\u3001156 \u4e07\u5355\u7ec6\u80de EAT \u751f\u6001\u4f4d\u3001\u5fc3\u6897 Visium \u7a7a\u95f4\u53cc\u6781\u5316\u300196 \u5b54\u677f\u84dd\u56fe\u4e0e\u89c4\u8303\u5316 SQLite\u3002')}</li>
    <li><b>v1.5\u2013v1.8</b> \u2014 ${L('Modules 7\u201310: 6-covariate purity firewall, 7,303-sample RPPA epistasis, Skyline 80-transition PRM schedule & 24-step bench-to-clinic SOP.','\u6a21\u5757 7\u201310\uff1a\u516d\u534f\u53d8\u91cf\u7eaf\u5ea6\u9632\u706b\u5899\u30017,303 \u4f8b RPPA \u4e0a\u4f4d\u6027\u3001Skyline 80 \u8f6c\u6362 PRM \u4e0e 24 \u6b65 SOP\u3002')}</li>
    <li><b>v1.0\u2013v1.4</b> \u2014 ${L('Core 14-organ GTEx v8 bidirectional atlas (1,258 hosts), AlphaFold Kinome 15,991 triads, live 4-gate sequence scanner, RPPA & XGBoost transfer.','\u6838\u5fc3 14 \u5668\u5b98 GTEx v8 \u53cc\u5411\u56fe\u8c31\uff081,258 \u5bbf\u4e3b\uff09\u3001AlphaFold \u6fc0\u9176\u7ec4\u3001\u5b9e\u65f6\u56db\u91cd\u5e8f\u5217\u626b\u63cf\u5668\u4e0e RPPA/XGBoost \u8fc1\u79fb\u3002')}</li>
   </ul>
  </div>
 </section>

 <section style="background:#fff;border:1px solid var(--border);border-radius:var(--r-xl,18px);padding:24px 26px;margin:0 0 42px;box-shadow:var(--shadow-sm);">
  <div class="row" style="align-items:center;margin-bottom:10px;">
   <div><h2 style="margin:0;font-size:1.35rem;">${L('Programmatic API & 17-Table SQLite Recipes','\u7a0b\u5e8f\u5316\u63a5\u53e3\u4e0e 17 \u8868 SQLite \u8c03\u7528\u793a\u4f8b')}</h2>
   <p class="note" style="margin:4px 0 0;">${L('All 12 JSON bundles and pepatlas.sqlite are served over HTTPS with zero authentication and CORS Access-Control-Allow-Origin: *.','\u6240\u6709 12 \u4e2a JSON \u6570\u636e\u5305\u4e0e pepatlas.sqlite \u5747\u901a\u8fc7 HTTPS \u514d\u9274\u6743\u5f00\u653e\u8bbf\u95ee\uff0c\u5e76\u542f\u7528 CORS\uff08Access-Control-Allow-Origin: *\uff09\u3002')}</p></div>
   <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
    <div class="cite-tabs" role="tablist" aria-label="${L('API language','\u7f16\u7a0b\u8bed\u8a00')}" style="margin:0;">
     <button type="button" role="tab" data-api="python" aria-selected="true">Python</button>
     <button type="button" role="tab" data-api="r" aria-selected="false">R</button>
     <button type="button" role="tab" data-api="sqlite" aria-selected="false">SQLite CLI</button>
     <button type="button" role="tab" data-api="curl" aria-selected="false">curl</button>
    </div>
    <button type="button" id="copyApi" class="outline btn-sm">${icon('copy',14)} ${L('Copy snippet','\u590d\u5236\u4ee3\u7801')}</button>
   </div>
  </div>
  <pre id="apiBox" class="code-snippet" style="margin-bottom:14px;">${esc(API_SNIPPETS.python)}</pre>
  <details><summary>${L('Inspect pepatlas.sqlite schema (17 tables + 2 views)','\u67e5\u770b pepatlas.sqlite \u6570\u636e\u5b57\u5178\uff0817 \u8868 + 2 \u89c6\u56fe\uff09')}</summary>
   <div class="tablebox" tabindex="0" style="margin-top:10px;"><table><thead><tr><th>${L('Table / View','\u8868 / \u89c6\u56fe\u540d')}</th><th class="num">${L('Rows','\u884c\u6570')}</th><th>${L('Description','\u8bf4\u660e')}</th></tr></thead><tbody>
    ${sqliteTables.map(([name,cnt,enD,zhD])=>`<tr><td><code>${esc(name)}</code></td><td class="num">${cnt}</td><td>${esc(L(enD,zhD))}</td></tr>`).join('')}
   </tbody></table></div>
  </details>
 </section>

 <h2>${L('Research figures (20)','\u7814\u7a76\u56fe\u8868 (20)')}</h2><div class="gallery">${figs.map((f,i)=>{
  const fmts=figFormats(f), title=L(f.en_t,f.zh_t);
  return `<div><button type="button" data-pic="${i}"><img loading="lazy" src="${assetPath('figures/'+f.fn)}" alt="${esc(title)}"><span>${esc(title)}</span></button><div class="actions"><a href="${assetPath('figures/'+f.fn)}" target="_blank" rel="noopener" class="link" aria-label="${esc(title)} (PNG)">PNG</a>${fmts.pdf?`<a class="link" href="${assetPath('figures/'+f.fn.replace('.png','.pdf'))}" target="_blank" rel="noopener" aria-label="${esc(title)} (PDF)">PDF</a>`:''}${fmts.svg?`<a class="link" href="${assetPath('figures/'+f.fn.replace('.png','.svg'))}" target="_blank" rel="noopener" aria-label="${esc(title)} (SVG)">SVG</a>`:''}</div></div>`;
 }).join('')}</div>`;

 let activeCite='bibtex', activeApi='python';
 $$('[data-cite]').forEach(b=>b.onclick=()=>{
  activeCite=b.dataset.cite;
  $$('[data-cite]').forEach(x=>x.setAttribute?.('aria-selected',String(x===b)));
  if($('#citeBox'))$('#citeBox').textContent=CITATIONS[activeCite];
 });
 if($('#copyCite'))$('#copyCite').onclick=()=>copyText(CITATIONS[activeCite],$('#copyCite'),L(`Copied ${activeCite.toUpperCase()} citation`,`\u5df2\u590d\u5236 ${activeCite.toUpperCase()} \u5f15\u7528`));
 if($('#dlBib'))$('#dlBib').onclick=()=>download('evocardiogi-pepatlas-v2.3.0.bib',CITATIONS.bibtex,'application/x-bibtex;charset=utf-8');
 if($('#dlRis'))$('#dlRis').onclick=()=>download('evocardiogi-pepatlas-v2.3.0.ris',CITATIONS.ris,'application/x-research-info-systems;charset=utf-8');

 $$('[data-api]').forEach(b=>b.onclick=()=>{
  activeApi=b.dataset.api;
  $$('[data-api]').forEach(x=>x.setAttribute?.('aria-selected',String(x===b)));
  if($('#apiBox'))$('#apiBox').textContent=API_SNIPPETS[activeApi];
 });
 if($('#copyApi'))$('#copyApi').onclick=()=>copyText(API_SNIPPETS[activeApi],$('#copyApi'),L(`Copied ${activeApi} recipe`,`\u5df2\u590d\u5236 ${activeApi} \u8c03\u7528\u793a\u4f8b`));

 if($('#allCsv'))$('#allCsv').onclick=()=>exportCSV(peptide,Object.keys(peptide[0]).filter(k=>!['clin','sc_prof','org_tpm','construct'].includes(k)),'peptide-hosts');
 $$('.gallery button[data-pic]').forEach(b=>b.onclick=()=>openLightbox(Number(b.dataset.pic)));
}

const advancedDescs=()=>({
 kinome:L('Module 5 \u00b7 Stratified 5-fold CV clinical diagnostic panels, 15,991 AlphaFold Kinome mediation triads, and browser-local 4-gate sequence scanner.','\u6a21\u5757 5 \u00b7 5 \u6298\u4ea4\u53c9\u9a8c\u8bc1\u4e34\u5e8a\u8bca\u65ad\u9762\u677f\u300115,991 \u6761 AlphaFold \u6fc0\u9176\u7ec4\u4e2d\u4ecb\u4e09\u5143\u7ec4\u53ca\u672c\u5730\u56db\u91cd\u5e8f\u5217\u626b\u63cf\u5668\u3002'),
 convergence:L('Modules 6\u201312 \u00b7 Evolutionary convergence, cross-organ XGBoost transfer, TCGA RPPA/Cox survival, purity & whole-blood firewalls, epistasis, PRM schedules, and 96-well execution blueprints.','\u6a21\u5757 6\u201312 \u00b7 \u6f14\u5316\u8d8b\u540c\u3001\u8de8\u5668\u5b98 XGBoost \u8fc1\u79fb\u3001TCGA RPPA/Cox \u751f\u5b58\u3001\u7eaf\u5ea6\u4e0e\u5168\u8840\u9632\u706b\u5899\u3001\u4e0a\u4f4d\u6027\u3001PRM \u6392\u7a0b\u4e0e 96 \u5b54\u677f\u84dd\u56fe\u3002'),
 plasma:L('Module 14 (v2.2.0) \u00b7 Multi-cohort human plasma proteome blind-spot audit (13 cohorts, 717.9 MB) and UKB-PPP 54,219-adult coding-firewall Tier-1 genetic pQTL atlas.','\u6a21\u5757 14 (v2.2.0) \u00b7 \u591a\u961f\u5217\u4eba\u7fa4\u8840\u6d46\u86cb\u767d\u7ec4\u76f2\u533a\u5ba1\u8ba1\uff0813 \u961f\u5217\uff0c717.9 MB\uff09\u4e0e UKB-PPP 54,219 \u4eba\u7f16\u7801\u9632\u706b\u5899 Tier-1 \u9057\u4f20 pQTL \u56fe\u8c31\u3002'),
 evoregen:L('Module 15 (v2.3.0) \u00b7 Human ENCODE Fetal vs. Adult DNase chromatin lock (46 tracks), 1,614 PRC2 BivProm2 regeneration promoters, and 29 Three-Way bridges.','\u6a21\u5757 15 (v2.3.0) \u00b7 \u4eba\u7c7b ENCODE \u80ce\u671f vs \u6210\u4eba\u671f DNase \u67d3\u8272\u8d28\u9501\uff0846 \u8f68\u9053\uff09\u30011,614 \u4e2a PRC2 BivProm2 \u518d\u751f\u542f\u52a8\u5b50\u4e0e 29 \u6761\u4e09\u7ef4\u6865\u6881\u3002'),
 wetlab:L('Dual-tier falsifiable \u201c5+1\u201d RNA/peptide uncoupling truth matrix, construct CDS blueprints, and 30-kDa plasma PRM-MS targets across 61 prioritized candidates.','61 \u4e2a\u91cd\u70b9\u5019\u9009\u7684\u53cc\u5c42\u7ea7\u53ef\u8bc1\u4f2a\u300c5+1\u300dRNA/\u5fae\u80bd\u89e3\u8026\u771f\u503c\u77e9\u9635\u3001\u6784\u5efa\u4f53 CDS \u84dd\u56fe\u4e0e 30-kDa \u8840\u6d46 PRM-MS \u9776\u80bd\u3002')
});

function advanced(params=null){
 $('#page').innerHTML=pageTitle(advancedDescs()[route]||L('Exploratory multi-omics analytical module.','\u63a2\u7d22\u6027\u591a\u7ec4\u5b66\u5206\u6790\u6a21\u5757\u3002'))+analysisSubnav();
 const viewEl=$('#view-'+route);
 if(viewEl)viewEl.hidden=false;
 $$('[data-i18n]').forEach(el=>{const t=I18N?.[currentLang]?.[el.dataset.i18n];if(t)el.textContent=t.replace(/^\u2b07\s*/,'');});
 translateStaticNodes();
 if(params){
  const pillar=params.get('pillar'), q=params.get('q'), orf=params.get('orf');
  if(route==='plasma'){
   if(pillar&&$('#mod14ViewMode')&&['tier1_pqtl','blindspot','convergence','rare_exwas'].includes(pillar))$('#mod14ViewMode').value=pillar;
   if(q!=null&&$('#mod14Search'))$('#mod14Search').value=q;
  }
  if(route==='evoregen'){
   if(pillar&&$('#mod15ViewMode')&&['threeway','tier1_encode','chromatin_organs','bivprom2_perms'].includes(pillar))$('#mod15ViewMode').value=pillar;
   if(q!=null&&$('#mod15Search'))$('#mod15Search').value=q;
  }
  if(route==='wetlab'&&orf&&$('#wetlabSelect'))$('#wetlabSelect').value=orf;
 }
 if(route==='wetlab'&&typeof renderWetlabStudio==='function')renderWetlabStudio();
 if(route==='kinome'&&typeof renderMod5KinomeTab==='function')renderMod5KinomeTab();
 if(route==='convergence'){
  [renderMod6ConvergenceTab,renderMod7FirewallBlock,renderMod8EpistasisPrmBlock,renderMod9StoichSkylineBlock,renderMod10NetworkSopBlock,renderMod11FirewallEatQpcrBlock,renderMod12SpatialHippo96WellBlock].forEach(fn=>typeof fn==='function'&&fn());
 }
 if(route==='plasma'&&typeof renderMod14PlasmaPqtlTab==='function')renderMod14PlasmaPqtlTab();
 if(route==='evoregen'&&typeof renderMod15EvoRegenTab==='function')renderMod15EvoRegenTab();
 const navEl=$('.switches[role="navigation"]');
 const actTab=navEl?.querySelector?.('[aria-current="page"]');
 if(navEl&&actTab&&navEl.scrollWidth>navEl.clientWidth){
  navEl.scrollLeft=Math.max(0,actTab.offsetLeft-(navEl.clientWidth-actTab.offsetWidth)/2);
 }
}

function parseHashState(){
 const raw=(location.hash||'').replace(/^#/,'').trim();
 if(!raw)return {key:'home',params:new URLSearchParams(),peptideRef:null};
 if(raw.startsWith('peptide=')){
  const ref=decodeURIComponent(raw.slice('peptide='.length).split('&')[0]||'').trim();
  return {key:'search',params:new URLSearchParams(),peptideRef:ref||null};
 }
 const qIdx=raw.indexOf('?');
 const key=(qIdx>=0?raw.slice(0,qIdx):raw).trim();
 const params=new URLSearchParams(qIdx>=0?raw.slice(qIdx+1):'');
 const peptideRef=params.get('peptide')||params.get('id')||null;
 return {key,params,peptideRef};
}

function render(){
 const parsed=parseHashState();
 const hashLang=(parsed.params.get('lang')||'').toLowerCase();
 if(hashLang.startsWith('zh'))currentLang='zh';
 else if(hashLang==='en')currentLang='en';

 document.documentElement.lang=L('en','zh-CN');
 const names=labels();
 route=Object.hasOwn(names,parsed.key)?parsed.key:'home';
 document.title=`${names[route]} \u00b7 EvoCardioGI-PepAtlas`;
 const metaDesc=$('meta[name="description"]');
 metaDesc?.setAttribute?.('content',L('EvoCardioGI-PepAtlas v2.3.0: Human and primate heart\u2013gut\u2013liver secreted micropeptide, AlphaFold kinome, UKB-PPP 54k pQTL, and ENCODE chromatin lock atlas.','EvoCardioGI-PepAtlas v2.3.0\uff1a\u4eba\u7c7b\u4e0e\u7075\u957f\u7c7b\u5fc3\u810f\u2014\u80c3\u80a0\u2014\u809d\u810f\u5206\u6ccc\u5fae\u80bd\u3001AlphaFold \u6fc0\u9176\u7ec4\u3001UKB-PPP 54k pQTL \u4e0e ENCODE \u67d3\u8272\u8d28\u9501\u56fe\u8c31\u3002'));

 if(route==='search'&&parsed.params.toString()){
  const p=parsed.params;
  filters={
   ...emptyFilter(),
   q:p.get('q')||'',
   scope:['','gold','track','trackB'].includes(p.get('scope')||'')?(p.get('scope')||''):'',
   dir:['','A','B'].includes(p.get('dir')||'')?(p.get('dir')||''):'',
   tier:['','Tier-1','Tier-2'].includes(p.get('tier')||'')?(p.get('tier')||''):'',
   proof:['','ms','ribo'].includes(p.get('proof')||'')?(p.get('proof')||''):'',
   organ:orgNames[p.get('organ')||'']?(p.get('organ')||''):'',
   pair:p.get('pair')||'',
   sort:['max_score','symbol','sep_score','mature_len','tau54','evo_tier','dirA_r','dirB_r','scoreA','scoreB'].includes(p.get('sort')||'')?(p.get('sort')||''):'max_score',
   order:['','asc','desc'].includes(p.get('order')||'')?(p.get('order')||''):''
  };
  const pg=parseInt(p.get('page')||'1',10);
  pageNo=Number.isFinite(pg)&&pg>0?pg-1:0;
 }
 if(route==='map'&&parsed.params.toString()){
  const p=parsed.params;
  if(cv.includes(p.get('cv')))selCV=p.get('cv');
  if(gi.includes(p.get('gi')))selGI=p.get('gi');
  if(['both','A','B'].includes(p.get('dir')))focusDir=p.get('dir');
 }
 if(route==='feedback'&&parsed.params.toString()){
  const p=parsed.params;
  loopQ=p.get('q')||'';
  loopOrg=loopActiveOrgans.has(p.get('organ'))?p.get('organ'):'';
  loopGold=p.get('gold')==='1'||p.get('gold')==='true';
  loopSort=p.get('sort')||'';
  loopOrder=['asc','desc'].includes(p.get('order'))?p.get('order'):'desc';
  const pg=parseInt(p.get('page')||'1',10);
  pageNo=Number.isFinite(pg)&&pg>0?pg-1:0;
 }

 navigation();
 translateStaticNodes();
 $('#page')?.classList?.toggle?.('page-full',route==='home'||route==='search');
 $$('.advanced').forEach(el=>el.hidden=true);
 const panels={home,search:searchPage,map:()=>organMap(),feedback,resources:files};
 if(panels[route])panels[route]();
 else advanced(parsed.params);

 if(parsed.peptideRef){
  const hit=idx(parsed.peptideRef);
  if(hit)profile(hit);
 }
}

function closeMenus(restoreFocus=false){
 const sm=$('#analysisMenu')||$('.submenu'), ab=$('#analysisBtn'), pri=$('#primary'), hb=$('#hamburger');
 const active=typeof document!=='undefined'?document.activeElement:null;
 const inSub=Boolean(sm&&!sm.hidden&&active&&(sm.contains?.(active)||active===ab));
 const inMob=Boolean(pri&&pri.classList?.contains?.('open')&&active&&pri.contains?.(active));
 if(sm)sm.hidden=true;
 ab?.setAttribute?.('aria-expanded','false');
 pri?.classList?.remove?.('open');
 hb?.setAttribute?.('aria-expanded','false');
 if(restoreFocus){
  if(inSub)ab?.focus?.();
  else if(inMob)hb?.focus?.();
 }
}

document.addEventListener('click',e=>{
 const t=e.target;
 if(!t||typeof t.closest!=='function')return;
 if(t===$('#detail')){
  const r=t.getBoundingClientRect();
  if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)t.close?.();
 }
 if(!t.closest('.cxg-search-wrap')&&$('#homeSuggest'))$('#homeSuggest').hidden=true;
 if(!t.closest('#mast')||t.closest('a'))closeMenus();
 else if(!t.closest('.dropdown')){
  const sm=$('#analysisMenu')||$('.submenu');
  if(sm)sm.hidden=true;
  $('#analysisBtn')?.setAttribute?.('aria-expanded','false');
 }
 if(t.closest('a[href="#search"]')){
  filters=emptyFilter();pageNo=0;
  if(route==='search'){syncUrl('search');searchPage();window.scrollTo?.(0,0);}
 }
 const el=t.closest('[data-gene],[data-id],[data-feature],[data-open]');
 if(!el)return;
 const d=el.dataset;
 if(d.id||d.open){const hit=byID.get(d.id||d.open);if(hit)profile(hit);}
 if(d.gene)searchFor({q:d.gene});
 if(d.feature){feature=d.feature;drawFeature();}
});

document.addEventListener('keydown',e=>{
 const dlg=$('#detail');
 if(e.key==='Escape'){closeMenus(true);return;}
 if(dlg?.open&&_lbIndex>=0){
  if(e.key==='ArrowLeft'){e.preventDefault();openLightbox((_lbIndex+figs.length-1)%figs.length);return;}
  if(e.key==='ArrowRight'){e.preventDefault();openLightbox((_lbIndex+1)%figs.length);return;}
  if(e.key==='+'||e.key==='='||e.key==='-'||e.key==='0'){
   const img=$('#lbImg'),zb=$('#lbZoom');
   if(img){
    e.preventDefault();
    const zoomIn=(e.key==='+'||e.key==='=');
    const on=(e.key==='0'||e.key==='-')?false:zoomIn;
    img.classList.toggle('zoom',on);
    if(zb){zb.setAttribute?.('aria-pressed',String(on));zb.innerHTML=`${icon('zoom',15)} ${on?L('Fit 100%','\u9002\u914d 100%'):L('Zoom 180%','\u653e\u5927 180%')}`;}
   }
   return;
  }
 }
 if((e.metaKey||e.ctrlKey)&&String(e.key||'').toLowerCase()==='k'){
  e.preventDefault();
  if(dlg?.open&&dlg.classList?.contains?.('cxg-cmd-dlg'))dlg.close?.();
  else openQuickSearch();
  return;
 }
 const isElem=typeof Element!=='undefined'?(e.target instanceof Element):(e.target&&typeof e.target.matches==='function');
 const isEditable=Boolean(isElem&&typeof e.target.matches==='function'&&e.target.matches('input,textarea,select,[contenteditable="true"]'));
 if(e.key==='/'&&!e.ctrlKey&&!e.metaKey&&!e.altKey&&!dlg?.open&&!isEditable){
  const q=$('#homeQ')||$('#keyword')||$('#lq');
  if(q){e.preventDefault();q.focus?.();}
 }
});

if(typeof window!=='undefined'&&typeof window.addEventListener==='function'&&typeof document!=='undefined'&&document.body&&typeof document.createElement==='function'){
 const stb=document.createElement('button');
 stb.type='button';stb.id='scrollTopBtn';stb.className='cxg-top-btn';stb.hidden=true;
 stb.setAttribute?.('aria-label','Back to top');
 stb.innerHTML='<svg aria-hidden="true" width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"><path d="m18 15-6-6-6 6"/></svg>';
 stb.onclick=()=>window.scrollTo?.({top:0,behavior:'smooth'});
 document.body.appendChild(stb);
 window.addEventListener('scroll',()=>{
  const y=window.scrollY||0;
  stb.hidden=y<520;
  if(!stb.hidden){
   const fTop=$('footer')?.getBoundingClientRect?.().top;
   const lift=fTop!=null?Math.max(0,Math.round(window.innerHeight-fTop)):0;
   stb.style.bottom=`${24+lift}px`;
  }
 },{passive:true});
}

window.addEventListener('hashchange',()=>{
 $('#detail')?.close?.();
 pageNo=0;
 render();
 window.scrollTo?.(0,0);
});

try{
 if(typeof urlLang==='string'&&urlLang.startsWith('zh'))currentLang='zh';
 else if(typeof urlLang==='string'&&urlLang==='en')currentLang='en';
 else if(!urlLang&&localStorage.getItem('pepLanguage')==='zh')currentLang='zh';
}catch{}
if(typeof initWetlabStudio==='function')initWetlabStudio();
render();
