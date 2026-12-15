
'use strict';
const $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)];
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=n=>Number(n).toLocaleString('en-US'), round=(v,d=2)=>v==null?'—':v.toFixed(d);
const dec=v=>v==null?'—':v===0?'0*':v<.001?v.toExponential(2):v.toFixed(4);
const peptide=DATA.peptides, pairs=DATA.organ_pairs, meta=DATA.meta, loops=DATA.feedback_loops, byID=new Map(peptide.map(p=>[p.ensg,p]));
const cv=[...new Set(pairs.map(x=>x.cv))], gi=[...new Set(pairs.map(x=>x.gi))], organs=[...cv,...gi,'Whole_Blood'];
const orgNames={
 Heart_LV:['Left ventricle','左心室'],Heart_AA:['Atrial appendage','心耳'],Artery_Coronary:['Coronary artery','冠状动脉'],Artery_Aorta:['Aorta','主动脉'],
 Esophagus_Mucosa:['Esophageal mucosa','食管黏膜'],Esophagus_Muscularis:['Esophageal muscle','食管肌层'],Esophagus_GEJ:['Gastroesophageal junction','胃食管交界处'],Stomach:['Stomach','胃'],Small_Intestine_Ileum:['Ileum','回肠'],Colon_Transverse:['Transverse colon','横结肠'],Colon_Sigmoid:['Sigmoid colon','乙状结肠'],Liver:['Liver','肝脏'],Pancreas:['Pancreas','胰腺'],Whole_Blood:['Whole blood','全血']};
const organ=o=>orgNames[o]?L(...orgNames[o]):o, gold=p=>p.is_goldA||p.is_goldB;
const repoURL='https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io', original='https://evocardiogi-pepatlas.github.io/';
const resources=window.localAtlasResources||'./';
const icons={
 glass:'<circle cx="10.5" cy="10.5" r="7.5"/><path d="m16.2 16.2 5.2 5.2"/>',
 globe:'<circle cx="12" cy="12" r="9.5"/><ellipse cx="12" cy="12" rx="4.2" ry="9.5"/><path d="M2.5 12h19"/>',
 chev:'<path d="m6 9 6 6 6-6"/>',menu:'<path d="M3 6h18M3 12h18M3 18h18"/>',
 close:'<path d="M5 5l14 14M19 5 5 19"/>',copy:'<rect x="8" y="8" width="13" height="13" rx="2"/><path d="M15 5V3H4a1 1 0 0 0-1 1v11h2"/>',
 git:'<path fill="currentColor" stroke="none" d="M12 1a11 11 0 0 0-3.48 21.44c.55.1.75-.24.75-.53v-2.05c-3.06.67-3.7-1.3-3.7-1.3-.5-1.27-1.23-1.61-1.23-1.61-1-.68.08-.67.08-.67 1.1.08 1.68 1.14 1.68 1.14.98 1.68 2.57 1.2 3.2.92.1-.71.38-1.2.7-1.47-2.44-.28-5.01-1.22-5.01-5.44 0-1.2.43-2.18 1.13-2.95-.11-.27-.49-1.39.11-2.9 0 0 .93-.3 3.03 1.13a10.62 10.62 0 0 1 5.51 0c2.1-1.43 3.03-1.13 3.03-1.13.6 1.51.22 2.63.11 2.9.71.77 1.14 1.75 1.14 2.95 0 4.23-2.57 5.16-5.03 5.43.4.35.75 1.01.75 2.04v3.01c0 .3.2.64.75.53A11 11 0 0 0 12 1Z"/>'
};
const icon=(id,w=20)=>`<svg aria-hidden="true" width="${w}" height="${w}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.75" stroke-linecap="round" stroke-linejoin="round">${icons[id]}</svg>`;
const brand=()=>`<a class="brand" href="#home"><img width="42" height="42" alt="" src="assets/mark.svg"><span>EvoCardioGI<span class="divider">–</span><i>PepAtlas</i></span></a>`;
const labels=()=>({home:L('Overview','概览'),search:L('Peptide explorer','微肽检索'),map:L('Organ atlas','器官图谱'),feedback:L('Feedback loops','反馈环'),kinome:L('Kinome & scanner','激酶与序列扫描'),convergence:L('Convergence & RPPA','功能趋同与 RPPA'),plasma:L('Population plasma & pQTL','人群血浆蛋白与 pQTL'),evoregen:L('EvoRegen & chromatin','跨物种再生与染色质锁'),wetlab:L('Validation & PRM','实验验证与 PRM'),resources:L('Resources','资源下载')});
const sections=['feedback','kinome','convergence','plasma','evoregen','wetlab'];
let route='home',selCV='Heart_LV',selGI='Liver',focusDir='both',loopOrg='',loopGold=false,loopQ='',pageNo=0,feature='PPP1R14B-AS1';
const emptyFilter=()=>({q:'',scope:'',dir:'',tier:'',proof:'',organ:'',pair:'',sort:'max_score'});
let filters=emptyFilter();
function navigation(){
 const names=labels();
 const link=k=>`<a href="#${k}" ${k===route?'aria-current="page"':''}>${names[k]}</a>`;
 $('#mast').innerHTML=`<div class="wrap navrow">${brand()}<nav id="primary">${['home','search','map'].map(link).join('')}
 <div class="dropdown"><button id="analysisBtn" aria-expanded="false" class="${sections.includes(route)?'active':''}">${L('Analysis','分析工具')}${icon('chev',15)}</button>
 <div class="submenu" hidden>${sections.map(link).join('')}</div></div>${link('resources')}</nav>
 <div class="utilities"><button id="language">${icon('globe',18)}${L('中文','EN')}</button><a aria-label="GitHub" title="GitHub" target="_blank" rel="noopener" href="${repoURL}">${icon('git',23)}</a><button id="hamburger" aria-expanded="false" aria-controls="primary" aria-label="${L('Menu','菜单')}">${icon('menu',23)}</button></div></div>`;
 $('#analysisBtn').onclick=()=>{$('.submenu').hidden=!$('.submenu').hidden;$('#analysisBtn').setAttribute('aria-expanded',!$('.submenu').hidden)};
 $('#hamburger').onclick=()=>$('#hamburger').setAttribute('aria-expanded',$('#primary').classList.toggle('open'));
 $('#language').onclick=()=>{
   const q=$('#homeQ')?.value;
   currentLang=L('zh','en');try{localStorage.setItem('pepLanguage',currentLang)}catch{}
   render();if(q!=null && $('#homeQ'))$('#homeQ').value=q;
 };
 $('footer').innerHTML=`<div class="wrap foot">${brand()}<p>© 2026 EvoCardioGI-PepAtlas Research Team · Z. Yu et al.</p><a href="#resources">${L('Data & citation','数据与引用')}</a><a href="${repoURL}/blob/main/LICENSE" target="_blank" rel="noopener">MIT / CC BY 4.0</a></div>`;
}
const idx=x=>peptide.find(p=>p.symbol===x);
const examples=['PPP1R14B-AS1','DLEU1','HOTAIRM1'];
function glyph(k){
 const shape=[
  '<path d="M8 4c0 26 36 17 36 44M44 4c0 26-36 17-36 44M9 10h34M13 17h26M13 35h26M9 42h34M20 22h12M20 30h12"/>',
  '<path d="m10 28 9-12 13 6 8-12M10 28l12 11 12-6 9 8"/>'+[[10,28],[19,16],[32,22],[40,10],[22,39],[34,33],[43,41]].map(([x,y])=>`<circle cx="${x}" cy="${y}" r="4" fill="var(--paper)"/>`).join(''),
  '<path d="M14 15l23-3 5 22-21 9-12-14zM14 15l28 19M37 12 21 43M9 29l28-17M21 43l-7-28M9 29l33 5"/>'+[[14,15],[37,12],[42,34],[21,43],[9,29],[26,24]].map(([x,y])=>`<circle cx="${x}" cy="${y}" r="3.7" fill="var(--paper)"/>`).join(''),
  '<path d="M26 6 5 17l21 11 21-11zM5 26l21 11 21-11M5 35l21 11 21-11M17 16l9-4 9 5-9 4z"/>',
  '<path d="M11 43c1-18 29-18 30 0M4 35q1-10 10-10M48 35q-1-10-10-10"/><circle cx="26" cy="16" r="8"/><path d="M13 11a6 6 0 0 0 0 12M39 11a6 6 0 0 1 0 12"/>'
 ];
 return `<svg aria-hidden="true" class="metric-icon" viewBox="0 0 52 52" fill="none" stroke="currentColor" stroke-linejoin="round" stroke-linecap="round" stroke-width="1.65">${shape[k]}</svg>`;
}
function home(){
 const stats=[[meta.total_translated_orfs,L('Translated sORFs','已翻译 sORF')],[meta.total_secreted_seps,L('Secreted peptides','分泌微肽')],[organs.length,L('Tissue groups','组织类别')],[meta.gtex_14organ_samples,L('GTEx samples','GTEx 样本')],[meta.gtex_unique_donors,L('GTEx donors','GTEx 供体')]];
 const pillars=[
  {href:'#map',accent:'var(--red)',soft:'var(--cardio-soft)',glow:'rgba(184,50,39,0.12)',border:'rgba(184,50,39,0.28)',
   tag:L('Core Axis · GTEx v8','核心轴线 · GTEx v8'),
   title:L('Heart ⇄ GI/Liver Bidirectional Atlas','心脏 ⇄ 胃肠肝双向通讯图谱'),
   desc:L('Same-donor 4-covariate residualized partial correlations across 14 human organs, mapping 110 Gold endocrine SEPs and 10,259 coupled feedback loops.','919 位同供体 14 器官四协变量残差偏相关网络，系统解析 110 个 Gold 内分泌微肽与 10,259 条跨器官反馈回路。'),
   chips:[L('36 Organ Pairs','36 器官组合'),L('110 Gold SEPs','110 Gold 微肽'),L('Interactive SVG','交互式流图')],
   cta:L('Open organ atlas →','进入器官图谱 →')},
  {href:'#plasma',accent:'var(--gi)',soft:'var(--gi-soft)',glow:'rgba(13,110,122,0.12)',border:'rgba(13,110,122,0.30)',
   tag:L('Module 14 · UKB-PPP 54k','Module 14 · UKB-PPP 54k'),
   title:L('Population Plasma Proteome & pQTLs','人群血浆蛋白组与 pQTL 因果桥'),
   desc:L('Audited across 13 landmark 2023–2026 cohorts (717.9 MB). Documents the 100% affinity blind spot on Track-A SEPs and isolates 56 non-pleiotropic Tier-1 pQTLs.','整合 13 篇 2023–2026 高分血浆蛋白队列（717.9 MB），实证商业亲和平台 100% 盲区并经编码防火墙筛出 56 条 Tier-1 因果 pQTL。'),
   chips:[L('100% Track-A Blind Spot','100% 亲和盲区'),L('56 Tier-1 pQTLs','56 条 Tier-1 pQTL'),L('0/56 Pleiotropy','0/56 超级多效性')],
   cta:L('Explore plasma & pQTLs →','进入血浆与 pQTL →')},
  {href:'#evoregen',accent:'var(--indigo)',soft:'var(--indigo-soft)',glow:'rgba(67,56,202,0.12)',border:'rgba(67,56,202,0.28)',
   tag:L('NEW · Module 15 · v2.3.0','新增 · Module 15 · v2.3.0'),
   title:L('EvoRegen Human Chromatin Lock','跨物种再生与人类染色质锁'),
   desc:L('Synthesizes 46 human hg38 ENCODE Fetal/Adult DNase tracks and 1,614 PRC2 BivProm2 promoters—revealing 48.2× Heart-lock vs Liver-open asymmetry and 29 3-way bridges.','整合 46 套人类 ENCODE 胎/成人 DNase 轨道与 1,614 个 PRC2 双价启动子，揭示心脏闭锁 vs 肝脏开启 48.2× 不对称与 29 条三维桥梁。'),
   chips:[L('OR 48.2× Heart Lock','心脏锁 OR 48.2×'),L('27/56 DNase pQTLs','27/56 命中开放峰'),L('29 Three-Way Bridges','29 个三维桥梁')],
   cta:L('Inspect chromatin lock →','进入再生染色质锁 →')}
 ];
 $('#page').innerHTML=`<section class="cover"><div class="intro">
 <div class="eyebrow">${L('Human & primate atlas','人类与灵长类图谱')} <span class="version">v2.3.0</span></div>
 <h1>EvoCardioGI<br><i>PepAtlas</i></h1>
 <p class="subtitle">${L('Explore secreted micropeptides and kinase signaling across the heart–gut–liver axis.','探索心脏、肠道与肝脏之间的分泌微肽及其关联的激酶信号。')}</p>
 <form id="query" class="searchbar">${icon('glass',22)}<input id="homeQ" aria-label="${L('Search the atlas','检索图谱')}" type="search" placeholder="${L('Gene, ORF, Ensembl ID or sequence','输入基因、ORF ID、Ensembl ID 或序列')}" autocomplete="off"><button class="mainbtn" type="submit">${L('Search','检索')}</button></form>
 <div class="examples"><span>${L('Try','示例')}</span>${examples.map(s=>`<button data-gene="${s}">${s}</button>`).join('')}</div>
 <div class="hero-badges">
  <a class="hero-badge badge-plasma" href="#plasma"><span class="dot"></span>${L('Module 14 · UKB-PPP 54k pQTL','Module 14 · UKB-PPP 54k 血浆 pQTL')}</a>
  <a class="hero-badge badge-evoregen" href="#evoregen"><span class="dot"></span>${L('NEW · Module 15 · EvoRegen Chromatin Lock','新增 · Module 15 · 跨物种再生染色质锁')}</a>
 </div></div>
 <div class="drawing"><img alt="${L('Engraved heart, liver and intestine linked by circulating peptides','心脏、肝脏与肠道之间的微肽交流艺术插画')}" src="assets/axis.jpg" width="1374" height="1145" fetchpriority="high">
 ${[['heart','Heart_LV','Liver'],['liver','Heart_LV','Liver'],['gut','Heart_LV','Small_Intestine_Ileum']].map(([key,c,g])=>`<button class="spot ${key}" data-pick="${key}" aria-label="${organ(c)} × ${organ(g)}"><span>${organ(c)} × ${organ(g)}</span></button>`).join('')}</div></section>
 <section class="stats">${stats.map(([num,txt],i)=>`<div>${glyph(i)}<div><strong>${fmt(num)}</strong><span>${txt}</span></div></div>`).join('')}</section>
 <section class="pillars-section"><div class="pillars-head"><div><div class="over">${L('Multi-modal discoveries','多模态实证架构')}</div><h2>${L('Three Research Pillars','三大核心研究支柱')}</h2><p>${L('From tissue-paired transcriptomic discovery to 54,219-adult population pQTL genetics and fetal-to-adult human chromatin dynamics.','从同供体跨器官微肽发现，到 54,219 人群血浆蛋白遗传因果，再到人类胎期至成人期染色质锁三维整合。')}</p></div><a class="outline" href="#resources">${L('20 Figures & SQLite','20 幅高清图表与 SQLite')}</a></div>
 <div class="pillars-grid">${pillars.map(c=>`<a class="pillar-card" href="${c.href}" style="--pillar-accent:${c.accent};--pillar-soft:${c.soft};--pillar-glow:${c.glow};--pillar-border:${c.border};"><div><span class="pillar-tag">${c.tag}</span><h3>${c.title}</h3><p>${c.desc}</p></div><div><div class="pillar-metrics">${c.chips.map(ch=>`<span class="pillar-chip">${ch}</span>`).join('')}</div><span class="pillar-cta">${c.cta}</span></div></a>`).join('')}</div></section>
 <section class="featured"><div class="row"><div><div class="over">${L('Interactive tissue expression','交互式多器官表达谱')}</div><h2 style="margin-top:10px;">${L('Featured micropeptides','重点微肽')}</h2></div><a class="outline" href="#search">${L('Browse all','查看全部')} ${fmt(peptide.length)}</a></div><div id="featurebox"></div></section>`;
 const ph=$('#homeQ').placeholder;
 const compact=()=>{if($('#homeQ'))$('#homeQ').placeholder=window.innerWidth<500?L('Gene, ORF or sequence','基因、ORF 或序列'):ph};
 compact();
 $('#query').onsubmit=e=>{e.preventDefault();searchFor({q:$('#homeQ').value.trim()})};
 $$('.spot').forEach(b=>b.onclick=()=>{
  selCV='Heart_LV';selGI=b.dataset.pick==='gut'?'Small_Intestine_Ileum':'Liver';
  focusDir=b.dataset.pick==='heart'?'A':'B';location.hash='map';
 });
 drawFeature();
}
function expression(p){
 const max=Math.max(...Object.values(p.org_tpm),0.001);
 return `<div class="expression">${organs.map(o=>{
  const fill=cv.includes(o)?'linear-gradient(90deg,#b83227,#dd5c4e)':o==='Whole_Blood'?'#7d9096':'linear-gradient(90deg,#0d6e7a,#1aa1a8)';
  return `<div><span>${organ(o)}</span><div class="track"><div style="width:${100*p.org_tpm[o]/max}%;background:${fill}"></div></div><code>${p.org_tpm[o].toFixed(3)}</code></div>`;
 }).join('')}</div>`;
}
function drawFeature(){
 const p=idx(feature);
 $('#featurebox').innerHTML=`<div class="features">${['PPP1R14B-AS1','CCDC144NL-AS1','DLEU1','ZBTB11-AS1','TRAF3IP2-AS1','HOTAIRM1'].map(s=>`<button data-feature="${s}" aria-pressed="${s===feature}"><b>${s}</b><small>${idx(s).orf_id}</small></button>`).join('')}</div><div class="profile"><div class="row"><h3>${p.symbol}</h3><button class="textlink" data-id="${p.ensg}">${L('View profile','查看档案')}</button></div>
 <p>${L('Median expression across 14 tissues','14 类组织的中位表达量')} · GTEx v8 · TPM</p>${expression(p)}</div>`;
}


function pageTitle(desc='',title=labels()[route]){
 return `<div class="pagehead"><div class="over">EvoCardioGI–PepAtlas</div><h2>${title}</h2>${desc?`<p>${desc}</p>`:''}</div>`;
}
function searchFor(params){
 filters={...emptyFilter(),...params};pageNo=0;
 if(route==='search'){render();window.scrollTo(0,0)}else location.hash='search';
}
function selector(label,id,options,val){
 return `<label>${label}<select id="${id}">${options.map(([v,k])=>`<option value="${esc(v)}" ${v===val?'selected':''}>${esc(k)}</option>`).join('')}</select></label>`;
}
function queryBox(id,value,placeholder){
 return `<div class="searchbar small">${icon('glass')}<input type="search" id="${id}" value="${esc(value)}" aria-label="${placeholder}" placeholder="${placeholder}" autocomplete="off"></div>`;
}
function optionsOrg(){return [['',L('All tissues','所有组织')],...organs.slice(0,13).map(o=>[o,organ(o)])]}
function searchPage(){
 const f=filters;
 $('#page').innerHTML=pageTitle(L('Search 1,258 host records by gene, ORF, Ensembl ID or amino acid sequence. Each host is represented by one ORF.','按基因、ORF、Ensembl ID 或氨基酸序列检索 1,258 条宿主记录。每个宿主展示一个代表性 ORF。'))+`
 <div class="row">${queryBox('keyword',f.q,L('Gene, ORF, Ensembl ID or sequence','基因、ORF ID、Ensembl ID 或序列'))}
 <div class="actions"><button class="outline" id="csv">${L('Export CSV','导出 CSV')}</button><button class="outline" id="fasta">${L('Mature FASTA','成熟肽 FASTA')}</button></div></div>
 <div class="filters">
 ${selector(L('Collection','集合'),'scope',[['',L('All hosts','所有宿主')],['gold',L('Gold candidates','Gold 候选')],['track','Track-A']],f.scope)}
 ${selector(L('Direction','关联方向'),'dir',[['',L('Both directions','方向不限')],['A',L('Cardio to GI','心血管至胃肠肝')],['B',L('GI to cardio','胃肠肝至心血管')]],f.dir)}
 ${selector(L('Evolution','演化分层'),'tier',[['',L('All tiers','所有层级')],['Tier-1',L('Tier 1 · Mammalian','Tier 1 · 哺乳类保守')],['Tier-2',L('Tier 2 · Primate','Tier 2 · 灵长类新生')]],f.tier)}
 ${selector(L('Evidence','证据'),'proof',[['',L('All evidence','证据不限')],['ms','MS Peptidein'],['ribo','Ribo > 0.2 CPM']],f.proof)}
 ${selector(L('Tissue','组织'),'organ',optionsOrg(),f.organ)}
 <button id="reset" class="textlink">${L('Reset','重置')}</button></div>
 ${f.pair?`<button id="clearPair" class="outline">${f.pair.split('|').map(organ).join(' × ')} ${icon('close',16)}</button>`:''}
 <p class="note">${L('Tissue and direction filters use the same top association (BH-FDR < 0.05). Gold status is direction-specific. Ribo evidence covers heart, cardiac fibroblasts or liver. 0* marks FDR values reported as zero.','组织和方向须匹配同一条最强关联（BH-FDR < 0.05）。Gold 按方向筛选。Ribo 证据来自心脏、心脏成纤维细胞或肝脏。0* 表示原表中 FDR 记为 0。')}</p>
 <div class="row tabletop"><div id="total" aria-live="polite"></div>${selector(L('Sort by','排序'),'sort',[['max_score',L('Priority','优先级')],['symbol',L('Gene A–Z','基因 A–Z')],['sep_score',L('SEP score','SEP 评分')],['mature_len',L('Mature length','成熟肽长度')],['tau54',L('Specificity τ','组织特异性 τ')]],f.sort)}</div>
 <div id="results"></div><div id="pages"></div>`;
 $('#keyword').oninput=e=>{filters.q=e.target.value;pageNo=0;renderRows()};
 $$('#page select').forEach(el=>el.onchange=()=>{filters[el.id]=el.value;pageNo=0;renderRows()});
 $('#reset').onclick=()=>searchFor({});
 if($('#clearPair'))$('#clearPair').onclick=()=>searchFor({...f,pair:''});
 $('#csv').onclick=()=>exportCSV(filtered(),['symbol','ensg','orf_id','host_track','evo_tier','is_goldA','is_goldB','is_ms_peptidein','aa_len','cleavage_site','mature_len','sep_score','tau54','dirA_src','dirA_tgt','dirA_r','dirA_fdr','dirB_src','dirB_tgt','dirB_r','dirB_fdr','max_score','mature_seq'],'pepatlas');
 $('#fasta').onclick=()=>download('pepatlas-mature.faa',filtered().map(p=>`>${p.symbol}|${p.orf_id}|${p.ensg}|mature_${p.mature_len}aa\n${p.mature_seq}\n`).join(''));
 renderRows();
}
function onAxis(p,d,f){
 const field=k=>p['dir'+d+'_'+k],a=field('src'),b=field('tgt');
 if(f.scope==='gold'&&!p['is_gold'+d])return false;
 if(f.dir && d!==f.dir)return false;
 if(!f.organ&&!f.pair&&!f.dir)return true;
 if(field('fdr')==null||field('fdr')>=.05||!a||!b)return false;
 return (!f.organ||[a,b].includes(f.organ))&&(!f.pair||f.pair===(d==='A'?a+'|'+b:b+'|'+a));
}
function filtered(f=filters){
 const q=f.q.trim().toUpperCase();
 return peptide.filter(p=>{
  if(q&&![p.symbol,p.orf_id,p.ensg,p.aa_seq].some(s=>s.toUpperCase().includes(q)))return false;
  if(f.scope==='track'&&p.host_track!=='Track-A')return false;
  if(!p.evo_tier.startsWith(f.tier))return false;
  if(f.proof==='ms'&&!p.is_ms_peptidein)return false;
  if(f.proof==='ribo'&&!(Math.max(p.heart_ribo,p.cf_ribo,p.liver_ribo)>.2))return false;
  return onAxis(p,'A',f)||onAxis(p,'B',f);
 }).sort((a,b)=>f.sort==='symbol'?a.symbol.localeCompare(b.symbol):b[f.sort]-a[f.sort]);
}
function axis(p,d){
 const field=k=>p['dir'+d+'_'+k];
 if(!field('src')||!field('tgt')||field('fdr')==null||field('fdr')>=.05)return '—';
 return `<span>${organ(field('src'))} → ${organ(field('tgt'))}</span><small>r ${round(field('r'),3)} · FDR ${dec(field('fdr'))}</small>`;
}
function nameCell(p){
 return `<button class="gene" data-id="${p.ensg}">${p.symbol}</button>${gold(p)?` <span class="gold">Gold ${p.is_goldA?'A':''}${p.is_goldB?'B':''}</span>`:''}<small>${p.orf_id}</small>`;
}
const resultTable=(head,rows)=>rows.length?`<div class="tablebox" tabindex="0"><table><thead><tr>${head.map(x=>`<th>${x}</th>`).join('')}</tr></thead><tbody>${rows.join('')}</tbody></table></div>`:`<div class="empty">${L('No matching records. Try a shorter term or reset the filters.','没有匹配记录。请缩短搜索词或重置筛选条件。')}</div>`;
const countStr=n=>`<strong>${fmt(n)}</strong> ${L(n===1?'record':'records','条记录')}`;
function renderRows(){
 const items=filtered(),list=items.slice(pageNo*20,pageNo*20+20);
 $('#total').innerHTML=countStr(items.length);
 $('#csv').disabled=$('#fasta').disabled=!list.length;
 $('#results').innerHTML=resultTable([L('Host / ORF','宿主 / ORF'),L('Evolution','演化分层'),L('Mature','成熟肽'),L('SEP / τ','评分 / τ'),L('A · Cardio to GI','A · 心血管至胃肠肝'),L('B · GI to cardio','B · 胃肠肝至心血管'),L('Priority','优先级')],list.map(p=>`<tr data-open="${p.ensg}"><td>${nameCell(p)}</td><td>${p.evo_tier.split(':')[0]}${p.is_ms_peptidein?'<small>MS+</small>':''}</td><td>${p.mature_len} aa</td><td>${p.sep_score}<small>τ ${round(p.tau54)}</small></td><td>${axis(p,'A')}</td><td>${axis(p,'B')}</td><td><b>${round(p.max_score,1)}</b></td></tr>`));
 paginate(items.length,renderRows);
}
function paginate(n,redraw){
 const last=Math.ceil(n/20)-1;
 $('#pages').innerHTML=last<=0?'':`<button class="outline" ${pageNo===0?'disabled':''}>${L('Previous','上一页')}</button><span>${pageNo+1} / ${last+1}</span><button class="outline" ${pageNo===last?'disabled':''}>${L('Next','下一页')}</button>`;
 $$('#pages button').forEach((b,i)=>b.onclick=()=>{pageNo+=i?1:-1;redraw();$('.tabletop').scrollIntoView()});
}
function download(filename,body,mime='text/plain;charset=utf-8'){
 const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([body],{type:mime}));a.download=filename;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
}
function exportCSV(rows,columns,name){
 const encode=v=>'"'+String(v??'').replaceAll('"','""')+'"';
 download(name+'.csv','\uFEFF'+[columns.join(','),...rows.map(p=>columns.map(k=>encode(p[k])).join(','))].join('\r\n'),'text/csv;charset=utf-8');
}
function loopList(){
 const q=loopQ.trim().toUpperCase();
 return loops.filter(f=>(!loopGold||f.is_gold_pair)&&(!loopOrg||[f.cardio_organ,f.digestive_organ].includes(loopOrg))&&(!q||[f.cardio_sep_symbol,f.digestive_sep_symbol,f.cardio_sep_orf,f.digestive_sep_orf,f.cardio_sep_ensg,f.digestive_sep_ensg].some(s=>s.toUpperCase().includes(q))));
}
function feedback(){
 $('#page').innerHTML=pageTitle(L('The source reports 10,259 significant feedback loops. The public release includes 350 paired records, of which 180 are Gold pairs.','原研究报告了 10,259 条显著反馈环。公开包中可检索 350 条明细，其中 180 条为 Gold 配对。'))+
 `<div class="row">${queryBox('lq',loopQ,L('Search either host or ORF','检索任一宿主或 ORF'))}<div class="actions">${selector(L('Tissue','组织'),'loopOrgan',optionsOrg(),loopOrg)}<label><input type="checkbox" id="lgold" ${loopGold?'checked':''}> ${L('Gold pairs','Gold 配对')}</label><button id="lcsv" class="outline">${L('Export CSV','导出 CSV')}</button></div></div><div class="tabletop" id="total"></div><div id="results"></div><div id="pages"></div>`;
 function rows(){
  const list=loopList();$('#total').innerHTML=countStr(list.length);$('#lcsv').disabled=list.length===0;
  $('#results').innerHTML=resultTable([L('Cardiovascular tissue','心血管组织'),L('Cardio-SEP','心血管微肽'),L('Digestive tissue','消化组织'),L('GI-SEP','胃肠肝微肽'),L('Donors','供体'),L('Partial r','偏相关 r'),'BH-FDR'],list.slice(pageNo*20,pageNo*20+20).map(x=>`<tr><td>${organ(x.cardio_organ)}</td><td>${nameCell(byID.get(x.cardio_sep_ensg))}</td><td>${organ(x.digestive_organ)}</td><td>${nameCell(byID.get(x.digestive_sep_ensg))}</td><td>${x.n_same_donors}</td><td>${round(x.r_coupled_partial,4)}</td><td>${dec(x.fdr_bh)}</td></tr>`));
  paginate(list.length,rows);
 }
 $('#lq').oninput=e=>{loopQ=e.target.value;pageNo=0;rows()};
 $('#lgold').onchange=e=>{loopGold=e.target.checked;pageNo=0;rows()};
 $('#loopOrgan').onchange=e=>{loopOrg=e.target.value;pageNo=0;rows()};
 $('#lcsv').onclick=()=>exportCSV(loopList(),Object.keys(loops[0]),'feedback');
 rows();
}


function organArcSVG(item,current,peak){
 const W=760,H=408,xL=14,wL=174,xR=564,wR=182;
 const yCV=Object.fromEntries(cv.map((o,i)=>[o,88+i*78]));
 const yGI=Object.fromEntries(gi.map((o,i)=>[o,56+i*40]));
 const parts=[];
 parts.push(`<defs>
  <linearGradient id="arcGradA" x1="0%" y1="0%" x2="100%" y2="0%"><stop offset="0%" stop-color="#b83227"/><stop offset="100%" stop-color="#e05a47"/></linearGradient>
  <linearGradient id="arcGradB" x1="0%" y1="0%" x2="100%" y2="0%"><stop offset="0%" stop-color="#0d6e7a"/><stop offset="100%" stop-color="#1ca3a8"/></linearGradient>
  <filter id="arcPillShadow" x="-20%" y="-30%" width="140%" height="180%"><feDropShadow dx="0" dy="3" stdDeviation="4" flood-color="#0d2630" flood-opacity="0.14"/></filter>
  <style>.arc-path{transition:stroke-opacity .18s ease,stroke-width .18s ease}.arc-path:hover{stroke-opacity:.95!important}.arc-node rect{transition:filter .18s ease,stroke-width .18s ease}.arc-node:hover rect{filter:brightness(0.97)}</style>
 </defs>`);
 parts.push(`<g><rect x="${xL}" y="6" width="${wL}" height="24" rx="12" fill="#fdf0ec"/><text x="${xL+wL/2}" y="19" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" fill="#991b1b">${L('Cardiovascular (4)','心血管器官 (4)')}</text></g>`);
 parts.push(`<g><rect x="${xR}" y="6" width="${wR}" height="24" rx="12" fill="#e6f4f2"/><text x="${xR+wR/2}" y="19" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" fill="#0d6e7a">${L('Digestive · Liver · Pancreas (9)','消化 · 肝 · 胰器官 (9)')}</text></g>`);
 for(const x of pairs){
  const v=x[current]; if(!v) continue;
  const active=(x===item);
  const w=v/peak;
  const y1=yCV[x.cv], y2=yGI[x.gi];
  const isRed=focusDir==='A'?true:focusDir==='B'?false:(x.n_dirA>=x.n_dirB);
  const col=active?(isRed?'url(#arcGradA)':'url(#arcGradB)'):(isRed?'#b83227':'#0d6e7a');
  const sw=active?Math.max(3.6,1.8+w*4.4):(0.75+w*2.1);
  const op=active?0.94:(x.cv===selCV||x.gi===selGI?0.34:0.10);
  parts.push(`<path class="arc-path" data-cv="${x.cv}" data-gi="${x.gi}" d="M ${xL+wL} ${y1} C ${xL+wL+130} ${y1}, ${xR-130} ${y2}, ${xR} ${y2}" fill="none" stroke="${col}" stroke-width="${sw.toFixed(1)}" stroke-opacity="${op.toFixed(2)}" stroke-linecap="round" style="cursor:pointer;"><title>${organ(x.cv)} × ${organ(x.gi)}: A=${x.n_dirA}, B=${x.n_dirB} (total ${x.total})</title></path>`);
 }
 const ym=(yCV[item.cv]+yGI[item.gi])/2;
 parts.push(`<g filter="url(#arcPillShadow)"><rect x="302" y="${ym-14}" width="156" height="28" rx="14" fill="#ffffff" stroke="#0d2630" stroke-width="1.25"/><text x="380" y="${ym+1}" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="750" fill="#0d2630">A: ${item.n_dirA}  ·  B: ${item.n_dirB}</text></g>`);
 for(const o of cv){
  const y=yCV[o], act=o===selCV;
  parts.push(`<g class="arc-node" data-tissue="${o}" style="cursor:pointer;" ${act?'filter="url(#arcPillShadow)"':''}><rect x="${xL}" y="${y-16}" width="${wL}" height="32" rx="10" fill="${act?'#b83227':'#fff7f5'}" stroke="#b83227" stroke-width="${act?2:1.1}"/><text x="${xL+wL/2}" y="${y+1}" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="700" fill="${act?'#ffffff':'#8f2219'}">${esc(organ(o))}</text></g>`);
 }
 for(const o of gi){
  const y=yGI[o], act=o===selGI;
  parts.push(`<g class="arc-node" data-tissue="${o}" style="cursor:pointer;" ${act?'filter="url(#arcPillShadow)"':''}><rect x="${xR}" y="${y-13}" width="${wR}" height="26" rx="8" fill="${act?'#0d6e7a':'#f3faf9'}" stroke="#0d6e7a" stroke-width="${act?2:1.0}"/><text x="${xR+wR/2}" y="${y+1}" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" fill="${act?'#ffffff':'#09525c'}">${esc(organ(o))}</text></g>`);
 }
 return `<div class="arcwrap"><div class="arcwrap-title"><span>${L('Interactive Cross-Organ Signaling Flow','交互式双向跨器官通讯流图')}</span><span class="arcwrap-hint">${L('Click any organ node or curve to synchronize','点击任意器官节点或连线同步联动')}</span></div><svg viewBox="0 0 ${W} ${H}" style="width:100%;height:auto;display:block;">${parts.join('')}</svg></div>`;
}
function organMap(){
 const item=pairs.find(x=>x.cv===selCV&&x.gi===selGI);
 const current=focusDir==='both'?'total':'n_dir'+focusDir,peak=Math.max(...pairs.map(x=>x[current]));
 const choose=(o,a)=>`<button data-tissue="${o}" class="tissue" aria-pressed="${o===(a?selCV:selGI)}">${organ(o)}</button>`;
 const values=gi.map(o=>choose(o,false)+cv.map(c=>{
  const x=pairs.find(v=>v.cv===c&&v.gi===o),weight=x[current]/peak;
  return `<button class="tile" data-cv="${c}" data-gi="${o}" aria-pressed="${x===item}" aria-label="${organ(c)}, ${organ(o)}, ${x[current]}" style="background:rgba(${focusDir==='A'?'179,46,32':'5,89,103'},${.06+weight*.94});color:${weight>.56?'white':'#102b35'}">${x[current]}</button>`;
 }).join('')).join('');
 const filter={...emptyFilter(),scope:'track',dir:focusDir==='both'?'':focusDir,pair:selCV+'|'+selGI},list=filtered(filter);
 $('#page').innerHTML=pageTitle(L('Select a tissue pair to compare significant Track-A associations. The 14th tissue, whole blood, is a reference and is excluded from the 4 × 9 matrix.','点击组织组合，查看 Track-A 显著关联。第 14 类组织为全血，用作参照，不计入 4 × 9 配对矩阵。'))+
 `<div class="maplayout"><div><div class="switches">${[['both',L('All axes','全部关联')],['A',L('Cardio to GI','心血管至胃肠肝')],['B',L('GI to cardio','胃肠肝至心血管')]].map(([k,name])=>`<button data-dir="${k}" aria-pressed="${k===focusDir}">${name}</button>`).join('')}</div>
 <div class="matrix"><span></span>${cv.map(o=>choose(o,true)).join('')}${values}</div>
 ${organArcSVG(item,current,peak)}
 <p class="note">${L('Darker cells indicate more significant axes, counted at BH-FDR < 0.05.','色块越深，显著关联数量越多。筛选阈值为 BH-FDR < 0.05。')} GTEx v8 · ${meta.gtex_unique_donors} ${L('donors','位供体')}</p></div>
 <aside class="selected"><div class="over">${L('Tissue pair','组织配对')}</div><h3>${organ(selCV)} × ${organ(selGI)}</h3>
 <div class="dual"><div><strong>${item.n_dirA}</strong>${L('Cardio to GI','心血管至胃肠肝')}</div><div><strong>${item.n_dirB}</strong>${L('GI to cardio','胃肠肝至心血管')}</div></div>
 <p>${L('Hosts whose strongest reported association matches the selection','最强关联符合当前选择的宿主')} (${list.length})</p>
 ${list.slice(0,5).map(p=>`<div class="leadrow">${nameCell(p)}</div>`).join('')}
 ${list.length?`<button class="mainbtn" id="showPair">${L('Explore matched hosts','检索匹配宿主')}</button>`:`<p class="note">${L('No matching top associations in the downloadable table.','公开明细中没有匹配的最强关联。')}</p>`}
 </aside></div><p class="note">${L('Direction refers to the source and target in the model. Partial correlations do not establish causal signaling. Each host record contains at most one top association per direction.','方向表示模型中的来源和目标。偏相关不能证明因果关系。每个宿主在每个方向最多保留一条最强关联。')}</p>`;
 $$('.matrix button,.switches button,.arcwrap [data-tissue],.arcwrap [data-cv]').forEach(b=>b.onclick=()=>{
  const d=b.dataset;
  if(d.dir)focusDir=d.dir;
  if(d.cv){selCV=d.cv;selGI=d.gi}
  if(d.tissue){if(cv.includes(d.tissue))selCV=d.tissue;else selGI=d.tissue}
  organMap();
 });
 if($('#showPair'))$('#showPair').onclick=()=>searchFor(filter);
}
function showDialog(content,wide=false){
 const dlg=$('#detail');dlg.classList.toggle('wide',wide);dlg.innerHTML=`<div class="closebar"><button class="close" aria-label="${L('Close','关闭')}">${icon('close',24)}</button></div>${content}`;
 $('.close').onclick=()=>dlg.close();if(!dlg.open)dlg.showModal();dlg.scrollTop=0;
}
function openBySymbol(sym){const hit=idx(sym);if(hit)profile(hit);else searchFor({q:sym})}
function openLightbox(src){showDialog(`<div class="plate"><img alt="${L('Research figure','研究图表')}" src="${esc(src)}"></div>`,true);$('.plate img').onclick=e=>e.target.classList.toggle('zoom')}
function profile(p){
 const clin=Object.entries(p.clin).filter(([,v])=>v!=null);
 const m14Info=window.MOD14_DATA?.dossier_lookup?.[p.symbol]||null;
 const m14Block=(()=>{
  if(!m14Info) return '';
  const bits=[];
  if(m14Info.ms_proof) bits.push(`<p style="margin:4px 0;color:#14532d;font-weight:600;">${esc(m14Info.ms_proof)}</p>`);
  if(m14Info.tier1_pqtls&&m14Info.tier1_pqtls.length){
   bits.push(`<p style="margin:4px 0;font-weight:700;">${L('Tier-1 Isolated UKB-PPP 54k pQTL Bridges (≥25 kb from nearest coding gene, 0 Eldjarn ST36 pleiotropy):','Tier-1 孤立 UKB-PPP 54k 人群 pQTL 因果桥（距最近编码基因 ≥25 kb，无超级多效性混杂）：')}</p><ul style="margin:4px 0 6px 18px;padding:0;font-size:12.5px;">`+
    m14Info.tier1_pqtls.slice(0,5).map(q=>{
     const cx=[q.ir!=null?`IR r=${q.ir}`:'',q.sema!=null?`Sema=${q.sema}`:'',q.cd_hr!=null?`CD16yr HR=${q.cd_hr}`:'',q.clock?`${q.clock} Clock`:''].filter(Boolean).join(' · ');
     return `<li><code>${esc(q.rsID)}</code> (${q.d_sep===0?'in-gene':Math.round(q.d_sep/1000)+' kb'} · PC ${esc(q.pc_gene)} ${q.d_pc>=1e6?(q.d_pc/1e6).toFixed(2)+' Mb':Math.round(q.d_pc/1000)+' kb'}) → <b>${esc(q.target)}</b> (${esc(q.type)}, β=${Number(q.beta)>=0?'+':''}${round(q.beta,3)}, -log₁₀P=${round(q.nlp,2)})${cx?' · <small>'+esc(cx)+'</small>':''}</li>`;
    }).join('')+`</ul>`);
  }
  if(m14Info.platforms&&m14Info.platforms.length){
   const cx=[m14Info.ir_r!=null?`IR r=${m14Info.ir_r}`:'',m14Info.sema_eff!=null?`Sema STEP1=${m14Info.sema_eff}`:'',m14Info.sema_wtind!=null?`Sema Wt-Indep=${m14Info.sema_wtind}`:'',m14Info.cd_hr!=null?`CD16yr HR=${m14Info.cd_hr}`:'',m14Info.cz67_n?`UKB67=${m14Info.cz67_n} dis`:'',m14Info.protage?'ProtAge204':'',m14Info.clock?`${m14Info.clock} Clock`:''].filter(Boolean).join(' · ');
   bits.push(`<p style="margin:4px 0;"><b>${L('Detected plasma platforms','实测检出血浆蛋白平台')}:</b> ${esc(m14Info.platforms.join(', '))}${m14Info.n_domains?` · <b>${m14Info.n_domains}/6 ${L('population domains','人群表型域')}</b>`:''}</p>`+(cx?`<p style="margin:4px 0;font-size:12.5px;color:#0f766e;">${esc(cx)}</p>`:''));
  }
  if(!bits.length) return '';
  return `<div style="margin-top:18px;padding:16px 18px;border-radius:14px;background:linear-gradient(135deg,#f0fdf6 0%,#f7fefb 100%);border:1px solid rgba(15,118,110,0.22);border-left:4px solid #0f766e;"><h3 style="margin-top:0;font-size:15px;font-family:var(--sans);font-weight:700;color:#0f5132;">${L('Population Plasma Proteome & UKB-PPP 54k pQTL (Module 14 · v2.2.0)','人群血浆蛋白组与 UKB-PPP 54k pQTL 证据（Module 14 · v2.2.0）')}</h3>${bits.join('')}</div>`;
 })();
 const m15Info=window.MOD15_DATA?.dossier_lookup?.[p.symbol]||null;
 const m15Block=(()=>{
  if(!m15Info) return '';
  const bivHtml=(m15Info.bivprom2&&m15Info.bivprom2.length)?`<p style="margin:6px 0 0;color:#4338ca;font-weight:700;">${L('ROT_EvoRegen PRC2 BivProm2 Regeneration Lock','ROT_EvoRegen PRC2 BivProm2 再生锁定层级')}: ${esc(m15Info.bivprom2.join(' · '))}</p>`:'';
  const stMap=s=>({'Fetal_Locked_Postnatal_Closed':L('Fetal-Locked (Postnatal Closed)','胎期锁闭（出生后关闭）'),'Adult_Gained_Postnatal_Open':L('Adult-Gained (Postnatal Open)','成人开启（出生后开放）'),'Constitutive_Open':L('Constitutive Open','持续开放'),'Constitutive_Closed':L('Closed','关闭')}[s]||s);
  return `<div style="margin-top:12px;padding:16px 18px;border-radius:14px;background:linear-gradient(135deg,#f5f3ff 0%,#faf9ff 100%);border:1px solid rgba(67,56,202,0.22);border-left:4px solid #4338ca;"><h3 style="margin-top:0;font-size:15px;font-family:var(--sans);font-weight:700;color:#3730a3;">${L('Human ENCODE Chromatin & ROT_EvoRegen Lock (Module 15 · v2.3.0)','人类 ENCODE 染色质锁与跨物种再生注释（Module 15 · v2.3.0）')}</h3><p style="margin:6px 0 0;font-size:13px;"><b>${L('Human Heart DNase (±2.5 kb)','人类心脏 DNase (±2.5 kb)')}:</b> ${esc(stMap(m15Info.heart_state))} &nbsp;·&nbsp; <b>${L('Human Liver DNase','人类肝脏 DNase')}:</b> ${esc(stMap(m15Info.liver_state))}</p>${bivHtml}</div>`;
 })();
 const metric=(k,v)=>`<div><small>${k}</small><b>${v}</b></div>`;
 const axes=['A','B'].map(d=>`<div><b>${d==='A'?L('Cardio to GI','心血管至胃肠肝'):L('GI to cardio','胃肠肝至心血管')}</b> ${p['is_gold'+d]?'<span class="gold">Gold</span>':''}<p>${axis(p,d)}</p>${p['dir'+d+'_fdr']!=null&&p['dir'+d+'_fdr']<.05?`<small>${p['dir'+d+'_prog'].replaceAll('_',' ')} · n = ${p['dir'+d+'_n']}</small>`:''}</div>`).join('');
 showDialog(`<div class="dossier"><div class="over">${p.host_track} · ${p.evo_tier.split(':')[0]} ${p.is_ms_peptidein?' · MS+':''}</div>
 <h2>${p.symbol}</h2><p class="sub">${p.ensg} · ${p.orf_id} · ${p.host_biotype}<br>${p.chrom}:${p.start}–${p.end} (${p.strand}) · ${p.evo_tier.split(':')[1]}</p>
 <div class="facts">${metric(L('Precursor','前体'),p.aa_len+' aa')}${metric(L('Mature','成熟肽'),p.mature_len+' aa')}${metric(L('SEP score','SEP 评分'),p.sep_score)}${metric(L('Specificity τ','组织特异性 τ'),p.tau54)}${metric(L('Priority','优先级'),p.max_score)}</div>
 <div class="row"><p><span class="sp">${L('Signal peptide','信号肽')} 1–${p.cleavage_site}</span> · <span class="mat">${L('Mature peptide','成熟肽')}</span></p><button id="copySeq" class="outline">${icon('copy',16)}${L('Copy mature sequence','复制成熟肽')}</button></div>
 <div class="sequence"><span class="sp">${p.aa_seq.slice(0,p.cleavage_site)}</span><span class="mat">${p.mature_seq}</span></div>
 <div class="duo axes">${axes}</div>${p.dirA_fdr===0||p.dirB_fdr===0?`<p class="note">* ${L('FDR reported as zero in the source.','原表中 FDR 记为 0。')}</p>`:''}
 <div class="duo"><div><h3>${L('Tissue expression','组织表达')}</h3><p class="note">GTEx v8 · ${L('Median TPM','中位 TPM')}</p>${expression(p)}</div>
 <div><h3>${L('Hydropathy','疏水性')}</h3><p class="note">Kyte–Doolittle · ${L('5-residue window','5 个残基滑动窗口')}</p>
 <canvas id="kdCanvas" width="480" height="176"></canvas>
 <p class="sub">Ribo-seq (CPM) · ${L('Heart','心脏')} ${p.heart_ribo??'—'} · ${L('Cardiac fibroblast','心脏成纤维细胞')} ${p.cf_ribo??'—'} · ${L('Liver','肝脏')} ${p.liver_ribo??'—'}</p>
 <p>${L('Cardiac cell type','心脏细胞类型')} · ${p.sc_ct||'—'} ${p.sc_ct?'('+p.sc_pct+'%)':''}</p>
 <p>${L('Spatial niche','空间区域')} · ${p.vis_niche||'—'}</p><p>${L('Mouse ortholog','小鼠直系同源基因')} · ${p.mouse_ortholog||'—'}</p></div></div>
 <h3>${L('Clinical cohorts','临床队列')}</h3><p class="note">${L('Disease vs. control','疾病组与对照组')} · log₂FC</p>
 ${clin.length?clin.map(([key,n])=>`<div class="clinical"><small>${key.replaceAll('_',' ')}</small><div><span style="width:${Math.abs(n)*48/Math.max(1,...clin.map(x=>Math.abs(x[1])))}%;${n<0?'right:50%;background:var(--gi)':'left:50%'}"></span></div><code>${n>0?'+':''}${round(n,3)}</code></div>`).join(''):`<p>${L('No cohort values in this record.','此记录没有队列数据。')}</p>`}
 ${m14Block}
 ${m15Block}
 ${p.construct?`<button class="outline" id="validation">${L('View validation data','查看验证资料')}</button>`:''}</div>`);
 drawHydropathyCanvas('kdCanvas',p.aa_seq,p.cleavage_site);
 $('#copySeq').onclick=()=>copyText(p.mature_seq,$('#copySeq'));
 if($('#validation'))$('#validation').onclick=()=>{
  $('#detail').close();$('#wetlabSelect').value=p.orf_uid;
  if(route==='wetlab'){renderWetlabStudio();window.scrollTo(0,0)}else location.hash='wetlab';
 };
}
async function copyText(str,b){
 const html=b.innerHTML;
 try{await navigator.clipboard.writeText(str);b.textContent=L('Copied','已复制')}
 catch{const t=document.createElement('textarea');b.after(t);t.value=str;t.select();if(document.execCommand('copy')){t.remove();b.textContent=L('Copied','已复制')}else b.textContent=L('Select and copy','选中后复制')}
 setTimeout(()=>b.innerHTML=html,1700);
}


const bundles=['evocardiogi_atlas_v1','mod6_convergence_rppa_v1_2','mod7_causal_firewalls_v1_5','mod8_epistasis_prm_v1_6','mod9_stoich_skyline_v1_7','mod10_network_sop_v1_8','mod11_firewall_eat_qpcr_v1_9','mod12_spatial_hippo_96well_v2_0','mod13_chamber_pancreas_translation_invivo_v2_1','mod14_ukbppp_plasma_pqtl_v2_2','mod15_evoregen_chromatin_v2_3'];
function assetPath(name){return window.embeddedURL?window.embeddedURL(name):resources+name}
function files(){
 $('#page').innerHTML=pageTitle(L('Download the public data, browse the figures or cite the original release.','下载公开数据、浏览研究图表或引用原始版本。'))+
 `<div class="downloads"><div><h3>${L('Atlas data','图谱数据')}</h3><p class="sub">${L('1,258 hosts · 36 tissue pairs · 56 Tier-1 pQTLs · 46 human ENCODE chromatin tracks','1,258 个宿主 · 36 个组织组合 · 56 条 Tier-1 pQTL · 46 套人类 ENCODE 染色质轨道')}</p>
 <div class="actions"><button class="mainbtn" id="core">JSON</button><button class="outline" id="allCsv">CSV</button><a class="outline" href="${assetPath('pepatlas.sqlite')}" download="pepatlas.sqlite">SQLite</a></div>
 <details><summary>${L('All JSON files','全部 JSON 文件')}</summary>${bundles.map(x=>`<a class="link" href="${assetPath('data/'+x+'.json')}" download="${x}.json">${x}.json</a>`).join('')}</details></div>
 <div><h3>${L('Citation','引用')}</h3><p class="sub">Yu, Z. (2026). EvoCardioGI-PepAtlas, v2.3.0. <a class="link" href="https://doi.org/10.5281/zenodo.25224068" target="_blank" rel="noopener">DOI: 10.5281/zenodo.25224068</a> · <a class="link" href="${original}" target="_blank" rel="noopener">${L('Official portal','官方网站')}</a></p>
 <p>${L('Data & figures','数据与图表')} · CC BY 4.0 &nbsp; ${L('Code','代码')} · MIT</p>
 <p class="note">${L('Modular web atlas and normalized SQLite release (17 tables, 2 views) including Module 14 UKB-PPP 54k pQTLs & Module 15 ROT_EvoRegen human ENCODE chromatin lock tables.','模块化交互图谱与规范化 SQLite 公开数据库（17 表 2 视图），集成 Module 14 UKB-PPP 54k pQTL 与 Module 15 人类 ENCODE 再生染色质锁表。')}</p><a class="link" href="${assetPath('CITATION.cff')}" download="CITATION.cff">CITATION.cff</a> &nbsp; <a class="link" href="${repoURL}/blob/main/LICENSE" target="_blank" rel="noopener">${L('License','许可协议')}</a></div></div>
 <h2>${L('Research figures','研究图表')}</h2><div class="gallery">${figs.map((f,i)=>`<div><button data-pic="${i}"><img loading="lazy" src="${assetPath('figures/'+f.fn)}" alt="${esc(L(f.en_t,f.zh_t))}"><span>${esc(L(f.en_t,f.zh_t))}</span></button><div class="actions"><a href="${assetPath('figures/'+f.fn)}" target="_blank" rel="noopener" class="link">PNG</a>${i>=12?`<a class="link" href="${assetPath('figures/'+f.fn.replace('.png','.pdf'))}" target="_blank" rel="noopener">PDF</a>`:''}${i>=18?`<a class="link" href="${assetPath('figures/'+f.fn.replace('.png','.svg'))}" target="_blank" rel="noopener">SVG</a>`:''}</div></div>`).join('')}</div>`;
 $('#core').onclick=()=>download(bundles[0]+'.json',JSON.stringify(DATA),'application/json');
 $('#allCsv').onclick=()=>exportCSV(peptide,Object.keys(peptide[0]).filter(k=>!['clin','sc_prof','org_tpm','construct'].includes(k)),'peptide-hosts');
 $$('.gallery button').forEach(b=>b.onclick=()=>{
  const f=figs[Number(b.dataset.pic)];openLightbox(assetPath('figures/'+f.fn));$('.plate').insertAdjacentHTML('beforeend',`<h3>${esc(L(f.en_t,f.zh_t))}</h3><p class="sub">${esc(L(f.en_d,f.zh_d))}</p>`);
 });
}
function advanced(){
 $('#page').innerHTML=pageTitle(L('Original v2 analysis modules. Reported associations and predictions are exploratory.','原版 v2 分析模块。关联结果与预测仅用于探索性研究。'))+
 `<div class="switches">${sections.map(x=>`<a href="#${x}" aria-current="${x===route?'page':'false'}">${labels()[x]}</a>`).join('')}</div>`;
 $('#view-'+route).hidden=false;
 $$('[data-i18n]').forEach(el=>{const t=I18N[currentLang][el.dataset.i18n];if(t)el.textContent=t.replace(/^⬇\s*/,'')});
 if(route==='wetlab')renderWetlabStudio();
 if(route==='kinome')renderMod5KinomeTab();
 if(route==='convergence'){
  [renderMod6ConvergenceTab,renderMod7FirewallBlock,renderMod8EpistasisPrmBlock,renderMod9StoichSkylineBlock,renderMod10NetworkSopBlock,renderMod11FirewallEatQpcrBlock,renderMod12SpatialHippo96WellBlock].forEach(f=>f());
 }
 if(route==='plasma')renderMod14PlasmaPqtlTab();
 if(route==='evoregen')renderMod15EvoRegenTab();
}
function render(){
 document.documentElement.lang=L('en','zh-CN');
 const key=location.hash.slice(1);route=Object.hasOwn(labels(),key)?key:'home';
 document.title=labels()[route]+' · EvoCardioGI-PepAtlas';
 navigation();$$('.advanced').forEach(el=>el.hidden=true);
 const panels={home,search:searchPage,map:organMap,feedback,resources:files};
 (panels[route]||advanced)();
}
function closeMenus(){
 $('.submenu').hidden=true;$('#analysisBtn').setAttribute('aria-expanded','false');
 $('#primary').classList.remove('open');$('#hamburger').setAttribute('aria-expanded','false');
}
document.addEventListener('click',e=>{
 const t=e.target;
 if(t===$('#detail')){const r=t.getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)t.close()}
 if(!t.closest('#mast')||t.closest('a'))closeMenus();
 else if(!t.closest('.dropdown')){$('.submenu').hidden=true;$('#analysisBtn').setAttribute('aria-expanded','false')}
 if(t.closest('a[href="#search"]')){filters=emptyFilter();pageNo=0;if(route==='search'){searchPage();window.scrollTo(0,0)}}
 const el=t.closest('[data-gene],[data-id],[data-feature],[data-open]');
 if(!el)return;
 const d=el.dataset;
 if(d.id||d.open)profile(byID.get(d.id||d.open));
 if(d.gene)searchFor({q:d.gene});
 if(d.feature){feature=d.feature;drawFeature()}
});
document.addEventListener('keydown',e=>{
 if(e.key==='Escape')closeMenus();
 if(e.key==='/'&&!e.ctrlKey&&!e.metaKey&&!$('#detail').open&&!e.target.matches('input,textarea,select')){
  const q=$('#homeQ')||$('#keyword')||$('#lq');if(q){e.preventDefault();q.focus()}
 }
});
window.addEventListener('hashchange',()=>{$('#detail').close();pageNo=0;render();window.scrollTo(0,0)});
try{if(!urlLang&&localStorage.getItem('pepLanguage')==='zh')currentLang='zh'}catch{}
initWetlabStudio();
render();

