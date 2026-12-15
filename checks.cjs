
// Offline dataset and renderer regression checks. No browser or third-party runtime needed.
const fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const root=fs.existsSync(path.join(__dirname,'dist'))?path.join(__dirname,'dist'):__dirname;
const read=name=>fs.readFileSync(path.join(root,name),'utf8'), html=read('index.html');
const assert=require('node:assert/strict');
const nodes=new Map();
function getNode(k){
 if(!nodes.has(k))nodes.set(k,{value:'',hidden:false,innerHTML:'',style:{},classList:{toggle(){}},showModal(){},getContext(){return new Proxy({},{get(){return ()=>{}}})}});
 return nodes.get(k);
}
const context=vm.createContext({URLSearchParams,location:{hash:'',search:''},document:{querySelector:getNode,querySelectorAll:()=>[],getElementById:k=>getNode('#'+k),documentElement:{},addEventListener(){}},addEventListener(){},setTimeout(){},console,assert,read});
context.window=context;
for(const [_,f] of html.matchAll(/<script src="([^"]+)"/g)){
 const source=read(f);
 if(f.includes('/assets/')){
  const a=/^\s*window\.(\w+)\s*=\s*([\s\S]+)$/.exec(source);
  context[a[1]]=JSON.parse(a[2].trim().replace(/;$/,''));
 }else vm.runInContext(source,context,{filename:f});
}
vm.runInContext(`{
assert.equal(JSON.stringify(DATA),JSON.stringify(JSON.parse(read('data/evocardiogi_atlas_v1.json'))));
assert.equal(filtered().length,1258);
const find=spec=>filtered({...emptyFilter(),...spec});
assert.equal(find({q:'EIF2AK3'}).length,2);
assert.equal(find({q:'ppp1r14b-as1'}).length,1);
assert.equal(find({q:'c1riboseqorf1648'})[0].symbol,'S1PR1-DT');
assert.equal(find({q:'ENSG00000225938'})[0].symbol,'S1PR1-DT');
assert.equal(find({q:'qslvalrshpg'})[0].symbol,'S1PR1-DT');
assert.equal(find({q:'__not_a_gene__'}).length,0);
assert.equal(find({scope:'gold'}).length,110);
assert.equal(find({scope:'gold',dir:'A'}).length,49);
assert.equal(find({scope:'gold',dir:'B'}).length,62);
assert.equal(find({proof:'ms'}).length,13);
assert.equal(loopList().length,350);loopGold=true;assert.equal(loopList().length,180);
for(const d of ['A','B'])for(const {cv:c,gi:g} of pairs){
 const list=find({scope:'track',pair:c+'|'+g,dir:d});
 const matches=peptide.filter(p=>p.host_track==='Track-A'&&p['dir'+d+'_src']===(d==='A'?c:g)&&p['dir'+d+'_tgt']===(d==='A'?g:c)&&p['dir'+d+'_fdr']!=null&&p['dir'+d+'_fdr']<.05);
 assert.equal(list.length,matches.length);
}
assert.equal(figs.length,20);
for(const f of figs)read('figures/'+f.fn);
for(const file of bundles)JSON.parse(read('data/'+file+'.json'));
assert.equal(MOD14_DATA.pillar3_pqtl_firewall.tier1_isolated_pqtls.length,56);
assert.equal(MOD14_DATA.pillar1_blindspot_audit.platform_table.length,7);
assert.equal(MOD15_DATA.pillar4_threeway_bivprom2_plasma_bridges.length,29);
assert.equal(MOD15_DATA.pillar1_encode_chromatin_dynamics.organ_summary.length,18);
for(currentLang of ['zh','en']){
 for(const k of Object.keys(labels())){
  location.hash='#'+k;render();assert.ok($('#page').innerHTML.length>40,k);
  if(k==='map'){
   assert.equal(($('#page').innerHTML.match(/class="tile"/g)||[]).length,36);
   assert.ok($('#page').innerHTML.includes('class="arcwrap"'));
  }
  if(k==='home')assert.ok($('#featurebox').innerHTML.includes('PPP1R14B-AS1'));
  if(k==='plasma'){
   assert.ok($('#mod14DynamicTable').innerHTML.includes('LINC02987'));
   assert.ok($('#mod14DynamicTable').innerHTML.includes('GIP'));
   assert.ok($('#mod14CausalSvgWrap').innerHTML.includes('<svg'));
  }
  if(k==='evoregen'){
   assert.ok($('#mod15DynamicTable').innerHTML.includes('GAS1'));
   assert.ok($('#mod15DynamicTable').innerHTML.includes('PITX2'));
  }
 }
 for(const p of peptide){
  profile(p);assert.ok($('#detail').innerHTML.includes(p.ensg));
  assert.ok(!$('#detail').innerHTML.includes('NaN'));
  if(p.symbol==='LINC02987'){
   assert.ok($('#detail').innerHTML.includes('rs141825592'));
   assert.ok($('#detail').innerHTML.includes('GIP'));
  }
  if(p.symbol==='GAS1'){
   assert.ok($('#detail').innerHTML.includes('Top-24 Closing'));
  }
 }
}
console.log('All ten views (incl. Organ SVG Arc, Module 14 Plasma/pQTL SVG & Module 15 EvoRegen Chromatin) in both languages, 1,258 profiles, 20 figures and 11 JSON bundles passed.');
}`,context);

