// Offline NAR Database Issue regression suite for EvoCardioGI-PepAtlas v2.3.0.
// Zero third-party dependencies — Node.js 20+ built-ins only. Compatible with GitHub Actions `node checks.cjs`.
'use strict';

const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');
const assert = require('node:assert/strict');

const root = fs.existsSync(path.join(__dirname, 'dist')) ? path.join(__dirname, 'dist') : __dirname;
const resolveFile = rel => path.join(root, rel.replace(/^\.\//, ''));
const read = rel => fs.readFileSync(resolveFile(rel), 'utf8');

const html = read('index.html');

// ==================== 1. HTML, Subpath Safety, JSON-LD & CSS Structural Invariants ====================
const ROOT_REL_PATTERNS = [
  /["']\/assets\//g,
  /["']\/data\//g,
  /["']\/figures\//g,
  /\b(?:href|src)="\/(?!\/)[^"]*"/g
];
for (const re of ROOT_REL_PATTERNS) {
  const hits = html.match(re);
  assert.equal(hits, null, `Root-relative URL found in index.html (${re}): ${hits}`);
}

const htmlIds = [...html.matchAll(/\bid="([^"]+)"/g)].map(m => m[1]);
const seenIds = new Set();
for (const id of htmlIds) {
  assert.ok(!seenIds.has(id), `Duplicate id="${id}" in index.html`);
  seenIds.add(id);
}

for (const [, attr, ref] of html.matchAll(/\b(href|src)="([^"]+)"/g)) {
  if (/^(?:https?:|mailto:|#|javascript:)/i.test(ref)) continue;
  assert.ok(!ref.startsWith('/'), `Subpath-unsafe ${attr}="${ref}" in index.html`);
  const target = resolveFile(ref);
  assert.ok(fs.existsSync(target) && fs.statSync(target).isFile(), `Missing local asset for ${attr}="${ref}" (${target})`);
}

const ldMatch = /<script\s+type="application\/ld\+json">([\s\S]*?)<\/script>/.exec(html);
assert.ok(ldMatch, 'Missing JSON-LD Bioschemas block in index.html');
const ldObj = JSON.parse(ldMatch[1]);
const ldDataset = (ldObj['@graph'] || []).find(n => n['@type'] === 'Dataset');
assert.ok(ldDataset && ldDataset.version === '2.3.0', 'JSON-LD Dataset v2.3.0 metadata missing');

for (const cssFile of ['atlas.css', 'analysis.css']) {
  const css = read(cssFile);
  assert.equal(css.match(/url\(\s*["']?\/(?!\/)[^)"']+/g), null, `Root-relative url() in ${cssFile}`);
  const opens = (css.match(/\{/g) || []).length;
  const closes = (css.match(/\}/g) || []).length;
  assert.equal(opens, closes, `Unbalanced braces in ${cssFile} (${opens} vs ${closes})`);
}

// ==================== 2. All 12 data/*.json Strict Parse & 11 assets/*_data.js Deep-Diff Parity ====================
const EXPECTED_JSON_FILES = [
  'evocardiogi_atlas_v1.json',
  'mod5_kinome_v1_1.json',
  'mod6_convergence_rppa_v1_2.json',
  'mod7_causal_firewalls_v1_5.json',
  'mod8_epistasis_prm_v1_6.json',
  'mod9_stoich_skyline_v1_7.json',
  'mod10_network_sop_v1_8.json',
  'mod11_firewall_eat_qpcr_v1_9.json',
  'mod12_spatial_hippo_96well_v2_0.json',
  'mod13_chamber_pancreas_translation_invivo_v2_1.json',
  'mod14_ukbppp_plasma_pqtl_v2_2.json',
  'mod15_evoregen_chromatin_v2_3.json'
];

const JSON_TO_ASSET_MIRROR = {
  'evocardiogi_atlas_v1.json': 'assets/atlas_data.js',
  'mod5_kinome_v1_1.json': 'assets/mod5_kinome_data.js',
  'mod6_convergence_rppa_v1_2.json': 'assets/mod6_convergence_rppa_data.js',
  'mod7_causal_firewalls_v1_5.json': 'assets/mod7_causal_firewalls_data.js',
  'mod8_epistasis_prm_v1_6.json': 'assets/mod8_epistasis_prm_data.js',
  'mod9_stoich_skyline_v1_7.json': 'assets/mod9_stoich_skyline_data.js',
  'mod10_network_sop_v1_8.json': 'assets/mod10_network_sop_data.js',
  'mod11_firewall_eat_qpcr_v1_9.json': 'assets/mod11_firewall_eat_qpcr_data.js',
  'mod12_spatial_hippo_96well_v2_0.json': 'assets/mod12_spatial_hippo_96well_data.js',
  'mod14_ukbppp_plasma_pqtl_v2_2.json': 'assets/mod14_ukbppp_plasma_pqtl_data.js',
  'mod15_evoregen_chromatin_v2_3.json': 'assets/mod15_evoregen_chromatin_data.js'
};

function assertFiniteNumbers(val, label) {
  if (typeof val === 'number') {
    assert.ok(Number.isFinite(val), `Non-finite number (${val}) in ${label}`);
  } else if (Array.isArray(val)) {
    for (let i = 0; i < val.length; i++) assertFiniteNumbers(val[i], `${label}[${i}]`);
  } else if (val && typeof val === 'object') {
    for (const [k, v] of Object.entries(val)) assertFiniteNumbers(v, `${label}.${k}`);
  }
}

const actualJsonFiles = fs.readdirSync(resolveFile('data')).filter(f => f.endsWith('.json')).sort();
assert.deepStrictEqual(actualJsonFiles, [...EXPECTED_JSON_FILES].sort(), 'data/*.json inventory mismatch');

const parsedJsonByFile = new Map();
for (const jf of EXPECTED_JSON_FILES) {
  const raw = read('data/' + jf);
  // Node JSON.parse strictly conforms to RFC 8259 (rejects NaN / Infinity / -Infinity).
  const obj = JSON.parse(raw);
  assertFiniteNumbers(obj, 'data/' + jf);
  parsedJsonByFile.set(jf, obj);
}

// ==================== 3. Headless VM DOM Harness & Script Loading ====================
const nodes = new Map();
function makeNode(key) {
  const attrs = new Map();
  const classes = new Set();
  const node = {
    id: key.replace(/^#/, ''),
    value: '',
    hidden: false,
    innerHTML: '',
    textContent: '',
    disabled: false,
    open: false,
    style: {},
    dataset: {},
    options: [],
    classList: {
      add(c) { classes.add(c); },
      remove(c) { classes.delete(c); },
      toggle(c, force) {
        if (force === undefined) {
          if (classes.has(c)) { classes.delete(c); return false; }
          classes.add(c);
          return true;
        }
        if (force) classes.add(c);
        else classes.delete(c);
        return Boolean(force);
      },
      contains(c) { return classes.has(c); }
    },
    setAttribute(k, v) { attrs.set(k, String(v)); },
    getAttribute(k) { return attrs.has(k) ? attrs.get(k) : null; },
    addEventListener() {},
    showModal() { node.open = true; },
    close() { node.open = false; },
    focus() {},
    click() {},
    remove() {},
    scrollIntoView() {},
    contains() { return false; },
    getContext() {
      return new Proxy({}, {
        get: (_, prop) => prop === 'measureText' ? (t => ({ width: String(t).length * 6 })) : () => {}
      });
    }
  };
  return node;
}

function getNode(k) {
  if (!nodes.has(k)) nodes.set(k, makeNode(k));
  return nodes.get(k);
}

// Hydrate initial <select> options and #seqPredInput textarea default from index.html
for (const m of html.matchAll(/<select\b[^>]*\bid="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g)) {
  const sel = getNode('#' + m[1]);
  sel.options = [...m[2].matchAll(/<option\b[^>]*\bvalue="([^"]*)"[^>]*>([\s\S]*?)<\/option>/g)].map(o => ({
    value: o[1],
    textContent: o[2],
    getAttribute() { return null; }
  }));
  if (sel.options.length) sel.value = sel.options[0].value;
}
const taMatch = /<textarea\b[^>]*\bid="seqPredInput"[^>]*>([\s\S]*?)<\/textarea>/.exec(html);
if (taMatch) getNode('#seqPredInput').value = taMatch[1];

const docListeners = {};
const blobExports = [];

const context = vm.createContext({
  URLSearchParams,
  Blob: class Blob { constructor(parts, opts) { this.parts = parts; this.opts = opts; } },
  URL: {
    createObjectURL(blob) { blobExports.push(blob); return 'blob:checks-mock'; },
    revokeObjectURL() {}
  },
  location: { hash: '', search: '', pathname: '/EvoCardioGI-PepAtlas/', origin: 'https://yuzy1996.github.io' },
  history: { replaceState() {} },
  document: {
    querySelector: getNode,
    querySelectorAll: () => [],
    getElementById: k => getNode('#' + k),
    documentElement: { lang: 'en' },
    title: '',
    body: { appendChild() {}, append() {}, removeChild() {} },
    createElement: tag => makeNode(tag),
    addEventListener(ev, fn) { (docListeners[ev] = docListeners[ev] || []).push(fn); }
  },
  addEventListener() {},
  setTimeout() {},
  clearTimeout() {},
  console,
  assert,
  read,
  fs,
  resolveFile
});
context.window = context;

const loadedAssetMirrors = new Map();
for (const [, f] of html.matchAll(/<script\s+src="([^"]+)"/g)) {
  const rel = f.replace(/^\.\//, '');
  const source = read(rel);
  if (rel.startsWith('assets/')) {
    const a = /^\s*window\.(\w+)\s*=\s*([\s\S]+)$/.exec(source);
    assert.ok(a, `Unexpected JS mirror format in ${rel}`);
    const parsed = JSON.parse(a[2].trim().replace(/;$/, ''));
    assertFiniteNumbers(parsed, rel);
    context[a[1]] = parsed;
    loadedAssetMirrors.set(rel, parsed);
  } else {
    vm.runInContext(source, context, { filename: rel });
  }
}

// Verify all 11 assets/*_data.js mirrors match their data/*.json files with 0 deep diffs
assert.equal(loadedAssetMirrors.size, Object.keys(JSON_TO_ASSET_MIRROR).length, 'Expected 11 assets/*_data.js mirrors in index.html');
for (const [jf, af] of Object.entries(JSON_TO_ASSET_MIRROR)) {
  assert.ok(loadedAssetMirrors.has(af), `Missing <script src="./${af}"> in index.html`);
  assert.deepStrictEqual(
    loadedAssetMirrors.get(af),
    parsedJsonByFile.get(jf),
    `Deep diff between data/${jf} and ${af}`
  );
}

// ==================== 4. Banned Token Scanner (Routes, Submodes, Dossiers, Wetlab, HTML) ====================
const BANNED_TOKENS = [
  { name: 'undefined', re: /\bundefined\b/ },
  { name: 'NaN', re: /\bNaN\b/ },
  { name: 'AUC=0.000', re: /AUC\s*=\s*0\.000/i },
  { name: 'Core-6 NSFC', re: /Core-6 NSFC/i },
  { name: '青基首选', re: /青基首选/ },
  { name: 'ROT_EvoRegen', re: /ROT_EvoRegen/ },
  { name: '胎期锁闭', re: /胎期锁闭/ },
  { name: 'raw unescaped <LLOQ', re: /<LLOQ\b/ }
];

function assertNoBanned(label, text) {
  const s = String(text || '');
  for (const { name, re } of BANNED_TOKENS) {
    if (re.test(s)) {
      const snippet = s.match(new RegExp('.{0,40}' + re.source + '.{0,40}', re.flags));
      assert.fail(`Leaked banned token [${name}] in ${label}: ${snippet ? snippet[0] : ''}`);
    }
  }
}
context.assertNoBanned = assertNoBanned;
assertNoBanned('index.html', html);

// ==================== 5. Run Comprehensive In-Context Regression Assertions ====================
vm.runInContext(`{
  // --- Core Dataset, Filter & Organ-Pair Invariants ---
  assert.equal(bundles.length, 12, 'atlas.js bundles must list all 12 JSON files');
  assert.ok(bundles.includes('mod5_kinome_v1_1'), 'bundles must include mod5_kinome_v1_1');
  for (const file of bundles) JSON.parse(read('data/' + file + '.json'));

  assert.equal(filtered().length, 1258);
  assert.equal(peptide.filter(p => p.host_track === 'Track-A').length, 265);
  assert.equal(peptide.filter(p => p.host_track === 'Track-B').length, 993);
  const find = spec => filtered({ ...emptyFilter(), ...spec });
  assert.equal(find({ q: 'EIF2AK3' }).length, 2);
  assert.equal(find({ q: 'ppp1r14b-as1' }).length, 1);
  assert.equal(find({ q: 'c1riboseqorf1648' })[0].symbol, 'S1PR1-DT');
  assert.equal(find({ q: 'ENSG00000225938' })[0].symbol, 'S1PR1-DT');
  assert.equal(find({ q: 'qslvalrshpg' })[0].symbol, 'S1PR1-DT');
  assert.equal(find({ q: '__not_a_gene__' }).length, 0);
  assert.equal(find({ scope: 'gold' }).length, 110);
  assert.equal(find({ scope: 'gold', dir: 'A' }).length, 49);
  assert.equal(find({ scope: 'gold', dir: 'B' }).length, 62);
  assert.equal(find({ proof: 'ms' }).length, 13);
  assert.equal(loopList().length, 350);
  loopGold = true;
  assert.equal(loopList().length, 180);
  loopGold = false;

  for (const d of ['A', 'B']) {
    for (const { cv: c, gi: g } of pairs) {
      const list = find({ scope: 'track', pair: c + '|' + g, dir: d });
      const matches = peptide.filter(p =>
        p.host_track === 'Track-A' &&
        p['dir' + d + '_src'] === (d === 'A' ? c : g) &&
        p['dir' + d + '_tgt'] === (d === 'A' ? g : c) &&
        p['dir' + d + '_fdr'] != null && p['dir' + d + '_fdr'] < 0.05
      );
      assert.equal(list.length, matches.length);
    }
  }

  assert.equal(MOD14_DATA.pillar3_pqtl_firewall.tier1_isolated_pqtls.length, 56);
  assert.equal(MOD14_DATA.pillar1_blindspot_audit.platform_table.length, 7);
  assert.equal(MOD14_DATA.pillar2_population_convergence.top_convergent_proteins.length, 50);
  assert.equal(MOD15_DATA.pillar4_threeway_bivprom2_plasma_bridges.length, 29);
  assert.equal(MOD15_DATA.pillar1_encode_chromatin_dynamics.organ_summary.length, 18);
  assert.equal(MOD15_DATA.alphagenome_p7g_proximal_seps.length, 29);

  // --- All 20 Figures + Declared PDF & SVG Files on Disk ---
  assert.equal(figs.length, 20);
  const declaredFigFiles = new Set();
  let declaredPdfCount = 0, declaredSvgCount = 0;
  for (const f of figs) {
    const pngPath = resolveFile('figures/' + f.fn);
    assert.ok(fs.existsSync(pngPath) && fs.statSync(pngPath).size > 10000, 'Missing/empty PNG: ' + f.fn);
    declaredFigFiles.add(f.fn);
    const fmts = figFormats(f);
    if (fmts.pdf) {
      declaredPdfCount++;
      const pdfName = f.fn.replace(/\\.png$/, '.pdf');
      const pdfPath = resolveFile('figures/' + pdfName);
      assert.ok(fs.existsSync(pdfPath) && fs.statSync(pdfPath).size > 1000, 'Missing/empty PDF: ' + pdfName);
      declaredFigFiles.add(pdfName);
    }
    if (fmts.svg) {
      declaredSvgCount++;
      const svgName = f.fn.replace(/\\.png$/, '.svg');
      const svgPath = resolveFile('figures/' + svgName);
      assert.ok(fs.existsSync(svgPath) && fs.statSync(svgPath).size > 1000, 'Missing/empty SVG: ' + svgName);
      declaredFigFiles.add(svgName);
    }
  }
  assert.equal(declaredPdfCount, 17, 'Expected 17 declared Arial Type-42 PDF figures');
  assert.equal(declaredSvgCount, 2, 'Expected 2 declared SVG figures (Fig18-Fig19)');
  const diskFigFiles = fs.readdirSync(resolveFile('figures')).filter(n => /\\.(?:png|pdf|svg)$/i.test(n) && !n.startsWith('._'));
  assert.deepStrictEqual([...diskFigFiles].sort(), [...declaredFigFiles].sort(), 'figures/ disk files mismatch declared figs[]');

  // --- All 10 Routes x Both Languages (en, zh) + Semantic <h1> + Zero Banned Tokens ---
  const routeKeys = Object.keys(labels());
  assert.equal(routeKeys.length, 10);
  for (const lang of ['en', 'zh']) {
    currentLang = lang;
    for (const k of routeKeys) {
      location.hash = '#' + k;
      render();
      const pageHtml = $('#page').innerHTML;
      assert.ok(pageHtml.length > 40, lang + ' #' + k + ' rendered empty');
      const h1Matches = pageHtml.match(/<h1\\b[^>]*>[\\s\\S]+?<\\/h1>/g) || [];
      assert.equal(h1Matches.length, 1, lang + ' #' + k + ' must contain exactly one semantic <h1>');
      assertNoBanned(lang + ' #' + k + ' #page', pageHtml);

      if (k === 'home') {
        assert.ok($('#featurebox').innerHTML.includes('PPP1R14B-AS1'));
        assertNoBanned(lang + ' #home #featurebox', $('#featurebox').innerHTML);
      }
      if (k === 'map') {
        assert.equal((pageHtml.match(/class="tile"/g) || []).length, 36);
        assert.ok(pageHtml.includes('class="arcwrap"'));
        assert.ok(pageHtml.includes('class="map-colorbar"'));
        assert.ok(pageHtml.includes('id="organFlowSvg"'));
        assert.ok(pageHtml.includes('id="arcArrowA"') && pageHtml.includes('id="arcArrowB"'));
      }
      if (k === 'kinome') {
        assertNoBanned(lang + ' #kinome #mod5SummaryGrid', $('#mod5SummaryGrid').innerHTML);
        assertNoBanned(lang + ' #kinome #seqPredOut', $('#seqPredOut').innerHTML);
      }
      if (k === 'convergence') {
        assertNoBanned(lang + ' #convergence #mod6KpiGrid', $('#mod6KpiGrid').innerHTML);
        assertNoBanned(lang + ' #convergence #mod6XgbTable', $('#mod6XgbTable').innerHTML);
        assertNoBanned(lang + ' #convergence #mod6RppaTable', $('#mod6RppaTable').innerHTML);
        assertNoBanned(lang + ' #convergence #mod6SurvTable', $('#mod6SurvTable').innerHTML);
      }
      if (k === 'plasma') {
        assert.ok($('#mod14DynamicTable').innerHTML.includes('LINC02987'));
        assert.ok($('#mod14DynamicTable').innerHTML.includes('GIP'));
        assert.ok($('#mod14CausalSvgWrap').innerHTML.includes('<svg'));
        assertNoBanned(lang + ' #plasma #mod14KpiGrid', $('#mod14KpiGrid').innerHTML);
        assertNoBanned(lang + ' #plasma #mod14CausalSvgWrap', $('#mod14CausalSvgWrap').innerHTML);
        assertNoBanned(lang + ' #plasma #mod14SubNote', $('#mod14SubNote').innerHTML);
        assertNoBanned(lang + ' #plasma #mod14DynamicTable', $('#mod14DynamicTable').innerHTML);
        assertNoBanned(lang + ' #plasma #mod14ProvenanceFoot', $('#mod14ProvenanceFoot').innerHTML);
      }
      if (k === 'evoregen') {
        assert.ok($('#mod15DynamicTable').innerHTML.includes('GAS1'));
        assert.ok($('#mod15DynamicTable').innerHTML.includes('PITX2'));
        assertNoBanned(lang + ' #evoregen #mod15KpiGrid', $('#mod15KpiGrid').innerHTML);
        assertNoBanned(lang + ' #evoregen #mod15SubNote', $('#mod15SubNote').innerHTML);
        assertNoBanned(lang + ' #evoregen #mod15DynamicTable', $('#mod15DynamicTable').innerHTML);
      }
      if (k === 'wetlab') {
        assertNoBanned(lang + ' #wetlab #wetlabDetailArea', $('#wetlabDetailArea').innerHTML);
      }
      if (k === 'resources') {
        for (const b of bundles) assert.ok(pageHtml.includes(b + '.json'), 'Missing bundle link in #resources: ' + b);
        assert.equal((pageHtml.match(/data-pic="/g) || []).length, 20, '#resources gallery must render 20 figures');
      }
    }

    // --- All 40 Mod 5-15 Interactive Submodes x Both Languages (covers all 28+ submodes) ---
    let submodeRuns = 0;
    for (const dirMode of ['all', 'B', 'A', 'rec']) {
      filterMod5Triads(dirMode, '');
      const h = $('#mod5SummaryGrid').innerHTML;
      assert.ok(h.length > 200, lang + ' Mod5 triad filter ' + dirMode + ' empty');
      assertNoBanned(lang + ' Mod5:' + dirMode, h);
      submodeRuns++;
    }
    filterMod5Triads('all', '');

    const expectedXgbCounts = {
      all: 36,
      Zero_Shot_Cross_Organ_Stress_Transfer: 26,
      Within_Cohort_5Fold_CV: 6,
      Same_Organ_Cross_Cohort_Transfer: 4
    };
    $('#mod6RppaSearch').value = '';
    for (const [reg, expRows] of Object.entries(expectedXgbCounts)) {
      $('#mod6XgbFilter').value = reg;
      renderMod6ConvergenceTab();
      const xHtml = $('#mod6XgbTable').innerHTML;
      const rHtml = $('#mod6RppaTable').innerHTML;
      const sHtml = $('#mod6SurvTable').innerHTML;
      assert.equal((xHtml.match(/<tr>/g) || []).length - 1, expRows, lang + ' Mod6 XGB row count mismatch for ' + reg);
      assert.equal((rHtml.match(/<tr>/g) || []).length - 1, 144, lang + ' Mod6 RPPA must render all 144 rows');
      assertNoBanned(lang + ' Mod6:' + reg, xHtml + rHtml + sHtml);
      submodeRuns++;
    }
    $('#mod6XgbFilter').value = 'all';

    const modSubmodes = [
      ['mod7ViewMode', ['purity', 'delong', 'etiology', 'ablation'], renderMod7FirewallBlock, '#mod7DynamicTable'],
      ['mod8ViewMode', ['epistasis', 'prm_primers', 'ontogeny', 'clinical'], renderMod8EpistasisPrmBlock, '#mod8DynamicTable'],
      ['mod9ViewMode', ['stoich_effectors', 'skyline_pk', 'birth_crispr', 'visium_dca_pfi'], renderMod9StoichSkylineBlock, '#mod9DynamicTable'],
      ['mod10ViewMode', ['sop_24', 'dev_eisenberg', 'multivar_cox', 'loops_init'], renderMod10NetworkSopBlock, '#mod10DynamicTable'],
      ['mod11ViewMode', ['qpcr_16', 'drug_targets', 'eat_splice', 'blood_normal'], renderMod11FirewallEatQpcrBlock, '#mod11DynamicTable'],
      ['mod12ViewMode', ['blueprint_32', 'mito_prosp', 'rppa_triad', 'spatial_te'], renderMod12SpatialHippo96WellBlock, '#mod12DynamicTable'],
      ['mod14ViewMode', ['tier1_pqtl', 'blindspot', 'convergence', 'rare_exwas'], renderMod14PlasmaPqtlTab, '#mod14DynamicTable'],
      ['mod15ViewMode', ['threeway', 'tier1_encode', 'chromatin_organs', 'bivprom2_perms'], renderMod15EvoRegenTab, '#mod15DynamicTable']
    ];
    $('#mod14Search').value = '';
    $('#mod15Search').value = '';
    for (const [selId, modes, renderFn, tblId] of modSubmodes) {
      for (const m of modes) {
        $('#' + selId).value = m;
        renderFn();
        const tblHtml = $(tblId).innerHTML;
        assert.ok(tblHtml.length > 150, lang + ' ' + selId + ':' + m + ' rendered empty');
        assertNoBanned(lang + ' ' + selId + ':' + m, tblHtml);
        if (selId === 'mod8ViewMode' && m === 'ontogeny') {
          assert.ok(tblHtml.includes('21.31%'), lang + ' Mod8 ontogeny missing real 21.31% metric');
        }
        if (selId === 'mod8ViewMode' && m === 'clinical') {
          assert.ok(tblHtml.includes('0.819') && tblHtml.includes('0.779'), lang + ' Mod8 clinical missing real 0.819/0.779 ancestry AUCs');
        }
        if (selId === 'mod12ViewMode' && m === 'blueprint_32') {
          assert.ok(tblHtml.includes('&lt;LLOQ'), lang + ' Mod12 blueprint_32 must HTML-escape <LLOQ as &lt;LLOQ');
        }
        if (selId === 'mod14ViewMode') {
          assertNoBanned(lang + ' mod14SubNote:' + m, $('#mod14SubNote').innerHTML);
        }
        if (selId === 'mod15ViewMode') {
          assertNoBanned(lang + ' mod15SubNote:' + m, $('#mod15SubNote').innerHTML);
          if (m === 'bivprom2_perms') {
            assert.ok(!/\\b0\\.000\\s*\\[/.test(tblHtml), lang + ' Mod15 zero-overlap row must not show impossible OR=0.000 [CI]');
            assert.ok(tblHtml.includes('OR = 0'), lang + ' Mod15 zero-overlap row must display explicit OR = 0');
            assert.ok(tblHtml.includes('MIRLET7BHG') && tblHtml.includes('ENH_Heart_01'), lang + ' Mod15 Pillar II missing AlphaGenome loci');
          }
        }
        submodeRuns++;
      }
    }
    assert.equal(submodeRuns, 40, 'Expected 40 interactive submode checks per language');
    // Reset defaults
    $('#mod14ViewMode').value = 'tier1_pqtl';
    $('#mod15ViewMode').value = 'threeway';

    // --- All 1,258 Candidate Dossiers x Both Languages ---
    for (const p of peptide) {
      profile(p);
      const dHtml = $('#detail').innerHTML;
      assert.ok(dHtml.includes(p.ensg), lang + ' dossier missing ENSG ' + p.ensg);
      assertNoBanned(lang + ' dossier ' + p.ensg, dHtml);
      assert.ok(!/\\b0\\*/.test(dHtml), lang + ' dossier ' + p.ensg + ' leaked 0* FDR artifact');
      assert.ok(!/(?:[( ]r\\s+|vis_r\\s*=\\s*)[−-]9(?:\\.0+)?\\b/.test(dHtml), lang + ' dossier ' + p.ensg + ' leaked vis_r=-9 sentinel');
      if (p.vis_r === -9) {
        assert.ok(!dHtml.includes('−9.000') && !dHtml.includes('-9.000'), lang + ' dossier ' + p.ensg + ' leaked formatted -9.000 sentinel');
      }
      if (p.symbol === 'LINC02987') {
        assert.ok(dHtml.includes('rs141825592') && dHtml.includes('GIP'));
      }
      if (p.symbol === 'GAS1') {
        assert.ok(dHtml.includes('Top-24 Closing'));
      }
      if (p.symbol === 'LINC01270') {
        assert.equal((dHtml.match(/<li><code>rs/g) || []).length, 10, 'LINC01270 must list all 10 Tier-1 pQTLs');
      }
      if (p.ensg === 'ENSG00000258760') {
        assert.equal((dHtml.match(/<li><code>rs/g) || []).length, 12, 'ENSG00000258760 must list all 12 Tier-1 pQTLs');
      }
    }

    // --- All 61 #wetlab Constructs & Arm 5 Non-Duplicate Check ---
    const cPeps = peptide.filter(p => p.construct);
    assert.equal(cPeps.length, 61);
    let slimMutCount = 0, noSlimCount = 0;
    for (const p of cPeps) {
      $('#wetlabSelect').value = p.orf_uid;
      renderWetlabStudio();
      const wHtml = $('#wetlabDetailArea').innerHTML;
      assert.ok(wHtml.includes(p.symbol), lang + ' wetlab missing ' + p.symbol);
      assertNoBanned(lang + ' wetlab:' + p.orf_uid, wHtml);
      const sm = buildSlimMutCds(p.construct.wt_nt, p.mature_seq);
      if (sm.hasSlim) {
        assert.ok(sm.nt && sm.nt !== p.construct.datg_nt, 'Arm 5 SLiM-Mut duplicated Arm 2 dATG for ' + p.symbol);
        assert.ok(sm.nt !== p.construct.wt_nt, 'Arm 5 SLiM-Mut identical to Arm 3 WT for ' + p.symbol);
        assert.equal(sm.nt.length, p.construct.wt_nt.length, 'Arm 5 SLiM-Mut length mismatch for ' + p.symbol);
        slimMutCount++;
      } else {
        assert.equal(sm.nt, null, 'No-SLiM construct must not auto-generate Arm 5 CDS for ' + p.symbol);
        noSlimCount++;
      }
    }
    assert.equal(slimMutCount, 42);
    assert.equal(noSlimCount, 19);
  }

  // --- EIF2AK3 Dossier Collision Check & PPP1R14B-AS1 Dossier Cleanliness ---
  currentLang = 'en';
  const eifA = byID.get('ENSG00000287686');
  const eifB = byID.get('ENSG00000172071');
  assert.ok(eifA && eifA.host_track === 'Track-A');
  assert.ok(eifB && eifB.host_track === 'Track-B');
  assert.equal(getM14Info(eifA), null, 'Track-A EIF2AK3 must NOT resolve Track-B Module 14 data');
  profile(eifA);
  const eifAHtml = $('#detail').innerHTML;
  assert.ok(eifAHtml.includes('ENSG00000287686'));
  assert.ok(!/Olink|SomaScan|Detected plasma platforms/i.test(eifAHtml), 'Track-A EIF2AK3 leaked Track-B plasma platform detection');
  profile(eifB);
  const eifBHtml = $('#detail').innerHTML;
  assert.ok(eifBHtml.includes('ENSG00000172071') && eifBHtml.includes('Olink 3072') && eifBHtml.includes('Olink HT'), 'Track-B EIF2AK3 missing expected Olink 3072/HT detection');

  openBySymbol('EIF2AK3');
  assert.ok($('#detail').innerHTML.includes('ENSG00000172071'), 'openBySymbol("EIF2AK3") must prefer canonical Track-B ENSG00000172071');
  openBySymbol('EIF2AK3', 'ENSG00000287686');
  assert.ok($('#detail').innerHTML.includes('ENSG00000287686') && !$('#detail').innerHTML.includes('Olink'), 'openBySymbol("EIF2AK3","ENSG00000287686") must open clean Track-A dossier');

  assert.equal(maskVisR(-9), '—', 'maskVisR(-9) must mask -9 sentinel to em-dash');
  assert.equal(dec(0), '< 1×10⁻⁴', 'dec(0) must format 0 as < 1×10⁻⁴ (not 0*)');
  const ppp = idx('PPP1R14B-AS1');
  assert.ok(ppp && ppp.vis_r === -9);
  profile(ppp);
  const pppHtml = $('#detail').innerHTML;
  assert.ok(pppHtml.includes(ppp.ensg) && pppHtml.includes('PPP1R14B-AS1'));
  assert.ok(!pppHtml.includes('Spatial niche'), 'Empty vis_niche on PPP1R14B-AS1 must be omitted');
  assert.ok(!/(?:[( ]r\\s+|vis_r\\s*=\\s*)[−-]9(?:\\.0+)?\\b|−9\\.000|-9\\.000|\\b0\\*/.test(pppHtml), 'PPP1R14B-AS1 dossier leaked vis_r=-9 or 0*');

  const zeroFdrPep = peptide.find(p => p.dirA_fdr === 0 || p.dirB_fdr === 0);
  assert.ok(zeroFdrPep);
  profile(zeroFdrPep);
  const zfHtml = $('#detail').innerHTML;
  assert.ok(zfHtml.includes('< 1×10⁻⁴') && !/\\b0\\*/.test(zfHtml), 'Zero-FDR dossier must render < 1×10⁻⁴ and never 0*');

  // --- Deep-Link Routing Checks ---
  $('#detail').close();
  location.hash = '#search?q=PPP1R14B-AS1';
  render();
  assert.equal(route, 'search');
  assert.equal(filters.q, 'PPP1R14B-AS1');
  assert.equal(filtered().length, 1);
  assert.equal(filtered()[0].symbol, 'PPP1R14B-AS1');

  $('#detail').close();
  location.hash = '#peptide=ENSG00000172071';
  render();
  assert.equal($('#detail').open, true, '#peptide=ENSG00000172071 must open dossier modal');
  assert.ok($('#detail').innerHTML.includes('ENSG00000172071') && $('#detail').innerHTML.includes('EIF2AK3'));

  $('#detail').close();
  location.hash = '#map?cv=Heart_LV&gi=Liver&dir=A';
  render();
  assert.equal(route, 'map');
  assert.equal(selCV, 'Heart_LV');
  assert.equal(selGI, 'Liver');
  assert.equal(focusDir, 'A');
  assert.ok($('#page').innerHTML.includes('Heart_LV') && $('#page').innerHTML.includes('Liver'));

  const zeroPair = pairs.find(x => x.n_dirA === 0);
  if (zeroPair) {
    location.hash = '#map?cv=' + zeroPair.cv + '&gi=' + zeroPair.gi + '&dir=A';
    render();
    assert.ok(!$('#page').innerHTML.includes('filter="url(#arcPillShadow)" pointer-events="none"'), 'Zero-pair map pill must be suppressed');
  }

  location.hash = '#plasma?pillar=blindspot&q=Olink';
  render();
  assert.equal(route, 'plasma');
  assert.equal($('#mod14ViewMode').value, 'blindspot');
  assert.equal($('#mod14Search').value, 'Olink');
  assert.ok($('#mod14DynamicTable').innerHTML.includes('Olink'));

  location.hash = '#evoregen?pillar=chromatin_organs&q=Heart';
  render();
  assert.equal(route, 'evoregen');
  assert.equal($('#mod15ViewMode').value, 'chromatin_organs');
  assert.equal($('#mod15Search').value, 'Heart');
  assert.ok($('#mod15DynamicTable').innerHTML.includes('Heart'));

  // --- 4-Gate Sequence Scanner Edge-Case & Biological Controls ---
  currentLang = 'en';
  $('#seqPredInput').value = '';
  runInlineKinomePredictor();
  assert.equal(lastBatchResults.length, 0);
  assert.ok($('#seqPredOut').innerHTML.includes('nar-empty'), 'Empty scanner input must show explicit guidance');

  $('#seqPredInput').value = '>TooShort\\nMKKLLAA';
  runInlineKinomePredictor();
  assert.equal(lastBatchResults.length, 1);
  assert.equal(lastBatchResults[0].valid, false);
  assert.ok($('#seqPredOut').innerHTML.includes('Validation Error') && $('#seqPredOut').innerHTML.includes('7 aa'));

  $('#seqPredInput').value = '>BadChars\\nMKKLLAAJOUZMKKLLAAJOUZMKKLLAAJOUZ';
  runInlineKinomePredictor();
  assert.equal(lastBatchResults[0].valid, false);

  $('#seqPredInput').value = '>TandemSSED\\nMKKLLLLLLLLLLLAAGAATRQKSSEDKLPGSRAA';
  runInlineKinomePredictor();
  assert.equal(lastBatchResults[0].valid, true);
  assert.ok(lastBatchResults[0].fam20c.some(m => m.startsWith('SSE@')), 'Tandem SSED must detect SSE');
  assert.ok(lastBatchResults[0].fam20c.some(m => m.startsWith('SED@')), 'Tandem SSED must detect overlapping SED');

  loadScannerPreset(1);
  assert.equal(lastBatchResults[0].inputMode, 'DNA→AA');
  assert.equal(lastBatchResults[0].passAll, true);
  assert.ok(lastBatchResults[0].fam20c.includes('STE@9'));

  loadScannerPreset(2);
  assert.ok(lastBatchResults[0].atlasHit && lastBatchResults[0].atlasHit.symbol === 'PPP1R14B-AS1');

  loadScannerPreset(3);
  assert.equal(lastBatchResults.length, 3);
  assert.equal(lastBatchResults[0].passAll, true, 'Demo 3 control 1 (soluble Cardio-SEP) must pass 4/4 gates');
  assert.equal(lastBatchResults[1].g1, false, 'Demo 3 control 2 (MitoTransit) must fail Gate 1');
  assert.equal(lastBatchResults[2].g3, false, 'Demo 3 control 3 (TM microprotein) must fail Gate 3');
  assert.ok(lastBatchResults[2].maxMatKd19 >= 1.60, 'Demo 3 Gate-3 fail must report real max KD19 >= 1.60, got ' + lastBatchResults[2].maxMatKd19);
  assert.ok(lastBatchResults[2].tmCount >= 1);
  renderSingleScanFocus(2);
  const tmFocusHtml = $('#singleScanFocusBox').innerHTML;
  assert.ok(tmFocusHtml.includes('≥ 1.60') && tmFocusHtml.includes(lastBatchResults[2].maxMatKd19.toFixed(2)), 'Demo 3 focus view must render real max KD19 >= 1.60');

  // --- Export Routines Smoke Check ---
  exportWetlabOrderTSV();
  exportWetlabFASTA();
  exportScannerBatchCSV();
  downloadSkyline80Csv();
  downloadTurnkeySop24Csv();
  downloadRtQpcr16Csv();
  downloadOrderReady96Well32Csv();
  downloadMod14Tier1Csv();
  downloadMod14ConvergentCsv();
  downloadMod15ThreeWayCsv();
  downloadMod15EncodePqtlCsv();
}`, context);

// --- Non-Element Keydown Safety Check (prevents '/' TypeError on document/non-Element targets) ---
for (const fn of (docListeners.keydown || [])) {
  fn({ key: '/', target: context.document, preventDefault() {} });
  fn({ key: '/', target: {}, preventDefault() {} });
  fn({ key: 'Escape', target: {}, preventDefault() {} });
}
assert.equal(blobExports.length, 11, 'All 11 CSV/TSV/FASTA export helpers must succeed');

console.log(
  'NAR regression suite PASSED: 12 strict JSON bundles (11 JS mirrors 0-diff), 10 routes x 2 langs (semantic <h1>, 0 leaked tokens), ' +
  '40 Mod 5-15 submodes x 2 langs, 1,258 dossiers x 2 langs (EIF2AK3/PPP1R14B-AS1 clean), deep links, 61 wetlab constructs (42 distinct SLiM-Mut), ' +
  '4-Gate scanner controls, 20 PNG + 17 PDF + 2 SVG figures, and subpath-safe HTML/CSS.'
);
