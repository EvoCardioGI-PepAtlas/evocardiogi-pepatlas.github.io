// EvoCardioGI-PepAtlas v2.3.0 — Modules 5–15 Analysis, Scanner, Wetlab & Figures Engine
// © Z. Yu et al. MIT License. See LICENSE.
const DATA = window.EVOCARDIOGI_ATLAS || {meta:{}, organ_pairs:[], peptides:[], feedback_loops:[]};
const urlLang = (new URLSearchParams(window.location.search).get('lang') || '').toLowerCase();
let currentLang = urlLang.startsWith('zh') ? 'zh' : 'en';
let selectedOrgan = 'all';
let lastBatchResults = [];
let mod5TriadFilter = { dir: 'all', q: '' };
let mod6ShowAllXgb = true;
let mod6ShowAllRppa = false;

const KD_MAP = {I:4.5,V:4.2,L:3.8,F:2.8,C:2.5,M:1.9,A:1.8,G:-0.4,T:-0.7,S:-0.8,W:-0.9,Y:-1.3,P:-1.6,H:-3.2,E:-3.5,Q:-3.5,D:-3.5,N:-3.5,K:-3.9,R:-4.5};
const CODON_STD = {
  TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',
  ATT:'I',ATC:'I',ATA:'I',ATG:'M',GTT:'V',GTC:'V',GTA:'V',GTG:'V',
  TCT:'S',TCC:'S',TCA:'S',TCG:'S',CCT:'P',CCC:'P',CCA:'P',CCG:'P',
  ACT:'T',ACC:'T',ACA:'T',ACG:'T',GCT:'A',GCC:'A',GCA:'A',GCG:'A',
  TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',
  AAT:'N',AAC:'N',AAA:'K',AAG:'K',GAT:'D',GAC:'D',GAA:'E',GAG:'E',
  TGT:'C',TGC:'C',TGA:'*',TGG:'W',CGT:'R',CGC:'R',CGA:'R',CGG:'R',
  AGT:'S',AGC:'S',AGA:'R',AGG:'R',GGT:'G',GGC:'G',GGA:'G',GGG:'G'
};
const AA_TO_OPT_CODON = {
  A:'GCC',R:'CGG',N:'AAC',D:'GAC',C:'TGC',Q:'CAG',E:'GAG',G:'GGC',H:'CAC',I:'ATC',
  L:'CTG',K:'AAG',M:'ATG',F:'TTC',P:'CCC',S:'AGC',T:'ACC',W:'TGG',Y:'TAC',V:'GTG'
};
const FLAG3_HIBIT_NT = 'GGCAGCAGCGGCGACTACAAGGACCACGACGGCGACTACAAGGACCACGACATCGACTACAAGGACGACGACGACAAGGGCAGCAGCGGCGTGAGCGGCTGGCGGCTGTTCAAGAAGATCAGCTGA';

/* ==================== Core Formatting, Escaping, Accessibility & I18N Helpers ==================== */
function L(enStr, zhStr) { return currentLang === 'en' ? enStr : zhStr; }

function escHtml(s) {
  return String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
}
const _m14Esc = escHtml;

const SUP_DIGITS = {'0':'⁰','1':'¹','2':'²','3':'³','4':'⁴','5':'⁵','6':'⁶','7':'⁷','8':'⁸','9':'⁹','-':'⁻','+':'⁺'};
function toSup(str) {
  return String(str).replace(/[0-9+-]/g, ch => SUP_DIGITS[ch] || ch);
}

function fmtStat(v, d = 3) {
  if (v == null || v === '' || Number.isNaN(Number(v))) return '—';
  const n = Number(v);
  const thr = 0.5 * Math.pow(10, -d);
  if (Math.abs(n) < thr) return (0).toFixed(d);
  return (n < 0 ? '−' : '') + Math.abs(n).toFixed(d);
}
const _m14Fmt = fmtStat;

function modFmtSigned(v, d = 3) {
  if (v == null || v === '' || Number.isNaN(Number(v))) return '—';
  const n = Number(v);
  const thr = 0.5 * Math.pow(10, -d);
  if (Math.abs(n) < thr) return (0).toFixed(d);
  return (n > 0 ? '+' : '−') + Math.abs(n).toFixed(d);
}

function fmtP(v) {
  if (v == null || v === '' || Number.isNaN(Number(v))) return '—';
  const n = Number(v);
  if (n === 0) return '&lt; 5.0×10⁻⁵';
  if (n <= 1e-300) return '&lt; 1.0×10⁻³⁰⁰';
  if (n < 0.001) {
    const [mant, exp] = n.toExponential(2).split('e');
    return `${mant}×10${toSup(parseInt(exp, 10))}`;
  }
  if (n < 0.01) return n.toFixed(4);
  return n.toFixed(3);
}
function fmtPPlain(v) {
  return fmtP(v).replace(/&lt;/g, '<');
}
const _m14P = fmtP;

function fmtRatio(v) {
  if (v == null || Number.isNaN(Number(v))) return '—';
  const n = Number(v);
  if (Math.abs(n - Math.round(n)) < 0.005 && n >= 1) return `${Math.round(n)}×`;
  return `${n.toFixed(2)}×`;
}

// Unified accessible sign-polarity CSS tokens (>= 5.9:1 on white)
const COL_POS = 'var(--cardio, #b53812)';    // positive association / risk (ρ > 0, β > 0, HR > 1)
const COL_NEG = 'var(--sapphire, #035388)';  // negative / inverse association (ρ < 0, β < 0, HR < 1)
const COL_OK  = 'var(--gi, #046c4e)';        // QC pass / AUC gain / protective confirmation
const COL_SUB = 'var(--subtle, #52646f)';    // muted / NS (>= 5.7:1)
const COL_AMB = 'var(--amber, #92400e)';     // caution / note (>= 7.2:1)
const COL_VIO = 'var(--violet, #6b21a8)';    // epigenetic / enrichment highlight (>= 7.8:1)

function polColor(v) {
  if (v == null || Number.isNaN(Number(v))) return COL_SUB;
  return Number(v) >= 0 ? COL_POS : COL_NEG;
}

function emptyRow(colspan, msg) {
  return `<tr><td colspan="${colspan}" class="nar-empty">${escHtml(msg || L('No matching records found. Try clearing or broadening your filter.', '未找到匹配记录，请清空或放宽检索条件。'))}</td></tr>`;
}

const MOD_ORG_MAP = {
  Heart_LV: ['Left Ventricle', '左心室'],
  Heart_AA: ['Atrial Appendage', '心耳'],
  Artery_Coronary: ['Coronary Artery', '冠状动脉'],
  Artery_Aorta: ['Aorta', '主动脉'],
  Esophagus_Mucosa: ['Esophageal Mucosa', '食管黏膜'],
  Esophagus_Muscularis: ['Esophageal Muscularis', '食管肌层'],
  Esophagus_GEJ: ['Gastroesophageal Junction', '胃食管交界处'],
  Stomach: ['Stomach', '胃'],
  Small_Intestine_Ileum: ['Ileum', '回肠'],
  Ileum: ['Ileum', '回肠'],
  Colon_Transverse: ['Transverse Colon', '横结肠'],
  Colon_Sigmoid: ['Sigmoid Colon', '乙状结肠'],
  Liver: ['Liver', '肝脏'],
  Pancreas: ['Pancreas', '胰腺'],
  Whole_Blood: ['Whole Blood', '全血'],
  Heart: ['Heart', '心脏'],
  Kidney: ['Kidney', '肾脏'],
  Lung: ['Lung', '肺'],
  Brain: ['Brain', '脑'],
  SkeletalMuscle: ['Skeletal Muscle', '骨骼肌'],
  Skeletal_Muscle: ['Skeletal Muscle', '骨骼肌'],
  Colon: ['Colon', '结肠']
};

function fmtOrgan(code) {
  if (!code) return '—';
  const k = String(code).trim();
  if (MOD_ORG_MAP[k]) return L(MOD_ORG_MAP[k][0], MOD_ORG_MAP[k][1]);
  if (typeof organ === 'function') return organ(k);
  return k.replace(/_/g, ' ');
}

function fmtOrganList(str) {
  if (!str || str === 'None') return L('None', '无');
  return String(str).split(/[,;|]+/).map(s => fmtOrgan(s.trim())).filter(Boolean).join(', ');
}

function _m14Dist(bp) {
  if (bp == null || Number.isNaN(Number(bp))) return '—';
  const n = Number(bp);
  if (n === 0) return L('0 bp (in-gene)', '0 bp（基因内）');
  if (n >= 1e6) return (n / 1e6).toFixed(2) + ' Mb';
  if (n >= 1e3) return (n / 1e3).toFixed(1) + ' kb';
  return n + ' bp';
}

function findAtlasPeptide(sym, ensgHint, trackHint) {
  const list = DATA.peptides || [];
  if (ensgHint) {
    const byE = list.find(p => p.ensg === ensgHint);
    if (byE) return byE;
  }
  if (!sym) return null;
  const matches = list.filter(p => p.symbol === sym);
  if (!matches.length) return null;
  if (matches.length === 1) return matches[0];
  if (trackHint) {
    const byTr = matches.find(p => p.host_track === trackHint);
    if (byTr) return byTr;
  }
  // Prefer Gold or highest priority score if symbol collides (e.g., EIF2AK3)
  return [...matches].sort((a, b) => ((b.is_goldA || b.is_goldB) ? 1 : 0) - ((a.is_goldA || a.is_goldB) ? 1 : 0) || (b.max_score || 0) - (a.max_score || 0))[0];
}

function _m14GeneBtn(sym, ensgHint, trackHint, isProtein) {
  const s = escHtml(sym);
  const hit = findAtlasPeptide(sym, ensgHint, trackHint);
  const inner = isProtein ? s : `<i>${s}</i>`;
  if (hit) return `<button type="button" class="gene" data-id="${escHtml(hit.ensg)}">${inner}</button>`;
  return `<b>${inner}</b>`;
}

let _modToastTimer = null;
function showModToast(msg) {
  if (typeof window !== 'undefined' && typeof window.showToast === 'function') {
    window.showToast(msg);
    return;
  }
  const t = document.getElementById('toast');
  if (!t) return;
  t.textContent = msg;
  t.hidden = false;
  if (t.classList && typeof t.classList.add === 'function') t.classList.add('show');
  if (_modToastTimer) clearTimeout(_modToastTimer);
  _modToastTimer = setTimeout(() => {
    if (t.classList && typeof t.classList.remove === 'function') t.classList.remove('show');
    t.hidden = true;
  }, 2200);
}

const _COPY_STORE = new Map();
let _copySeqId = 0;
function registerCopyPayload(str) {
  const key = 'cp_' + (++_copySeqId);
  _COPY_STORE.set(key, String(str ?? ''));
  return key;
}

function copyFromBtn(btn) {
  if (!btn) return;
  const key = btn.getAttribute && btn.getAttribute('data-copy-key');
  const payload = key ? _COPY_STORE.get(key) : (btn.getAttribute && btn.getAttribute('data-copy'));
  if (payload == null) return;
  safeCopyText(payload, btn);
}

async function safeCopyText(str, btn) {
  const text = String(str ?? '');
  if (typeof window !== 'undefined' && typeof window.copyText === 'function' && btn) {
    try {
      await window.copyText(text, btn);
      return true;
    } catch (_) {}
  }
  const orig = btn && !btn.dataset?.copyOrig ? btn.textContent : (btn?.dataset?.copyOrig || '');
  if (btn && btn.dataset && !btn.dataset.copyOrig) btn.dataset.copyOrig = orig;
  let ok = false;
  try {
    if (typeof navigator !== 'undefined' && navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
      await navigator.clipboard.writeText(text);
      ok = true;
    }
  } catch (_) {
    ok = false;
  }
  if (!ok && typeof document !== 'undefined' && document.createElement) {
    try {
      const ta = document.createElement('textarea');
      ta.value = text;
      ta.setAttribute('readonly', '');
      ta.style.position = 'fixed';
      ta.style.opacity = '0';
      document.body.appendChild(ta);
      ta.select();
      ok = document.execCommand && document.execCommand('copy');
      document.body.removeChild(ta);
    } catch (_) {
      ok = false;
    }
  }
  const msg = ok ? L('Copied to clipboard', '已复制到剪贴板') : L('Clipboard blocked — please select and copy manually', '剪贴板受限，请手动选中复制');
  if (btn) {
    btn.textContent = ok ? L('Copied ✓', '已复制 ✓') : L('Select & Copy', '手动复制');
    setTimeout(() => { if (btn && btn.dataset && btn.dataset.copyOrig) btn.textContent = btn.dataset.copyOrig; }, 1700);
  }
  showModToast(msg);
  return ok;
}

function _saveBlob(filename, body, mime = 'text/csv;charset=utf-8;') {
  if (typeof download === 'function') {
    download(filename, body, mime);
    return;
  }
  const blob = new Blob([body], { type: mime });
  const a = document.createElement('a');
  const url = URL.createObjectURL(blob);
  a.href = url;
  a.download = filename;
  if (document.body && document.body.appendChild) document.body.appendChild(a);
  a.click();
  if (a.remove) a.remove();
  setTimeout(() => { try { URL.revokeObjectURL(url); } catch (_) {} }, 10000);
}

/* ==================== Static Control & <option> Bilingual Translator ==================== */
const OPTION_I18N_FALLBACK = {
  mod7ViewMode: {
    purity:   ['Pillar A · 6-Covariate Purity Firewall (RPPA & FAO)', '支柱 A · 六协变量微环境纯度防火墙（RPPA 与脂氧化）'],
    delong:   ['Pillar B · Incremental DeLong Gain & PRM-MS Power', '支柱 B · 双轴 ABI 增量 DeLong 增益与 PRM-MS 效能'],
    etiology: ['Pillar C · ICM/DCM/HCM, SABV Sex & Prospective Severity', '支柱 C · 病因亚型、SABV 性别分层与前瞻严重度'],
    ablation: ['Pillar D · Leave-Kinase-Out XGBoost & SLiM Disorder', '支柱 D · 逐族激酶消融 XGBoost 与 SLiM 环区无序度']
  },
  mod8ViewMode: {
    epistasis:   ['Pillar II · Pan-Human 7,303 RPPA Specificity & 2×2 Epistasis', '支柱 II · 泛人类 7,303 例 RPPA 器官特异性与 2×2 上位性'],
    prm_primers: ['Pillar IV · Exact Orbitrap ¹³C/¹⁵N-AQUA PRM-MS & "5+1" Primers', '支柱 IV · Orbitrap ¹³C/¹⁵N-AQUA 精准 PRM-MS 与 5+1 引物'],
    ontogeny:    ['Pillar I · Primate iPSC→iPSC-CM→Adult LV Ribo-seq Ontogeny', '支柱 I · 灵长类 iPSC→iPSC-CM→成人左室 Ribo-seq 发育谱'],
    clinical:    ['Pillar III · Liver NAS Subgrades, UC Escalation & HF Ancestry', '支柱 III · 肝脏 NAS 亚项、UC 激素升级与心衰族裔校准']
  },
  mod9ViewMode: {
    stoich_effectors: ['Pillar II · Catalytic Phospho-Stoichiometry & SCD1/CLAUDIN7/PAI-1', '支柱 II · 总蛋白正交催化磷酸化化学计量与效应蛋白组'],
    skyline_pk:       ['Pillar IV · 4-Peptidase/ARNI Stability & 80-Row Skyline PRM Schedule', '支柱 IV · 四肽酶/ARNI 稳定性与 80 行 Skyline PRM 排程'],
    birth_crispr:     ['Pillar I · Primate Transcript-First Birth & Human CRISPR KO Screens', '支柱 I · 灵长类转录先行起源与人类心脏 CRISPR KO 筛选'],
    visium_dca_pfi:   ['Pillar III · Post-MI Visium IZ/BZ, Vickers–Elkin DCA & TCGA-CDR PFI/DSS', '支柱 III · 心梗 Visium 边界区、Vickers–Elkin DCA 与 PFI/DSS']
  },
  mod10ViewMode: {
    sop_24:        ['Pillar IV-B · 24-Step Turnkey Bench-to-Clinic Calibration SOP', '支柱 IV-B · 24 步湿实验至临床定量质控 SOP'],
    dev_eisenberg: ['Pillar IV-A · Eisenberg Non-Hemolytic Phase, Boman & MHC-II De-Risking', '支柱 IV-A · Eisenberg 非溶血相区、Boman 与 MHC-II 成药性'],
    multivar_cox:  ['Pillar III · Multivariable TNM-Stage/Grade Cox & Multi-Ancestry OOF', '支柱 III · 多变量分期/分级校正 Cox 预后与跨族裔验证'],
    loops_init:    ['Pillars I & II · 10,259 Feedback Loops, Kinome Relay & AUG/PCSK Grammar', '支柱 I–II · 10,259 条反馈环、激酶接力与 AUG/PCSK 加工语法']
  },
  mod11ViewMode: {
    qpcr_16:      ['Pillar IV · 16-Pair Human Top-8 + Mouse (mm39) RT-qPCR Primer Atlas', '支柱 IV · 16 对人核心 Top-8 与小鼠 mm39 定量 RT-qPCR 引物库'],
    drug_targets: ['Pillar III · Clinical HF (ADRB1/SERCA2a), MASH (THRB) & IBD Anti-TNF', '支柱 III · 心衰 (ADRB1/SERCA2a)、MASH (THRB) 与 IBD 抗 TNF 耐药'],
    eat_splice:   ['Pillar II · 1.56M Cardiac Single-Cell EAT Sender Niche & Splicing', '支柱 II · 156 万心脏单细胞 EAT 发送生态位与多外显子剪接'],
    blood_normal: ['Pillar I · Whole-Blood Leukocyte Firewall (n = 1,061) & Normal Parenchyma', '支柱 I · 同供体全血白细胞防火墙 (n = 1,061) 与正常实质配对']
  },
  mod12ViewMode: {
    blueprint_32: ['Pillar IV · 32-Item Order-Ready Vendor Reconstitution & 96-Well Map', '支柱 IV · 32 项试剂精确复溶与三板 96 孔排布方案'],
    mito_prosp:   ['Pillar III · Dual-Organ PGC-1α/PINK1/BDH1/Gal-3 & Prospective IBD', '支柱 III · 双器官 PGC-1α/PINK1/BDH1 与前瞻性 IBD 分层'],
    rppa_triad:   ['Pillar II · 7,303-Sample RPPA NF-κB p65, Hippo-YAP, FOXO3a & Caveolin-1', '支柱 II · 7,303 例 RPPA NF-κB p65、Hippo-YAP、FOXO3a 与 Caveolin-1'],
    spatial_te:   ['Pillar I · 14,976-Spot Post-MI Spatial Bipolarity, CRISPRi & TEvar', '支柱 I · 14,976 点心梗空间双极化、CRISPRi 与跨物种 TEvar']
  },
  mod14ViewMode: {
    tier1_pqtl:  ['Pillar III · Tier-1 Isolated SEP pQTL Bridges (56)', '支柱 III · Tier-1 孤立非编码微肽 pQTL 遗传桥 (56)'],
    blindspot:   ['Pillar I · Cross-Platform Blind-Spot Audit (7)', '支柱 I · 跨平台血浆覆盖与盲区审计 (7)'],
    convergence: ['Pillar II · 10,000-Permutation Convergence & Dual-Coding Hubs (50)', '支柱 II · 10,000 次置换汇聚与双编码核心蛋白 (50)'],
    rare_exwas:  ['Pillar IV · Track-B pQTLs & Rare-Variant Collapsing ExWAS', '支柱 IV · Track-B pQTL 与罕见变异坍塌 ExWAS']
  },
  mod15ViewMode: {
    threeway:         ['Pillar IV · Rare Three-Way Bridges: BivProm2 × SEP (29)', '支柱 IV · 罕见三维跨界桥梁：BivProm2 × 微肽 (29)'],
    tier1_encode:     ['Pillar III · Tier-1 pQTL SNPs in ENCODE DNase (56)', '支柱 III · Tier-1 pQTL 哨兵变异 ENCODE DNase 注释 (56)'],
    chromatin_organs: ['Pillar I · 6-Organ Fetal vs. Adult Chromatin Table (18)', '支柱 I · 六器官胎期 vs 成人期染色质动态表 (18)'],
    bivprom2_perms:   ['Pillar II · 10,000-Perm PRC2 BivProm2 & AlphaGenome Loci (29)', '支柱 II · 10,000 次 PRC2 BivProm2 置换与 AlphaGenome 位点 (29)']
  }
};

function translateStaticControls() {
  if (typeof document === 'undefined' || typeof document.querySelectorAll !== 'function') return;
  const attr = currentLang === 'zh' ? 'data-zh' : 'data-en';
  for (const el of document.querySelectorAll('[data-en][data-zh]')) {
    const val = el.getAttribute(attr);
    if (val) el.textContent = val;
  }
  const ariaAttr = currentLang === 'zh' ? 'data-aria-zh' : 'data-aria-en';
  for (const el of document.querySelectorAll('[data-aria-en][data-aria-zh]')) {
    const val = el.getAttribute(ariaAttr);
    if (val) el.setAttribute('aria-label', val);
  }
  const phAttr = currentLang === 'zh' ? 'data-zh-placeholder' : 'data-en-placeholder';
  for (const el of document.querySelectorAll('[data-en-placeholder][data-zh-placeholder]')) {
    const val = el.getAttribute(phAttr);
    if (val) el.setAttribute('placeholder', val);
  }
  const phAttrAlt = currentLang === 'zh' ? 'data-ph-zh' : 'data-ph-en';
  for (const el of document.querySelectorAll('[data-ph-en][data-ph-zh]')) {
    const val = el.getAttribute(phAttrAlt);
    if (val) el.setAttribute('placeholder', val);
  }
  // Fallback for any <select> options without data-en/data-zh
  for (const [selId, map] of Object.entries(OPTION_I18N_FALLBACK)) {
    const sel = document.getElementById(selId);
    if (!sel || !sel.options) continue;
    for (let i = 0; i < sel.options.length; i++) {
      const opt = sel.options[i];
      if (opt && !opt.getAttribute('data-en') && map[opt.value]) {
        opt.textContent = L(map[opt.value][0], map[opt.value][1]);
      }
    }
  }
  // Fallback for scanner preset buttons & Mod 14/15 static PDF/SVG/JSON links if missing data-en/data-zh
  for (const btn of document.querySelectorAll('#view-kinome .btn-outline')) {
    if (btn.getAttribute('data-en') || btn.getAttribute('data-i18n')) continue;
    const oc = btn.getAttribute('onclick') || '';
    if (oc.includes('loadScannerPreset(1)')) btn.textContent = L('Demo 1: CCDC144NL-AS1 (DNA CDS · STE@9)', '示例 1：CCDC144NL-AS1（DNA CDS · STE@9）');
    else if (oc.includes('loadScannerPreset(2)')) btn.textContent = L('Demo 2: PPP1R14B-AS1 (Peptidein AA)', '示例 2：PPP1R14B-AS1（质谱确证肽段 AA）');
    else if (oc.includes('loadScannerPreset(3)')) btn.textContent = L('Demo 3: Multi-FASTA 3-Way Control Batch', '示例 3：Multi-FASTA 三重对照批量测试');
  }
  for (const a of document.querySelectorAll('#view-plasma a.btn-outline, #view-evoregen a.btn-outline')) {
    if (a.getAttribute('data-en')) continue;
    const href = a.getAttribute('href') || '';
    if (href.endsWith('.pdf')) a.textContent = L('Vector PDF', '矢量 PDF');
    else if (href.endsWith('.svg')) a.textContent = L('Vector SVG', '矢量 SVG');
    else if (href.includes('mod14')) a.textContent = L('Module 14 JSON', '模块 14 JSON');
    else if (href.includes('mod15')) a.textContent = L('Module 15 JSON', '模块 15 JSON');
  }
}

const I18N = {
  en: {
    brand_sub: 'Human & Primate Heart ⇄ Digestive–Liver Bidirectional Non-Canonical Secreted Micropeptide & Kinome Atlas',
    tab_overview: '14-Organ Circuit',
    tab_explorer: 'Micropeptide Search',
    tab_feedback: 'Feedback Loops',
    tab_wetlab: '"5+1" Uncoupling & PRM',
    tab_kinome: 'ROC, Kinome & Scanner',
    tab_convergence: 'Convergence & RPPA',
    tab_figures: '20 Figures & API',
    hero_badge: 'OUP NAR DATABASE ISSUE · EVOLUTIONARILY STRATIFIED HEART ⇄ DIGESTIVE–LIVER SECRETED MICROPEPTIDE ATLAS (v2.3.0)',
    hero_title: 'Decoding Bidirectional Non-Canonical Secreted Micropeptides and Conserved Kinase Phospho-Switches Across the Human Heart–Gut–Liver Axis',
    hero_desc: 'Integrating 4-gate soluble secretome triage (Mature TM = 0) across 28,540 translated sORFs, 4-covariate-residualized modeling across 5,612 paired biopsies from 919 GTEx donors, 70 primary Ribo-seq libraries, 1.56M cardiac single cells, 14,976 Visium spots, 15,991 AlphaFold Kinome triads, 1,263 human RPPA phosphoproteomes, UKB-PPP 54k pQTLs, and human ENCODE chromatin dynamics.',
    hero_ph: 'Search gene symbol / ORF ID / ENSG / amino-acid motif (e.g., PPP1R14B-AS1, CCDC144NL-AS1, DLEU1, STE, HOTAIRM1)...',
    btn_search: 'Search Atlas →',
    hot_leads: 'Featured Leads:',
    circuit_title: 'Same-Donor 14-Organ Bidirectional Endocrine Micropeptide Circuit (Click Any Organ Node to Filter)',
    circuit_desc: 'Bezier stroke width encodes significant Track-A non-coding cross-organ axes (BH-FDR < 0.05) across 919 GTEx v8 donors residualized for age, sex, RIN, and ischemic time.',
    btn_reset_organs: 'Reset All Organs',
    focus_desc: 'Gold filtering excludes ubiquitous nuclear housekeeping RNAs (MALAT1/NEAT1/SNHG) and requires 54-tissue Yanai τ ≥ 0.35 and soluble Mature TM = 0.',
    dirA_hdr: '● Direction A · Cardio-SEPs (Heart / Vasculature → Digestive & Liver) Top Leads',
    dirB_hdr: '● Direction B · Entero/Hepato-SEPs (Digestive & Liver → Heart NR4A3 / FAO) Top Leads',
    exp_title: 'Bidirectional Secreted Micropeptide Multi-Omics Search & Export Engine',
    exp_desc: 'Click any candidate row to inspect residue-level SP cleavage, Kyte–Doolittle hydropathy curve, 14-organ GTEx TPM, multi-cohort clinical remodeling, 1.56M scRNA/Visium profiles, and construct CDSs.',
    btn_exp_csv: 'Export Filtered CSV',
    btn_exp_fasta: 'Export Mature FASTA',
    lbl_kw: 'Keyword / Gene / ORF / Motif',
    lbl_scope: 'Endocrine Specificity Scope',
    opt_scope_gold: 'Gold Organ-Enriched SEPs (Recommended)',
    opt_scope_tracka: 'Track-A All Independent Non-Coding Hosts',
    opt_scope_all: 'All Soluble SEP Hosts (Track-A + Track-B, n = 1,258)',
    lbl_dir: 'Signaling Direction',
    opt_dir_all: 'Bidirectional (Heart ⇄ GI/Liver)',
    opt_dir_a: 'Direction A: Heart/CV → GI & Liver',
    opt_dir_b: 'Direction B: GI & Liver → Heart',
    lbl_evo: 'Evolutionary Stratum',
    opt_evo_all: 'All Evolutionary Strata',
    opt_evo_t1: 'Tier-1: Mammalian-Conserved (Mouse Ortholog)',
    opt_evo_t2: 'Tier-2: Primate-Emerged (NHP-Conserved)',
    opt_evo_t3: 'Tier-3: Human-Specific De Novo',
    lbl_evid: 'Translatome & MS Evidence',
    opt_evid_all: 'All Ribo-seq Translated',
    opt_evid_ms: 'Nature 2026 MS-Confirmed Peptideins',
    opt_evid_ribo: 'Primary Heart / Fibroblast / Liver Ribo-seq RPF+',
    lbl_org: 'Source or Target Organ',
    opt_org_all: 'All 14 Compartments',
    exp_hint: 'Click any row to open comprehensive multi-omics dossier & construct sequences',
    fb_title: 'Same-Donor Coupled Bidirectional Micropeptide Feedback Loops (Cardio-SEP ⇄ Entero/Hepato-SEP)',
    fb_desc: 'Pairs of non-canonical secreted micropeptides significantly co-varying within the same GTEx donors after residualizing age, sex, and bilateral RIN & ischemic time (BH-FDR < 0.05).',
    opt_fb_gold: 'Gold Organ-Enriched Feedback Pairs (Gold ⇄ Gold)',
    opt_fb_all: 'Top 350 Track-A Coupled Feedback Loops',
    wetlab_title: 'Falsifiable Dual-Tier "5+1" RNA/Peptide Uncoupling Truth Matrix, Transmembrane Gating & Plasma PRM-MS Studio',
    wetlab_desc: 'Pairs Tier-I native full-length exonic cDNA (FL-WT vs. codon-unaltered single-nt FL-ΔATG) with Tier-II flank-stripped vectors (Kozak-WT / ΔSP / SLiM-Mut) and ≥95% HPLC synthetic/pSer peptides to test the [+, −, +, −, −, +] uncoupling signature.',
    btn_wetlab_tsv: 'Download "5+1" Order Sheet (.tsv)',
    btn_wetlab_fasta: 'Download "5+1" Construct FASTA',
    kin_title: 'Multi-Cohort Clinical Diagnostic ROC (5-Fold CV, 5 Cohorts n = 1,184; 6 Cohorts n = 1,262) & AlphaFold Kinome Mediation Atlas (15,991 Triads)',
    kin_desc: 'Integrates stratified 5-fold cross-validated diagnostic panels with paired-donor Sobel statistical mediation across 377 GTEx-expressed kinases (from 398 curated; 372 catalytic Ser/Thr + 5 secreted, including FAM20C, ACVR1B, TGFBR1, STK4, and ULK1).',
    scanner_title: 'Zero-Upload Browser-RAM Multi-FASTA Sequence Scanner (DNA / RNA / AA) + Live Hydropathy & Auto-"5+1" Designer',
    scanner_desc: 'Paste single or multi-FASTA DNA, RNA, or canonical 20-AA sequences (24–140 aa). Evaluates Gate 1 Anti-mTP, Gate 2 SP h-core KD8 ≥ 1.48 + heuristic (−3, −1) cleavage, Gate 3 Mature TM = 0 (max KD19 < 1.60), and Gate 4 FAM20C/MAPK/CDK/CMGC SLiMs locally with HiDPI Kyte–Doolittle plotting.',
    btn_scan_csv: 'Export Batch Scan CSV',
    privacy_note: '🔒 100% Local Browser RAM Execution · 0 Bytes Uploaded · Full Sequence Privacy',
    btn_run_scan: 'Run 4-Gate & Kinome Motif Scan →',
    f9_card_t: 'Figure 9 · Phylostratigraphic Asymmetry (Track-A OR = 270.2; Gold OR = 352.7), 643.4× Semantic Convergence & Cross-Stress XGBoost (450-DPI)',
    f9_card_d: 'Primate-emerged Track-A hosts (74.3%, 197/265; OR = 270.2, P = 2.4 × 10⁻⁹⁹) and Gold SEPs (79.1%, 87/110; OR = 352.7, P = 7.1 × 10⁻⁶⁹; vs. 97.6% conserved Track-B internal control) converge onto 98.9% conserved kinases (373/377), supporting zero-shot cross-organ transfer.',
    f10_card_t: 'Figure 10 · Human TCGA RPPA Site-Specific Phosphoproteome Coupling (n = 1,263) & Multivariable Cox Survival (n = 1,220 RPPA / 1,737 RNA)',
    f10_card_d: '692 significant phospho-couplings across 51 validated RPPA phospho-antibodies oppose an AMPK_pT172/ACC_pS79 protective pole against an AKT_pT308/JNK risk pole (triple-matched PFI HR = 1.62, n = 1,220).',
    xgb_title: 'Orthology-Free 16-Module Pathway-Projected XGBoost Cross-Organ Disease Transfer Matrix (6 Biopsy Cohorts, n = 1,262)',
    xgb_desc: 'Head-to-head ROC-AUC comparison of conserved Kinome/Effector pathway projection versus raw micropeptide-ID XGBoost across all 36 within-cohort, same-organ, and zero-shot cross-organ evaluations.',
    opt_xgb_all: 'All Evaluation Regimes (36 Pairs)',
    opt_xgb_cross: 'Zero-Shot Cross-Organ Transfer (26 Pairs)',
    opt_xgb_cv: 'Within-Cohort 5-Fold CV (6 Cohorts)',
    opt_xgb_same: 'Same-Organ Cross-Cohort Validation (4 Pairs)',
    rppa_title: 'Human RPPA Site-Specific Phospho-Coupling Explorer (144 Curated Pairs, n = 1,263 Tumors)',
    rppa_desc: 'Spearman rank couplings between secreted micropeptide hosts / mediating kinases and AMPK_pT172, ACC_pS79, AKT_pT308, 4EBP1_pS65, and JNK_pT183/Y185. Click any atlas host symbol to open its dossier.',
    surv_title: 'Age-, Sex- & AJCC Stage-Adjusted Multivariable Cox Forest Table (n = 365–1,737)',
    surv_desc: 'Newton–Raphson Breslow partial-likelihood hazard ratios (HR per 1-SD and 95% CI) across OS and PFI endpoints.',
    gal_title: 'Camera-Ready 20-Figure High-Resolution Gallery (Graphical Abstract + Figures 1–19 · 450-DPI PNG; Vector PDF Figs 12–19; SVG Figs 18–19)',
    gal_desc: 'Publication-resolution plates with bilingual captions; click any figure to inspect full resolution.',
    api_title: 'Rate-Limit-Free Programmatic Access (Verified SQLite SQL & Python/R Static JSON Recipes)',
    api_desc: 'All 17 normalized tables and 2 views in pepatlas.sqlite and static CORS JSON bundles can be queried offline or over HTTPS with zero authentication.',
    dep_title: 'Zero-Cost Multi-Mirror Hosting & Long-Term Persistence Architecture (GitHub Pages / Zenodo DOI)',
    dep_desc: 'Static HTML5 + Vanilla ES6 + pre-compiled JSON/SQLite bundles support unlimited concurrent readers with zero backend decay.',
    btn_close_modal: '✕ Close Dossier'
  },
  zh: {
    brand_sub: '人类与灵长类「心脏 ⇄ 胃肠肝」双向非经典分泌微肽与激酶磷酸化开关交互数据库',
    tab_overview: '14 器官总览',
    tab_explorer: '双向微肽检索',
    tab_feedback: '同供体互馈环',
    tab_wetlab: '5+1 解耦与 PRM 台',
    tab_kinome: 'ROC/激酶组/扫描器',
    tab_convergence: '演化趋同与 RPPA',
    tab_figures: '20 幅组图与 API',
    hero_badge: 'OUP NAR DATABASE ISSUE · 跨物种演化分层「心脏 ⇄ 胃肠肝」分泌微肽与激酶开关图谱（v2.3.0）',
    hero_title: '解码人类与灵长类「心脏 ⇄ 胃肠肝胰」双向非经典分泌微肽与保守激酶磷酸化开关网络',
    hero_desc: '整合 28,540 个翻译 sORF 四重可溶性外泌门控（成熟区 TM = 0）、GTEx v8 同供体 14 器官（919 人 / 5,612 转录组）四协变量残差化双向模型、70 套原代 Ribo-seq、155.9 万心脏单细胞 + 14,976 空间位点、15,991 条 AlphaFold 激酶介导轴、1,263 例人类 RPPA 磷酸化蛋白组、UKB-PPP 54k pQTL 及人类 ENCODE 染色质动态图谱。',
    hero_ph: '搜索基因名 / ORF 编号 / ENSG / 氨基酸基序（如 PPP1R14B-AS1, CCDC144NL-AS1, DLEU1, STE, HOTAIRM1）...',
    btn_search: '立即检索微肽图谱 →',
    hot_leads: '核心靶点直达：',
    circuit_title: '同供体 14 器官「心血管 ⇄ 胃肠肝胰」双向内分泌微肽交互网络（点击任一器官节点实时过滤）',
    circuit_desc: '贝塞尔弧线粗细代表 GTEx v8 同供体（残差校正年龄、性别、RIN 与缺血时间后）BH-FDR < 0.05 的独立非编码分泌微肽显著通路数。',
    btn_reset_organs: '重置全部器官',
    focus_desc: 'Gold 级筛选剔除泛表达核管家 RNA（MALAT1/NEAT1/SNHG），要求 54 组织 Yanai τ ≥ 0.35 且成熟区零跨膜螺旋（Mature TM = 0）。',
    dirA_hdr: '● Direction A · 心源外泌微肽（心脏/血管 → 胃肠肝）核心候选',
    dirB_hdr: '● Direction B · 胃肠肝源外泌微肽（胃肠肝 → 心脏 NR4A3 / 脂氧化）核心候选',
    exp_title: '双向可溶性分泌微肽多组学检索引擎与一键导出',
    exp_desc: '点击任意候选行即可查看信号肽切割点、Kyte–Doolittle 疏水曲线、14 器官 GTEx 表达谱、多队列临床重塑、156 万单细胞/空间定位及构建体 CDS。',
    btn_exp_csv: '导出筛选 CSV',
    btn_exp_fasta: '导出成熟肽 FASTA',
    lbl_kw: '关键词 / 基因 / ORF / 基序',
    lbl_scope: '内分泌特异度层级',
    opt_scope_gold: 'Gold 级器官富集内分泌微肽（推荐）',
    opt_scope_tracka: 'Track-A 全部独立非编码宿主',
    opt_scope_all: '全库可溶分泌微肽宿主（n = 1,258）',
    lbl_dir: '跨器官作用方向',
    opt_dir_all: '双向全部（心脏 ⇄ 胃肠肝）',
    opt_dir_a: 'Direction A：心脏/血管 → 胃肠肝',
    opt_dir_b: 'Direction B：胃肠肝 → 心脏',
    lbl_evo: '跨物种演化层级',
    opt_evo_all: '全部演化层级',
    opt_evo_t1: 'Tier-1：哺乳动物保守（含小鼠直系同源）',
    opt_evo_t2: 'Tier-2：灵长类新生保守（NHP-Conserved）',
    opt_evo_t3: 'Tier-3：人类特异从头起源',
    lbl_evid: '翻译组与质谱证据',
    opt_evid_all: '全部 Ribo-seq 翻译验证',
    opt_evid_ms: 'Nature 2026 质谱确证肽段（Peptidein）',
    opt_evid_ribo: '原代心/成纤维/肝 Ribo-seq RPF+',
    lbl_org: '限定源或靶器官',
    opt_org_all: '全部 14 个器官',
    exp_hint: '点击任意行打开多组学综合档案与质粒/PRM 序列',
    fb_title: '同供体「心源微肽 ⇄ 胃肠肝微肽」双向互馈内分泌环路（10,259 对显著环路）',
    fb_desc: '在同一 GTEx 供体内同时校正年龄、性别及心-消双侧 RIN 与缺血时间后显著共变（BH-FDR < 0.05）的非经典分泌微肽配对。',
    opt_fb_gold: 'Gold 级器官特异微肽互馈对（Gold ⇄ Gold）',
    opt_fb_all: 'Top 350 Track-A 显著互馈环路',
    wetlab_title: '可证伪双层级「5+1」RNA/微肽解耦真值矩阵、跨膜信号与临床血浆 PRM-MS 设计工作台',
    wetlab_desc: '配对 Tier-I 天然全长外显子 cDNA（FL-WT 对比单碱基零密码子改写 FL-ΔATG）与 Tier-II 去侧翼优化载体（Kozak-WT / ΔSP / SLiM-Mut）及 ≥95% 合成成熟肽/pSer 肽回补，用于检验 [+, −, +, −, −, +] 真值签名。',
    btn_wetlab_tsv: '下载 5+1 订购总表（.tsv）',
    btn_wetlab_fasta: '下载 5+1 构建体 FASTA',
    kin_title: '多队列临床疾病 5 折交叉验证诊断 ROC（5 队列 n = 1,184；6 队列合计 n = 1,262）与 AlphaFold Kinome 激酶介导图谱（15,991 条三元组）',
    kin_desc: '融合 5 折交叉验证多微肽诊断组合与 377 个 GTEx 表达激酶（源自 398 个注释激酶；含 372 个催化 Ser/Thr 及 5 个胞外分泌激酶：FAM20C、ACVR1B、TGFBR1、STK4、ULK1）的同供体跨器官 Sobel 统计中介模型。',
    scanner_title: '零上传浏览器内存 Multi-FASTA 批量扫描器（DNA / RNA / AA）+ 高清疏水切割图与自动「5+1」设计器',
    scanner_desc: '支持单条或多条 FASTA 格式 DNA、RNA 或 20 种标准氨基酸序列（24–140 aa），100% 本地浏览器 RAM 完成四重可溶性外泌门控与 FAM20C / MAPK / CDK / CMGC 基序检测，实时绘制高清 Kyte–Doolittle 曲线。',
    btn_scan_csv: '导出批量扫描 CSV',
    privacy_note: '🔒 100% 本地浏览器内存运算 · 0 字节网络上传 · 序列隐私安全',
    btn_run_scan: '执行四重外泌与激酶基序扫描 →',
    f9_card_t: 'Figure 9 · 演化地层不对称（Track-A OR = 270.2；Gold OR = 352.7）、643.4 倍语义趋同与跨胁迫 XGBoost 迁移（450-DPI）',
    f9_card_d: '上游灵长类新生 Track-A 宿主（74.3%，197/265，OR = 270.2，P = 2.4 × 10⁻⁹⁹）与 Gold 级微肽（79.1%，87/110，OR = 352.7，P = 7.1 × 10⁻⁶⁹；对比 97.6% 保守 Track-B 内参）汇聚接入 98.9% 保守激酶（373/377），支持零样本跨器官疾病迁移识别。',
    f10_card_t: 'Figure 10 · 人类 TCGA RPPA 位点特异磷酸化蛋白组耦合（n = 1,263）与多因素生存验证（n = 1,220 RPPA / 1,737 RNA）',
    f10_card_d: '51 种验证磷酸化抗体检出 692 项显著耦合，揭示 AMPK_pT172/ACC_pS79 能量保护极与 AKT_pT308/JNK 促炎风险极拮抗（三组学配对 PFI HR = 1.62，n = 1,220）。',
    xgb_title: '无直系同源依赖的 16 模块通路投影 XGBoost 跨器官疾病迁移矩阵（6 大活检队列，n = 1,262）',
    xgb_desc: '头对头对比保守激酶-效应通路投影空间与原始微肽 ID 空间在全部 36 组队列内 5 折交叉验证、同器官跨队列与零样本跨器官迁移中的 ROC-AUC。',
    opt_xgb_all: '全部评估模式（36 对）',
    opt_xgb_cross: '零样本跨器官迁移（26 对）',
    opt_xgb_cv: '队列内 5 折交叉验证（6 队列）',
    opt_xgb_same: '同器官跨独立队列验证（4 对）',
    rppa_title: '人类 RPPA 位点特异磷酸化耦合检索器（144 对，n = 1,263 肿瘤）',
    rppa_desc: '检索分泌微肽宿主与保守介导激酶对 AMPK_pT172、ACC_pS79、AKT_pT308、4EBP1_pS65、JNK_pT183/Y185 的实测 Spearman 耦合。点击图谱宿主符号可打开详情档案。',
    surv_title: '年龄、性别与 AJCC 分期多因素校正 Cox 生存预后榜单（n = 365–1,737）',
    surv_desc: 'Newton–Raphson Breslow 偏似然精确回归（每 1-SD 风险比 HR 及 95% CI）。',
    gal_title: '出版级 20 幅高清组图画廊（图文摘要 + Figures 1–19 · 450-DPI PNG；Figs 12–19 附矢量 PDF；Figs 18–19 附 SVG）',
    gal_desc: '双语详注高清科研组图；点击任意组图全屏高清放大检视。',
    api_title: '零限流程序化访问接口（SQLite SQL 与 Python/R 静态 JSON 调用示例）',
    api_desc: 'pepatlas.sqlite（17 张规范化表与 2 个视图）与静态 CORS JSON 数据包支持离线或 HTTPS 免鉴权调用。',
    dep_title: '零成本多镜像部署与长期可复现架构（GitHub Pages / Zenodo DOI）',
    dep_desc: '纯静态 HTML5 + Vanilla ES6 + 预编译 JSON/SQLite，无需后端容器维护即可稳定访问。',
    btn_close_modal: '✕ 关闭档案'
  }
};

/* ==================== HiDPI Retina Kyte–Doolittle Hydropathy Canvas ==================== */
function computeMatureTmStats(seq, cpos) {
  const mat = String(seq || '').slice(Math.max(0, cpos || 0));
  if (!mat.length) return { maxMatKd19: 0, tmCount: 0, matLen: 0 };
  let maxKd19 = -9;
  let tmCount = 0;
  let inTm = false;
  if (mat.length >= 19) {
    for (let i = 0; i <= mat.length - 19; i++) {
      let s = 0;
      for (let k = 0; k < 19; k++) s += (KD_MAP[mat[i + k]] ?? 0);
      const avg = s / 19;
      if (avg > maxKd19) maxKd19 = avg;
      if (avg >= 1.60) {
        if (!inTm) { tmCount++; inTm = true; }
      } else {
        inTm = false;
      }
    }
  } else {
    let s = 0;
    for (let k = 0; k < mat.length; k++) s += (KD_MAP[mat[k]] ?? 0);
    maxKd19 = s / mat.length;
    if (maxKd19 >= 1.60) tmCount = 1;
  }
  return { maxMatKd19: maxKd19, tmCount, matLen: mat.length };
}

function drawHydropathyCanvas(canvasId, seq, cpos, opts = {}) {
  const cv = document.getElementById(canvasId);
  if (!cv || !seq) return;
  const ctx = cv.getContext('2d');
  if (!ctx) return;

  const cleanSeq = String(seq).toUpperCase();
  const safeCpos = Math.max(0, Math.min(cleanSeq.length, Number(cpos) || 0));
  const tmStats = computeMatureTmStats(cleanSeq, safeCpos);
  const maxMatKd19 = opts.maxMatKd19 != null ? Number(opts.maxMatKd19) : tmStats.maxMatKd19;
  const tmCount = opts.tmCount != null ? Number(opts.tmCount) : tmStats.tmCount;
  const hasTm = tmCount > 0 || maxMatKd19 >= 1.60;

  // Retina HiDPI scaling (safe in headless/Node VM mock where getBoundingClientRect is absent)
  const dpr = (typeof window !== 'undefined' && window.devicePixelRatio) ? Math.min(window.devicePixelRatio, 3) : 1;
  const rect = (typeof cv.getBoundingClientRect === 'function') ? cv.getBoundingClientRect() : null;
  const cssW = (rect && rect.width > 80) ? Math.round(rect.width) : (Number(cv.getAttribute && cv.getAttribute('width')) || cv.width || 480);
  const cssH = opts.height || 200;
  if (rect && rect.width > 80) {
    cv.width = Math.round(cssW * dpr);
    cv.height = Math.round(cssH * dpr);
    if (cv.style) { cv.style.width = '100%'; cv.style.height = cssH + 'px'; }
  }
  const W = (rect && rect.width > 80) ? cssW : (cv.width || 480);
  const H = (rect && rect.width > 80) ? cssH : (cv.height || 200);
  if (typeof ctx.setTransform === 'function') ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, H);

  // White editorial background
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, W, H);

  const padL = 44, padR = 14, padT = 28, padB = 34;
  const pw = Math.max(40, W - padL - padR);
  const ph = Math.max(40, H - padT - padB);
  const Llen = cleanSeq.length;

  const vals = cleanSeq.split('').map(a => KD_MAP[a] ?? 0);
  const sm = vals.map((_, i) => {
    let s = 0, c = 0;
    for (let k = Math.max(0, i - 2); k <= Math.min(Llen - 1, i + 2); k++) { s += vals[k]; c++; }
    return s / c;
  });

  const xOf = idx => padL + (idx / Math.max(1, Llen - 1)) * pw;
  const yOf = v => padT + ((4.5 - Math.max(-4.5, Math.min(4.5, v))) / 9.0) * ph;
  const cx = safeCpos > 0 && safeCpos < Llen ? xOf(safeCpos - 0.5) : xOf(Math.min(Llen - 1, safeCpos));

  // CVD-safe zone fills (blue SP vs warm-amber/neutral Mature; light terracotta warning if TM detected)
  ctx.fillStyle = 'rgba(219, 234, 254, 0.58)'; // soft blue SP
  ctx.fillRect(padL, padT, Math.max(0, cx - padL), ph);
  ctx.fillStyle = hasTm ? 'rgba(254, 226, 226, 0.45)' : 'rgba(254, 243, 199, 0.42)'; // amber mature or rose if TM>=1
  ctx.fillRect(cx, padT, Math.max(0, padL + pw - cx), ph);

  // Plot frame border
  ctx.strokeStyle = '#cbd5e1';
  ctx.lineWidth = 1;
  ctx.strokeRect(padL, padT, pw, ph);

  // Zero line (WCAG >= 4.5:1 contrast)
  ctx.strokeStyle = '#64748b';
  ctx.lineWidth = 1.1;
  ctx.beginPath(); ctx.moveTo(padL, yOf(0)); ctx.lineTo(padL + pw, yOf(0)); ctx.stroke();

  // Gate 2 SP h-core threshold (KD8 = 1.48) in SP zone
  ctx.strokeStyle = '#035388';
  ctx.lineWidth = 1.25;
  ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(padL, yOf(1.48)); ctx.lineTo(cx, yOf(1.48)); ctx.stroke();

  // Gate 3 Mature TM threshold (KD19 = 1.60) in Mature zone
  ctx.strokeStyle = '#b53812';
  ctx.lineWidth = 1.3;
  ctx.setLineDash([5, 3]);
  ctx.beginPath(); ctx.moveTo(cx, yOf(1.60)); ctx.lineTo(padL + pw, yOf(1.60)); ctx.stroke();
  ctx.setLineDash([]);

  // Subtle highlight fill above 1.60 in mature region when curve rises above TM threshold
  const y16 = yOf(1.60);
  if (hasTm) {
    ctx.fillStyle = 'rgba(181, 56, 18, 0.16)';
    ctx.beginPath();
    let started = false;
    for (let i = safeCpos; i < Llen; i++) {
      const x = xOf(i), y = yOf(sm[i]);
      if (!started) { ctx.moveTo(x, y16); started = true; }
      ctx.lineTo(x, Math.min(y16, y));
    }
    if (started) {
      ctx.lineTo(xOf(Llen - 1), y16);
      ctx.closePath();
      ctx.fill();
    }
  }

  // Cleavage line
  ctx.strokeStyle = '#b53812';
  ctx.lineWidth = 1.75;
  ctx.beginPath(); ctx.moveTo(cx, padT); ctx.lineTo(cx, padT + ph); ctx.stroke();

  // 5-residue Kyte–Doolittle hydropathy curve
  ctx.strokeStyle = '#13202a';
  ctx.lineWidth = 2;
  ctx.lineJoin = 'round';
  ctx.lineCap = 'round';
  ctx.beginPath();
  sm.forEach((v, i) => {
    const x = xOf(i), y = yOf(v);
    if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
  });
  ctx.stroke();

  // Y-axis ticks & labels (Unicode minus)
  const measure = txt => (ctx.measureText && ctx.measureText(txt) && ctx.measureText(txt).width) || txt.length * 6.2;
  ctx.font = '600 10.5px -apple-system, BlinkMacSystemFont, "PingFang SC", sans-serif';
  ctx.fillStyle = '#334155';
  ctx.textAlign = 'right';
  ctx.fillText('+4.5', padL - 5, padT + 7);
  ctx.fillStyle = '#b53812';
  ctx.fillText('+1.6', padL - 5, yOf(1.60) + 3);
  ctx.fillStyle = '#334155';
  ctx.fillText('0.0', padL - 5, yOf(0) + 3);
  ctx.fillText('−4.5', padL - 5, padT + ph);

  // Subtle threshold callout inside mature zone (right-aligned)
  ctx.font = '600 9.5px -apple-system, BlinkMacSystemFont, "PingFang SC", sans-serif';
  ctx.fillStyle = '#9a2c10';
  ctx.textAlign = 'right';
  const tmTag = L('TM ≥1.60', '跨膜阈值 1.60');
  if (padL + pw - cx > measure(tmTag) + 8) {
    ctx.fillText(tmTag, padL + pw - 4, yOf(1.60) - 4);
  }

  // Dedicated top strip labels (ABOVE padT -> ZERO curve collisions & clamped inside canvas)
  ctx.font = '700 11px -apple-system, BlinkMacSystemFont, "PingFang SC", sans-serif';
  const spLbl = L(`SP (1–${safeCpos})`, `信号肽 (1–${safeCpos})`);
  const matLbl = hasTm
    ? L(`Mature (${tmStats.matLen} aa, TM≥1 · KD19=${maxMatKd19.toFixed(2)})`, `成熟肽 (${tmStats.matLen} aa, 跨膜 · KD19=${maxMatKd19.toFixed(2)})`)
    : L(`Mature (${tmStats.matLen} aa, TM=0 · KD19=${maxMatKd19.toFixed(2)})`, `成熟肽 (${tmStats.matLen} aa, 无跨膜 · KD19=${maxMatKd19.toFixed(2)})`);
  const spW = measure(spLbl);
  const matW = measure(matLbl);

  // Clamp SP label left-aligned at padL, Mature label safely placed without overlapping SP or clipping right edge
  ctx.textAlign = 'left';
  ctx.fillStyle = '#035388';
  ctx.fillText(spLbl, padL, 17);

  ctx.fillStyle = hasTm ? '#9a2c10' : '#046c4e';
  const desiredMatX = Math.max(cx + 6, padL + spW + 12);
  if (desiredMatX + matW <= W - padR) {
    ctx.textAlign = 'left';
    ctx.fillText(matLbl, desiredMatX, 17);
  } else {
    ctx.textAlign = 'right';
    // Shorten if extremely narrow
    const shortMat = hasTm
      ? L(`Mat ${tmStats.matLen}aa · TM≥1 (${maxMatKd19.toFixed(2)})`, `成熟 ${tmStats.matLen}aa · 跨膜 (${maxMatKd19.toFixed(2)})`)
      : L(`Mat ${tmStats.matLen}aa · TM=0`, `成熟 ${tmStats.matLen}aa · 无跨膜`);
    ctx.fillText((padL + spW + 10 + matW <= W - padR) ? matLbl : shortMat, W - padR, 17);
  }

  // X-axis residue ticks & bilingual axis title in padB band
  const axisY = padT + ph;
  ctx.strokeStyle = '#64748b';
  ctx.lineWidth = 1;
  ctx.fillStyle = '#475569';
  ctx.font = '600 10px -apple-system, BlinkMacSystemFont, "PingFang SC", sans-serif';

  // Tick 1
  ctx.beginPath(); ctx.moveTo(padL, axisY); ctx.lineTo(padL, axisY + 4); ctx.stroke();
  ctx.textAlign = 'left';
  ctx.fillText('1', padL, axisY + 14);

  // Tick End
  ctx.beginPath(); ctx.moveTo(padL + pw, axisY); ctx.lineTo(padL + pw, axisY + 4); ctx.stroke();
  ctx.textAlign = 'right';
  ctx.fillText(`${Llen} aa`, padL + pw, axisY + 14);

  // Cleavage tick (clamped so it never collides with '1' or end tick)
  const cTickLbl = `✂${safeCpos}`;
  const cTickX = Math.max(padL + 28, Math.min(padL + pw - 36, cx));
  ctx.strokeStyle = '#b53812';
  ctx.beginPath(); ctx.moveTo(cx, axisY); ctx.lineTo(cx, axisY + 5); ctx.stroke();
  ctx.fillStyle = '#b53812';
  ctx.textAlign = 'center';
  ctx.fillText(cTickLbl, cTickX, axisY + 14);

  // Bottom axis caption
  ctx.fillStyle = '#52646f';
  ctx.font = '600 10px -apple-system, BlinkMacSystemFont, "PingFang SC", sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(L('Residue position (5-aa Kyte–Doolittle window)', '氨基酸位点（5 残基 Kyte–Doolittle 窗口）'), padL + pw / 2, H - 5);
  ctx.textAlign = 'left';
}

/* ==================== #wetlab: Dual-Tier "5+1" Uncoupling Studio ==================== */
function _mutateMatureCodons(wtNt, matSeq, idxs) {
  const spLen = Math.round((wtNt.length - 6 - FLAG3_HIBIT_NT.length) / 3) - matSeq.length;
  let nt = wtNt;
  for (const idx of idxs) {
    const ntPos = 6 + (spLen + idx) * 3;
    if (ntPos < 6 || ntPos + 3 > wtNt.length - FLAG3_HIBIT_NT.length) return null;
    nt = nt.slice(0, ntPos) + 'GCC' + nt.slice(ntPos + 3);
  }
  return nt;
}

function buildSlimMutCds(wtNt, matSeq) {
  const mat = String(matSeq || '');
  let m;
  // 1. FAM20C S-x-E/D phospho-acceptor Ser -> Ala
  if ((m = mat.match(/S.[ED]/))) {
    const nt = _mutateMatureCodons(wtNt, mat, [m.index]);
    if (nt) {
      return {
        hasSlim: true,
        motifClass: 'FAM20C',
        label: L(`FAM20C Phospho-Null (${m[0]}→A${m[0].slice(1)}@${m.index + 1})`, `FAM20C 磷酸化失活（${m[0]}→A${m[0].slice(1)}@${m.index + 1}）`),
        nt
      };
    }
  }
  // 2. MAPK D-motif ([KR]{2,4}.{1,6}[LIVM].[LIVMF]): mutate first two basic docking residues -> Ala
  if ((m = mat.match(/[KR]{2,4}.{1,6}[LIVM].[LIVMF]/))) {
    const sub = m[0];
    const idxs = [];
    for (let i = 0; i < sub.length && idxs.length < 2; i++) {
      if (sub[i] === 'K' || sub[i] === 'R') idxs.push(m.index + i);
    }
    const nt = idxs.length ? _mutateMatureCodons(wtNt, mat, idxs) : null;
    if (nt) {
      return {
        hasSlim: true,
        motifClass: 'MAPK D-motif',
        label: L(`MAPK D-Motif Docking-Null (${m[0]}@${m.index + 1}, basic→AA)`, `MAPK D-基序对接失活（${m[0]}@${m.index + 1}，碱性残基→AA）`),
        nt
      };
    }
  }
  // 3. CDK RxL ([RK].L.{0,1}[FYLIVMP]): mutate R/K + L -> Ala
  if ((m = mat.match(/[RK].L.{0,1}[FYLIVMP]/))) {
    const nt = _mutateMatureCodons(wtNt, mat, [m.index, m.index + 2]);
    if (nt) {
      return {
        hasSlim: true,
        motifClass: 'CDK RxL',
        label: L(`CDK RxL Docking-Null (${m[0]}→A${m[0][1]}A${m[0].slice(3)}@${m.index + 1})`, `CDK RxL 对接失活（${m[0]}→A${m[0][1]}A${m[0].slice(3)}@${m.index + 1}）`),
        nt
      };
    }
  }
  // 4. CMGC Proline-directed [ST]P: mutate phospho-acceptor S/T -> Ala
  if ((m = mat.match(/[ST]P/))) {
    const nt = _mutateMatureCodons(wtNt, mat, [m.index]);
    if (nt) {
      return {
        hasSlim: true,
        motifClass: 'CMGC [ST]P',
        label: L(`CMGC Pro-Directed Phospho-Null (${m[0]}→A${m[0][1]}@${m.index + 1})`, `CMGC 脯氨酸导向磷酸化失活（${m[0]}→A${m[0][1]}@${m.index + 1}）`),
        nt
      };
    }
  }
  // 5. No canonical SLiM detected — NEVER silently fall back to ATG->ATT duplicate of Arm 2!
  return {
    hasSlim: false,
    motifClass: null,
    label: L('No canonical SLiM motif detected — neutral/scrambled control recommended', '未检出经典 SLiM 基序 — 建议采用中性/乱序对照或丙氨酸扫描'),
    nt: null
  };
}

function getWetlabDirectionLabel(p) {
  if (p.is_goldA && p.is_goldB) return L('Dual-Gold Heart⇄GI', '双 Gold 心⇄胃肠肝');
  if (p.is_goldA) return L('Gold Heart→GI', 'Gold 心→胃肠肝');
  if (p.is_goldB) return L('Gold GI→Heart', 'Gold 胃肠肝→心');
  const hasA = Boolean(p.dirA_src) && (p.dirA_fdr == null || p.dirA_fdr < 0.05);
  const hasB = Boolean(p.dirB_src) && (p.dirB_fdr == null || p.dirB_fdr < 0.05);
  const isDirA = (hasA && !hasB) ? true : (!hasA && hasB) ? false : ((p.scoreA || 0) >= (p.scoreB || 0));
  return isDirA ? L('Track-A Heart→GI', 'Track-A 心→胃肠肝') : L('Track-A GI→Heart', 'Track-A 胃肠肝→心');
}

function initWetlabStudio() {
  const cPeps = (DATA.peptides || []).filter(p => p.construct);
  const sel = document.getElementById('wetlabSelect');
  if (!sel) return;
  const prev = sel.value;
  sel.innerHTML = cPeps.map(p => {
    const dirLbl = getWetlabDirectionLabel(p);
    const tier = (p.evo_tier || '').split(':')[0];
    return `<option value="${escHtml(p.orf_uid)}">${escHtml(p.symbol)} (${escHtml(p.orf_id)}) · ${escHtml(dirLbl)} · ${escHtml(tier)}${p.is_ms_peptidein ? ' ★MS' : ''}</option>`;
  }).join('');
  if (prev && cPeps.some(p => p.orf_uid === prev)) sel.value = prev;
}

function getSelectedWetlabPeptide() {
  const sel = document.getElementById('wetlabSelect');
  const uid = sel ? sel.value : '';
  return (DATA.peptides || []).find(x => x.orf_uid === uid) || (DATA.peptides || []).find(x => x.construct);
}

function renderWetlabStudio() {
  translateStaticControls();
  initWetlabStudio();
  const p = getSelectedWetlabPeptide();
  const area = document.getElementById('wetlabDetailArea');
  if (!p || !p.construct || !area) return;
  const c = p.construct;
  const slimMut = buildSlimMutCds(c.wt_nt, p.mature_seq);
  const prmList = c.prm ? String(c.prm).split(';').map(s => s.trim()).filter(Boolean) : [];
  const prmHtml = prmList.length
    ? `<div class="mono" style="font-weight:700;font-size:13px;margin-top:3px;word-break:break-all;">${escHtml(prmList.join(' · '))}</div><div style="font-size:12px;color:var(--muted);margin-top:2px;">${L('Tryptic PRM-MS target (QC: S/N ≥ 10, dotp ≥ 0.90)', '胰蛋白酶 PRM-MS 靶肽（质控：S/N ≥ 10，dotp ≥ 0.90）')}</div>`
    : `<div style="font-size:12.5px;color:${COL_AMB};font-weight:600;margin-top:3px;">${L('No standard tryptic PRM fragment (6–22 aa) in mature sequence — intact-peptide PRM or chymotrypsin/Asp-N digest recommended.', '成熟序列无标准胰蛋白酶 PRM 肽段（6–22 aa）— 建议采用完整肽 PRM 或胰凝乳蛋白酶/Asp-N 酶解。')}</div>`;

  const cpMat = registerCopyPayload(p.mature_seq);
  const cpWt = registerCopyPayload(c.wt_nt);
  const cpDatg = registerCopyPayload(c.datg_nt);
  const cpDsp = registerCopyPayload(c.dsp_nt);
  const cpSlim = slimMut.hasSlim ? registerCopyPayload(slimMut.nt) : null;

  const arm5RowHtml = slimMut.hasSlim
    ? `<tr><td><b>${L('Arm 5 · Tier-II Kozak-SLiM-Mut', '第 5 组 · Tier-II 基序失活突变体')}</b> (${escHtml(slimMut.label)})</td><td>${L('Absent (−)', '缺失 (−)')}</td><td><span class="pill pill-t1">${L('Present (+)', '表达 (+)')}</span></td><td><span class="pill pill-t2">${L('Motif-Null (−)', '基序失活 (−)')}</span></td><td class="mono"><b>H1:(−)</b> | H2:(−) | H3:(−) | H4:(+) · <i>${L('Tests necessity of detected kinase phosphorylation or docking motif', '检验检出激酶磷酸化或对接基序的功能必要性')}</i></td></tr>`
    : `<tr><td><b>${L('Arm 5 · Tier-II Motif-Control', '第 5 组 · Tier-II 基序对照')}</b> (${escHtml(slimMut.label)})</td><td>${L('Absent (−)', '缺失 (−)')}</td><td><span class="pill pill-t2">${L('Design Required', '需另行设计')}</span></td><td>${L('Neutral / Scrambled', '中性/乱序对照')}</td><td class="mono"><i>${L('No canonical FAM20C/MAPK/CDK/CMGC SLiM in mature chain; Arm 5 is not auto-generated (never duplicates Arm 2 ΔATG). Use neutral/scrambled mature control or systematic Ala scan.', '成熟肽未检出经典 FAM20C/MAPK/CDK/CMGC 线性基序；不自动生成重复的 ΔATG 序列，建议采用中性/乱序对照或丙氨酸扫描。')}</i></td></tr>`;

  const arm5CardHtml = slimMut.hasSlim
    ? `<div class="construct-card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;"><b>${L('Arm 5 · Tier-II Kozak-SLiM-Mut CDS', '第 5 组 · Tier-II 基序失活突变体 CDS')} (${escHtml(slimMut.label)})</b><button type="button" class="btn-outline" data-copy-key="${cpSlim}" onclick="copyFromBtn(this)">${L('Copy SLiM-Mut CDS', '复制基序突变 CDS')}</button></div>
        <div class="code-pre">${escHtml(slimMut.nt)}</div>
      </div>`
    : `<div class="construct-card nar-note">
        <div><b>${L('Arm 5 · SLiM-Null Control Status', '第 5 组 · 线性基序失活对照说明')}</b></div>
        <p style="margin-top:6px;font-size:13px;color:var(--muted);">${escHtml(slimMut.label)}. ${L('For peptides lacking a canonical linear kinase motif (3D-surface interaction candidates), synthesize a scrambled-sequence mature control or perform interface alanine scanning rather than repeating the Arm 2 ΔATG construct.', '对于不含经典线性激酶基序的微肽（可能通过三维表面界面互作），建议采用成熟肽乱序对照或界面丙氨酸扫描，以避免与第 2 组 ΔATG 重复。')}</p>
      </div>`;

  area.innerHTML = `
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px;margin-bottom:16px;">
      <div class="construct-card"><div style="font-size:12.5px;color:var(--subtle);">${L('Host & Evolutionary Stratum', '宿主与演化层级')}</div><div style="font-weight:800;font-size:15px;margin-top:2px;"><i>${escHtml(p.symbol)}</i> (${escHtml((p.evo_tier || '').split(':')[0])})</div><div style="font-size:12.5px;color:var(--muted);">${escHtml(getWetlabDirectionLabel(p))} · mm39: ${escHtml(p.mouse_ortholog || L('Primate-specific', '灵长类特异'))}</div></div>
      <div class="construct-card"><div style="font-size:12.5px;color:var(--subtle);">${L('Cleavage & Soluble Mature Chain', '信号肽切割与成熟肽')}</div><div style="font-weight:800;font-size:15px;margin-top:2px;">1–${p.cleavage_site} ✂ ${p.mature_len} aa</div><div style="font-size:12.5px;color:var(--muted);">${L('MW:', '分子量：')} ${fmtStat(c.mw_kda, 2)} kDa (${L('Mature TM = 0', '成熟区无跨膜')})</div></div>
      <div class="construct-card"><div style="font-size:12.5px;color:var(--subtle);">${L('Net Charge (pH 7.4) & Hydropathy', '生理电荷与疏水性')}</div><div style="font-weight:800;font-size:15px;margin-top:2px;">${L('Charge:', '净电荷：')} ${modFmtSigned(c.charge, 2)} e</div><div style="font-size:12.5px;color:var(--muted);">GRAVY (KD): ${modFmtSigned(c.gravy, 2)}</div></div>
      <div class="construct-card"><div style="font-size:12.5px;color:var(--subtle);">${L('30-kDa Plasma ¹³C/¹⁵N PRM-MS Peptide', '30-kDa 血浆超滤 + ¹³C/¹⁵N PRM 靶肽')}</div>${prmHtml}</div>
    </div>
    <div class="table-wrap" tabindex="0" style="margin-bottom:16px;">
      <table class="atlas-tbl">
        <thead>
          <tr>
            <th>${L('Falsifiable "5+1" Construct Arm', '可证伪「5+1」实验干预组')}</th>
            <th>${L('Native Host lncRNA Folding', '天然宿主 lncRNA 折叠')}</th>
            <th>${L('Intracellular Peptide', '胞内微肽合成')}</th>
            <th>${L('Secreted Mature Ligand', '胞外分泌成熟配体')}</th>
            <th>${L('Truth Signature (H1 Secreted SLiM | H2 Host RNA | H3 Intra-Pep | H4 Motif-Indep.)', '排他真值签名（H1 分泌基序配体 | H2 宿主 RNA | H3 胞内滞留 | H4 基序无关）')}</th>
          </tr>
        </thead>
        <tbody>
          <tr><td><b>${L('Arm 1 · Tier-I FL-WT-HiBiT', '第 1 组 · Tier-I 天然全长 FL-WT-HiBiT')}</b> (${L('Native full-length exons', '天然全长外显子 cDNA')})</td><td><span class="pill pill-t1">${L('Intact (+)', '完整 (+)')}</span></td><td><span class="pill pill-t1">${L('Present (+)', '表达 (+)')}</span></td><td><span class="pill pill-gi">${L('Secreted (+)', '分泌 (+)')}</span></td><td class="mono"><b>H1:(+)</b> | H2:(+) | H3:(+) | H4:(+)</td></tr>
          <tr><td><b>${L('Arm 2 · Tier-I FL-ΔATG', '第 2 组 · Tier-I 翻译失活 FL-ΔATG')}</b> (${L('Single-nt ATG→ATT, 0 codon rewrite', '单碱基 ATG→ATT，零密码子改写')})</td><td><span class="pill pill-t1">${L('&gt;99.9% Intact (+)', '&gt;99.9% 完整 (+)')}</span></td><td>${L('Absent (−)', '缺失 (−)')}</td><td>${L('Absent (−)', '缺失 (−)')}</td><td class="mono"><b>H1:(−)</b> | H2:(+) | H3:(−) | H4:(−) · <i>${L('Rules out cis/trans lncRNA scaffold effect', '排除宿主 lncRNA 非编码折叠效应')}</i></td></tr>
          <tr><td><b>${L('Arm 3 · Tier-II Kozak-sORF-WT', '第 3 组 · Tier-II 剥离侧翼 Kozak-WT')}</b> (${L('Flank-stripped optimized CDS', '剥离非编码侧翼纯编码框')})</td><td>${L('Absent (−)', '缺失 (−)')}</td><td><span class="pill pill-t1">${L('Present (+)', '表达 (+)')}</span></td><td><span class="pill pill-gi">${L('Secreted (+)', '分泌 (+)')}</span></td><td class="mono"><b>H1:(+)</b> | H2:(−) | H3:(+) | H4:(+)</td></tr>
          <tr><td><b>${L('Arm 4 · Tier-II Kozak-sORF-ΔSP', '第 4 组 · Tier-II 切除信号肽 Kozak-ΔSP')}</b> (${L('Signal peptide deleted', '切除信号肽阻断分泌')})</td><td>${L('Absent (−)', '缺失 (−)')}</td><td><span class="pill pill-t1">${L('Retained (+)', '胞内滞留 (+)')}</span></td><td>${L('ER-Blocked (−)', '内质网阻断 (−)')}</td><td class="mono"><b>H1:(−)</b> | H2:(−) | H3:(+) | H4:(−) · <i>${L('Rules out intracellular retention effect', '排除胞内未分泌微肽滞留效应')}</i></td></tr>
          ${arm5RowHtml}
          <tr><td><b>${L('Arm 6 · FL-ΔATG + ≥95% Synthetic Mature / pSer Peptide (10–100 nM)', '第 6 组 · FL-ΔATG + ≥95% 合成成熟肽 / pSer 肽回补（10–100 nM）')}</b></td><td><span class="pill pill-t1">${L('Intact (+)', '完整 (+)')}</span></td><td>${L('Exogenous', '外源纯肽')}</td><td><span class="pill pill-gi">${L('Restored (+)', '外源恢复 (+)')}</span></td><td class="mono"><b>H1:(+)</b> | H2:(+) | H3:(−) | H4:(+) · <i>${L('Tests chemically defined extracellular sufficiency', '检验外源纯化成熟配体充分性回补')}</i></td></tr>
        </tbody>
      </table>
    </div>
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:12px;margin-bottom:14px;">
      <div class="construct-card" style="border-left:4px solid var(--cardio, #b53812);">
        <div style="font-weight:800;font-size:12.5px;color:${COL_POS};">${L('Transmembrane Track A · Surface Receptor Orthosteric vs. Allosteric BS³ + MST', '跨膜机制 A · 细胞膜受体正构激动与变构增敏（BS³ + MST）')}</div>
        <div style="font-size:13px;color:var(--muted);margin-top:4px;">${L('Membrane-impermeable BS³ surface crosslinking + recombinant ACVR1B / TGFBR1 ectodomain MST titration (± sub-threshold 0.5 ng/mL Activin A / TGF-β1) → p-SMAD2/3 & STK4 → NR4A3 nuclear regulation.', '活细胞非透膜 BS³ 交联 + 重组 ACVR1B/TGFBR1 胞外域 MST 滴定（对比 ± 0.5 ng/mL Activin A / TGF-β1），区分直接正构激动与变构增敏 → p-SMAD2/3 与 STK4 → NR4A3 核调控。')}</div>
      </div>
      <div class="construct-card" style="border-left:4px solid var(--sapphire, #035388);">
        <div style="font-weight:800;font-size:12.5px;color:${COL_NEG};">${L('Transmembrane Track B · 4 °C / 37 °C Endocytosis + LKB1/CaMKK2 Epistasis & Plasma PRM-MS', '跨膜机制 B · 4 °C / 37 °C 内吞阻滞 + LKB1/CaMKK2 上位性与血浆 PRM-MS')}</div>
        <div style="font-size:13px;color:var(--muted);margin-top:4px;">${L('4 °C arrest vs. 37 °C ± Pitstop-2 (15 μM) / Dynasore (40 μM) + STK11 siRNA vs. STO-609 (10 μM) for ULK1 pS555–AMPK pT172–ACC pS79; plasma 30-kDa MWCO + C18 SPE + ¹³C/¹⁵N Orbitrap PRM-MS (CV < 15%).', '4 °C 阻滞对比 37 °C ± Pitstop-2 / Dynasore 联合 STK11 siRNA 与 STO-609 解析 ULK1 pS555–AMPK pT172–ACC pS79；血浆经 30-kDa 超滤 + C18 + ¹³C/¹⁵N Orbitrap PRM-MS 定量（CV < 15%）。')}</div>
      </div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;"><b>${L('Arm 6 · ≥95% RP-HPLC Synthetic Mature / pSer Secreted Peptide (H₂N–Mature–OH)', '第 6 组 · ≥95% RP-HPLC 合成成熟肽 / pSer 肽（H₂N–Mature–OH）')}</b><button type="button" class="btn-outline" data-copy-key="${cpMat}" onclick="copyFromBtn(this)">${L('Copy Mature AA', '复制成熟肽')}</button></div>
      <div class="code-pre">${escHtml(p.mature_seq)}</div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;"><b>${L('Arm 3 · Tier-II Kozak-sORF-WT-3×Flag-HiBiT CDS', '第 3 组 · Tier-II Kozak-sORF-WT-3×Flag-HiBiT 编码序列')}</b><button type="button" class="btn-outline" data-copy-key="${cpWt}" onclick="copyFromBtn(this)">${L('Copy WT CDS', '复制 WT CDS')}</button></div>
      <div class="code-pre">${escHtml(c.wt_nt)}</div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;"><b>${L('Arm 2 · Translation-Null ΔATG (ATG→ATT) CDS', '第 2 组 · 翻译失活 ΔATG（ATG→ATT）编码序列')}</b><button type="button" class="btn-outline" data-copy-key="${cpDatg}" onclick="copyFromBtn(this)">${L('Copy ΔATG CDS', '复制 ΔATG CDS')}</button></div>
      <div class="code-pre">${escHtml(c.datg_nt)}</div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;"><b>${L('Arm 4 · ER-Blocked ΔSP-3×Flag-HiBiT CDS', '第 4 组 · 切除信号肽 ΔSP-3×Flag-HiBiT 编码序列')}</b><button type="button" class="btn-outline" data-copy-key="${cpDsp}" onclick="copyFromBtn(this)">${L('Copy ΔSP CDS', '复制 ΔSP CDS')}</button></div>
      <div class="code-pre">${escHtml(c.dsp_nt)}</div>
    </div>
    ${arm5CardHtml}`;
}

function exportWetlabOrderTSV() {
  const p = getSelectedWetlabPeptide();
  if (!p || !p.construct) return;
  const c = p.construct;
  const sm = buildSlimMutCds(c.wt_nt, p.mature_seq);
  const prmVal = c.prm ? c.prm : 'No standard tryptic fragment (6-22 aa); use intact-peptide or chymotrypsin/Asp-N PRM';
  const rows = [
    ['Arm', 'Construct_Name', 'Host_Symbol', 'ORF_ID', 'Sequence_Type', 'Sequence', 'Expected_H1_Readout'],
    ['Arm_1_Spec', `${p.symbol}_TierI_FL_WT_HiBiT`, p.symbol, p.orf_id, 'Native_Exonic_cDNA_Spec', `Clone full-length native exonic ${p.ensg} cDNA + C-term HiBiT before stop codon`, 'Positive (+)'],
    ['Arm_2_Spec', `${p.symbol}_TierI_FL_dATG`, p.symbol, p.orf_id, 'Single_Nt_ATG_to_ATT_Spec', `Mutate sORF start ATG->ATT in full-length ${p.ensg} cDNA (0 internal codon rewrite)`, 'Negative (-)'],
    ['Arm_2_CDS', `${p.symbol}_TierII_Kozak_dATG_TranslationNull`, p.symbol, p.orf_id, 'DNA_CDS', c.datg_nt, 'Negative (-)'],
    ['Arm_3_CDS', `${p.symbol}_TierII_Kozak_WT_3xFlag_HiBiT`, p.symbol, p.orf_id, 'DNA_CDS', c.wt_nt, 'Positive (+)'],
    ['Arm_4_CDS', `${p.symbol}_TierII_Kozak_dSP_3xFlag_HiBiT`, p.symbol, p.orf_id, 'DNA_CDS', c.dsp_nt, 'Negative (-)'],
    ['Arm_5_CDS', `${p.symbol}_TierII_Kozak_SLiM_Mut`, p.symbol, p.orf_id, sm.hasSlim ? `DNA_CDS (${sm.motifClass})` : 'Design_Required_No_Canonical_SLiM', sm.hasSlim ? sm.nt : 'No canonical SLiM motif detected; use neutral/scrambled control or Ala scan', sm.hasSlim ? 'Negative (-)' : 'Control Required'],
    ['Arm_6_Peptide', `${p.symbol}_Synthetic_Mature_HPLC95`, p.symbol, p.orf_id, 'Synthetic_AA', p.mature_seq, 'Rescue Positive (+)'],
    ['PRM_Heavy_IS', `${p.symbol}_13C15N_Orbitrap_PRM`, p.symbol, p.orf_id, c.prm ? 'Heavy_Tryptic_PRM_Peptide' : 'Alternate_Digest_Required', prmVal, c.prm ? 'S/N>=10, dotp>=0.90, CV<15%' : 'Intact / Non-tryptic PRM']
  ];
  const tsv = rows.map(r => r.map(v => String(v ?? '').replace(/[\t\r\n]+/g, ' ')).join('\t')).join('\n');
  _saveBlob(`${p.symbol}_${p.orf_id}_5plus1_Order_Sheet.tsv`, tsv, 'text/tab-separated-values;charset=utf-8;');
}

function exportWetlabFASTA() {
  const p = getSelectedWetlabPeptide();
  if (!p || !p.construct) return;
  const c = p.construct;
  const sm = buildSlimMutCds(c.wt_nt, p.mature_seq);
  const seqs = [
    `>${p.symbol}|${p.orf_id}|Arm3_Kozak_WT_3xFlag_HiBiT_CDS\n${c.wt_nt}`,
    `>${p.symbol}|${p.orf_id}|Arm2_Kozak_dATG_TranslationNull_CDS\n${c.datg_nt}`,
    `>${p.symbol}|${p.orf_id}|Arm4_Kozak_dSP_ERBlocked_CDS\n${c.dsp_nt}`
  ];
  if (sm.hasSlim && sm.nt) {
    seqs.push(`>${p.symbol}|${p.orf_id}|Arm5_Kozak_SLiM_Mut_${sm.motifClass.replace(/\s+/g, '_')}_CDS\n${sm.nt}`);
  }
  seqs.push(`>${p.symbol}|${p.orf_id}|Arm6_Mature_Secreted_Peptide_${p.mature_len}aa\n${p.mature_seq}`);
  _saveBlob(`${p.symbol}_${p.orf_id}_5plus1_Constructs.fasta`, seqs.join('\n') + '\n', 'text/plain;charset=utf-8;');
}

/* ==================== #kinome: Module 5 ROC & AlphaFold Kinome Triads ==================== */
const MOD5_COHORT_LABELS = {
  'Failing LV DCM/ICM (n=64)':      ["Failing LV DCM/ICM (n = 64)", '终末期心衰左心室 DCM/ICM（n = 64）'],
  'MAGNet Heart Failure (n=356)':   ["MAGNet Heart Failure (n = 356)", 'MAGNet 心力衰竭左心室队列（n = 356）'],
  'Ulcerative Colitis (n=226)':     ["Ulcerative Colitis (n = 226)", '溃疡性结肠炎 PROTECT 队列（n = 226）'],
  'Ileal Crohns / IBD (n=322)':     ["Ileal Crohn's / IBD (n = 322)", '回肠克罗恩病 / IBD RISK 队列（n = 322）'],
  'MASLD Fibrosis F3-F4 (n=216)':   ["MASLD Fibrosis F3–F4 (n = 216)", 'MASLD 肝纤维化 F3–F4 队列（n = 216）']
};

function _getAllMod5Triads(M5) {
  const raw = [...(M5.top_dirB_triads || []), ...(M5.top_dirA_triads || []), ...(M5.receptor_secreted_triads || [])];
  const seen = new Set();
  const out = [];
  for (const t of raw) {
    const k = [t.direction, t.source_organ, t.secreted_micropeptide, t.target_organ, t.target_kinase, t.target_effector_axis].join('|');
    if (seen.has(k)) continue;
    seen.add(k);
    out.push(t);
  }
  return out;
}

function filterMod5Triads(dirVal, qVal) {
  if (dirVal != null) mod5TriadFilter.dir = dirVal;
  if (qVal != null) mod5TriadFilter.q = qVal;
  renderMod5KinomeTab(true);
}

function renderMod5KinomeTab(skipScanner) {
  translateStaticControls();
  const M5 = window.EVOCARDIOGI_MOD5;
  const grid = document.getElementById('mod5SummaryGrid');
  if (!M5 || !grid) return;

  const rocs = Object.entries(M5.panel_rocs || {}).map(([k, v]) => {
    const lbl = MOD5_COHORT_LABELS[k] ? L(MOD5_COHORT_LABELS[k][0], MOD5_COHORT_LABELS[k][1]) : escHtml(k.replace(/Crohns/g, "Crohn's").replace(/F3-F4/g, 'F3–F4'));
    const leadsHtml = (v.leads || []).slice(0, 5).map(sym => _m14GeneBtn(sym)).join(', ');
    const pct = Math.max(0, Math.min(100, ((Number(v.auc) - 0.5) / 0.5) * 100));
    return `
      <div class="leader-item" style="cursor:default;">
        <div style="min-width:0;flex:1;">
          <div style="font-weight:800;font-size:13px;">${escHtml(lbl)}</div>
          <div style="font-size:12.5px;color:var(--muted);margin-top:2px;">${L('Panel Leads:', '核心组合：')} ${leadsHtml}</div>
          <div style="margin-top:6px;display:flex;align-items:center;gap:8px;">
            <div class="score-bar-bg" style="width:96px;" aria-hidden="true"><div class="score-bar-fill" style="width:${pct.toFixed(1)}%;background:${COL_POS};"></div></div>
            <span class="mono" style="font-size:11.5px;color:var(--subtle);">95% CI ${fmtStat(v.ci_low, 3)}–${fmtStat(v.ci_high, 3)}</span>
          </div>
        </div>
        <div style="text-align:right;flex-shrink:0;"><span class="pill pill-cardio" style="white-space:nowrap;">${L('5-Fold CV AUC', '5 折 AUC')} = ${fmtStat(v.auc, 3)}</span></div>
      </div>`;
  }).join('');

  const allTriads = _getAllMod5Triads(M5);
  const q = (mod5TriadFilter.q || '').trim().toUpperCase();
  const dir = mod5TriadFilter.dir || 'all';
  const filteredTriads = allTriads.filter(t => {
    if (dir === 'A' && !String(t.direction || '').startsWith('DirA')) return false;
    if (dir === 'B' && !String(t.direction || '').startsWith('DirB')) return false;
    if (dir === 'rec' && !t.is_receptor_or_secreted_kinase) return false;
    if (!q) return true;
    return [t.secreted_micropeptide, t.target_kinase, t.afk_kinase_group, t.source_organ, t.target_organ, t.target_effector_axis, fmtOrgan(t.source_organ), fmtOrgan(t.target_organ)]
      .some(x => String(x || '').toUpperCase().includes(q));
  });

  // When unfiltered default ('all', no query), pick diverse micropeptides (max 2 per host) for top 8 display
  let displayTriads = filteredTriads;
  if (!q && dir === 'all') {
    const perHost = {};
    const diverse = [];
    for (const t of filteredTriads) {
      const h = t.secreted_micropeptide;
      if ((perHost[h] || 0) >= 2) continue;
      perHost[h] = (perHost[h] || 0) + 1;
      diverse.push(t);
      if (diverse.length >= 8) break;
    }
    displayTriads = diverse;
  } else {
    displayTriads = filteredTriads.slice(0, 12);
  }

  let hasSuppressionNote = false;
  const trs = displayTriads.length
    ? displayTriads.map(t => {
        const hit = findAtlasPeptide(t.secreted_micropeptide);
        const isSupp = t.r_sep_to_kinase != null && t.r_kinase_to_effector != null && t.r_total_sep_to_effector != null &&
          Math.abs(t.r_sep_to_kinase * t.r_kinase_to_effector) > Math.abs(t.r_total_sep_to_effector) + 1e-6;
        if (isSupp) hasSuppressionNote = true;
        const medPct = Math.min(100, Math.max(0, Number(t.proportion_mediated_pct || 0)));
        const effClean = String(t.target_effector_axis || '').replace(/_/g, ' ');
        const grp = String(t.afk_kinase_group || '').split('_')[0];
        const openAttr = hit ? `data-id="${escHtml(hit.ensg)}"` : `onclick="openBySymbol('${escHtml(t.secreted_micropeptide)}')"`;
        return `
          <div class="leader-item" tabindex="0" role="button" ${openAttr} onkeydown="if(event.key==='Enter'||event.key===' '){event.preventDefault();this.click();}">
            <div style="min-width:0;flex:1;">
              <div style="font-weight:800;font-size:12.5px;">${escHtml(fmtOrgan(t.source_organ))} <i>${escHtml(t.secreted_micropeptide)}</i> → ${escHtml(fmtOrgan(t.target_organ))} <b>${escHtml(t.target_kinase)}</b> <span style="color:var(--subtle);font-weight:600;">(${escHtml(grp)})</span></div>
              <div style="font-size:12px;color:var(--muted);margin-top:2px;">${L('Effector:', '效应轴：')} ${escHtml(effClean)} · <i>n</i> = ${t.n_paired_donors} · BH-FDR = ${fmtP(t.sobel_fdr)}</div>
              <div style="margin-top:5px;display:flex;align-items:center;gap:8px;">
                <div class="score-bar-bg" style="width:76px;" aria-hidden="true"><div class="score-bar-fill" style="width:${medPct}%;background:${COL_OK};"></div></div>
                <span class="mono" style="font-size:11.5px;color:var(--subtle);">Sobel <i>Z</i> = ${modFmtSigned(t.sobel_mediation_z, 2)}</span>
              </div>
            </div>
            <div style="text-align:right;flex-shrink:0;"><span class="pill pill-gi" style="white-space:nowrap;">${L('Mediated', 'Sobel 中介')} ${t.proportion_mediated_pct}%${isSupp ? '*' : ''}</span></div>
          </div>`;
      }).join('')
    : `<div class="nar-empty">${L('No matching AlphaFold Kinome triads found. Clear or broaden your search filter.', '未找到匹配的 AlphaFold Kinome 激酶介导三元组，请清空或放宽筛选条件。')}</div>`;

  const suppNote = hasSuppressionNote
    ? `<div style="font-size:11.5px;color:var(--subtle);margin-top:6px;">* ${L('Proportion mediated capped at 100% where indirect effect exceeds total effect (statistical suppression / opposite-sign direct path).', '* 当间接效应绝对值超过总效应（统计抑制效应）时，Sobel 中介比例封顶显示为 100%。')}</div>`
    : '';

  grid.innerHTML = `
    <div>
      <div style="font-weight:800;font-size:13.5px;margin-bottom:8px;color:${COL_POS};">${L('● Stratified 5-Fold Cross-Validated Diagnostic ROC (5 Cohorts, n = 1,184; Fig. 7c adds GSE130970 n = 78 → 1,262)', '● 五大临床队列 5 折交叉验证多微肽诊断 ROC（n = 1,184；Fig. 7c 含 GSE130970 n = 78 合计 1,262）')}</div>
      <div class="leader-list">${rocs}</div>
    </div>
    <div>
      <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:8px;">
        <div style="font-weight:800;font-size:13.5px;color:${COL_OK};">${L(`● AlphaFold Kinome Sobel Mediation Triads (${(M5.n_mediation_triads || 15991).toLocaleString('en-US')} Total; ${allTriads.length} Top Curated)`, `● AlphaFold Kinome 同供体 Sobel 激酶介导三元组（共 ${(M5.n_mediation_triads || 15991).toLocaleString('en-US')} 条；精选 ${allTriads.length} 条）`)}</div>
      </div>
      <div style="display:flex;gap:6px;flex-wrap:wrap;margin-bottom:8px;align-items:center;">
        <select class="f-ctrl" style="width:auto;min-width:135px;height:34px;font-size:12px;" aria-label="${L('Filter triad direction', '筛选三元组方向')}" onchange="filterMod5Triads(this.value, null)">
          <option value="all" ${dir === 'all' ? 'selected' : ''}>${L('All Directions', '全部方向')}</option>
          <option value="B" ${dir === 'B' ? 'selected' : ''}>${L('Dir B · GI/Liver → Heart', '方向 B · 胃肠肝 → 心脏')}</option>
          <option value="A" ${dir === 'A' ? 'selected' : ''}>${L('Dir A · Heart → GI/Liver', '方向 A · 心脏 → 胃肠肝')}</option>
          <option value="rec" ${dir === 'rec' ? 'selected' : ''}>${L('Receptor / Secreted Kinases', '受体 / 分泌激酶')}</option>
        </select>
        <input type="search" class="f-ctrl" style="flex:1;min-width:140px;height:34px;font-size:12px;" aria-label="${L('Filter kinome triads', '搜索激酶三元组')}" placeholder="${L('Filter SEP, kinase, organ...', '筛选微肽、激酶或器官...')}" value="${escHtml(mod5TriadFilter.q)}" oninput="filterMod5Triads(null, this.value)" />
        <span class="mono" style="font-size:11.5px;color:var(--subtle);">${displayTriads.length}/${filteredTriads.length}</span>
      </div>
      <div class="leader-list">${trs}</div>
      ${suppNote}
    </div>`;

  if (!skipScanner) runInlineKinomePredictor();
}

/* ==================== Live 4-Gate Multi-FASTA Sequence Scanner ==================== */
function loadScannerPreset(idx) {
  const el = document.getElementById('seqPredInput');
  if (!el) return;
  if (idx === 1) {
    el.value = '>CCDC144NL-AS1_c17riboseqorf235_DNA_CDS\nATGATGAAGAGTTATATAATGATCTACTTGCATTTAATGAACATGCAGAGAACAGCGACTTCTCATCTTGAAAAACTCCCCCACTCTACTGAGGCTTGCATTTTGCAGCTGTCTTTCATGTAA';
  } else if (idx === 2) {
    el.value = '>PPP1R14B-AS1_c11riboseqorf251_MS_Peptidein\nMQGSGHRVQTGSLIVSATGLRPAPTWSAGATRLEQSSNPLLLGKLPGSR';
  } else {
    el.value = [
      '>CCDC144NL-AS1_Soluble_CardioSEP_Control',
      'MMKSYIMIYLHLMNMQRTATSHLEKLPHSTEACILQLSFM',
      '>MitoTransit_ArgHelix_Negative_Control_Gate1_Fail',
      'MLRRLRRLRRLVRALRSLRRLAAQSTVKPQLSTEDKLLPGSR',
      '>Sarcoplasmic_SinglePass_TM_Microprotein_Gate3_Fail',
      'MKKFFILLLLAVVLLAAAGATRSQLEKLPQSTEVILFILIVLVIIVLLFIVLFLKRS'
    ].join('\n');
  }
  runInlineKinomePredictor();
}

function parseMultiFastaEntries(text) {
  const lines = String(text || '').trim().split(/\r?\n/);
  const entries = [];
  let curHdr = 'Query_1', curSeq = [];
  for (const ln of lines) {
    const t = ln.trim();
    if (!t) continue;
    if (t.startsWith('>')) {
      if (curSeq.length) entries.push({ id: curHdr, raw: curSeq.join('') });
      curHdr = t.slice(1).trim().split(/\s+/)[0].replace(/[^\w:.-]/g, '_').replace(/^-/, '_') || `Query_${entries.length + 1}`;
      curSeq = [];
    } else {
      curSeq.push(t);
    }
  }
  if (curSeq.length) entries.push({ id: curHdr, raw: curSeq.join('') });
  return { entries: entries.slice(0, 100), truncated: entries.length > 100, totalCount: entries.length };
}

function _translateLongestOrf(dna) {
  const starts = ['ATG', 'CTG', 'GTG', 'TTG'];
  let bestAtg = null;
  let bestNear = null;
  for (let frame = 0; frame < 3; frame++) {
    for (let i = frame; i + 3 <= dna.length; i += 3) {
      const cod = dna.slice(i, i + 3);
      if (!starts.includes(cod)) continue;
      let pep = '';
      for (let j = i; j + 3 <= dna.length; j += 3) {
        const c = dna.slice(j, j + 3);
        const aa = CODON_STD[c] || 'X';
        if (aa === '*') break;
        pep += (j === i && cod !== 'ATG') ? 'M' : aa;
      }
      if (cod === 'ATG') {
        if (!bestAtg || pep.length > bestAtg.pep.length) bestAtg = { pep, startCodon: cod };
      } else {
        if (!bestNear || pep.length > bestNear.pep.length) bestNear = { pep, startCodon: cod };
      }
    }
  }
  if (bestAtg && bestAtg.pep.length >= 20) return bestAtg;
  if (bestNear && bestNear.pep.length >= 20) return bestNear;
  if (bestAtg) return bestAtg;
  if (bestNear) return bestNear;
  // Direct frame-0 translation fallback
  let pep = '';
  for (let i = 0; i + 3 <= dna.length; i += 3) {
    const aa = CODON_STD[dna.slice(i, i + 3)] || 'X';
    if (aa === '*') break;
    pep += aa;
  }
  return { pep, startCodon: dna.slice(0, 3) };
}

function _matchOverlapping(str, regex) {
  const out = [];
  for (const m of str.matchAll(regex)) {
    const hit = m[1] || m[0];
    if (hit) out.push(`${hit}@${m.index + 1}`);
  }
  return out;
}

function evaluateOneSequence(entry) {
  const cleaned = String(entry.raw || '').toUpperCase().replace(/[\s\d-]+/g, '').replace(/\*+$/, '');
  if (!cleaned) {
    return { id: entry.id, valid: false, msg: L('Empty sequence body after removing whitespace/numbers.', '去除空白与数字后序列为空。') };
  }
  if (/[^A-Z]/.test(cleaned)) {
    const bad = [...new Set(cleaned.match(/[^A-Z]/g))].slice(0, 6).join(' ');
    return { id: entry.id, valid: false, msg: L(`Non-alphabetic characters detected (${bad}). Paste canonical 20-AA or DNA/RNA sequence.`, `检测到非法字符（${bad}），请粘贴标准 20 种氨基酸或 DNA/RNA 序列。`) };
  }

  let inputMode = 'AA';
  let startCodon = 'ATG';
  let seq = cleaned;
  if (/^[ATCGUN]+$/.test(cleaned) && cleaned.length >= 30) {
    inputMode = cleaned.includes('U') ? 'RNA→AA' : 'DNA→AA';
    const dna = cleaned.replace(/U/g, 'T');
    const tr = _translateLongestOrf(dna);
    seq = tr.pep;
    startCodon = tr.startCodon || 'ATG';
  } else {
    const invalidAa = [...new Set(seq.match(/[^ACDEFGHIKLMNPQRSTVWY]/g) || [])];
    if (invalidAa.length) {
      return {
        id: entry.id,
        valid: false,
        msg: L(`Invalid amino-acid letters detected: ${invalidAa.join(', ')}. Expected canonical 20-AA alphabet [ACDEFGHIKLMNPQRSTVWY].`, `检测到非标准氨基酸字符：${invalidAa.join('、')}。请输入 20 种标准氨基酸单字母序列。`)
      };
    }
  }

  if (seq.length < 20 || seq.length > 200) {
    return {
      id: entry.id,
      valid: false,
      msg: L(`Length ${seq.length} aa is outside the [20, 200] aa micropeptide scan window (4-gate passing window: 24–140 aa).`, `序列长度 ${seq.length} aa 超出 [20, 200] aa 微肽扫描区间（四重门控通过区间为 24–140 aa）。`)
    };
  }

  const n24 = seq.slice(0, 24);
  const nArg = (n24.match(/R/g) || []).length;
  const nAcid = (n24.match(/[DE]/g) || []).length;
  const g1 = !(nArg >= 5 && nAcid === 0);

  let maxKd = -9, bestH = 3;
  for (let i = 2; i < Math.min(33, seq.length - 8); i++) {
    let s = 0; for (let k = 0; k < 8; k++) s += (KD_MAP[seq[i + k]] ?? 0);
    if (s / 8 > maxKd) { maxKd = s / 8; bestH = i; }
  }
  let bestPos = Math.min(seq.length - 10, bestH + 11);
  for (let c = Math.max(13, bestH + 8); c <= Math.min(38, seq.length - 12); c++) {
    if ('AGSTCV'.includes(seq[c - 1]) && 'AGSTCVL'.includes(seq[c - 3])) { bestPos = c; break; }
  }
  const g2 = maxKd >= 1.48;

  const mat = seq.slice(bestPos);
  const tmStats = computeMatureTmStats(seq, bestPos);
  const maxMatKd19 = tmStats.maxMatKd19;
  const tmCount = tmStats.tmCount;
  const g3 = maxMatKd19 < 1.60 && mat.length >= 12;
  const lenOk = seq.length >= 24 && seq.length <= 140;
  const passAll = g1 && g2 && g3 && lenOk;

  // Overlapping positive-lookahead regexes so tandem SSED detects BOTH SSE@1 and SED@2!
  const fam20c = _matchOverlapping(mat, /(?=(S.[ED]))/g);
  const dmotif = _matchOverlapping(mat, /(?=([KR]{2,4}.{1,6}[LIVM].[LIVMF]))/g);
  const rxl    = _matchOverlapping(mat, /(?=([RK].L.{0,1}[FYLIVMP]))/g);
  const agc    = _matchOverlapping(mat, /(?=((?:[RK].[RK]..[ST]|[RK].{2}[ST])))/g);
  const cmgc   = _matchOverlapping(mat, /(?=([ST]P))/g);

  // Auto back-translate for '5+1' construct preview & tryptic PRM candidate
  const optCds = 'GCCACC' + seq.split('').map(a => AA_TO_OPT_CODON[a] || 'GCC').join('') + FLAG3_HIBIT_NT;
  const datgCds = optCds.replace(/^GCCACCATG/, 'GCCACCATT');
  const dspCds = 'GCCACCATG' + mat.split('').map(a => AA_TO_OPT_CODON[a] || 'GCC').join('') + FLAG3_HIBIT_NT;
  const trypticList = mat.split(/(?<=[KR])(?!P)/).filter(f => f.length >= 7 && f.length <= 22);
  const tryptic = trypticList[0] || '';

  // Cross-check against curated EvoCardioGI Atlas
  const atlasHit = (DATA.peptides || []).find(p => p.aa_seq === seq) || null;

  return {
    id: entry.id, valid: true, inputMode, startCodon, seq, len: seq.length, cpos: bestPos, mat, matLen: mat.length,
    g1, nArg, nAcid, g2, maxKd, g3, maxMatKd19, tmCount, lenOk, passAll, fam20c, dmotif, rxl, agc, cmgc,
    optCds, datgCds, dspCds, tryptic, atlasHit
  };
}

function runInlineKinomePredictor() {
  translateStaticControls();
  const el = document.getElementById('seqPredInput');
  const out = document.getElementById('seqPredOut');
  if (!el || !out) return;
  const parsed = parseMultiFastaEntries(el.value);
  if (!parsed.entries.length) {
    lastBatchResults = [];
    out.innerHTML = `<div class="nar-empty">${L('Please enter at least one DNA, RNA, or canonical 20-AA sequence (or click a Demo preset above) to run the 4-Gate scanner.', '请输入至少一条 DNA、RNA 或 20 种标准氨基酸序列（或点击上方示例按钮）以执行四重门控扫描。')}</div>`;
    return;
  }
  const res = parsed.entries.map(evaluateOneSequence);
  lastBatchResults = res;
  const badge = ok => ok
    ? `<span style="color:${COL_OK};font-weight:800;">${L('PASS ✓', '通过 ✓')}</span>`
    : `<span style="color:${COL_POS};font-weight:800;">${L('FAIL ✕', '未通过 ✕')}</span>`;

  const truncWarn = parsed.truncated
    ? `<div class="nar-note" style="margin-bottom:10px;font-size:12.5px;color:${COL_AMB};">${L(`Showing the first 100 of ${parsed.totalCount} submitted FASTA records (browser batch limit = 100).`, `已展示前 100 条（共提交 ${parsed.totalCount} 条 FASTA 序列；浏览器批量上限 100 条）。`)}</div>`
    : '';

  // Single invalid sequence — explicitly show error card instead of blank output!
  if (res.length === 1 && !res[0].valid) {
    out.innerHTML = truncWarn + `<div class="nar-empty" style="text-align:left;border-left:4px solid ${COL_POS};"><b>${escHtml(res[0].id)}</b> — <span style="color:${COL_POS};font-weight:700;">${L('Validation Error:', '序列校验未通过：')}</span> ${escHtml(res[0].msg)}</div>`;
    return;
  }

  let batchTableHtml = '';
  if (res.length > 1) {
    batchTableHtml = `<div class="table-wrap" tabindex="0" style="margin-bottom:14px;"><table class="atlas-tbl">
      <thead><tr>
        <th>${L('Query ID', '查询编号')}</th>
        <th>${L('Mode / Length', '模式 / 长度')}</th>
        <th>${L('Gate 1 (Anti-mTP)', '门控 1（抗线粒体转运）')}</th>
        <th>${L('Gate 2 (KD8 ≥ 1.48 & SP)', '门控 2（KD8 ≥ 1.48 与信号肽）')}</th>
        <th>${L('Gate 3 (Mature TM = 0)', '门控 3（成熟区无跨膜）')}</th>
        <th>${L('FAM20C / Kinome SLiMs', 'FAM20C / 激酶线性基序')}</th>
        <th>${L('4-Gate Verdict', '四重门控结论')}</th>
      </tr></thead>
      <tbody>` + res.map((r, idx) => !r.valid
        ? `<tr><td><b>${escHtml(r.id)}</b></td><td colspan="6" style="color:${COL_POS};font-weight:600;">${escHtml(r.msg)}</td></tr>`
        : `<tr style="cursor:pointer;" tabindex="0" role="button" onclick="renderSingleScanFocus(${idx})" onkeydown="if(event.key==='Enter'||event.key===' '){event.preventDefault();renderSingleScanFocus(${idx});}">
            <td><b>${escHtml(r.id)}</b></td>
            <td class="mono num">${escHtml(r.inputMode)} (${r.len} aa)</td>
            <td class="mono">${badge(r.g1)}</td>
            <td class="mono">${badge(r.g2)} (KD8=${fmtStat(r.maxKd, 2)}, 1–${r.cpos})</td>
            <td class="mono">${badge(r.g3)} (KD19=${fmtStat(r.maxMatKd19, 2)}, TM=${r.tmCount})</td>
            <td class="mono">${escHtml([...r.fam20c.map(x => 'FAM20C:' + x), ...r.dmotif.map(x => 'MAPK:' + x), ...r.rxl.map(x => 'RxL:' + x), ...r.cmgc.map(x => 'CMGC:' + x)].join('; ') || L('3D Surface', '三维表面对接'))}</td>
            <td>${r.passAll ? `<span class="pill pill-gi">${L('SOLUBLE SEP (4/4)', '可溶分泌微肽 (4/4)')}</span>` : `<span class="pill pill-cardio">${L('REJECTED', '未通过')}</span>`}</td>
          </tr>`).join('') + `</tbody></table></div>`;
  }

  out.innerHTML = truncWarn + batchTableHtml + '<div id="singleScanFocusBox"></div>';
  const firstValidIdx = res.findIndex(x => x.valid);
  if (firstValidIdx >= 0) renderSingleScanFocus(firstValidIdx);
  else if (res.length > 1) {
    document.getElementById('singleScanFocusBox').innerHTML = `<div class="nar-empty">${L('None of the submitted FASTA entries passed input validation. Review error messages above.', '所有提交的 FASTA 序列均未通过格式校验，请查看上表提示。')}</div>`;
  }
}

function renderSingleScanFocus(idx) {
  const r = lastBatchResults[idx];
  const box = document.getElementById('singleScanFocusBox');
  if (!r || !r.valid || !box) return;
  const badge = ok => ok
    ? `<span style="color:${COL_OK};font-weight:800;">${L('PASS ✓', '通过 ✓')}</span>`
    : `<span style="color:${COL_POS};font-weight:800;">${L('FAIL ✕', '未通过 ✕')}</span>`;

  const g3Cmp = r.maxMatKd19 < 1.60 ? '&lt; 1.60' : '≥ 1.60';
  const g3Reason = (!r.g3 && r.matLen < 12) ? L(`; mature ${r.matLen} aa < 12 aa`, `；成熟肽 ${r.matLen} aa < 12 aa`) : '';
  const lenWarn = (r.g1 && r.g2 && r.g3 && !r.lenOk)
    ? `<div style="margin-top:6px;font-size:12px;color:${COL_POS};font-weight:700;">${L(`Note: Gates 1–3 passed, but precursor length (${r.len} aa) falls outside the 24–140 aa micropeptide window.`, `提示：前 3 项门控通过，但前体长度（${r.len} aa）超出 24–140 aa 微肽范围。`)}</div>`
    : '';

  const atlasNotice = r.atlasHit
    ? `<div class="nar-note" style="margin-top:8px;font-size:12px;color:var(--ink);">
        <b>${L('Exact EvoCardioGI Atlas Match:', '命中 EvoCardioGI 图谱收录序列：')}</b> ${_m14GeneBtn(r.atlasHit.symbol, r.atlasHit.ensg)} (${escHtml(r.atlasHit.orf_id)}) ·
        ${L(`Curated SignalP/Atlas cleavage: 1–${r.atlasHit.cleavage_site} ✂ ${r.atlasHit.mature_len} aa (${r.atlasHit.sep_class.replace(/_/g, ' ')})`, `数据库 SignalP/图谱注释切割位点：1–${r.atlasHit.cleavage_site} ✂ ${r.atlasHit.mature_len} aa（${r.atlasHit.sep_class.replace(/_/g, ' ')}）`)}.
      </div>`
    : '';

  const heurNote = `<div style="margin-top:6px;font-size:11.5px;color:var(--subtle);line-height:1.5;">${L('Heuristic Note: This browser-RAM engine applies a fast Kyte–Doolittle & (−3, −1) cleavage heuristic, which can shift cleavage by 1–3 aa relative to SignalP/Atlas precomputed boundaries (e.g., PPP1R14B-AS1 pos 25 vs. curated pos 27) or reject prohormone-cleaved SEPs that follow an alternate cleavage track.', '算法说明：浏览器内存扫描器采用快速 Kyte–Doolittle 与 (−3, −1) 启发式切割规则，切割位点可能与数据库 SignalP 预计算边界相差 1–3 aa（如 PPP1R14B-AS1 启发式位点 25 对比图谱注释位点 27），且不含前激素双碱性酶切路径。')}</div>`;

  const cpWt = registerCopyPayload(r.optCds);
  const cpDatg = registerCopyPayload(r.datgCds);
  const cpDsp = registerCopyPayload(r.dspCds);
  const noneLbl = L('None', '无');
  const prmLbl = r.tryptic
    ? `${L('Tryptic PRM Candidate:', '胰蛋白酶 PRM 候选肽：')} <b>${escHtml(r.tryptic)}</b>`
    : `<span style="color:${COL_AMB};">${L('No standard 7–22 aa tryptic PRM fragment in mature chain', '成熟肽无标准 7–22 aa 胰蛋白酶 PRM 片段')}</span>`;

  box.innerHTML = `
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:16px;" class="construct-card">
      <div style="font-size:12.5px;">
        <div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <span><b>${escHtml(r.id)}</b> · ${escHtml(r.inputMode)} (${r.len} aa)</span>
          <span>${r.passAll ? `<span class="pill pill-gi">${L('SOLUBLE SECRETED MICROPEPTIDE (4/4 GATES PASS)', '可溶性分泌微肽（4/4 门控通过）')}</span>` : `<span class="pill pill-cardio">${L('NON-SECRETED / MEMBRANE-RETAINED', '非分泌型 / 膜滞留或未通过门控')}</span>`}</span>
        </div>
        <div>
          <b>${L('Gate 1 (Anti-mTP):', '门控 1（抗线粒体转运）：')}</b> ${badge(r.g1)} (N24 Arg=${r.nArg}, Asp/Glu=${r.nAcid}) &nbsp;|&nbsp;
          <b>${L('Gate 2 (SP KD8 ≥ 1.48):', '门控 2（信号肽 KD8 ≥ 1.48）：')}</b> ${badge(r.g2)} (KD8=<b>${fmtStat(r.maxKd, 2)}</b>, <b>1–${r.cpos} ✂ ${r.matLen} aa</b>) &nbsp;|&nbsp;
          <b>${L('Gate 3 (Mature TM = 0):', '门控 3（成熟区无跨膜）：')}</b> ${badge(r.g3)} (max KD19=<b>${fmtStat(r.maxMatKd19, 2)}</b> ${g3Cmp}, TM=${r.tmCount}${escHtml(g3Reason)})
        </div>
        ${lenWarn}
        <div class="seq-box" style="margin-top:8px;padding:10px 12px;font-size:13px;"><span class="seq-sp">${escHtml(r.seq.slice(0, r.cpos))}</span> <span style="color:#fbbf24;font-weight:800;">✂</span> <span class="seq-mat">${escHtml(r.mat)}</span></div>
        <div style="margin-top:8px;">
          <b>${L('Gate 4 (AlphaFold Kinome SLiMs):', '门控 4（AlphaFold Kinome 线性基序）：')}</b>
          FAM20C (<code>S-x-E/D</code>): <b>${escHtml(r.fam20c.join(', ') || noneLbl)}</b> |
          MAPK (<code>D-motif</code>): <b>${escHtml(r.dmotif.join(', ') || noneLbl)}</b> |
          CDK (<code>RxL</code>): <b>${escHtml(r.rxl.join(', ') || noneLbl)}</b> |
          AGC/CAMK: <b>${escHtml(r.agc.join(', ') || noneLbl)}</b> |
          CMGC (<code>S/T-P</code>): <b>${escHtml(r.cmgc.join(', ') || noneLbl)}</b>
        </div>
        <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;">
          <button type="button" class="btn-outline" data-copy-key="${cpWt}" onclick="copyFromBtn(this)">${L('Copy Auto-Designed Kozak-WT-HiBiT CDS', '复制自动生成 Kozak-WT-HiBiT CDS')}</button>
          <button type="button" class="btn-outline" data-copy-key="${cpDatg}" onclick="copyFromBtn(this)">${L('Copy ΔATG Control CDS', '复制 ΔATG 对照 CDS')}</button>
          <button type="button" class="btn-outline" data-copy-key="${cpDsp}" onclick="copyFromBtn(this)">${L('Copy ΔSP Control CDS', '复制 ΔSP 对照 CDS')}</button>
          <span class="mono" style="align-self:center;color:var(--muted);">${prmLbl}</span>
        </div>
        ${atlasNotice}
        ${heurNote}
      </div>
      <div>
        <div style="font-size:12px;font-weight:800;margin-bottom:6px;">${L('Live Browser-RAM Kyte–Doolittle Hydropathy & Cleavage Profile', '实时浏览器内存 Kyte–Doolittle 疏水与切割曲线')} (${escHtml(r.id)})</div>
        <canvas id="scannerKdCanvas" width="460" height="200" style="width:100%;height:200px;background:#fff;border-radius:8px;border:1px solid var(--border);display:block;"></canvas>
      </div>
    </div>`;

  const drawNow = () => drawHydropathyCanvas('scannerKdCanvas', r.seq, r.cpos, { maxMatKd19: r.maxMatKd19, tmCount: r.tmCount, height: 200 });
  if (typeof requestAnimationFrame === 'function') requestAnimationFrame(drawNow);
  else drawNow();
}

function exportScannerBatchCSV() {
  if (!lastBatchResults.length) runInlineKinomePredictor();
  const validRows = lastBatchResults.filter(r => r.valid);
  if (!validRows.length) {
    showModToast(L('No valid scanned sequences to export.', '没有可导出的有效扫描序列。'));
    return;
  }
  const hdr = ['query_id','input_mode','precursor_len_aa','gate1_anti_mtp','gate2_sp_kd8','cleavage_site','mature_len_aa','gate3_mature_max_kd19','tm_count','pass_all_4_gates','fam20c_sxe','mapk_dmotif','cdk_rxl','cmgc_sp_tp','mature_seq','prm_candidate'];
  const lines = [hdr.join(',')].concat(validRows.map(r => [
    r.id, r.inputMode, r.len, r.g1, r.maxKd.toFixed(3), r.cpos, r.matLen, r.maxMatKd19.toFixed(3), r.tmCount, r.passAll,
    r.fam20c.join(';'), r.dmotif.join(';'), r.rxl.join(';'), r.cmgc.join(';'), r.mat, r.tryptic || 'None'
  ].map(v => JSON.stringify(v)).join(',')));
  _saveBlob('EvoCardioGI_Custom_4Gate_BatchScan.csv', lines.join('\n'), 'text/csv;charset=utf-8;');
}

/* ==================== #convergence: Module 6 (Convergence, XGBoost, RPPA, Cox) ==================== */
function _regimeLabel(reg) {
  if (reg === 'Zero_Shot_Cross_Organ_Stress_Transfer') return L('Zero-Shot Cross-Organ Transfer', '零样本跨器官迁移');
  if (reg === 'Within_Cohort_5Fold_CV') return L('Within-Cohort 5-Fold CV', '队列内 5 折交叉验证');
  if (reg === 'Same_Organ_Cross_Cohort_Transfer') return L('Same-Organ Cross-Cohort', '同器官跨队列验证');
  return String(reg || '').replace(/_/g, ' ');
}

function renderMod6ConvergenceTab() {
  translateStaticControls();
  const M6 = window.MOD6_CONVERGENCE_RPPA;
  if (!M6) return;

  // Dynamic regime counts in #mod6XgbFilter (26 Cross-Organ, 6 CV, 4 Same-Organ = 36 total)
  const allXgb = (M6.xgboost && M6.xgboost.transfer_matrix) || [];
  const cntCross = allXgb.filter(r => r.evaluation_regime === 'Zero_Shot_Cross_Organ_Stress_Transfer').length;
  const cntCv = allXgb.filter(r => r.evaluation_regime === 'Within_Cohort_5Fold_CV').length;
  const cntSame = allXgb.filter(r => r.evaluation_regime === 'Same_Organ_Cross_Cohort_Transfer').length;
  const xgbSel = document.getElementById('mod6XgbFilter');
  if (xgbSel && xgbSel.options) {
    for (let i = 0; i < xgbSel.options.length; i++) {
      const o = xgbSel.options[i];
      if (o.value === 'all') o.textContent = L(`All Evaluation Regimes (${allXgb.length} Pairs)`, `全部评估模式（${allXgb.length} 对）`);
      else if (o.value === 'Zero_Shot_Cross_Organ_Stress_Transfer') o.textContent = L(`Zero-Shot Cross-Organ Transfer (${cntCross} Pairs)`, `零样本跨器官迁移（${cntCross} 对）`);
      else if (o.value === 'Within_Cohort_5Fold_CV') o.textContent = L(`Within-Cohort 5-Fold CV (${cntCv} Cohorts)`, `队列内 5 折交叉验证（${cntCv} 队列）`);
      else if (o.value === 'Same_Organ_Cross_Cohort_Transfer') o.textContent = L(`Same-Organ Cross-Cohort Validation (${cntSame} Pairs)`, `同器官跨独立队列验证（${cntSame} 对）`);
    }
  }

  const asym = M6.asymmetry || {};
  const fTrk = asym.fisher_trackA_hosts_vs_kinases || { or: 270.15, log10_p: -98.62 };
  const fGld = asym.fisher_gold_vs_kinases || { or: 352.73, log10_p: -68.15 };

  const kpiEl = document.getElementById('mod6KpiGrid');
  if (kpiEl) {
    const kpis = currentLang === 'en' ? [
      { num: `OR = ${Number(fTrk.or || 270.2).toFixed(1)}`, lbl: 'Phylostratigraphic Asymmetry', sub: `74.3% Primate Track-A Hosts (197/265) vs. 98.9% Conserved Kinases (P = 2.4×10⁻⁹⁹; Gold 79.1%, OR = ${Number(fGld.or || 352.7).toFixed(1)}, P = 7.1×10⁻⁶⁹)` },
      { num: '643.4×', lbl: 'Cross-Organ Functional Convergence', sub: 'Gene ID Jaccard 0.001 vs. Kinome/GO 0.643 (1,407 Pairs; Track-B 97.6% conserved control)' },
      { num: 'AUC 0.952', lbl: 'Zero-Shot Cross-Organ XGBoost Peak', sub: `NASH Liver → UC Colon (vs. Raw SEP ID 0.472; all ${allXgb.length} pairs shown below, n = 1,262)` },
      { num: 'HR = 1.62', lbl: 'Human RPPA Phospho-Axis Survival', sub: 'n = 1,220 Triple-Matched PFI (KM P = 4.6×10⁻¹⁸ | Cox P = 4.2×10⁻²³; RNA cohort n = 1,737)' }
    ] : [
      { num: `OR = ${Number(fTrk.or || 270.2).toFixed(1)}`, lbl: '上下游演化地层不对称度', sub: `Track-A 宿主 74.3%（197/265）对比激酶 98.9% 保守（P = 2.4×10⁻⁹⁹；Gold 级 79.1%，OR = ${Number(fGld.or || 352.7).toFixed(1)}，P = 7.1×10⁻⁶⁹）` },
      { num: '643.4×', lbl: '跨器官功能语义趋同倍数', sub: '微肽 ID Jaccard 0.001 对比激酶/通路 0.643（1,407 对；Track-B 97.6% 保守内参）' },
      { num: 'AUC 0.952', lbl: '零样本跨器官 XGBoost 峰值', sub: `NASH 肝 → UC 结肠（对比原始微肽 ID 0.472；下表完整展示全部 ${allXgb.length} 对，n = 1,262）` },
      { num: 'HR = 1.62', lbl: '人类 RPPA 磷酸化轴预后风险', sub: 'n = 1,220 三组学配对 PFI（KM P = 4.6×10⁻¹⁸ | Cox P = 4.2×10⁻²³；RNA 队列 n = 1,737）' }
    ];
    kpiEl.innerHTML = kpis.map(k => `<div class="kpi-card light"><div class="kpi-num">${k.num}</div><div class="kpi-lbl">${k.lbl}</div><div class="kpi-sub">${k.sub}</div></div>`).join('');
  }

  // XGBoost transfer table — show ALL 36 matching rows (zero silent truncation!)
  const flt = (xgbSel && xgbSel.value) || 'all';
  const rows = allXgb
    .filter(r => flt === 'all' || r.evaluation_regime === flt)
    .sort((a, b) => b.auc_pathway_projected_xgb - a.auc_pathway_projected_xgb);
  const xtbl = document.getElementById('mod6XgbTable');
  if (xtbl) {
    const countBar = `<caption style="caption-side:top;text-align:left;padding:6px 12px;font-size:12px;color:var(--subtle);font-weight:600;">${L(`Showing all ${rows.length} of ${allXgb.length} evaluated transfer pairs (sorted by Pathway XGBoost ROC-AUC)`, `当前完整展示 ${rows.length} / ${allXgb.length} 组评估配对（按通路投影 XGBoost ROC-AUC 降序）`)}</caption>`;
    xtbl.innerHTML = countBar + (currentLang === 'en'
      ? `<thead><tr><th>Train Cohort (Organ)</th><th>Test Cohort (Organ)</th><th>Evaluation Regime</th><th class="num">Pathway XGBoost AUC (95% CI)</th><th class="num">Raw SEP ID AUC</th><th class="num">ΔAUC Gain</th><th>Top Conserved Modules</th></tr></thead><tbody>`
      : `<thead><tr><th>训练队列（器官）</th><th>测试队列（器官）</th><th>评估模式</th><th class="num">通路投影 XGBoost AUC（95% CI）</th><th class="num">原始微肽 ID AUC</th><th class="num">ΔAUC 增益</th><th>核心保守模块</th></tr></thead><tbody>`) +
      (rows.length ? rows.map(r => `<tr>
        <td><b>${escHtml(r.train_cohort)}</b> <span style="color:var(--muted);font-size:12.5px;">${escHtml(fmtOrgan(r.train_organ))} (<i>n</i> = ${r.n_train})</span></td>
        <td><b>${escHtml(r.test_cohort)}</b> <span style="color:var(--muted);font-size:12.5px;">${escHtml(fmtOrgan(r.test_organ))} (<i>n</i> = ${r.n_test})</span></td>
        <td><span class="pill ${r.evaluation_regime.includes('Cross_Organ') ? 'pill-gi' : 'pill-cardio'}">${escHtml(_regimeLabel(r.evaluation_regime))}</span></td>
        <td class="mono num" style="font-weight:800;color:${COL_NEG};">${fmtStat(r.auc_pathway_projected_xgb, 3)} (${fmtStat(r.ci95_low_pathway, 3)}–${fmtStat(r.ci95_high_pathway, 3)})</td>
        <td class="mono num" style="color:var(--subtle);">${fmtStat(r.auc_raw_micropeptide_id_xgb, 3)}</td>
        <td class="mono num" style="font-weight:700;color:${r.delta_auc_pathway_minus_raw >= 0 ? COL_OK : COL_POS};">${modFmtSigned(r.delta_auc_pathway_minus_raw, 3)}</td>
        <td class="mono" style="font-size:12.5px;">${escHtml((r.top_xgboost_gain_modules || '').split(';').slice(0, 2).join('; '))}</td>
      </tr>`).join('') : emptyRow(7)) + `</tbody>`;
  }

  // RPPA 144-pair table — show ALL matching rows (or toggle) + live count + clickable gene links + empty state!
  const allRppa = (M6.tcga_rppa_survival && M6.tcga_rppa_survival.fig10a_grid) || [];
  const rq = ((document.getElementById('mod6RppaSearch') || {}).value || '').trim().toUpperCase();
  const rgrid = allRppa
    .filter(x => !rq || x.gene.toUpperCase().includes(rq) || x.phospho.toUpperCase().includes(rq))
    .sort((a, b) => Math.abs(b.pangi_rho) - Math.abs(a.pangi_rho));
  const showRppa = (rq || mod6ShowAllRppa) ? rgrid : rgrid; // Display all matching 144 rows inside scrollable box so zero truncation!
  const rtbl = document.getElementById('mod6RppaTable');
  if (rtbl) {
    const rCap = `<caption style="caption-side:top;text-align:left;padding:6px 12px;font-size:12px;color:var(--subtle);font-weight:600;">${L(`Showing ${showRppa.length} of ${allRppa.length} RPPA phospho-couplings (sorted by |Pan-GI/Liver ρ|)`, `当前展示 ${showRppa.length} / ${allRppa.length} 对 RPPA 磷酸化耦合（按 |泛胃肠肝 ρ| 降序）`)}</caption>`;
    rtbl.innerHTML = rCap + (currentLang === 'en'
      ? `<thead><tr><th>SEP Host / Kinase</th><th>RPPA Phospho-Antibody</th><th class="num">Pan-GI/Liver <i>ρ</i> (<i>n</i> = 1,263)</th><th class="num">BH-FDR</th><th class="num">LIHC <i>ρ</i> (<i>n</i> = 181)</th></tr></thead><tbody>`
      : `<thead><tr><th>微肽宿主 / 激酶</th><th>RPPA 磷酸化抗体</th><th class="num">泛胃肠肝 <i>ρ</i>（<i>n</i> = 1,263）</th><th class="num">BH-FDR</th><th class="num">LIHC <i>ρ</i>（<i>n</i> = 181）</th></tr></thead><tbody>`) +
      (showRppa.length ? showRppa.map(x => `<tr>
        <td>${_m14GeneBtn(x.gene, null, x.is_sep ? 'Track-A' : null, !x.is_sep)} <span class="pill ${x.is_sep ? 'pill-cardio' : 'pill-gi'}" style="font-size:11.5px;">${x.is_sep ? 'SEP' : L('Kinase', '激酶')}</span></td>
        <td class="mono">${escHtml(x.phospho)}</td>
        <td class="mono num" style="font-weight:800;color:${polColor(x.pangi_rho)};">${modFmtSigned(x.pangi_rho, 3)}</td>
        <td class="mono num">${fmtP(x.pangi_fdr)}</td>
        <td class="mono num" style="color:${polColor(x.lihc_rho)};">${modFmtSigned(x.lihc_rho, 3)}</td>
      </tr>`).join('') : emptyRow(5, L('No matching RPPA couplings. Try AMPK, DLEU1, HOXA11-AS, or FAM20C.', '未找到匹配的 RPPA 磷酸化耦合，可尝试搜索 AMPK、DLEU1、HOXA11-AS 或 FAM20C。'))) + `</tbody>`;
  }

  const stbl = document.getElementById('mod6SurvTable');
  if (stbl) {
    const survRows = (M6.tcga_rppa_survival && M6.tcga_rppa_survival.curated_forest_12) || [];
    stbl.innerHTML = (currentLang === 'en'
      ? `<thead><tr><th>Prognostic Axis / Feature</th><th class="num">Endpoint (<i>n</i> / Events)</th><th class="num">Adjusted Cox HR (95% CI)</th><th class="num">Cox <i>P</i></th></tr></thead><tbody>`
      : `<thead><tr><th>预后轴 / 靶点</th><th class="num">终点（样本 / 事件）</th><th class="num">校正 Cox HR（95% CI）</th><th class="num">校正 <i>P</i> 值</th></tr></thead><tbody>`) +
      survRows.map(s => `<tr>
        <td><b>${escHtml(s.label)}</b></td>
        <td class="mono num">${escHtml(s.endpoint)} (${s.n}/${s.events})</td>
        <td class="mono num" style="font-weight:800;color:${s.hr >= 1 ? COL_POS : COL_NEG};">${fmtStat(s.hr, 2)} (${fmtStat(s.ci_low, 2)}–${fmtStat(s.ci_high, 2)})</td>
        <td class="mono num">${fmtP(s.cox_p)}</td>
      </tr>`).join('') + `</tbody>`;
  }
}

/* ==================== #convergence: Module 7 (6-Covariate Firewall, DeLong, Etiology, Ablation) ==================== */
function renderMod7FirewallBlock() {
  translateStaticControls();
  const M7 = window.MOD7_CAUSAL_FIREWALLS;
  const tbl = document.getElementById('mod7DynamicTable');
  if (!M7 || !tbl) return;
  const tEl = document.getElementById('mod7CardTitle'), dEl = document.getElementById('mod7CardDesc');
  if (tEl) tEl.textContent = L(
    '6-Covariate Microenvironment Purity Firewall, Dual-Axis ABI DeLong Gain & Leave-Kinase-Out Ablation (n = 2,525)',
    '六协变量微环境细胞纯度防火墙、双轴拮抗指数 ABI 增量增益与激酶家族消融（n = 2,525）'
  );
  if (dEl) dEl.textContent = L(
    'Simultaneous stromal, myeloid/T-cell, vascular, parenchymal lineage, age & sex residualization across 1,263 RPPA phosphoproteomes & 1,262 non-oncologic biopsies (Figure 12; Table S11).',
    '在 1,263 例人类 RPPA 磷酸化组与 1,262 例非肿瘤活检中同时残差剥离成纤维基质、髓系/T 细胞、血管内皮、实质谱系、年龄与性别混杂（Figure 12；Table S11）。'
  );
  const mode = (document.getElementById('mod7ViewMode') || {}).value || 'purity';
  if (mode === 'purity') {
    tbl.innerHTML = `<thead><tr><th>${L('Predictor / SEP Host', '微肽宿主 / 激酶')}</th><th>${L('Phospho-Site / FAO Target', '磷酸化位点 / 代谢靶轴')}</th><th class="num">${L('Raw ρ', '原始 ρ')}</th><th class="num">${L('6-Covariate Partial ρ', '六协变量偏相关 ρ')}</th><th class="num">BH-FDR</th><th class="num">${L('Effect Retained', '效应保留率')}</th></tr></thead><tbody>` +
      (M7.pillarA_tcga_rppa_6cov_firewall || []).map(r => `<tr>
        <td>${_m14GeneBtn(r.gene)}</td><td class="mono">${escHtml(r.phospho)}</td>
        <td class="mono num">${modFmtSigned(r.raw_rho, 3)}</td>
        <td class="mono num" style="font-weight:800;color:${r.purity_adj_fdr < 0.05 ? polColor(r.purity_adj_rho) : COL_SUB};">${modFmtSigned(r.purity_adj_rho, 3)}</td>
        <td class="mono num">${fmtP(r.purity_adj_fdr)}</td>
        <td class="mono num"><b>${fmtStat(r.retention_pct, 1)}%</b></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'delong') {
    tbl.innerHTML = `<thead><tr><th>${L('Cohort (n)', '队列（n）')}</th><th>${L('Canonical Biomarker', '经典临床标志物')}</th><th class="num">${L('Baseline AUC', '基线 5 折 AUC')}</th><th class="num">${L('+ Dual-Axis ABI AUC', '+ 双轴 ABI AUC')}</th><th class="num">${L('ΔAUC (DeLong P)', 'ΔAUC（DeLong P）')}</th><th class="num">${L("cNRI / Cohen's d", "cNRI / Cohen's d")}</th></tr></thead><tbody>` +
      (M7.pillarB_incremental_biomarker_delong || []).map(r => `<tr>
        <td><b>${escHtml(r.cohort)}</b> (<i>n</i> = ${r.n})</td><td>${escHtml(r.std_biomarker)}</td>
        <td class="mono num">${fmtStat(r.auc_std, 3)}</td>
        <td class="mono num" style="font-weight:800;color:${COL_OK};">${fmtStat(r.auc_plus_abi, 3)}</td>
        <td class="mono num">${modFmtSigned(r.delta_auc, 3)} (<i>P</i> = ${fmtP(r.delong_p)})</td>
        <td class="mono num">cNRI = ${modFmtSigned(r.cnri, 2)} | <i>d</i> = ${modFmtSigned(r.cohens_d_abi, 2)}</td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'etiology') {
    const rawRows = M7.pillarC_etiology_sabv_prospective || [];
    const expanded = [];
    for (const r of rawRows) {
      const tgt = String(r.target_or_comparator || '');
      if (tgt.includes('Total Mayo Score') && tgt.includes('Week-4 Non-Remission')) {
        // Split dual GSE109142 record cleanly so Week-4 Non-Remission AUC is never dropped!
        expanded.push({
          cohort: r.cohort, n: r.n_samples,
          label: L('Total Mayo Score (continuous severity, Spearman)', 'Total Mayo 评分（连续严重度，Spearman）'),
          metric: `ρ = ${modFmtSigned(r.raw_metric, 3)}`,
          eff: '—',
          p: fmtP(Number(r.raw_p))
        });
        expanded.push({
          cohort: r.cohort, n: r.n_samples,
          label: L('Week-4 Non-Remission (binary, ROC-AUC)', '第 4 周未缓解（二分类，ROC-AUC）'),
          metric: `AUC = ${fmtStat(r.adjusted_or_new_metric, 3)}`,
          eff: modFmtSigned(r.delta_or_effect_size, 3),
          p: fmtP(Number(r.adjusted_or_delong_p))
        });
      } else {
        const isRho = tgt.toLowerCase().includes('score') || tgt.toLowerCase().includes('spearman') || Number(r.raw_metric) < 0.45;
        expanded.push({
          cohort: r.cohort, n: r.n_samples,
          label: tgt,
          metric: isRho ? `ρ = ${modFmtSigned(r.raw_metric, 3)}` : `AUC = ${fmtStat(r.raw_metric, 3)}`,
          eff: modFmtSigned(r.delta_or_effect_size, 3),
          p: fmtP(Number(r.raw_p))
        });
      }
    }
    tbl.innerHTML = `<thead><tr><th>${L('Cohort (n)', '队列（n）')}</th><th>${L('Clinical Etiology / SABV / Endpoint', '病因亚型 / SABV 性别 / 前瞻终点')}</th><th class="num">${L('Metric (ROC-AUC or ρ)', '指标（ROC-AUC 或 ρ）')}</th><th class="num">${L("Cohen's d / Effect", "Cohen's d / 效应量")}</th><th class="num">${L('Nominal P', '名义 P 值')}</th></tr></thead><tbody>` +
      expanded.map(r => `<tr>
        <td><b>${escHtml(r.cohort)}</b> (<i>n</i> = ${r.n})</td><td>${escHtml(r.label)}</td>
        <td class="mono num" style="font-weight:800;color:${COL_NEG};">${r.metric}</td>
        <td class="mono num">${r.eff}</td>
        <td class="mono num">${r.p}</td>
      </tr>`).join('') + `</tbody>`;
  } else {
    tbl.innerHTML = `<thead><tr><th>${L('Zero-Shot Transfer Pair', '零样本跨器官迁移对')}</th><th class="num">${L('Full 16-Mod', '完整 16 模块')}</th><th class="num">${L('Core-6 Switches', '核心 6 通路开关')}</th><th class="num">−ULK1/AMPK</th><th class="num">−FAM20C/TGFBR</th><th class="num">${L('−Sobel Kinome', '−Sobel 激酶组')}</th></tr></thead><tbody>` +
      (M7.pillarD_kinase_family_ablation || []).map(r => `<tr>
        <td><b>${escHtml(r.pair)}</b></td>
        <td class="mono num"><b>${fmtStat(r.full_16mod_auc, 3)}</b></td>
        <td class="mono num" style="color:${COL_OK};font-weight:700;">${fmtStat(r.ablations['Only_Core_NSFC_Switches_(FAM20C+ACVR1B/TGFBR1+ULK1/AMPK+NR4A3/FAO)'], 3)}</td>
        <td class="mono num">${fmtStat(r.ablations['Drop_ULK1_AMPK_FAO_Bioenergetic_Switch'], 3)}</td>
        <td class="mono num">${fmtStat(r.ablations['Drop_FAM20C_and_TGFBR_ACVR1B_Secretory_Receptor'], 3)}</td>
        <td class="mono num">${fmtStat(r.ablations['Drop_Sobel_CrossOrgan_Kinome_Projections'], 3)}</td>
      </tr>`).join('') + `</tbody>`;
  }
}

/* ==================== #convergence: Module 8 (Ontogeny, RPPA Epistasis, NAS/UC, PRM-MS) ==================== */
function renderMod8EpistasisPrmBlock() {
  translateStaticControls();
  const M8 = window.MOD8_EPISTASIS_PRM;
  const tbl = document.getElementById('mod8DynamicTable');
  if (!M8 || !tbl) return;
  const tEl = document.getElementById('mod8CardTitle'), dEl = document.getElementById('mod8CardDesc');
  if (tEl) tEl.textContent = L(
    'Primate Cardiomyocyte Ribo-seq Ontogeny, Pan-Human 7,303-Sample RPPA Epistasis, NAS/UC Clinical Dissection & Exact Orbitrap ¹³C/¹⁵N-AQUA PRM-MS Studio',
    '灵长类心肌 Ribo-seq 发育成熟谱、泛人类 7,303 例 RPPA 器官特异性与 2×2 上位性、NAS/UC 临床分层及 Orbitrap ¹³C/¹⁵N-AQUA 精准 PRM 质谱与引物工作台'
  );
  if (dEl) dEl.textContent = L(
    'Day-30 iPSC-CM translational maturation (92.3% vs. 93.4% Adult LV), 19.1×–32.5× floored GI/Liver RPPA selectivity (CASC2→AMPK_pT172: 19.1× floored / 87.0× raw ratio) & full 8-row LKB1/ACVR1B/STK4 2×2 epistasis (n = 7,303), NAS/PROTECT UC escalation, 84.55% natural DPP4 resistance & Orbitrap PRM-MS transitions (Figure 13; Tables S12 & S12B).',
    '涵盖 Day-30 人 iPSC-CM 翻译成熟度验证（92.3% 对比成人左室 93.4%）、泛人类 31 队列 n = 7,303 胃肠肝 RPPA 选择性（下限校准 19.1×–32.5×；CASC2→AMPK_pT172 校准 19.1× / 原始比值 87.0×）与完整 8 组 LKB1/ACVR1B/STK4 2×2 门控上位性、肝脏 NAS 亚项与 PROTECT 溃疡性结肠炎激素升级分层、84.55% 天然抗 DPP4 降解及 Top-8 精准单同位素 PRM 离子对与 ΔATG/SLiM 引物（Figure 13；Tables S12 & S12B）。'
  );
  const mode = (document.getElementById('mod8ViewMode') || {}).value || 'epistasis';
  if (mode === 'epistasis') {
    // Show ALL 11 organ-specificity rows AND ALL 8 epistasis rows (including ACVR1B & significant STK4!)
    const specRows = (M8.pillar2_pan_human_organ_specificity || []).map(r => {
      const rawRatio = Math.abs(r.rho_nongi) > 1e-6 ? Math.abs(r.rho_gi_liver) / Math.abs(r.rho_nongi) : null;
      const ratioNote = (r.gene === 'CASC2' && r.rppa_target === 'AMPK_pT172' && rawRatio)
        ? ` <span style="font-size:11px;color:var(--subtle);">(${rawRatio.toFixed(1)}× ${L('raw', '原始')})</span>`
        : '';
      return `<tr>
        <td>${_m14GeneBtn(r.gene)}</td><td class="mono">${escHtml(r.rppa_target)}</td>
        <td class="mono num" style="font-weight:800;color:${polColor(r.rho_gi_liver)};">${modFmtSigned(r.rho_gi_liver, 3)} (<i>P</i> = ${fmtP(r.p_gi_liver)})</td>
        <td class="mono num">${modFmtSigned(r.rho_nongi, 3)}</td>
        <td class="mono num"><b>${fmtStat(r.gi_amplification_ratio, 1)}×</b>${ratioNote}</td>
        <td class="mono num">${L('Pan', '泛人群')} <i>ρ</i> = ${modFmtSigned(r.rho_pan, 3)} (<i>n</i> = ${r.n_pan})</td>
      </tr>`;
    }).join('');
    const epiRows = (M8.pillar2_2x2_biochemical_epistasis || []).map(e => `<tr style="background:#f8fafc;">
      <td>${_m14GeneBtn(e.micropeptide)} × <b>${escHtml(e.gate)}</b></td><td class="mono">${escHtml(e.rppa_readout)} (${escHtml(String(e.scope || '').replace(/_/g, ' '))})</td>
      <td class="mono num">${L('Low gate', '低门控')} <i>ρ</i> = ${modFmtSigned(e.rho_low_gate_tertile, 3)}</td>
      <td class="mono num">${L('High gate', '高门控')} <i>ρ</i> = ${modFmtSigned(e.rho_high_gate_tertile, 3)}</td>
      <td class="mono num" style="color:${e.ols_interaction_p < 0.05 ? polColor(e.ols_interaction_beta) : COL_SUB};"><b>${L('2×2 Int β', '交互 β')} = ${modFmtSigned(e.ols_interaction_beta, 3)}</b></td>
      <td class="mono num" style="font-weight:${e.ols_interaction_p < 0.05 ? '700' : '400'};color:${e.ols_interaction_p < 0.05 ? COL_OK : COL_SUB};"><i>P</i><sub>int</sub> = ${fmtP(e.ols_interaction_p)} (<i>n</i> = ${e.n_total})</td>
    </tr>`).join('');
    const cap = `<caption style="caption-side:top;text-align:left;padding:6px 12px;font-size:12px;color:var(--subtle);">${L('All 11 pan-human organ-specificity rows (selectivity = |ρ_GI| / max(|ρ_nonGI|, 0.01); CASC2→AMPK_pT172 = 19.1× floored, 87.0× raw) + all 8 2×2 LKB1/ULK1/ACVR1B/STK4 epistasis tests (nominal P).', '完整展示全部 11 行泛人类器官特异性（选择倍数 = |ρ_胃肠肝| / max(|ρ_非消化|, 0.01)；CASC2→AMPK_pT172 校准 19.1× / 原始 87.0×）及全部 8 组 LKB1/ULK1/ACVR1B/STK4 2×2 上位性检验（名义 P 值）。')}</caption>`;
    tbl.innerHTML = cap + `<thead><tr><th>${L('Axis / 2×2 Gate', '微肽轴 / 2×2 门控因子')}</th><th>${L('RPPA Phospho / Protein', 'RPPA 磷酸化 / 靶蛋白')}</th><th class="num">${L('GI/Liver (n = 1,270) / Low Gate', '胃肠肝（n = 1,270）/ 低门控')}</th><th class="num">${L('24 Non-GI (n = 6,033) / High Gate', '24 非消化器官（n = 6,033）/ 高门控')}</th><th class="num">${L('Selectivity / Int β', '器官选择倍数 / 交互 β')}</th><th class="num">${L('Pan-Human / Interaction P', '泛人类检验 / 交互 P 值')}</th></tr></thead><tbody>` + specRows + epiRows + `</tbody>`;
  } else if (mode === 'prm_primers') {
    tbl.innerHTML = `<thead><tr><th>${L('# · Host (ORF)', '# · 宿主（ORF）')}</th><th>${L('DPP4 N-Term Status', 'DPP4 N 端稳定性')}</th><th>${L('Proteotypic AQUA Peptide', '特征酶切 AQUA 肽段')}</th><th class="num">${L('z = +2 Light → Heavy (m/z)', 'z = +2 轻 → 重母离子 (m/z)')}</th><th>${L('Top Diagnostic y-Ions (m/z)', '核心定性定量 y 离子对 (m/z)')}</th><th>${L('Arm-2 ΔATG Primer (Tm) & Arm-5 SLiM-Mut', 'Arm-2 ΔATG 引物 (Tm) 与 Arm-5 基序突变')}</th></tr></thead><tbody>` +
      (M8.top8_prm_and_primers || []).map(p => {
        const digestCaveat = p.host_symbol === 'DLEU1'
          ? `<div style="font-size:11px;color:${COL_AMB};margin-top:2px;">${L('Note: N-term F|I requires chymotrypsin+trypsin dual digest (or intact PRM).', '注：N 端 F|I 切点需胰凝乳蛋白酶+胰蛋白酶双酶解（或完整肽 PRM）。')}</div>`
          : (p.host_symbol === 'HOTAIRM1'
            ? `<div style="font-size:11px;color:${COL_SUB};margin-top:2px;">${L('Skyline uses z = +3 (822.74→826.08 m/z) within Orbitrap window.', 'Skyline 排程优先采用 z = +3（822.74→826.08 m/z）。')}</div>`
            : '');
        return `<tr>
          <td><b>#${escHtml(p.priority_rank)}</b> ${_m14GeneBtn(p.host_symbol)}<br><span class="mono" style="font-size:12px;color:var(--subtle);">${escHtml(p.orf_id)} (${escHtml(p.mature_len_aa)} aa, μH = ${fmtStat(p.amphipathic_muH, 2)})</span></td>
          <td><span style="color:${COL_OK};font-weight:700;">${escHtml(p.dpp4_nterm_status)}</span></td>
          <td class="mono"><b>${escHtml(p.prm_aqua_peptide_seq)}</b><br><span style="font-size:12px;color:var(--subtle);">${escHtml(p.prm_heavy_isotope_mod)}</span>${digestCaveat}</td>
          <td class="mono num" style="font-weight:800;color:${COL_NEG};">${fmtStat(p.prm_precursor_mz_z2_light, 4)} → ${fmtStat(p.prm_precursor_mz_z2_heavy, 4)} m/z</td>
          <td class="mono" style="font-size:12px;">${escHtml((p.prm_top5_y_ion_transitions_mz || '').split(' | ').slice(0, 3).join(' | '))}</td>
          <td class="mono" style="font-size:12px;">Fwd: ${escHtml(p.arm2_delta_atg_fwd_primer_5to3)} (<i>T</i><sub>m</sub> = ${fmtStat(p.arm2_primer_tm_c, 1)} °C)<br><span style="color:${COL_AMB};">SLiM: ${escHtml(p.arm5_slim_mutation_design)}</span></td>
        </tr>`;
      }).join('') + `</tbody>`;
  } else if (mode === 'ontogeny') {
    const P1 = M8.pillar1_translational_ontogeny || {};
    const PM = P1.primate_ontogeny_moesm6 || {};
    const hLV = PM.Human_LV_vs_iPSCCM || {};
    const cLV = PM.Chimp_LV_vs_iPSCCM || {};
    const rLV = PM.Rhesus_LV_vs_iPSCCM || {};
    // FIXED ALL 5 BROKEN JSON KEYS (ribo_only_discordant_pct_of_ribo_hits, n_ribo_only_discordant_from_rna, human_dcm_ribo_vs_rna_p)!
    const rows = [
      [
        L('Human Cardiac Young Loci (Ruiz-Orera et al. 2024, n = 181)', '人类心脏年轻位点（Ruiz-Orera 等 2024，n = 181）'),
        L('Undifferentiated iPSC → Day-30 iPSC-CM → Adult LV', '未分化 iPSC → Day-30 iPSC-CM → 成人左室'),
        `${fmtStat(P1.young_human_active_in_iPSC_pct, 2)}% → ${fmtStat(P1.young_human_active_in_iPSCCM_pct, 2)}% → ${fmtStat(P1.young_human_active_in_AdultLV_pct, 2)}%`,
        L('Day-30 human iPSC-CM achieves 98.8% of Adult LV RPF translational competency', 'Day-30 人类 iPSC-CM 达到成人左室 98.8% 的核糖体翻译活性')
      ],
      [
        L('Cardiac-Quantified SEP Hosts (n = 396)', '心脏可定量微肽宿主（n = 396）'),
        L('Day-30 Human iPSC-CM vs. Adult Human LV', 'Day-30 人类 iPSC-CM 对比成人左室'),
        `${fmtStat(P1.sep_hosts_ipsccm_competent_pct, 2)}% (${P1.sep_hosts_ipsccm_competent_n ?? '—'}/${P1.sep_hosts_in_human_cm_ribo_ontogeny_n ?? '—'})`,
        L('Supports Day-30 human iPSC-CM as an experimentally competent secretory/receptor model', '支持采用 Day-30 人源 iPSC-CM 作为微肽分泌与受体功能验证体系')
      ],
      [
        L('Human Cardiac Maturation Remodeling (n = 6,110)', '人类心脏发育成熟翻译重塑（n = 6,110）'),
        L('Adult LV vs. iPSC-CM Pure Translational Control', '成人左室对比 iPSC-CM 纯翻译层调控'),
        `${fmtStat(hLV.ribo_only_discordant_pct_of_ribo_hits, 2)}% (${hLV.n_ribo_only_discordant_from_rna ?? '—'} ${L('loci', '位点')})`,
        L(`${hLV.n_noncoding_ribo_dev_regulated ?? 66}/${hLV.n_noncoding_lnc ?? 109} cardiac lncRNAs are Ribo-regulated; missed by steady-state RNA-seq alone`, `${hLV.n_noncoding_ribo_dev_regulated ?? 66}/${hLV.n_noncoding_lnc ?? 109} 个心脏 lncRNA 受翻译层发育调控，常规 RNA-seq 难以检出`)
      ],
      [
        L('Chimpanzee & Rhesus Maturation (Primate Ribo-seq)', '黑猩猩与猕猴发育成熟（灵长类 Ribo-seq）'),
        L('Adult LV vs. iPSC-CM Cross-Primate Comparison', '成人左室对比 iPSC-CM 跨灵长类比较'),
        `${L('Chimp', '黑猩猩')} ${fmtStat(cLV.ribo_only_discordant_pct_of_ribo_hits, 2)}% (${cLV.n_ribo_only_discordant_from_rna ?? '—'}) | ${L('Rhesus', '猕猴')} ${fmtStat(rLV.ribo_only_discordant_pct_of_ribo_hits, 2)}% (${rLV.n_ribo_only_discordant_from_rna ?? '—'})`,
        L('Conserved primate developmental translational remodeling across Homininae & Cercopithecidae', '人科与猴科灵长类间高度保守的心肌发育翻译重塑程序')
      ],
      [
        L('Primary Human DCM LV (n = 56 SEPs)', '人类原代扩张型心肌病左室（n = 56 微肽）'),
        L('Paired Ribo-seq vs. Steady-State RNA-seq log₂FC', '配对 Ribo-seq 对比稳态 RNA-seq log₂FC'),
        `78.57% (${P1.human_dcm_translationally_buffered_or_burst_n ?? '—'}/${P1.human_dcm_ribo_vs_rna_n ?? '—'}) ${L('Ribo-only shift', '纯翻译层偏移')}`,
        L(`Spearman ρ = ${modFmtSigned(P1.human_dcm_ribo_vs_rna_spearman_rho, 4)} (P = ${fmtPPlain(P1.human_dcm_ribo_vs_rna_p)}, transcriptionally uncoupled)`, `Spearman ρ = ${modFmtSigned(P1.human_dcm_ribo_vs_rna_spearman_rho, 4)}（P = ${fmtPPlain(P1.human_dcm_ribo_vs_rna_p)}，与转录水平解耦）`)
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Primate / Human Cardiac Cohort', '灵长类 / 人类心脏队列')}</th><th>${L('Developmental / Pathological Contrast', '发育阶段 / 病理对比')}</th><th class="num">${L('Ribo-seq Translational Metric', 'Ribo-seq 核糖体翻译指标')}</th><th>${L('Mechanistic Significance', '机制与实验模型意义')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td>${escHtml(r[1])}</td><td class="mono num" style="font-weight:800;color:${COL_NEG};">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  } else {
    const NAS = M8.pillar3_liver_nas_subgrade_dissection || {};
    const UC = M8.pillar3_protect_uc_calprotectin_and_therapy || {};
    const HF = M8.pillar3_myocardial_ancestry_aging || {};
    const anc = HF.ancestry || {};
    const stea = NAS.GSE130970_Steatosis_Grade_0_3 || {};
    const infl = NAS.GSE130970_Lobular_Inflammation_0_3 || {};
    const ball = NAS.GSE130970_Hepatocyte_Ballooning_0_2 || {};
    const fib78 = NAS.GSE130970_Kleiner_Fibrosis_Stage_F0_F4 || {};
    const fib216 = NAS.GSE135251_Kleiner_Fibrosis || {};
    const cau = anc.Caucasian || {};
    const aa = anc.African_American || {};
    // FIXED ALL 6 BROKEN JSON KEYS (rho_abi, p_abi, nppa_nppb_plus_abi_auc — real 0.819 / 0.779, zero false 0.000!)
    const rows = [
      [
        L('GSE130970 Liver Biopsies (n = 78)', 'GSE130970 肝穿刺活检（n = 78）'),
        L('Simple Steatosis Grade (0–3) vs. Dual-Axis ABI', '单纯脂肪变性分级（0–3）对比双轴 ABI'),
        `ρ = ${modFmtSigned(stea.rho_abi, 3)} (P = ${fmtPPlain(stea.p_abi)}, NS)`,
        L('Unconfounded by benign simple hepatic lipid accumulation', '不受单纯良性肝细胞脂质沉积混杂')
      ],
      [
        L('GSE130970 (n = 78) & GSE135251 (n = 216)', 'GSE130970（n = 78）与 GSE135251（n = 216）'),
        L('Lobular Inflammation, Ballooning & Kleiner Fibrosis', '小叶炎症、气球样变与 Kleiner 纤维化分期'),
        L(`n = 78: Inflammation ρ = ${modFmtSigned(infl.rho_abi, 3)} (P = ${fmtPPlain(infl.p_abi)}) | Ballooning ρ = ${modFmtSigned(ball.rho_abi, 3)} (P = ${fmtPPlain(ball.p_abi)}) | Fibrosis ρ = ${modFmtSigned(fib78.rho_abi, 3)} (P = ${fmtPPlain(fib78.p_abi)})`,
          `n = 78：小叶炎症 ρ = ${modFmtSigned(infl.rho_abi, 3)}（P = ${fmtPPlain(infl.p_abi)}）| 气球样变 ρ = ${modFmtSigned(ball.rho_abi, 3)}（P = ${fmtPPlain(ball.p_abi)}）| 纤维化 ρ = ${modFmtSigned(fib78.rho_abi, 3)}（P = ${fmtPPlain(fib78.p_abi)}）`),
        L(`Independent replication in GSE135251 (n = 216): Kleiner Fibrosis ρ = ${modFmtSigned(fib216.rho_abi, 3)} (P = ${fmtPPlain(fib216.p_abi)}); tracks necroinflammatory fibrogenesis`,
          `GSE135251 独立队列（n = 216）复现：Kleiner 纤维化 ρ = ${modFmtSigned(fib216.rho_abi, 3)}（P = ${fmtPPlain(fib216.p_abi)}），特异性追踪坏死性炎症与纤维化进展`)
      ],
      [
        L('GSE109142 PROTECT Pediatric UC (n = 226)', 'GSE109142 PROTECT 儿童溃疡性结肠炎（n = 226）'),
        L('Induction Escalation: Ctrl → 5-ASA → Oral CS → IV CS', '诱导治疗升级：对照 → 5-ASA → 口服激素 → 静脉激素'),
        '−1.54 SD → −0.08 SD → +0.01 SD → +0.48 SD',
        L(`Corticosteroid Escalation vs. 5-ASA AUC = ${fmtStat(UC.need_corticosteroid_vs_5asa_auc, 3)} (d = ${modFmtSigned(UC.need_corticosteroid_vs_5asa_d, 2)}, P = ${fmtPPlain(UC.need_corticosteroid_vs_5asa_p)}); PUCAI ρ = ${modFmtSigned(UC.rho_pucai, 3)} (P = ${fmtPPlain(UC.p_pucai)})`,
          `激素升级对比 5-ASA AUC = ${fmtStat(UC.need_corticosteroid_vs_5asa_auc, 3)}（d = ${modFmtSigned(UC.need_corticosteroid_vs_5asa_d, 2)}，P = ${fmtPPlain(UC.need_corticosteroid_vs_5asa_p)}）；PUCAI ρ = ${modFmtSigned(UC.rho_pucai, 3)}（P = ${fmtPPlain(UC.p_pucai)}）`)
      ],
      [
        L('GSE141910 MAGNet LV Aging & Ancestry (n = 356)', 'GSE141910 MAGNet 左室衰老与族裔校准（n = 356）'),
        L('Premature Myocardial Aging & Caucasian / African-American Calibration', '早发心肌衰老与高加索 / 非裔美国人族裔校准'),
        L(`Young HF < 50 yr (+0.103 SD) vs. Older NF ≥ 60 yr (−0.287 SD)`, `早发心衰 < 50 岁（+0.103 SD）对比高龄非心衰 ≥ 60 岁（−0.287 SD）`),
        L(`NPPA+NPPB+ABI: Caucasian AUC = ${fmtStat(cau.nppa_nppb_plus_abi_auc, 3)} (n = ${cau.n_total ?? 234}) | African-American AUC = ${fmtStat(aa.nppa_nppb_plus_abi_auc, 3)} (n = ${aa.n_total ?? 122}); standalone ABI AUC = ${fmtStat(cau.auc, 3)} vs. ${fmtStat(aa.auc, 3)}`,
          `NPPA+NPPB+ABI 联合模型：高加索裔 AUC = ${fmtStat(cau.nppa_nppb_plus_abi_auc, 3)}（n = ${cau.n_total ?? 234}）| 非裔美国人 AUC = ${fmtStat(aa.nppa_nppb_plus_abi_auc, 3)}（n = ${aa.n_total ?? 122}）；单变量 ABI AUC 分别为 ${fmtStat(cau.auc, 3)} 与 ${fmtStat(aa.auc, 3)}`)
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Clinical Biopsy Cohort', '临床活检队列')}</th><th>${L('Histological / Therapeutic Endpoint', '组织学亚项 / 治疗升级终点')}</th><th class="num">${L('Quantitative Effect Size', '定量效应值')}</th><th>${L('Translational Interpretation', '临床转化解读')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td>${escHtml(r[1])}</td><td class="mono num" style="font-weight:800;color:${COL_OK};">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  }
}

/* ==================== #convergence: Module 9 (Stoichiometry, Skyline PRM, Birth/CRISPR, DCA) ==================== */
function downloadSkyline80Csv() {
  const M9 = window.MOD9_STOICH_SKYLINE;
  if (!M9 || !M9.skyline_all_80_transitions || !M9.skyline_all_80_transitions.length) return;
  const cols = Object.keys(M9.skyline_all_80_transitions[0]);
  const lines = [cols.join(',')];
  M9.skyline_all_80_transitions.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] == null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  _saveBlob('EvoCardioGI_Top8_Skyline_Orbitrap_Exploris480_Scheduled_PRM_80Transitions.csv', lines.join('\n'));
}

function renderMod9StoichSkylineBlock() {
  translateStaticControls();
  const M9 = window.MOD9_STOICH_SKYLINE;
  const tbl = document.getElementById('mod9DynamicTable');
  if (!M9 || !tbl) return;
  const tEl = document.getElementById('mod9CardTitle'), dEl = document.getElementById('mod9CardDesc');
  if (tEl) tEl.textContent = L(
    'Primate sORF Birth & CRISPR Essentiality, Catalytic Phospho-Stoichiometry & SCD1/Barrier Effectors, Vickers–Elkin DCA & Skyline 80-Transition PRM Studio',
    '灵长类 sORF「转录先行」起源与 CRISPR 必需性、催化磷酸化化学计量与 SCD1/CLAUDIN7 效应蛋白、临床 DCA/PFI 净获益及四肽酶/沙库巴曲缬沙坦 (ARNI) 兼容 Skyline 定时 PRM 工作台'
  );
  if (dEl) dEl.textContent = L(
    '89.4% Transcript-First primate birth & 58.9% human lncORF CRISPR KO hit rate, total-protein-independent catalytic stoichiometry & CLAUDIN7/SCD1/FASN/PAI-1 effector proteomics (n = 7,303), post-MI Visium IZ/BZ & DCA/PFI utility, and 4-peptidase/ARNI-safe Skyline scheduled PRM-MS export (Figure 14; Tables S13 & S13B).',
    '涵盖 89.4% 同线性转录先行起源与 58.9% 人类心脏 lncORF CRISPR 敲除表型率、扣除总蛋白丰度的催化磷酸化比与 CLAUDIN7/E-Cadherin/FASN/SCD1/PAI-1 效应蛋白实证（n = 7,303）、心梗边界区空间富集与 DCA/PFI 临床效用，以及 7/8 核心微肽天然抗 NEP（沙库巴曲缬沙坦 ARNI 兼容）与一键导出 80 行 Skyline 定时 PRM 方法表（Figure 14；Tables S13 & S13B）。'
  );
  const btn = document.getElementById('btnSkylineCsv');
  if (btn) btn.textContent = L('Skyline PRM CSV (80 Rows)', '导出 Skyline 定时 PRM 表（80 行）');
  const mode = (document.getElementById('mod9ViewMode') || {}).value || 'stoich_effectors';

  if (mode === 'stoich_effectors') {
    // Show ALL 8 stoichiometric rows (including STK4->YAP_pS127 & Dual-Axis ABI->AMPK_pT172) + top effector rows
    const stRows = (M9.pillar2_stoichiometric_phospho_ratios || []).map(r => {
      const isNullCtrl = r.predictor === 'CASC2' && String(r.stoichiometric_ratio || '').includes('AMPK') && r.stoichiometric_p_gi > 0.05;
      const interp = isNullCtrl
        ? L('Attenuates to null after total-AMPK normalization (11.5% retention, P = 0.434; total-abundance-driven negative stoichiometric control vs. HOXA11-AS 44.1% and CASC2→S6 93.3%)',
            '扣除总 AMPK 后衰减至无显著性（保留率 11.5%，P = 0.434；提示受总蛋白丰度驱动，可作为 HOXA11-AS 44.1% 与 CASC2→S6 93.3% 的阴性化学计量对照）')
        : r.interpretation;
      const retNote = r.retention_pct_vs_raw > 100 ? '*' : '';
      return `<tr>
        <td>${_m14GeneBtn(r.predictor)}</td><td class="mono">${escHtml(r.stoichiometric_ratio)} (${L('⊥ Total', '扣除总蛋白')})</td>
        <td class="mono num" style="font-weight:800;color:${r.stoichiometric_p_gi < 0.05 ? polColor(r.stoichiometric_rho_gi) : COL_SUB};">${modFmtSigned(r.stoichiometric_rho_gi, 3)} (<i>P</i> = ${fmtP(r.stoichiometric_p_gi)})</td>
        <td class="mono num">${fmtStat(r.retention_pct_vs_raw, 1)}%${retNote} (${L('raw', '原始')} ${modFmtSigned(r.raw_phospho_rho_gi, 3)})</td>
        <td class="mono num">${L('Pan', '泛人群')} <i>ρ</i> = ${modFmtSigned(r.stoichiometric_rho_pan, 3)} (<i>P</i> = ${fmtP(r.stoichiometric_p_pan)})</td>
        <td>${escHtml(interp)}</td>
      </tr>`;
    }).join('');
    const efRows = (M9.pillar2_downstream_effector_proteins || []).filter(e => Math.abs(e.rho_gi_liver) >= 0.075 || Math.abs(e.rho_pan_human) >= 0.09).slice(0, 8).map(e => `<tr style="background:#f8fafc;">
      <td>${_m14GeneBtn(e.predictor)}</td><td class="mono"><b>${escHtml(e.effector_protein)}</b> (${L('Effector Protein', '下游效应蛋白')})</td>
      <td class="mono num" style="font-weight:800;color:${polColor(e.rho_gi_liver)};">${modFmtSigned(e.rho_gi_liver, 3)} (<i>P</i> = ${fmtP(e.p_gi_liver)})</td>
      <td class="mono num"><i>n</i> = ${e.n_gi_liver} ${L('GI/Liver', '胃肠肝')}</td>
      <td class="mono num">${L('Pan', '泛人群')} <i>ρ</i> = ${modFmtSigned(e.rho_pan_human, 3)} (<i>P</i> = ${fmtP(e.p_pan_human)})</td>
      <td>${escHtml(e.pathway_role)}</td>
    </tr>`).join('');
    const cap = `<caption style="caption-side:top;text-align:left;padding:6px 12px;font-size:12px;color:var(--subtle);">${L('All 8 catalytic phospho-stoichiometry ratios + 8 downstream RPPA effector proteins (nominal P). *Retention > 100% reflects amplification upon removing a suppressor total-protein covariate.', '完整展示全部 8 组催化磷酸化化学计量比及 8 组下游 RPPA 效应蛋白（名义 P 值）。*保留率 > 100% 反映扣除反向总蛋白协变量后的效应增强。')}</caption>`;
    tbl.innerHTML = cap + `<thead><tr><th>${L('Micropeptide / Axis', '微肽 / 双轴指数')}</th><th>${L('Catalytic Ratio / Effector Protein', '催化计量比 / 下游效应蛋白')}</th><th class="num">${L('GI/Liver ρ (P)', '胃肠肝 ρ（P）')}</th><th class="num">${L('Retention / Scope', '总蛋白剥离保留率')}</th><th class="num">${L('Pan-Human (n = 7,303)', '泛人类（n = 7,303）')}</th><th>${L('Mechanistic Role', '生化与病理机制')}</th></tr></thead><tbody>` + stRows + efRows + `</tbody>`;
  } else if (mode === 'skyline_pk') {
    const rank1 = (M9.skyline_all_80_transitions || []).filter(r => Number(r.TransitionRank) <= 2 && r.IsotopeLabelType === 'heavy');
    tbl.innerHTML = `<thead><tr><th>${L('Protein Name', '微肽名称')}</th><th>${L('Modified AQUA Sequence', '修饰 AQUA 肽段序列')}</th><th class="num">${L('Precursor m/z (z)', '母离子 m/z (价态)')}</th><th class="num">${L('Fragment (Product m/z)', '子离子（碎片 m/z）')}</th><th class="num">${L('iRT → 60 min RT (±2 min)', 'iRT → 60 分钟保留时间（±2 分钟）')}</th><th>${L('4-Peptidase & ARNI (Sacubitril) Profile', '四肽酶与沙库巴曲缬沙坦 (ARNI) 稳定性')}</th></tr></thead><tbody>` +
      rank1.map(r => {
        const parts = String(r.ProteinName || '').split('|');
        const sym = parts[1] || r.ProteinName;
        const orf = parts[2] || '';
        const prof = String(r.Peptidase_ARNI_Profile || '');
        return `<tr>
          <td class="mono">${_m14GeneBtn(sym)} ${orf ? `(${escHtml(orf)})` : ''}</td>
          <td class="mono">${escHtml(r.ModifiedPeptideSequence)}</td>
          <td class="mono num" style="font-weight:800;color:${COL_NEG};">${fmtStat(r.PrecursorMz, 4)} (+${escHtml(r.PrecursorCharge)})</td>
          <td class="mono num"><b>${escHtml(r.FragmentIon)}</b> → ${fmtStat(r.ProductMz, 4)} (+1)</td>
          <td class="mono num">iRT ${fmtStat(r.Predicted_iRT, 1)} → <b>${fmtStat(r.Scheduled_RT_min_60minGrad, 2)} min</b></td>
          <td><span style="color:${prof.includes('Shielded') ? COL_OK : COL_AMB};font-weight:700;">${escHtml(prof)}</span></td>
        </tr>`;
      }).join('') + `</tbody>`;
  } else if (mode === 'birth_crispr') {
    const B = M9.pillar1_evolutionary_birth_and_crispr || {};
    const ypHit = B.crispr_young_primate_positive_hits ?? 2;
    const ypScr = B.crispr_young_primate_screened ?? 3;
    const rows = [
      [
        L('Human Cardiac lncRNA-ORFs vs. uORF/uoORFs (Ruiz-Orera et al. 2024)', '人类心脏 lncRNA-ORF 对比 uORF/uoORF（Ruiz-Orera 等 2024）'),
        `${fmtStat(B.human_lncorf_young_pct, 2)}% (${B.human_lncorf_young_n}/${B.human_lncorf_total}) vs. ${fmtStat(B.human_uorf_young_pct, 2)}% (${B.human_uorf_young_n}/${B.human_uorf_total})`,
        `Fisher OR = ${fmtStat(B.fisher_or_young_lncorf_vs_uorf, 2)} (P = ${fmtPPlain(B.fisher_p_young_lncorf_vs_uorf)})`,
        L('10.5-fold enrichment of primate/human young translation in lncRNA-ORFs vs. mRNA uORFs', 'lncRNA-ORF 中灵长类/人类年轻翻译事件的富集度较 mRNA uORF 高 10.5 倍')
      ],
      [
        L('Transcript-First Ribosomal Recruitment Birth Mode', '「转录先行」核糖体招募起源模式'),
        `${fmtStat(B.young_lncorf_birth_intact_syntenic_pct, 2)}% (${B.young_lncorf_birth_intact_syntenic_n}/${B.human_lncorf_young_n}) ${L('intact syntenic structure', '完整同线性结构')}`,
        L('85.5% chimp syntenic RNA (vs. 9.4% de novo frame, 1.2% orphan)', '85.5% 具黑猩猩同线性 RNA（对比 9.4% 从头读码框、1.2% 孤儿基因）'),
        L('Primate micropeptides evolve primarily by recruiting ribosomes onto pre-existing syntenic lncRNAs', '灵长类微肽主要通过保守同线性 lncRNA 招募核糖体起源')
      ],
      [
        L('Genome-Scale Human Cardiac sORF CRISPR KO Screens', '全基因组人类心脏 sORF CRISPR 敲除筛选'),
        `${L('Overall', '总体')} ${fmtStat(B.crispr_positive_hit_pct_overall, 1)}% (${B.crispr_positive_hits_total}/${B.crispr_screened_total}) | lncRNA-ORF ${fmtStat(B.crispr_lncorf_positive_hit_pct, 1)}% (${B.crispr_lncorf_positive_hits}/${B.crispr_lncorf_screened})`,
        L(`Young primate CRISPR hit rate: ${ypHit}/${ypScr} (${Math.round((ypHit / Math.max(1, ypScr)) * 100)}%, small n)`, `年轻灵长类 CRISPR 命中率：${ypHit}/${ypScr}（${Math.round((ypHit / Math.max(1, ypScr)) * 100)}%，小样本）`),
        L('Direct functional knockout phenotypes refute neutral translational noise', '直接功能敲除表型排除中性随机翻译噪声假说')
      ],
      [
        L('Young Human/Primate sORF ESMFold & CRISPRi Perturbation', '年轻灵长类 sORF ESMFold 结构预测与 CRISPRi 扰动'),
        `${fmtStat(B.young_esmfold_ge_0p70_pct, 1)}% (n = ${B.young_esmfold_n}) pLDDT ≥ 0.70 (${L('mean', '均值')} ${fmtStat(B.young_esmfold_mean_plddt, 2)})`,
        `LINC01405 CRISPRi: ${B.crispri_linc01405_deg_count} DEGs (${B.crispri_linc01405_top_go})`,
        L('Ordered α-helical cores + direct cardiomyocyte translational remodeling', '具备有序 α-螺旋结构核心并直接调控心肌细胞翻译程序')
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Evolutionary / Functional Genomics Dataset', '演化与功能基因组数据集')}</th><th class="num">${L('Primary Empirical Rate', '核心实证比例')}</th><th class="num">${L('Statistical / Structural Metric', '统计检验 / 结构指标')}</th><th>${L('Biological Conclusion', '核心生物学结论')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td class="mono num" style="font-weight:800;color:${COL_NEG};">${escHtml(r[1])}</td><td class="mono num">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  } else {
    const V = (M9.pillar3_spatial_visium_and_sc_lineages || {}).top_visium_izbz_induced_gold_seps || [];
    const CD = M9.pillar3_subclinical_microscopic_cd_gse57945 || {};
    const CDR = M9.pillar3_tcga_cdr_pfi_dss_survival || [];
    const tiers = CD.continuum_tiers || {};
    const stagedN = Object.values(tiers).reduce((a, b) => a + Number(b.n || 0), 0);
    const rows = [
      [
        L('14,976-Spot Post-MI 10x Visium IZ/BZ Spatial Surge', '14,976 点心梗后 10x Visium 梗死边界区空间上调'),
        V.slice(0, 3).map(x => `${x.symbol} (${fmtStat(x.izbz_fold_vs_ctrl, 2)}×)`).join(' | '),
        L('Cardiomyoblast & Cardiac ILC niches', '心肌母细胞与心脏先天淋巴细胞生态位'),
        L('Focal spatial induction of pro-senescent Cardio-SEPs inside myocardial infarct border zones (pseudocount-adjusted ratio)', '促衰老心源微肽在人类心肌梗死边界区呈现显著局灶空间诱导（含伪计数校正比值）')
      ],
      [
        L('Vickers–Elkin 5-Fold OOF DCA (MAGNet HF n = 356 & MASLD n = 216)', 'Vickers–Elkin 5 折 OOF 临床决策曲线（MAGNet 心衰 n = 356；MASLD n = 216）'),
        L('HF pt = 0.60: NB 0.264 → 0.294 (ΔNB +2.95/100; +1.97 extra avoided vs. NPPA+NPPB)', '心衰阈值 pt = 0.60：净获益 0.264 → 0.294（ΔNB +2.95/100；较 NPPA+NPPB 额外减少 1.97/100）'),
        L('Vs. Treat-All: 28.3 HF (pt=0.60) & 32.3–47.9 MASLD (pt=0.35–0.55) avoided/100; incremental ΔNB > 0 at HF pt = 0.20, 0.30, 0.60 & MASLD pt = 0.35, 0.55 (negative at HF 0.40/0.50/0.70, MASLD 0.15/0.25)',
          '对比全干预策略减少 28.3（心衰 pt=0.60）与 32.3–47.9（MASLD pt=0.35–0.55）/100；增量 ΔNB 在心衰 pt=0.20/0.30/0.60 与 MASLD pt=0.35/0.55 为正（其余阈值略低于基线）'),
        L('Incremental net benefit concentrates at high-specificity decision thresholds beyond NPPA+NPPB & TGFB1+TIMP1', '在较高特异性临床决策阈值区间提供超越 NPPA+NPPB 与 TGFB1+TIMP1 的增量净获益')
      ],
      [
        L(`GSE57945 5-Stage Endoscopic/Microscopic CD Continuum (n = ${stagedN || 255} staged of 322)`, `GSE57945 五阶段内镜/镜下克罗恩病连续谱（${stagedN || 255}/322 例分期样本）`),
        `Microscopic vs. Ctrl AUC = ${fmtStat(CD.microscopic_vs_nonibd_auc, 3)} (d = ${modFmtSigned(CD.microscopic_vs_nonibd_d, 2)}, P = ${fmtPPlain(CD.microscopic_vs_nonibd_p)})`,
        '−0.25 (Ctrl) → −0.17 (cCD) → −0.03 (Micro) → +0.04 (Macro) → +0.41 (Deep Ulcer)',
        L('Detects subclinical microscopic mucosal inflammation prior to macroscopic ulceration', '在肉眼可见溃疡形成前捕获亚临床镜下黏膜炎症重塑')
      ],
      [
        L('TCGA-CDR Gold-Standard Clinical Outcomes (GI/Liver)', 'TCGA-CDR 金标准临床预后终点（胃肠肝）'),
        CDR.map(c => `${c.endpoint.split('_').pop()}: HR = ${fmtStat(c.hr_high_vs_low_abi, 2)} [${fmtStat(c.ci95?.[0], 2)}–${fmtStat(c.ci95?.[1], 2)}] (P = ${fmtPPlain(c.logrank_p)})`).join(' | '),
        L('n = 1,168–1,223 primary patients', 'n = 1,168–1,223 例原发队列'),
        L('Consistent prognostic stratification across Progression-Free Interval (PFI), DSS & OS', '在无进展间隔（PFI）、疾病特异生存（DSS）与总生存（OS）间保持一致分层能力')
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Spatial / Clinical Outcome Benchmark', '空间微区 / 临床决策与预后基准')}</th><th class="num">${L('Headline Quantitative Metric', '核心定量指标')}</th><th>${L('Clinical Scope / Continuum', '临床覆盖范围与梯度')}</th><th>${L('Translational Impact', '临床转化价值')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td class="mono num" style="font-weight:800;color:${COL_OK};">${escHtml(r[1])}</td><td class="mono">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  }
}

/* ==================== #convergence: Module 10 (24-Step SOP, Eisenberg, Multivar Cox, Loops) ==================== */
function downloadTurnkeySop24Csv() {
  const M10 = window.MOD10_NETWORK_SOP;
  if (!M10 || !M10.turnkey_all_24_sop_steps || !M10.turnkey_all_24_sop_steps.length) return;
  const cols = Object.keys(M10.turnkey_all_24_sop_steps[0]);
  const lines = [cols.join(',')];
  M10.turnkey_all_24_sop_steps.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] == null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  _saveBlob('EvoCardioGI_Table_S14B_Turnkey_24Step_BenchToClinic_Experimental_SOP.csv', lines.join('\n'));
}

function renderMod10NetworkSopBlock() {
  translateStaticControls();
  const M10 = window.MOD10_NETWORK_SOP;
  const tbl = document.getElementById('mod10DynamicTable');
  if (!M10 || !tbl) return;
  const tEl = document.getElementById('mod10CardTitle'), dEl = document.getElementById('mod10CardDesc');
  if (tEl) tEl.textContent = L(
    'Same-Donor 10,259-Loop Evolutionary Rewiring, Start-Codon & PCSK Maturation Grammar, Multivariable Stage/Grade Cox & Eisenberg/Boman/24-Step SOP Studio',
    '同供体 10,259 条跨器官反馈回路演化重编程、起始密码子与 PCSK 加工语法、多变量分期校正 Cox 预后及 Eisenberg 成药性与 24 步湿实验质控工作台'
  );
  if (dEl) dEl.textContent = L(
    '87.4% Primate-rewired cross-organ feedback circuits & two-step receptor-to-cytosolic kinome relay (n = 15,991), canonical AUG/near-cognate "5+1" wobble rules & 45.5% PCSK/Furin cleavage, TNM-stage/grade-adjusted Cox & cross-ancestry OOF evaluation, and 99.1% non-hemolytic Eisenberg phase + 24-step SOP (Figure 15; Tables S14 & S14B).',
    '集成 87.4% 灵长类重塑跨器官反馈回路与两步式跨膜-胞内激酶接力（n = 15,991）、经典 AUG 富集与近同义密码子 5+1 摆动失活规则及 45.5% PCSK/Furin 双碱性前激素切割、扣除 TNM 分期/分级/年龄/性别的多变量独立 Cox 预后与跨族裔验证，以及 99.1% Eisenberg 非溶血配体相区、98.2% 低 MHC-II 免疫原性与 24 步湿实验 QC 标定表（Figure 15；Tables S14 & S14B）。'
  );
  const btn = document.getElementById('btnSop24Csv');
  if (btn) btn.textContent = L('24-Step Wet-Lab SOP CSV', '导出 24 步湿实验 SOP 表');
  const mode = (document.getElementById('mod10ViewMode') || {}).value || 'sop_24';

  if (mode === 'sop_24') {
    const steps = M10.turnkey_all_24_sop_steps || [];
    tbl.innerHTML = `<thead><tr><th>${L('Step', '步骤')}</th><th>${L('Module', '实验模块')}</th><th>${L('Assay Step', '标准实验步骤')}</th><th>${L('Key Reagent / Construct', '关键载体 / 试剂')}</th><th>${L('Exact Dosing / Condition', '精确剂量与条件')}</th><th>${L('QC Pass Threshold', '定量质控阈值')}</th></tr></thead><tbody>` +
      steps.map(s => `<tr>
        <td class="mono"><b>${escHtml(s.Step_ID)}</b></td>
        <td class="mono">${escHtml(String(s.Experimental_Module || '').replace(/^Module\d+_/, '').replace(/_/g, ' '))}</td>
        <td><b>${escHtml(s.Assay_Step_Name)}</b><br><span style="font-size:12px;color:var(--subtle);">${escHtml(s.Biological_System_or_Matrix)}</span></td>
        <td class="mono">${escHtml(s.Key_Reagent_or_Construct)}</td>
        <td>${escHtml(s.Exact_Dosing_or_Condition)}</td>
        <td><span style="color:${COL_OK};font-weight:700;">${escHtml(s.QC_Pass_Threshold)}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'dev_eisenberg') {
    const D = M10.pillar4_pharmaceutical_developability || {};
    const top8 = D.top8_developability_profiles || [];
    tbl.innerHTML = `<thead><tr><th>${L('Rank · Lead SEP', '排名 · 核心微肽')}</th><th class="num">${L('Mature Len (Cys)', '成熟长度 (Cys)')}</th><th class="num">${L('Eisenberg <H> / μH', 'Eisenberg <H> / μH')}</th><th class="num">${L('Boman Affinity (kcal/mol)', 'Boman 结合指数 (kcal/mol)')}</th><th class="num">${L('pI (Net Z @ pH 7.4)', 'pI（pH 7.4 净电荷）')}</th><th>${L('Hemolysis / MHC-II / Alzet 2004 Formulation', '溶血 / MHC-II 风险与 Alzet 2004 配方')}</th></tr></thead><tbody>` +
      top8.map(x => `<tr>
        <td class="mono"><b>#${escHtml(x.rank)}</b> ${_m14GeneBtn(x.symbol)} (${escHtml(x.orf_id)})</td>
        <td class="mono num">${x.mature_len_aa} aa (Cys = ${x.cys_count})</td>
        <td class="mono num">${modFmtSigned(x.eisenberg_H, 3)} / <b>${fmtStat(x.eisenberg_muH, 3)}</b></td>
        <td class="mono num" style="font-weight:800;color:${COL_NEG};">${modFmtSigned(x.boman_kcal_mol, 2)} kcal/mol</td>
        <td class="mono num">pI ${fmtStat(x.pI, 2)} (${modFmtSigned(x.net_charge_pH74, 2)} e)</td>
        <td><span style="color:${COL_OK};font-weight:700;">${L('Non-Lytic ✓ | Low MHC-II ✓', '非溶血 ✓ | 低 MHC-II 免疫原性 ✓')}</span> · <span class="mono">${escHtml(x.alzet_buffer)}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'multivar_cox') {
    const C = M10.pillar3_multivariable_stage_grade_cox || [];
    const P3A = M10.pillar3_ancestry_8sep_and_pancardiomyopathy || {};
    const A = P3A.ancestry_8sep_parity || {};
    const ucDleu = (P3A.protect_dleu1_mucosal_scaling || {}).pucai || {};
    const cRows = C.map(c => `<tr>
      <td><b>TCGA-CDR ${escHtml(c.endpoint_label)}</b></td>
      <td class="mono num"><i>n</i> = ${c.n_patients} (${c.n_events} ${L('events', '事件')})</td>
      <td class="mono num" style="font-weight:800;color:${COL_POS};">ABI aHR = ${fmtStat(c.abi_per_sd_aHR, 3)} [${fmtStat(c.abi_ci95?.[0], 3)}–${fmtStat(c.abi_ci95?.[1], 3)}]</td>
      <td class="mono num"><i>Z</i> = ${modFmtSigned(c.abi_wald_z, 2)} (<i>P</i> = ${fmtP(c.abi_multivar_p)})</td>
      <td>${L(`Independent of AJCC Stage III/IV (aHR = ${fmtStat(c.ajcc_stage34_aHR, 2)}), Grade G3/G4, Age & Sex`, `校正 AJCC III/IV 期（aHR = ${fmtStat(c.ajcc_stage34_aHR, 2)}）、组织学 G3/G4 级、年龄与性别后保持独立`)}</td>
    </tr>`).join('');
    const aRows = Object.keys(A).map(k => {
      const r = A[k];
      const ci1 = r.sep_panel_ci95 ? ` [${fmtStat(r.sep_panel_ci95[0], 3)}–${fmtStat(r.sep_panel_ci95[1], 3)}]` : '';
      const ci2 = r.combined_ci95 ? ` [${fmtStat(r.combined_ci95[0], 3)}–${fmtStat(r.combined_ci95[1], 3)}]` : '';
      return `<tr style="background:#f8fafc;">
        <td><b>MAGNet ${escHtml(k)} ${L('Cohort', '队列')}</b></td>
        <td class="mono num"><i>n</i> = ${r.n} (HF = ${r.n_hf}, NF = ${r.n_nf})</td>
        <td class="mono num" style="font-weight:800;color:${COL_OK};">${L('SEP Panel OOF AUC', '微肽组合 OOF AUC')} = ${fmtStat(r.sep_panel_oof_auc, 3)}${ci1}</td>
        <td class="mono num">+NPPA/NPPB AUC = ${fmtStat(r.combined_nppa_nppb_sep_oof_auc, 3)}${ci2}</td>
        <td>${L('Cross-ancestry 5-fold OOF diagnostic validation (JSON key: ancestry_8sep_parity; Fig. 15c 13-SEP panel)', '跨族裔 5 折 OOF 心衰诊断验证（含 95% 置信区间）')}</td>
      </tr>`;
    }).join('');
    const ucRow = ucDleu.rho_dleu1 != null ? `<tr style="background:#f8fafc;">
      <td><b>PROTECT Pediatric UC (GSE109142)</b></td>
      <td class="mono num"><i>n</i> = ${ucDleu.n || 206}</td>
      <td class="mono num" style="font-weight:800;color:${COL_NEG};"><i>DLEU1</i> vs. PUCAI <i>ρ</i> = ${modFmtSigned(ucDleu.rho_dleu1, 3)}</td>
      <td class="mono num"><i>P</i> = ${fmtP(ucDleu.p_val)}</td>
      <td>${L('Protective GI micropeptide inversely tracks mucosal severity (Total Mayo ρ = −0.337; Histology ρ = −0.229)', '保护性胃肠微肽与黏膜临床及内镜严重度呈显著负相关（Total Mayo ρ = −0.337；组织学 ρ = −0.229）')}</td>
    </tr>` : '';
    tbl.innerHTML = `<thead><tr><th>${L('Multivariable / Ancestry Cohort', '多变量预后 / 跨族裔队列')}</th><th class="num">${L('Sample Scope', '样本规模')}</th><th class="num">${L('Primary Adjusted HR / OOF AUC', '主要校正风险比 / OOF AUC')}</th><th class="num">${L('Significance / Combined AUC', '显著性 / 联合模型 AUC')}</th><th>${L('Clinical Interpretation', '临床解读')}</th></tr></thead><tbody>` + cRows + aRows + ucRow + `</tbody>`;
  } else {
    const P1 = M10.pillar1_feedback_circuit_and_kinome_relay || {};
    const P2 = M10.pillar2_initiation_pcsk_and_crispri || {};
    const rows = [
      [
        L('10,259 Same-Donor Paired GTEx Heart ⇄ GI/Liver Loops', '10,259 条同供体 GTEx 心脏 ⇄ 胃肠肝反馈环路'),
        `${fmtStat(P1.total_primate_rewired_loops_pct, 2)}% (${P1.total_primate_rewired_loops_n}/${P1.n_gtex_same_donor_feedback_loops}) ${L('Primate-Rewired', '灵长类重塑')}`,
        L('41.6% Tier-2⇄Tier-2 | 45.8% Chimeric | 12.6% Tier-1⇄Tier-1', '41.6% 灵长类⇄灵长类 | 45.8% 嵌合型 | 12.6% 保守⇄保守'),
        L('Atrial Appendage⇄Liver (1,927) & Left Ventricle⇄Ileum (1,481) dominate inter-organ coupling', '心耳⇄肝脏（1,927）与左心室⇄回肠（1,481）主导跨器官互馈偶联')
      ],
      [
        L('15,991 AlphaFold Kinome Two-Step Relay Triads', '15,991 条 AlphaFold Kinome 两步式激酶接力三元组'),
        L(`Receptor/Secreted Kinases: ${fmtStat(P1.extracellular_mean_proportion_mediated_pct, 2)}% mediated (n = ${P1.extracellular_receptor_secreted_kinase_triads_n})`, `受体/分泌激酶：平均中介 ${fmtStat(P1.extracellular_mean_proportion_mediated_pct, 2)}%（n = ${P1.extracellular_receptor_secreted_kinase_triads_n}）`),
        L(`vs. Cytosolic ${fmtStat(P1.intracellular_mean_proportion_mediated_pct, 2)}% (MWU P = ${fmtPPlain(P1.mann_whitney_p_receptor_vs_cytosolic_mediation)})`, `对比胞内激酶 ${fmtStat(P1.intracellular_mean_proportion_mediated_pct, 2)}%（MWU P = ${fmtPPlain(P1.mann_whitney_p_receptor_vs_cytosolic_mediation)}）`),
        L('Extracellular FAM20C/ACVR1B/TGFBR1 entry switches gate CMGC/CAMK/AGC/STE relays', '胞外 FAM20C/ACVR1B/TGFBR1 入口激酶门控下游 CMGC/CAMK/AGC/STE 级联')
      ],
      [
        L('Start-Codon Selection & Codon-Matched "5+1" Wobble Rule', '起始密码子选择与密码子匹配 5+1 摆动规则'),
        L(`Gold Canonical AUG = ${fmtStat(P2.gold_canonical_atg_pct, 2)}% vs. 4-Gate ${fmtStat(P2.s2_canonical_atg_pct, 2)}%`, `Gold 级经典 AUG 占比 ${fmtStat(P2.gold_canonical_atg_pct, 2)}% 对比全库四门控 ${fmtStat(P2.s2_canonical_atg_pct, 2)}%`),
        `Fisher OR = ${fmtStat(P2.fisher_or_gold_vs_4gate_canonical_atg, 2)} (P = ${fmtPPlain(P2.fisher_p_gold_vs_4gate_canonical_atg)})`,
        L('35.5% near-cognate Gold SEPs covered by silent wobble rules (CTG→CTA, GTG→GTA, TTG→TTA)', '35.5% 近同义起始 Gold 微肽适用沉默摆动失活规则（CTG→CTA、GTG→GTA、TTG→TTA）')
      ],
      [
        L('Bimodal PCSK1/2/Furin Maturation & Primary CF/Liver Ribo-seq', '双模式 PCSK1/2/Furin 成熟加工与原代成纤维/肝 Ribo-seq'),
        L('45.45% (50/110) Two-Step SPase+PCSK vs. 54.55% SPase-only', '45.45%（50/110）SPase+PCSK 两步加工对比 54.55% 单步 SPase'),
        L(`CF Ribo+ = ${fmtStat(P2.primary_cardiac_fibroblast_ribo_active_s2_pct, 1)}% | Liver Ribo+ = ${fmtStat(P2.primary_human_liver_ribo_active_s2_pct, 1)}% | Dual = ${fmtStat(P2.dual_cardiac_fibroblast_and_liver_ribo_s2_pct, 2)}%`,
          `心脏成纤维 Ribo+ = ${fmtStat(P2.primary_cardiac_fibroblast_ribo_active_s2_pct, 1)}% | 肝 Ribo+ = ${fmtStat(P2.primary_human_liver_ribo_active_s2_pct, 1)}% | 双组织共译 = ${fmtStat(P2.dual_cardiac_fibroblast_and_liver_ribo_s2_pct, 2)}%`),
        L('Mirrors pro-BNP/proglucagon dibasic maturation; DLEU1 cardiac fibroblast TGF-β1 Ribo log₂FC = +0.91', '符合 pro-BNP/proglucagon 双碱性成熟语法；DLEU1 在心肌成纤维 TGF-β1 刺激下 Ribo log₂FC = +0.91')
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Systems / Translational Architecture', '系统与翻译调控架构')}</th><th class="num">${L('Headline Empirical Rate', '核心实证比例')}</th><th class="num">${L('Stratified Breakdown / Test', '分层细分与统计检验')}</th><th>${L('Mechanistic Principle', '核心机制原则')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td class="mono num" style="font-weight:800;color:${COL_NEG};">${escHtml(r[1])}</td><td class="mono num">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  }
}

/* ==================== #convergence: Module 11 (Whole-Blood Firewall, EAT Niche, Drug Targets, qPCR) ==================== */
function downloadRtQpcr16Csv() {
  const M11 = window.MOD11_FIREWALL_EAT_QPCR;
  if (!M11 || !M11.turnkey_all_16_qpcr_primers || !M11.turnkey_all_16_qpcr_primers.length) return;
  const cols = Object.keys(M11.turnkey_all_16_qpcr_primers[0]);
  const lines = [cols.join(',')];
  M11.turnkey_all_16_qpcr_primers.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] == null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  _saveBlob('EvoCardioGI_Table_S15B_16Pair_Human_Mouse_SantaLucia_RTqPCR_Primers.csv', lines.join('\n'));
}

function renderMod11FirewallEatQpcrBlock() {
  translateStaticControls();
  const M11 = window.MOD11_FIREWALL_EAT_QPCR;
  const tbl = document.getElementById('mod11DynamicTable');
  if (!M11 || !tbl) return;
  const tEl = document.getElementById('mod11CardTitle'), dEl = document.getElementById('mod11CardDesc');
  if (tEl) tEl.textContent = L(
    'Same-Donor Whole-Blood Leukocyte Firewall, 1.56M Cardiac Single-Cell Epicardial Adipose (EAT) Sender Niche, HF/MASH/IBD Clinical Drug-Target Coupling & 16-Pair Human/Mouse RT-qPCR Primer Studio',
    '同供体全血白细胞去混杂防火墙、156 万心脏单细胞心外膜脂肪（EAT）发送源、心衰/MASH/IBD 临床药物靶点偶联与 16 对人鼠 RT-qPCR 引物工作台'
  );
  if (dEl) dEl.textContent = L(
    '92.5% Whole-Blood leukocyte orthogonality (|blood r| < 0.20, 4.73× solid-organ ratio) & 160 non-malignant normal parenchyma baselines, left-ventricular epicardial adipose tissue (EAT, 26.5%) #1 cardiac endocrine sender niche & 50.0% multi-exon spliced Gold SEPs, clinical couplings to ADRB1/MYH6/SERCA2a, Resmetirom target THRB & anti-TNF resistance triad OSM/OSMR/TREM1 (5-fold OOF AUC = 0.807), and 16-pair SantaLucia Tm-calibrated RT-qPCR atlas (Figure 16; Tables S15 & S15B).',
    '集成 92.5% GTEx 同供体全血白细胞正交防火墙（|blood r| < 0.20，固相器官信号比 4.73×）与 160 例正常胃肠肝实质及 50 对同患者配对基线、156 万心脏单细胞心外膜脂肪（EAT，26.5%）第一分泌源与 50.0% 多外显子剪接结构、1,262 例临床活检中心衰 ADRB1/MYH6/SERCA2a、MASH 药物靶标 THRB 与 IBD 抗 TNF 耐药三联轴 OSM/OSMR/TREM1 偶联（5 折 OOF AUC = 0.807），及 16 对 SantaLucia Tm 校准人鼠 RT-qPCR 引物库（Figure 16；Tables S15 & S15B）。'
  );
  const btn = document.getElementById('btnQpcr16Csv');
  if (btn) btn.textContent = L('16-Pair Human/Mouse qPCR CSV', '导出 16 对人鼠 qPCR 引物表');
  const mode = (document.getElementById('mod11ViewMode') || {}).value || 'qpcr_16';

  if (mode === 'qpcr_16') {
    const prms = M11.turnkey_all_16_qpcr_primers || [];
    const cap = `<caption style="caption-side:top;text-align:left;padding:6px 12px;font-size:12px;color:var(--subtle);">${L('Human Top-8 pairs are tightly matched to 60 °C (|ΔTm| ≤ 0.09 °C); mouse mm39 ortholog primers span 56.9–61.0 °C (ΔTm up to 1.98 °C on Cpt1a).', '人源 Top-8 引物严格校准于 60 °C（|ΔTm| ≤ 0.09 °C）；小鼠 mm39 同源引物退火范围 56.9–61.0 °C（Cpt1a ΔTm = 1.98 °C）。')}</caption>`;
    tbl.innerHTML = cap + `<thead><tr><th>${L('ID · Target', '编号 · 靶基因')}</th><th>${L('Species / Role', '物种 / 功能定位')}</th><th>${L("Forward Primer (5'→3')", "正向引物 (5'→3')")}</th><th>${L("Reverse Primer (5'→3')", "反向引物 (5'→3')")}</th><th class="num">${L('Tm (ΔTm) · Amplicon', 'Tm (ΔTm) · 产物长度')}</th><th>${L('Splice / gDNA QC Gate', '剪接 / gDNA 质控架构')}</th></tr></thead><tbody>` +
      prms.map(p => {
        const cpPair = registerCopyPayload(`${p.Primer_ID}_${p.Target_Symbol}_F\t${p.Forward_Primer_5to3}\n${p.Primer_ID}_${p.Target_Symbol}_R\t${p.Reverse_Primer_5to3}`);
        return `<tr>
          <td class="mono"><b>${escHtml(p.Primer_ID)}</b><br>${_m14GeneBtn(p.Target_Symbol)}</td>
          <td><span style="font-size:12.5px;font-weight:700;">${escHtml(p.Species_Assembly)}</span><br><span style="font-size:12px;color:var(--subtle);">${escHtml(p.Functional_Tier_and_Role)}</span></td>
          <td class="mono" style="color:${COL_NEG};font-weight:700;">${escHtml(p.Forward_Primer_5to3)}</td>
          <td class="mono" style="color:${COL_OK};font-weight:700;">${escHtml(p.Reverse_Primer_5to3)}</td>
          <td class="mono num">${fmtStat(p.Fwd_Tm_C, 2)} / ${fmtStat(p.Rev_Tm_C, 2)} °C (Δ${fmtStat(p.Delta_Tm_C, 2)} °C) · <b>${p.Amplicon_bp} bp</b></td>
          <td style="font-size:12.5px;">${escHtml(p.Splice_or_gDNA_Control_Architecture)} <button type="button" class="btn-outline" style="padding:2px 8px;min-height:26px;font-size:11px;margin-left:4px;" data-copy-key="${cpPair}" onclick="copyFromBtn(this)">${L('Copy', '复制')}</button></td>
        </tr>`;
      }).join('') + `</tbody>`;
  } else if (mode === 'drug_targets') {
    const D = M11.pillar3_clinical_drug_target_couplings || [];
    const O = M11.pillar3_antitnf_refractory_oof_endotype || {};
    const dRows = D.map(d => {
      const sameCohortDup = d.cohort_replication === 'Cross-Liver Biopsy Validation' &&
        Math.abs(Number(d.rho_replication) - Number(d.rho_sep_only_primary)) < 1e-9;
      const repHtml = sameCohortDup
        ? `<span style="color:${COL_AMB};">${L(`Within-cohort SEP-only: ρ = ${modFmtSigned(d.rho_sep_only_primary, 3)} (P = ${fmtPPlain(d.p_sep_only_primary)}); no independent liver replication`, `同队列纯微肽指数：ρ = ${modFmtSigned(d.rho_sep_only_primary, 3)}（P = ${fmtPPlain(d.p_sep_only_primary)}）；无独立肝脏外部复现`)}</span>`
        : `<span style="color:${Number(d.p_replication) < 0.05 ? COL_OK : COL_SUB};">${escHtml(d.cohort_replication)}: <i>ρ</i> = ${modFmtSigned(d.rho_replication, 3)} (<i>P</i> = ${fmtP(d.p_replication)})${Number(d.p_replication) >= 0.05 ? ` (${L('NS', '不显著')})` : ''}</span>`;
      return `<tr>
        <td><b>${escHtml(String(d.domain || '').replace(/_/g, ' '))}</b></td>
        <td class="mono"><b><i>${escHtml(d.target_gene)}</i></b></td>
        <td class="mono">${escHtml(d.cohort_primary)}</td>
        <td class="mono num" style="font-weight:800;color:${Number(d.p_primary) < 0.05 ? polColor(d.rho_primary) : COL_SUB};"><i>ρ</i> = ${modFmtSigned(d.rho_primary, 3)} (<i>P</i> = ${fmtP(d.p_primary)})</td>
        <td class="mono" style="font-size:12px;">${repHtml}</td>
        <td>${escHtml(d.mechanism)}</td>
      </tr>`;
    }).join('');
    const oRows = Object.keys(O).map(k => {
      const r = O[k];
      const ci = r.ci95 ? ` [${fmtStat(r.ci95[0], 3)}–${fmtStat(r.ci95[1], 3)}]` : '';
      return `<tr style="background:#f8fafc;">
        <td><b>${L('5-Fold OOF Anti-TNF-Refractory Endotype', '5 折 OOF 抗 TNF 原发耐药内型')}</b></td>
        <td class="mono"><b>${L('SEP-Only Panel', '纯微肽组合')}</b></td>
        <td class="mono">${escHtml(k.replace(/_/g, ' '))} (<i>n</i> = ${r.n})</td>
        <td class="mono num" style="font-weight:800;color:${COL_OK};">OOF AUC = ${fmtStat(r.oof_roc_auc, 3)}${ci}</td>
        <td class="mono num"><i>d</i> = ${modFmtSigned(r.cohens_d, 2)} (<i>P</i> = ${fmtP(r.p_val)})</td>
        <td>${L('Stratifies top-quartile OSM/OSMR/TREM1 primary anti-TNF biologic resistance prior to therapy', '在治疗前分层预测 OSM/OSMR/TREM1 高四分位抗 TNF 生物制剂原发耐药内型')}</td>
      </tr>`;
    }).join('');
    tbl.innerHTML = `<thead><tr><th>${L('Clinical Therapeutic Axis', '临床治疗靶轴')}</th><th>${L('Target / Panel', '靶基因 / 组合')}</th><th>${L('Primary Biopsy Cohort', '主活检队列')}</th><th class="num">${L('Primary ρ / OOF AUC', '主队列 ρ / OOF AUC')}</th><th>${L('Replication / Effect Size', '外部复现 / 效应量')}</th><th>${L('Pharmacological & Translational Mechanism', '药理与临床转化机制')}</th></tr></thead><tbody>` + dRows + oRows + `</tbody>`;
  } else if (mode === 'eat_splice') {
    const P2 = M11.pillar2_cardiac_singlecell_eat_and_splicing || {};
    const nb = P2.gold_niche_breakdown || {};
    const mb = P2.master_niche_breakdown || {};
    const masterDenom = P2.master_named_niche_n || 1109;
    const rows = Object.keys(nb).map(k => {
      const desc = k.includes('EAT')
        ? L('Shares fascia-free coronary microcirculation with LV myocardium (CASC2)', '与左室心肌共享无筋膜阻隔的冠状动脉微循环（CASC2）')
        : k.includes('Cardiomyo')
          ? L('Contractile myocardial sender niche (PPP1R14B-AS1; 11.6× pseudocount-adjusted / 9.34× unadjusted post-MI IZ/BZ)', '心肌收缩实质发送源（PPP1R14B-AS1；心梗边界区诱导 11.6× 伪计数校正 / 9.34× 原始比值）')
          : k.includes('Pericyte')
            ? L('Microvascular mural sender compartment (TRAF3IP2-AS1 34.5%, CCDC144NL-AS1, ZBTB11-AS1)', '微血管周细胞壁层发送生态位（TRAF3IP2-AS1 34.5%、CCDC144NL-AS1、ZBTB11-AS1）')
            : L('Resident vascular/stromal/neuro-immune cardiac micropeptide sender compartment', '心脏常驻血管/基质/神经免疫微肽发送微环境');
      return `<tr>
        <td><b>${escHtml(k.replace(/_/g, ' '))}</b></td>
        <td class="mono num" style="font-weight:800;color:${COL_NEG};">${fmtStat(nb[k].pct, 1)}% (${nb[k].n}/${P2.gold_named_niche_n} Gold)</td>
        <td class="mono num">${mb[k] ? `${fmtStat(mb[k].pct, 2)}% (${mb[k].n}/${masterDenom})` : '—'}</td>
        <td>${escHtml(desc)}</td>
      </tr>`;
    }).join('');
    const exRow = `<tr style="background:#f8fafc;">
      <td><b>${L('Multi-Exon Spliced sORF Architecture (≥2 Exons)', '多外显子剪接 sORF 结构（≥2 外显子）')}</b></td>
      <td class="mono num" style="font-weight:800;color:${COL_OK};">${fmtStat(P2.gold_multi_exon_ge2_pct, 1)}% (${P2.gold_multi_exon_ge2_n}/110 Gold)</td>
      <td class="mono num">${fmtStat(P2.s2_multi_exon_ge2_pct, 1)}% (${P2.s2_multi_exon_ge2_n}/1,554 ${L('4-Gate', '四门控')})</td>
      <td>${L('2-exon: 40, 3-exon: 13, 4-exon: 2; supports intron-spanning cDNA-specific RT-qPCR', '含 2 外显子 40 个、3 外显子 13 个、4 外显子 2 个，支持跨内含子 cDNA 特异 RT-qPCR 设计')}</td>
    </tr>`;
    tbl.innerHTML = `<thead><tr><th>${L('1.56M Cardiac Single-Cell Sender Niche / Splice Topology', '156 万心脏单细胞发送生态位 / 剪接拓扑')}</th><th class="num">${L('Gold Endocrine Share', 'Gold 级微肽占比')}</th><th class="num">${L(`Named-Niche Master Share (n = ${masterDenom}/1,258)`, `具名生态位主库占比（n = ${masterDenom}/1,258）`)}</th><th>${L('Anatomical & Molecular Significance', '解剖与分子意义')}</th></tr></thead><tbody>` + rows + exRow + `</tbody>`;
  } else {
    const P1 = M11.pillar1_wholeblood_firewall_and_normal_parenchyma || {};
    const rows = [
      [
        L('Same-Donor GTEx Whole-Blood Leukocyte Firewall (Track-A, n = 1,061)', '同供体 GTEx 全血白细胞防火墙（Track-A，n = 1,061）'),
        `${fmtStat(P1.trackA_blood_lt020_pct, 2)}% (${P1.trackA_blood_lt020_n}/${P1.trackA_sig_axes_n}) |blood r| < 0.20`,
        L(`Mean |blood r| = ${fmtStat(P1.trackA_mean_abs_blood_myeloid_r, 3)} vs. inter-organ ${fmtStat(P1.trackA_mean_abs_interorgan_partial_r, 3)} (${fmtStat(P1.trackA_interorgan_to_blood_ratio, 2)}×)`, `全血均值 |r| = ${fmtStat(P1.trackA_mean_abs_blood_myeloid_r, 3)} 对比跨器官 ${fmtStat(P1.trackA_mean_abs_interorgan_partial_r, 3)}（${fmtStat(P1.trackA_interorgan_to_blood_ratio, 2)}×）`),
        L('87.84% < 0.15; rules out passenger circulating leukocyte confounding', '87.84% 低于 0.15，排除循环白细胞过客信号混杂')
      ],
      [
        L('All-Track Significant Directional Axes Paired with Whole Blood (n = 10,018)', '全库显著定向轴配对全血检验（n = 10,018）'),
        `${fmtStat(P1.all_tracks_blood_lt020_pct, 2)}% (${P1.all_tracks_blood_lt020_n}/${P1.all_tracks_sig_axes_n}) |blood r| < 0.20`,
        `${L('Mean |blood r|', '全血均值 |r|')} = ${fmtStat(P1.all_tracks_mean_abs_blood_myeloid_r, 3)}`,
        L('Heart→GI targets mucosal leak (419) & barrier (108); GI/Liver→Heart targets NR4A3 (236) & FAO (66)', '心→胃肠肝聚焦黏膜渗漏（419）与屏障（108）；胃肠肝→心聚焦 NR4A3（236）与脂氧化（66）')
      ],
      [
        L('160 Non-Malignant Normal Human GI/Liver Parenchyma Tissues (TCGA Solid Tissue Normal)', '160 例非肿瘤正常人类胃肠肝实质组织（TCGA 正常实质样本）'),
        `FAM20C → SERPINE1 ρ = +0.798 (P = 1.48×10⁻³⁶)`,
        `TGFBR1 → COL1A1 ρ = +0.417 (P = 4.20×10⁻⁸) | STK11 ↔ PRKAA2 P = 1.97×10⁻⁶`,
        L('Consistent with physiological co-variation of kinase-effector relays in non-neoplastic parenchyma', '与非肿瘤正常固相实质组织中激酶-效应通路的生理性共变一致')
      ],
      [
        L('50 Matched Same-Patient Normal-to-Pathological Human Liver Pairs (n = 421)', '50 对同患者正常-病变配对人类肝脏样本（n = 421）'),
        `Paired Δ = ${modFmtSigned(P1.matched_same_patient_mean_delta_abi_sd, 2)} SD (t = ${modFmtSigned(P1.matched_same_patient_paired_t, 2)}, P = ${fmtPPlain(P1.matched_same_patient_paired_p)})`,
        L(`Elevated in ${fmtStat(P1.matched_same_patient_elevated_pct, 1)}% pairs | Full Cohort AUC = ${fmtStat(P1.unpaired_normal_vs_pathological_abi_auc, 3)}`, `${fmtStat(P1.matched_same_patient_elevated_pct, 1)}% 配对升高 | 全队列 AUC = ${fmtStat(P1.unpaired_normal_vs_pathological_abi_auc, 3)}`),
        L('Captures within-donor loss of CASC2/DLEU1/CPT1A/THRB against FASN lipogenic elevation', '在同患者配对层面捕获 CASC2/DLEU1/CPT1A/THRB 下调与 FASN 脂生成上升')
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Physiological Deconfounding / Homeostatic Benchmark', '生理去混杂与稳态基准')}</th><th class="num">${L('Primary Empirical Metric', '核心实证指标')}</th><th class="num">${L('Comparative / Paired Test', '对照 / 配对检验')}</th><th>${L('Biological Interpretation', '生物学解读')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td class="mono num" style="font-weight:800;color:${COL_NEG};">${escHtml(r[1])}</td><td class="mono num">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  }
}

/* ==================== #convergence: Module 12 (Post-MI Spatial, RPPA Triad, Mito/IBD, 96-Well) ==================== */
function downloadOrderReady96Well32Csv() {
  const M12 = window.MOD12_SPATIAL_HIPPO_96WELL;
  if (!M12 || !M12.turnkey_all_32_order_ready_items || !M12.turnkey_all_32_order_ready_items.length) return;
  const cols = Object.keys(M12.turnkey_all_32_order_ready_items[0]);
  const lines = [cols.join(',')];
  M12.turnkey_all_32_order_ready_items.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] == null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  _saveBlob('EvoCardioGI_Table_S16B_32Item_OrderReady_Reconstitution_and_96Well_Plate_Blueprint.csv', lines.join('\n'));
}

function renderMod12SpatialHippo96WellBlock() {
  translateStaticControls();
  const M12 = window.MOD12_SPATIAL_HIPPO_96WELL;
  const tbl = document.getElementById('mod12DynamicTable');
  if (!M12 || !tbl) return;
  const tEl = document.getElementById('mod12CardTitle'), dEl = document.getElementById('mod12CardDesc');
  if (tEl) tEl.textContent = L(
    '14,976-Spot Post-MI Spatial Bipolarity, 7,303-Sample RPPA Hippo-YAP / NF-κB / FOXO3a / Caveolin-1 Triad, Dual-Organ PGC-1α / PINK1 / Ketone BDH1 & 32-Item 96-Well Blueprint Studio',
    '14,976 点心梗空间双极化、7,303 例 RPPA Hippo-YAP / NF-κB / FOXO3a / Caveolin-1 蛋白轴、心肝双器官 PGC-1α / PINK1 / 酮体 BDH1 与 32 项试剂订购及三板 96 孔排布工作台'
  );
  if (dEl) dEl.textContent = L(
    '61.2% Post-MI 10x Visium spatial polarization (IZ/BZ stress pole vs. healthy-LV/EAT pole) & LINC01405 CRISPRi translational control (P = 7.6 × 10⁻¹⁶), RPPA NF-κB p65_pS536 suppression, Hippo-YAP / FOXO3A_pS318/321 antagonism & Caveolin-1 coupling (P = 1.3 × 10⁻⁷⁵), dual-organ PGC-1α/PINK1/BDH1 & prospective UC IV-steroid rescue (OOF AUC = 0.838) / CD deep ulcer (0.696), and 32-item vendor reconstitution (Ac-DLEU1-NH₂ = 275.0 μL) & 3-plate 96-well map (Figure 17; Tables S16 & S16B).',
    '集成 14,976 点心梗空间双极重塑（61.2% Gold 级微肽空间极化）与心肌细胞 LINC01405 CRISPRi 翻译调控（P = 7.6 × 10⁻¹⁶）、7,303 例 RPPA NF-κB p65_pS536 抑制与 Hippo-YAP / FOXO3a 出核磷酸化拮抗及 Caveolin-1 内吞微区（P = 1.3 × 10⁻⁷⁵）、心肝双器官 PGC-1α/PINK1/酮体酶 BDH1 崩解与前瞻性 UC 静脉激素抢救（OOF AUC = 0.838）/ CD 深溃疡（0.696），及 32 项试剂精确摩尔复溶（Ac-DLEU1-NH₂ = 275.0 μL）与三块 96 孔板排布蓝图（Figure 17；Tables S16 & S16B）。'
  );
  const btn = document.getElementById('btnBlueprint32Csv');
  if (btn) btn.textContent = L('32-Item Vendor & 96-Well CSV', '导出 32 项订购与 96 孔排板表');
  const mode = (document.getElementById('mod12ViewMode') || {}).value || 'blueprint_32';

  if (mode === 'blueprint_32') {
    const items = M12.turnkey_all_32_order_ready_items || [];
    tbl.innerHTML = `<thead><tr><th>${L('Item ID · Target', '编号 · 靶点')}</th><th>${L('Category / MW', '类别 / 分子量')}</th><th>${L('Order-Ready Sequence or Construct Spec', '可直接订购序列 / 构建体规格')}</th><th>${L('Exact 1.00 mM Stock Reconstitution Recipe', '精确 1.00 mM 母液复溶方案')}</th><th>${L('96-Well Plate Coordinates & SOP QC Gate', '96 孔板坐标与 SOP 质控阈值')}</th></tr></thead><tbody>` +
      items.map(x => {
        // ESCAPE ALL HTML — fixes unescaped <LLOQ (>98% loss) and <1% / <5 ppm!
        const critEsc = escHtml(x.Linked_SOP_and_Pass_Criterion);
        return `<tr>
          <td class="mono"><b>${escHtml(x.Item_ID)}</b><br>${_m14GeneBtn(x.Target_Symbol)}</td>
          <td><span style="font-size:12.5px;font-weight:700;">${escHtml(String(x.Reagent_Category || '').replace(/^\d+_/, '').replace(/_/g, ' '))}</span><br><span class="mono" style="font-size:12px;color:var(--subtle);">${escHtml(x.Molecular_Weight_or_Size)}</span></td>
          <td class="mono" style="font-size:12px;">${escHtml(x.Exact_Sequence_or_Construct_Spec)}</td>
          <td style="color:${COL_NEG};font-weight:600;font-size:12.5px;">${escHtml(x.Master_Stock_Reconstitution_Recipe)}</td>
          <td style="font-size:12.5px;"><b>${escHtml(x.Plate_and_96Well_Coordinates)}</b><br><span style="color:${COL_OK};">${critEsc}</span></td>
        </tr>`;
      }).join('') + `</tbody>`;
  } else if (mode === 'mito_prosp') {
    const M = M12.pillar3_dual_organ_mito_ketone_mitokines || [];
    const P = M12.pillar3_prospective_ibd_outcomes || {};
    const mRows = M.map(m => `<tr>
      <td><b>${escHtml(String(m.cohort || '').replace(/_/g, ' '))}</b></td>
      <td class="mono"><b><i>${escHtml(m.target_gene)}</i></b></td>
      <td class="mono">${escHtml(m.primary_index)}</td>
      <td class="mono num" style="font-weight:800;color:${polColor(m.rho_primary)};"><i>ρ</i> = ${modFmtSigned(m.rho_primary, 3)} (<i>P</i> = ${fmtP(m.p_primary)})</td>
      <td>${escHtml(m.mechanism)}</td>
    </tr>`).join('');
    const pRows = Object.keys(P).map(k => {
      const r = P[k];
      const ci = r.ci95 ? ` [${fmtStat(r.ci95[0], 3)}–${fmtStat(r.ci95[1], 3)}]` : '';
      return `<tr style="background:#f8fafc;">
        <td><b>${escHtml(k.replace(/_/g, ' '))}</b></td>
        <td class="mono"><b>${L('15-Gold-SEP OOF', '15-Gold 微肽 OOF')}</b></td>
        <td class="mono num"><i>n</i> = ${r.n}</td>
        <td class="mono num" style="font-weight:800;color:${COL_OK};">OOF AUC = ${fmtStat(r.oof_roc_auc, 3)}${ci} (<i>d</i> = ${modFmtSigned(r.cohens_d, 2)}, <i>P</i> = ${fmtP(r.p_val)})</td>
        <td>${L('Prospective pediatric IBD clinical & endoscopic severity stratification', '前瞻性儿童 IBD 临床治疗升级与内镜严重度分层')}</td>
      </tr>`;
    }).join('');
    tbl.innerHTML = `<thead><tr><th>${L('Clinical Biopsy Cohort / Trial', '临床活检队列 / 试验')}</th><th>${L('Target / Classifier', '靶基因 / 分类器')}</th><th class="num">${L('Index / Sample Size', '指数 / 样本量')}</th><th class="num">${L('Spearman ρ / 5-Fold OOF AUC', 'Spearman ρ / 5 折 OOF AUC')}</th><th>${L('Bioenergetic or Prospective Clinical Mechanism', '线粒体代谢或前瞻临床机制')}</th></tr></thead><tbody>` + mRows + pRows + `</tbody>`;
  } else if (mode === 'rppa_triad') {
    const R = M12.pillar2_rppa_nfkb_hippo_foxo3a_caveolin1 || [];
    tbl.innerHTML = `<thead><tr><th>${L('Predictor SEP / Kinase', '微肽宿主 / 激酶')}</th><th>${L('Human RPPA Target', '人类 RPPA 靶蛋白')}</th><th class="num">${L('GI/Liver (n = 1,270)', '胃肠肝（n = 1,270）')}</th><th class="num">${L('Pan-Human (n = 7,303)', '泛人类（n = 7,303）')}</th><th>${L('Post-Translational Mechanism', '翻译后调控机制')}</th></tr></thead><tbody>` +
      R.map(r => `<tr>
        <td class="mono">${_m14GeneBtn(r.predictor)}</td>
        <td class="mono"><b>${escHtml(r.rppa_target)}</b></td>
        <td class="mono num" style="font-weight:800;color:${polColor(r.rho_gi_liver)};"><i>ρ</i> = ${modFmtSigned(r.rho_gi_liver, 3)} (<i>P</i> = ${fmtP(r.p_gi_liver)})</td>
        <td class="mono num" style="color:${polColor(r.rho_pan_human)};"><i>ρ</i> = ${modFmtSigned(r.rho_pan_human, 3)} (<i>P</i> = ${fmtP(r.p_pan_human)})</td>
        <td>${escHtml(r.mechanism)}</td>
      </tr>`).join('') + `</tbody>`;
  } else {
    const S = M12.pillar1_spatial_izbz_crispri_and_tevar || {};
    const rows = [
      [
        L('14,976-Spot Post-MI 10x Visium Spatial Detection', '14,976 点心梗后 10x Visium 空间检测'),
        `${L('Master', '主库')} ${fmtStat(S.master_spatially_detected_pct, 2)}% (${S.master_spatially_detected_n}/1,258) | Gold ${fmtStat(S.gold_spatially_detected_pct, 2)}% (${S.gold_spatially_detected_n}/110)`,
        `${fmtStat(S.gold_bipolar_remodeled_total_pct, 2)}% (52/85) ${L('Spatially Polarized (≥1.5×)', '空间双极化 (≥1.5×)')}`,
        L('32.94% (28/85) IZ/BZ stress pole (PPP1R14B-AS1, CIRBP-AS1) vs. 28.24% (24/85) healthy-LV/EAT pole (PDZRN3-AS1, LINC00630)', '32.94%（28/85）梗死边界区应激极（PPP1R14B-AS1、CIRBP-AS1）对比 28.24%（24/85）正常左室/EAT 稳态极（PDZRN3-AS1、LINC00630）')
      ],
      [
        L('Human Cardiomyocyte CRISPRi Knockdown (LINC01405, 39,296 Genes)', '人类心肌细胞 CRISPRi 敲低（LINC01405，39,296 基因）'),
        L(`Target log₂FC = ${modFmtSigned(S.crispri_linc01405_knockdown_lfc, 2)} (zero-count MLE saturation; Padj = 3.79×10⁻⁴)`, `靶基因 log₂FC = ${modFmtSigned(S.crispri_linc01405_knockdown_lfc, 2)}（零计数饱和值；Padj = 3.79×10⁻⁴）`),
        `GO Cytoplasmic Translation P = 7.58×10⁻¹⁶`,
        L('Reprograms peptide biosynthetic process (P = 5.09×10⁻¹¹) & ribosome components (P = 6.27×10⁻¹⁰); upstream sORF locus external to 1,258-host atlas', '重编程肽段生物合成（P = 5.09×10⁻¹¹）与核糖体组分（P = 6.27×10⁻¹⁰）；属上游 28,540 sORF 集合（未纳入 1,258 宿主主库）')
      ],
      [
        L('Cross-Mammalian Pairwise Myocardial Ribo-seq TEvar Atlas', '跨哺乳动物成对心肌 Ribo-seq 翻译效率分歧（TEvar）图谱'),
        L('Human vs. Chimp = 1,016 | Human vs. Macaque = 969', '人 vs 黑猩猩 = 1,016 | 人 vs 猕猴 = 969'),
        L('Human vs. Gorilla CM = 778 | Human vs. Mouse LV = 417', '人 vs 大猩猩心肌 = 778 | 人 vs 小鼠左室 = 417'),
        L('Quantifies hominoid/primate translational efficiency rewiring grafted onto conserved mammalian cardiac core', '量化灵长类翻译效率重塑如何嫁接于保守哺乳动物心肌核心程序之上')
      ]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Spatial / Perturbation / Evolutionary Benchmark', '空间 / 扰动 / 演化基准')}</th><th class="num">${L('Primary Quantitative Metric', '核心定量指标')}</th><th class="num">${L('Secondary Test / Enrichment', '二级检验 / 富集结果')}</th><th>${L('Mechanistic Significance', '机制意义')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${escHtml(r[0])}</b></td><td class="mono num" style="font-weight:800;color:${COL_NEG};">${escHtml(r[1])}</td><td class="mono num">${escHtml(r[2])}</td><td>${escHtml(r[3])}</td></tr>`).join('') + `</tbody>`;
  }
}

/* ==================== 20 Publication-Grade Figures & Audited Captions (figs[0..19]) ==================== */
const figs = [
  {
    fn: 'Graphical_Abstract_EvoCardioGI_PepAtlas_450DPI.png',
    en_t: 'Graphical Abstract · Four-Module Overview of the Human Heart–Gut–Liver Secreted Micropeptide Atlas (Core v1.2 Architecture)',
    en_d: 'Synthesizes 28,540→1,554→111 directional Gold assignments (110 unique Gold hosts: 49 Dir-A + 62 Dir-B, 1 bidirectional overlap ENSG00000247934) via 4-gate secretome triage (1), 919-donor 14-organ bidirectional circuitry (2), primate messengers converging onto conserved kinase switches & triple-matched RPPA PFI survival (HR = 1.62, n = 1,220 RPPA; full RNA survival cohort n = 1,737; 3), and core web server & XGBoost transfer (4; extended in v2.2–v2.3 with Modules 14–15, Figs. 18–19).',
    zh_t: 'Graphical Abstract · 人类「心脏–胃肠肝」分泌微肽与激酶开关图谱四模块总览（核心 v1.2 架构）',
    zh_d: '四模块浓缩呈现 28,540→1,554→111 项定向 Gold 分配（110 个唯一 Gold 宿主：49 心源 + 62 胃肠肝源，1 个双向重叠 ENSG00000247934）四重外泌筛选（1）、919 位同供体 14 器官双向网络（2）、灵长类微肽汇聚保守激酶开关及三组学配对 RPPA PFI 生存验证（HR = 1.62，n = 1,220 RPPA；全 RNA 队列 n = 1,737；3）与交互服务器及跨器官 XGBoost 迁移（4；v2.2–v2.3 已扩展至模块 14–15，见 Figs. 18–19）。'
  },
  {
    fn: 'Fig1_PanHuman_Primate_sORF_Secretome_Funnel.png',
    en_t: 'Figure 1 · Pan-Human & Primate sORF Four-Gate Biophysical Secretome Funnel & Evolutionary Tiers',
    en_d: 'Six-stage funnel transitioning from sORFs (28,540→12,436→1,554→362 Track-A sORFs) to unique Track-A host genes (265 unique hosts→190 GTEx-coupled→110 unique Gold; a), Track-A vs. 97.6%-conserved Track-B (969/993) evolutionary control (b), 8-aa N-terminal Kyte–Doolittle hydropathy (KD8; c), and overlapping Ribo-seq/MS evidence across n = 1,554 soluble SEPs including 16 MS peptidein ORFs (13 unique hosts; d).',
    zh_t: 'Figure 1 · 人类与灵长类非经典微肽四重生物物理外泌漏斗与演化分层',
    zh_d: '由 sORF 计数（28,540→12,436→1,554→362 个 Track-A sORF）过渡至唯一宿主计数（265 个独立宿主→190 个 GTEx 偶联→110 个唯一 Gold；a）、Track-A 对比 97.6% 保守 Track-B（969/993）演化内参（b）、8 残基 N 端 Kyte–Doolittle 疏水核分布（KD8；c）及 n = 1,554 可溶微肽的原代 Ribo-seq 与质谱 peptidein 支持（16 个质谱 ORF / 13 个唯一宿主；d）。'
  },
  {
    fn: 'Fig2_GTEx14Organ_Bidirectional_PartialCorr_Atlas.png',
    en_t: 'Figure 2 · Same-Donor 14-Organ 4-Covariate-Residualized Bidirectional Partial Correlation Atlas (n = 919)',
    en_d: '4 cardiovascular × 9 digestive/hepatic organ density matrix (Whole Blood excluded as circulating reference; 1,061 significant Track-A associations = 644 Dir-A + 417 Dir-B at BH-FDR < 0.05; a), Direction A volcano (b), Direction B volcano (c), and paired ileal HOTAIRM1 → LV NR4A3 regression (n = 102 paired donors, Spearman r = +0.419, BH-FDR = 2.86 × 10⁻³; d).',
    zh_t: 'Figure 2 · GTEx v8 14 器官同供体（n = 919）四协变量残差化双向偏相关图谱',
    zh_d: '4 心血管 × 9 胃肠肝胰器官显著互作矩阵（第 14 类组织全血作为循环参照不入矩阵；BH-FDR < 0.05 共 1,061 条 Track-A 关联 = 644 条方向 A + 417 条方向 B；a）、心→胃肠肝火山图（b）、胃肠肝→心火山图（c）及回肠 HOTAIRM1 → 左室 NR4A3 同供体回归（n = 102，Spearman r = +0.419，BH-FDR = 2.86 × 10⁻³；d）。'
  },
  {
    fn: 'Fig3_54Tissue_Specificity_and_Coupled_Feedback_Loops.png',
    en_t: 'Figure 3 · 54-Tissue Yanai τ Endocrine Specificity Quadrants & 10,259 Coupled Feedback Loops',
    en_d: 'Organ dominance vs. 54-tissue Yanai τ ≥ 0.35 isolating 49 Gold Cardio-SEPs and 62 Gold Entero/Hepato-SEPs (110 unique hosts; 1 bidirectional overlap; a), top coupled loops ordered by partial Spearman P across Heart AA × Colon Sigmoid (AA–Col) and Liver (AA–Liver) (full IDs: ENSG00000233461, CCDC144NL-AS1, ENSG00000260978; note ENSG00000260978 ⇄ CASC19 is an inverse loop r = −0.434, FDR = 4.49 × 10⁻⁸ clipped by the positive axis; b), and 14-organ row-z-scored log₂(TPM + 1) expression heatmap of 16 lead Gold SEPs (8 Cardio, 8 Entero/Hepato; c).',
    zh_t: 'Figure 3 · 54 组织内分泌特异度象限、10,259 条双向互馈环路与 14 器官表达热图',
    zh_d: '器官优势比与 Yanai τ ≥ 0.35 分离 49 个心源与 62 个胃肠肝源 Gold 级微肽（110 个唯一宿主，1 个双向重叠；a）、按偏相关 P 值排序的核心互馈环路（完整编号 ENSG00000233461、CCDC144NL-AS1、ENSG00000260978；注 ENSG00000260978 ⇄ CASC19 为负向互馈 r = −0.434，FDR = 4.49 × 10⁻⁸，原图正向横轴将其裁切；b）及 16 个核心 Gold 微肽（8 心源、8 胃肠肝源）的 14 器官行 z 标准化 log₂(TPM + 1) 热图（c）。'
  },
  {
    fn: 'Fig4_MultiCohort_Clinical_and_RiboSeq_Validation.png',
    en_t: 'Figure 4 · Eight-Cohort Clinical HF, MASLD/NASH & IBD Remodeling + Primary Organ Ribo-seq Validation',
    en_d: 'Differential expression across 4 HF cohorts (a) and 4 MASLD/NASH/IBD cohorts (b), primary LV/fibroblast/liver Ribo-seq log₂(CPM + 1) (c), and 0–100 Composite Priority Scores (orange = Dir-A Cardio-SEPs; green = Dir-B Entero/Hepato-SEPs; T1 mammalian-conserved, T2 primate-emerged, *MS peptidein; d).',
    zh_t: 'Figure 4 · 8 大人类临床心衰/MASLD/IBD 队列重塑与原代组织翻译组验证',
    zh_d: '4 个心衰队列（a）与 4 个 MASLD/NASH/IBD 队列（b）差异重塑、原代左室/成纤维/肝脏 Ribo-seq log₂(CPM + 1) 丰度（c）及 0–100 双向综合优先级评分（橙色 = 方向 A 心源微肽，绿色 = 方向 B 胃肠肝源微肽；T1 哺乳类保守、T2 灵长类新生、*MS 质谱确证；d）。'
  },
  {
    fn: 'Fig5_SingleCell_156M_and_Spatial_Visium_Niche_Atlas.png',
    en_t: 'Figure 5 · Cellular Origins Across 1.56M Human Cardiac Single Cells & 14,976 Post-MI 10x Visium Spots',
    en_d: '8-lineage cardiac single-cell dot plot (a), 6-lineage cardiac z-enrichment heatmap (Cardiomyocyte, Fibroblast, Endothelial, Myeloid, Pericyte, Adipocyte; note: Panel b row order in the static raster is inverted top-to-bottom relative to aligned Panels a/c pending image regeneration; b), and post-MI border/ischemic vs. control Visium spatial remodeling (c).',
    zh_t: 'Figure 5 · 155.9 万人类心脏单细胞谱系溯源与 14,976 位点心梗 10x Visium 空间微环境',
    zh_d: '八大心脏细胞谱系富集点图（a）、六大心脏细胞谱系 z 富集热图（心肌、成纤维、内皮、髓系、周细胞、脂肪细胞；注：静态图中 Panel b 行序相对 Panel a/c 上下倒置，精确数据见数据库表；b）及心梗缺血边界区对比健康左室空间表达重塑（c）。'
  },
  {
    fn: 'Fig6_Lead_Micropeptide_Hydropathy_and_WetLab_Blueprints.png',
    en_t: 'Figure 6 · Signal-Peptide Cleavage Hydropathy Maps of MS Peptideins & Wet-Lab Construct Blueprint',
    en_d: '5-residue Kyte–Doolittle cleavage profiles (dashed SP h-core reference ~1.5) of ZBTB11-AS1 (88→74 aa; a) and PPP1R14B-AS1 (49→22 aa, TWS↓AG; b), 1.3–10.9 kDa Gold mature MW solubility window (c), and 4-construct uncoupling stack (Kozak-WT, Kozak-ΔATG, Kozak-ΔSP, HPLC synthetic; see Fig. 11 and Validation Studio for the expanded dual-tier "5+1" matrix; d).',
    zh_t: 'Figure 6 · 质谱确证微肽信号肽切割疏水曲线与四构建体解耦蓝图',
    zh_d: 'ZBTB11-AS1（88→74 aa；a）与 PPP1R14B-AS1（49→22 aa，TWS↓AG；b）的 5 残基 Kyte–Doolittle 疏水切割曲线（虚线示 ~1.5 疏水核参考阈值）、1.3–10.9 kDa Gold 成熟肽理化溶解度窗口（c）及四构建体单层级解耦示意（Kozak-WT/ΔATG/ΔSP 与合成肽；扩展双层级「5+1」真值矩阵见 Fig. 11 与实验验证台；d）。'
  },
  {
    fn: 'Fig7_MultiCohort_Clinical_Diagnostics_and_Multimorbidity.png',
    en_t: 'Figure 7 · Stratified 5-Fold CV Clinical Diagnostic ROC (n = 1,184 / 1,262) & MASLD Kleiner F0–F4 Trajectories',
    en_d: 'Stratified 5-fold CV 8-micropeptide diagnostic ROC curves across 5 cohorts (n = 1,184, AUC up to 0.983 and 0.999; a), stage-dependent MASLD Kleiner F0–F4 fibrosis trajectories (n = 216; b), single-micropeptide ROC-AUC (95% CI) forest plot across 6 cohorts (adding GSE130970 NASH n = 78 → n = 1,262; orange = HF cohorts, green = GI/liver cohorts; c), and cross-organ HF vs. MASLD/IBD remodeling scatter plot (max |log₂FC|; d).',
    zh_t: 'Figure 7 · 多队列 5 折交叉验证临床诊断 ROC（n = 1,184 / 1,262）与 MASLD F0–F4 分期轨迹',
    zh_d: '5 大人类临床队列 5 折交叉验证 8 微肽组合 ROC 曲线（n = 1,184，峰值 AUC = 0.983 与 0.999；a）、216 例人类肝穿刺 MASLD Kleiner F0–F4 分期演进轨迹（b）、6 大队列单微肽 ROC-AUC（95% CI）森林图（含 GSE130970 NASH n = 78，合计 n = 1,262；橙色 = 心衰队列，绿色 = 胃肠肝队列；c）及心衰与 MASLD/IBD 跨器官重塑散点图（max |log₂FC|；d）。'
  },
  {
    fn: 'Fig8_AlphaFold_Kinome_372SerThr_Signaling_and_Motif_Atlas.png',
    en_t: 'Figure 8 · AlphaFold Kinome SLiMs, Extracellular FAM20C Switches & 15,991 Sobel Mediation Triads',
    en_d: 'FAM20C S-x-E/D (16.4%), MAPK D-motif (18.2%) & CDK RxL (21.8%) maps (a), 15,991 kinase family triads across 377 GTEx-expressed kinases (398 curated → 377 expressed → 372 catalytic Ser/Thr; b, c), and featured esophageal mucosa VPS9D1-AS1 → cardiac LV FAM20C → NR4A3 senescence score mediation triad (n = 292 paired donors, Sobel Z = +5.50, 75.2% mediated, BH-FDR = 4.91 × 10⁻⁵; d).',
    zh_t: 'Figure 8 · AlphaFold Kinome 激酶识别基序、FAM20C 胞外磷酸化开关与 15,991 条中介三元组',
    zh_d: 'FAM20C S-x-E/D（16.4%）、MAPK D-基序（18.2%）与 CDK RxL（21.8%）分布（a）、覆盖 377 个表达激酶（398 注释→377 表达→372 催化 Ser/Thr）的 15,991 条激酶家族中介分布与核心榜单（b, c）及代表性食管黏膜 VPS9D1-AS1 → 左室 FAM20C → 心脏 NR4A3 衰老评分中介三元组（n = 292 同供体，Sobel Z = +5.50，中介占比 75.2%，BH-FDR = 4.91 × 10⁻⁵；d）。'
  },
  {
    fn: 'Fig9_Evolutionary_Asymmetry_Functional_Convergence_and_CrossStress_ML.png',
    en_t: 'Figure 9 · Phylostratigraphic Asymmetry (Track-A OR = 270.2; Gold OR = 352.7), 643.4× Convergence & Cross-Stress XGBoost',
    en_d: 'Primate Track-A hosts (74.3%, 197/265; OR = 270.2, P = 2.4 × 10⁻⁹⁹) and Gold SEPs (79.1%, 87/110; OR = 352.7, P = 7.1 × 10⁻⁶⁹) vs. 98.9% conserved kinases (373/377) & 97.6% conserved Track-B control (969/993; a), 10,000-permutation Lin BMA convergence (b, P = 0.035), top 8 of 15 organ pairs from the 643.4× UpSet Jaccard analysis (c), and illustrative cross-organ XGBoost transfers plus 6-cohort 5-fold CV (peak AUC = 0.952; full 36 pairs in Module 6 table; d).',
    zh_t: 'Figure 9 · 演化地层不对称（Track-A OR = 270.2；Gold OR = 352.7）、643.4 倍功能语义趋同与跨器官 XGBoost 迁移',
    zh_d: '灵长类新生 Track-A 宿主（74.3%，197/265；OR = 270.2，P = 2.4 × 10⁻⁹⁹）与 Gold 级微肽（79.1%，87/110；OR = 352.7，P = 7.1 × 10⁻⁶⁹）对比 98.9% 保守激酶（373/377）与 97.6% 保守 Track-B 内参（969/993；a）、万次置换 Lin BMA 语义趋同检验（b，P = 0.035）、643.4 倍跨器官趋同前 8 组器官对（全 15 组见数据表；c）及代表性跨器官 XGBoost 迁移与 6 队列 5 折交叉验证（峰值 AUC = 0.952；全 36 对见模块 6 交互表；d）。'
  },
  {
    fn: 'Fig10_TCGA_RPPA_PhosphoSignaling_and_Clinical_Survival_Validation.png',
    en_t: 'Figure 10 · Human TCGA RPPA Site-Specific Phosphoproteome Coupling (n = 1,263) & Cox Survival (n = 365–1,737)',
    en_d: '12 × 12 curated subset of 692 significant phospho-couplings across 51 validated RPPA antibodies (n = 1,263; a), Pan-GI/Liver SEP–FAM20C–AMPK phospho-axis PFI KM curve (n = 1,220, P = 4.6 × 10⁻¹⁸; b), TCGA-LIHC SNHG1–CDK1–4EBP1 phospho-axis OS KM curve (n = 365, P = 8.4 × 10⁻⁴; c), and multivariable adjusted Cox forest plot across endpoints (n = 365–1,737, PFI HR = 1.62; d).',
    zh_t: 'Figure 10 · 人类 TCGA RPPA 位点特异磷酸化蛋白组耦合（n = 1,263）与多因素生存验证（n = 365–1,737）',
    zh_d: '51 种验证 RPPA 磷酸化抗体 692 项显著耦合中的 12 × 12 核心点阵（n = 1,263；a）、泛胃肠肝 SEP–FAM20C–AMPK 磷酸化轴 PFI 生存曲线（n = 1,220，P = 4.6 × 10⁻¹⁸；b）、TCGA-LIHC SNHG1–CDK1–4EBP1 磷酸化轴 OS 曲线（n = 365，P = 8.4 × 10⁻⁴；c）及多因素校正 Cox 森林图（n = 365–1,737，PFI HR = 1.62；d）。'
  },
  {
    fn: 'Fig11_Database_Architecture_and_DualTier_Uncoupling_450DPI.png',
    en_t: 'Figure 11 · Foundational Database Architecture, Zero-Backend SPA & Dual-Tier "5+1" Transmembrane/PRM Pipeline',
    en_d: 'Foundational v1.x conceptual SQLite/JSON schema (a), bilingual zero-upload SPA & RAM scanner (b), and dual-tier "5+1" truth matrix + BS³/MST & 4 °C/37 °C endocytic + 30-kDa plasma ¹³C/¹⁵N PRM-MS pipeline (c). Note: The current v2.3.0 release ships normalized pepatlas.sqlite (17 tables, 2 views), 10 routes, and Modules 14–15 (Figs. 18–19).',
    zh_t: 'Figure 11 · 数据库基础架构、零后端双语 SPA 与双层级「5+1」跨膜/血浆 PRM-MS 流水线',
    zh_d: '基础 v1.x 概念关系表与 JSON 引擎架构（a）、零上传双语 SPA 与浏览器 RAM 扫描器（b）及双层级「5+1」真值矩阵 + BS³/MST 与 4 °C/37 °C 内吞 + 30-kDa 血浆 ¹³C/¹⁵N PRM-MS 闭环（c）。注：当前 v2.3.0 正式版已升级为 17 表 2 视图规范化 pepatlas.sqlite、10 个交互路由及模块 14–15（见 Figs. 18–19）。'
  },
  {
    fn: 'Fig12_CellDeconfounded_Causal_Specificity_and_Antagonistic_Balance_450DPI.png',
    pdf: true,
    en_t: 'Figure 12 · 6-Covariate Microenvironment Purity Firewall (n = 2,525), Dual-Axis ABI DeLong Gain, SABV/Etiology & Kinase Ablation',
    en_d: '91.7% (11/12) RPPA phospho-couplings & myocardial/hepatic CPT1A-PPARA FAO links survive 6-covariate cell-purity adjustment (n = 2,525 pooled across 1,263 RPPA + 1,262 clinical biopsies; a); ABI improves MAGNet HF 5-fold CV AUC over NPPA+NPPB (0.832→0.871, DeLong P = 0.0039, cNRI = +0.753) alongside PRM-MS sample-size power curves (b); ICM/DCM/HCM (NS), Male/Female SABV, PROTECT UC Total Mayo (n = 206), deep ulcer & NASH ballooning (continuous Spearman P = 0.071; binary G1–2 vs. G0 P = 0.176; c); leave-kinase-out & TOP-IDP SLiM disorder (+58.5%; d).',
    zh_t: 'Figure 12 · 六协变量微环境纯度防火墙（n = 2,525）、双轴拮抗指数 ABI 增量诊断、病因/性别分层与激酶消融',
    zh_d: '91.7%（11/12）RPPA 磷酸化耦合及心肌/肝脏 CPT1A-PPARA 脂氧化关联在六协变量纯度校正后稳健（汇总 n = 2,525 = 1,263 RPPA + 1,262 临床活检；a）；ABI 显著提升 MAGNet 心衰较 NPPA+NPPB 的 5 折交叉验证 AUC（0.832→0.871，DeLong P = 0.0039，cNRI = +0.753）并附 PRM-MS 统计效能曲线（b）；ICM/DCM/HCM（NS）、雌雄 SABV、PROTECT UC Total Mayo（n = 206）、深溃疡与 NASH 气球样变（连续 Spearman P = 0.071；二分类 G1–2 对比 G0 P = 0.176；c）；逐族激酶消融与 SLiM 无序环区富集（+58.5%；d）。'
  },
  {
    fn: 'Fig13_Primate_Translational_Ontogeny_RPPA_Epistasis_and_PRM_Biophysics_450DPI.png',
    pdf: true,
    en_t: 'Figure 13 · Primate Cardiomyocyte Ribo-seq Ontogeny, Pan-Human 7,303-Sample RPPA Specificity & 2×2 Epistasis, NAS/UC Dissection & Orbitrap ¹³C/¹⁵N-AQUA PRM-MS',
    en_d: 'Day-30 human iPSC-CM reaches 92.27% (167/181) RPF translation matching Adult LV (93.37%) while DCM SEPs show pure translational uncoupling (78.57%, ρ = −0.119, P = 0.382; a); GI/Liver (n = 1,270) vs. 24 non-GI (n = 6,033; total n = 7,303) RPPA selectivity (19.1×–32.5× floored at |ρ_nonGI| ≥ 0.01; CASC2→AMPK_pT172 = 19.1× floored / 87.0× raw) & LKB1/ACVR1B/STK4 2×2 epistasis (b); GSE130970 (n = 78) NAS subgrades, PROTECT UC escalation & premature HF aging (c); 84.55% natural DPP4 resistance & Orbitrap PRM-MS transitions (canonical Table S12B / Skyline values for TRAF3IP2-AS1 RPPFHIQQR 589.83→594.83 & HOTAIRM1 z=+2 1233.61→1238.62 / z=+3 822.74→826.08 supersede the static Panel d snapshot; d).',
    zh_t: 'Figure 13 · 灵长类心肌 Ribo-seq 发育成熟谱、泛人类 7,303 例 RPPA 器官特异性与 2×2 上位性、NAS/UC 临床分层及 Orbitrap ¹³C/¹⁵N-AQUA 精准 PRM 质谱参数',
    zh_d: 'Day-30 人 iPSC-CM 核糖体翻译激活率达 92.27%（167/181）逼近成人左室（93.37%），扩心病微肽呈纯翻译层解耦（78.57%，ρ = −0.119，P = 0.382；a）；胃肠肝（n = 1,270）对比 24 个非消化器官（n = 6,033；合计 n = 7,303）RPPA 选择性（下限校准 19.1×–32.5×；CASC2→AMPK_pT172 校准 19.1× / 原始 87.0×）与 LKB1/ACVR1B/STK4 2×2 上位性（b）；GSE130970（n = 78）NAS 亚项、PROTECT UC 激素升级与早发心衰偏移（c）；84.55% 天然抗 DPP4 降解及 Orbitrap PRM 离子对（注：交互表 Table S12B / Skyline 中 TRAF3IP2-AS1 RPPFHIQQR 589.83→594.83 与 HOTAIRM1 z=+2 1233.61→1238.62 / z=+3 822.74→826.08 为权威校正值；d）。'
  },
  {
    fn: 'Fig14_Primate_sORF_Birth_Stoichiometric_RPPA_Effectors_DCA_and_Skyline_PRM_450DPI.png',
    pdf: true,
    en_t: 'Figure 14 · Primate sORF Transcript-First Birth & CRISPR Essentiality, Catalytic Phospho-Stoichiometry & Effector Proteomics, Clinical DCA/PFI & Skyline Scheduled PRM-MS',
    en_d: '89.41% (76/85) of young human cardiac lncRNA-ORFs arise from intact syntenic transcripts (OR = 10.48, P = 3.9 × 10⁻³⁸) with 58.89% (53/90) CRISPR KO hit rate and ESMFold pLDDT ≥ 0.70 (n = 34; a); total-protein-orthogonalized catalytic phosphorylation & CLAUDIN7/E-Cadherin/FASN/SCD1/PAI-1 effector proteomics across GI/Liver (n = 1,270) & Pan-Human (n = 7,303; b); post-MI Visium IZ/BZ surge of PPP1R14B-AS1, Vickers–Elkin DCA net benefit across positive-gain thresholds (HF pt = 0.20, 0.30, 0.60; MASLD pt = 0.35, 0.55) & TCGA-CDR PFI/DSS/OS (c); 67.3% NEP-shielded (sacubitril/valsartan ARNI-compatible) PK & 60-min nanoLC Skyline scheduled PRM-MS (d).',
    zh_t: 'Figure 14 · 灵长类 sORF「转录先行」起源与 CRISPR 功能必需性、总蛋白正交催化磷酸化化学计量与效应蛋白组、临床决策曲线 DCA/PFI 及 Skyline 定时 PRM 质谱排程',
    zh_d: '89.41%（76/85）人类年轻心脏 lncRNA-ORF 经保守同线性转录本招募核糖体起源（OR = 10.48，P = 3.9 × 10⁻³⁸），58.89%（53/90）具 CRISPR 敲除表型且 ESMFold pLDDT ≥ 0.70（n = 34；a）；扣除总蛋白丰度的催化磷酸化与胃肠肝（n = 1,270）/泛人类（n = 7,303）CLAUDIN7/E-Cadherin/FASN/SCD1/PAI-1 效应蛋白实证（b）；心梗边界区 PPP1R14B-AS1 空间诱导、Vickers–Elkin DCA 在正向阈值区间的临床净获益及 TCGA-CDR PFI/DSS/OS 预后（c）；67.3% 天然抗脑啡肽酶 NEP（兼容沙库巴曲缬沙坦 ARNI）与 60 min Skyline 定时 PRM 窗口（d）。'
  },
  {
    fn: 'Fig15_Feedback_Network_Initiation_MultivarCox_and_Developability_450DPI.png',
    pdf: true,
    en_t: 'Figure 15 · Same-Donor 10,259-Loop Evolutionary Rewiring, Start-Codon & PCSK Maturation Grammar, Multivariable Stage/Grade Cox & Developability / 24-Step SOP',
    en_d: '87.43% (8,969/10,259) of same-donor Heart ⇄ GI/Liver feedback loops are primate-rewired and extracellular receptor/secreted kinases mediate 59.1% vs. 56.1% across 15,991 triads (a); 64.55% canonical AUG enrichment (OR = 2.19), codon-matched "5+1" wobble rules, 45.45% PCSK/Furin cleavage & primary CF/Liver Ribo-seq competence (authoritative Table S14 dual CF+Liver Ribo+ = 75.35% [1,171/1,554] vs. 58.6% in static Panel b; b); multivariable Stage/Grade/Age/Sex-adjusted Cox across PFS (n = 1,220, P = 4.6 × 10⁻¹⁰), OS (n = 1,219), PFI (n = 1,220), DSS (n = 1,165) & cross-ancestry OOF performance (c); 99.09% Eisenberg non-hemolytic regime, 98.18% low MHC-II immunogenicity & 24-step SOP (d).',
    zh_t: 'Figure 15 · 同供体 10,259 条跨器官反馈回路演化重编程、起始密码子与 PCSK 前激素加工语法、多变量分期校正 Cox 预后及 Eisenberg 成药性与 24 步湿实验规范',
    zh_d: '87.43%（8,969/10,259）同供体心⇄胃肠肝反馈回路经灵长类微肽重塑，跨膜/分泌激酶在 15,991 个三元组中呈现更高介导占比（59.1% 对比 56.1%，P = 8.9 × 10⁻⁵；a）；Gold 级微肽经典 AUG 富集（64.55%，OR = 2.19）、5+1 近同义摆动突变规则、45.45% PCSK/Furin 双碱性切割及原代心脏成纤维/肝脏 Ribo-seq（注：表 S14 双组织共译权威值为 75.35% [1,171/1,554]，高于静态图 Panel b 标注的 58.6%；b）；扣除 TNM 分期/分级/年龄/性别的多变量 Cox 独立预后（PFS n = 1,220，P = 4.6 × 10⁻¹⁰；OS n = 1,219；PFI n = 1,220；DSS n = 1,165）与跨族裔验证（c）；99.09% Eisenberg 非溶血配体相区、98.18% 低 MHC-II 免疫原性及 24 步湿实验 QC 规范（d）。'
  },
  {
    fn: 'Fig16_WholeBlood_Firewall_SingleCell_EAT_DrugTargets_and_qPCR_450DPI.png',
    pdf: true,
    en_t: 'Figure 16 · Same-Donor Whole-Blood Leukocyte Firewall & Normal Parenchyma Pairs, 1.56M Cardiac Single-Cell EAT Sender Niche, HF/MASH/IBD Therapy Targets & 16-Pair RT-qPCR Atlas',
    en_d: '92.46% (981/1,061) of Track-A directional axes pass the same-donor GTEx Whole-Blood leukocyte firewall (|blood r| < 0.20, 4.73× solid-organ ratio) alongside 160 normal GI/liver parenchyma tissues & 50 matched liver pairs (Δ = +1.14 SD, P = 4.2 × 10⁻⁸; a); 1.56M cardiac single-cell sender niches led by left-ventricular epicardial adipose tissue (EAT, 26.5%, 26/98 named-niche Gold SEPs of 103 resolved) & cardiomyoblasts (22.5%) plus 50.0% multi-exon spliced Gold SEPs (b); clinical couplings across 1,262 biopsies to HF ADRB1/MYH6/ATP2A2 (SERCA2a), MASH Resmetirom target THRB, and IBD anti-TNF resistance triad OSM/OSMR/TREM1 (5-fold OOF CD AUC = 0.807, UC AUC = 0.749; c); SantaLucia Tm-calibrated Human Top-8 (|ΔTm| ≤ 0.09 °C) & Mouse mm39 RT-qPCR primers (10 representative rows plotted; all 16 pairs in Table S15B; d).',
    zh_t: 'Figure 16 · 同供体全血白细胞去混杂防火墙与正常实质配对基线、156 万心脏单细胞心外膜脂肪（EAT）内分泌发送源、心衰/MASH/IBD 临床药物靶点偶联及 16 对人鼠定量 RT-qPCR 引物图谱',
    zh_d: '92.46%（981/1,061）Track-A 跨器官轴通过 GTEx 同供体全血白细胞防火墙（|blood r| < 0.20，固相器官信号比 4.73×），并在 160 例正常胃肠肝实质与 50 对同患者配对肝样本中获证（Δ = +1.14 SD，P = 4.2 × 10⁻⁸；a）；156 万人类心脏单细胞揭示左心室心外膜脂肪（EAT，26.5%，26/98 具名生态位 Gold 微肽）与心肌母细胞（22.5%）为前两大微肽分泌源，50.0% Gold 级微肽具多外显子剪接结构（b）；1,262 例临床活检揭示 ABI 与心衰 ADRB1/MYH6/ATP2A2（SERCA2a）、MASH 靶标 THRB 及 IBD 抗 TNF 原发耐药三联轴 OSM/OSMR/TREM1 强偶联（5 折 OOF CD AUC = 0.807，UC AUC = 0.749；c）；人核心 Top-8（|ΔTm| ≤ 0.09 °C）与小鼠 mm39 定量 RT-qPCR 引物库（图示 10 对代表引物，全部 16 对见表 S15B；d）。'
  },
  {
    fn: 'Fig17_SpatialIZBZ_HippoNFkBCav1_MitoKetoneProspective_and_96WellBlueprint_450DPI.png',
    pdf: true,
    en_t: 'Figure 17 · 14,976-Spot Post-MI Spatial Bipolarity & CRISPRi/TEvar, 7,303-Sample RPPA NF-κB/Hippo-YAP/FOXO3a/Caveolin-1, Dual-Organ PGC-1α/PINK1/BDH1 & 32-Item 96-Well Blueprint',
    en_d: '89.83% Master & 77.27% Gold SEPs spatially resolved across 14,976 post-MI 10x Visium spots with 61.18% bipolar IZ/BZ vs. Healthy-LV partitioning, LINC01405 CRISPRi ribosome control (P = 7.6 × 10⁻¹⁶) & cross-mammalian TEvar (a); RPPA suppression of NF-κB p65_pS536, FAM20C/STK4→YAP & DLEU1/FAM20C→FOXO3A_pS318/321⊥FOXO3A antagonism, and Caveolin-1 coupling (P = 1.3 × 10⁻⁷⁵; b); dual-organ PGC-1α/PINK1/BDH1 loss vs. Galectin-3/GDF15 elevation & 5-fold OOF UC CS-IV rescue (AUC = 0.838), Week-4 non-remission (0.600) and CD deep ulcer (0.696; c); 32-item vendor reconstitution (1.0 mg→1.0 mM exact μL) & 3-plate 96-well layout (d). Note: Cohort-separated RPPA values (n = 1,270 GI/Liver vs. n = 7,303 Pan-Human), separate Heart/Liver PPARGC1A stats, and authoritative 275.0 μL reconstitution volume for Ac-DLEU1-NH₂ (ORD-PEP-03) are provided in the interactive Module 12 table and CSV.',
    zh_t: 'Figure 17 · 14,976 点心梗空间双极化与 CRISPRi/TEvar、7,303 例 RPPA NF-κB/Hippo-YAP/FOXO3a/Caveolin-1 蛋白轴、心肝双器官 PGC-1α/PINK1/酮体 BDH1 与前瞻结局及 32 项 96 孔排布方案',
    zh_d: '14,976 点心梗 10x Visium 空间双极重塑（61.18% Gold 级微肽呈梗死边界区 IZ/BZ 应激极对比正常左室/EAT 稳态极分离）、心肌细胞 LINC01405 CRISPRi 核糖体翻译调控（P = 7.6 × 10⁻¹⁶）与跨物种 TEvar（a）；RPPA 揭示保护微肽强抑炎性衰老核心调控因子 NF-κB p65_pS536、拮抗 FAM20C→YAP 与 FOXO3A_pS318/321⊥FOXO3A 出核失活并偶联 Caveolin-1 内吞微区（P = 1.3 × 10⁻⁷⁵；b）；心肝双器官 PGC-1α/PINK1/酮体酶 BDH1 下调与 Galectin-3/GDF15 升高，及 5 折 OOF 预测 UC 静脉激素抢救（AUC = 0.838）、第 4 周未缓解（0.600）与 CD 深溃疡（0.696；c）；32 项试剂精确摩尔复溶体积（1.0 mg→1.0 mM，μL）与三块 96 孔板排布方案（d）。注：按队列拆分的 RPPA 值（胃肠肝 n = 1,270 对比泛人类 n = 7,303）、心/肝独立 PPARGC1A 统计及 Ac-DLEU1-NH₂ 权威复溶体积 275.0 μL（ORD-PEP-03）见模块 12 交互表与 CSV。'
  },
  {
    fn: 'Fig18_UKBPPP_54k_Population_Plasma_Proteome_and_pQTL_Atlas_450DPI.png',
    pdf: true,
    svg: true,
    en_t: 'Figure 18 · Multi-Cohort Human Plasma Proteome Blind-Spot Audit, 10,000-Permutation Convergence & UKB-PPP (n = 54,219) Coding-Firewall pQTL Atlas (Module 14 · v2.2.0)',
    en_d: 'ENSG-audited cross-platform coverage across Olink Explore 3072/HT, SomaScan 7K, Mag-Net EV-MS & Neat LC-MS documenting a 100.0% affinity blind spot on Gold Track-A SEPs (0/110 across all affinity panels) and 98.87% on All Track-A in Olink HT (262/265; 100.0% in Olink 3072 & SomaScan 7K), while rescuing Gold IDI2-AS1 (Q9NZ38) by LC-MS and 541/993 Track-B hosts (a); 10,000-permutation convergence showing Track-B depletion in Wang 2026 (OR = 0.33, q = 0.0082), Ding 2026 (OR = 0.52, q = 0.033) & Oh 2025 (OR = 0.44, nominal P = 0.0095, q = 0.064) alongside effector convergence on Kjærgaard 2026 insulin resistance (continuous MWU q = 0.033; 5-platform Fisher OR = 4.28, nominal P = 0.0057, q = 0.133; b); UKB-PPP pQTL enrichment (±0 kb FE = 1.38×, nominal P = 0.044, BH-FDR q = 0.159) & GENCODE v46 firewall isolating 56 Tier-1 non-coding pQTL associations (0/56 Eldjarn ST36 pleiotropy; c); prioritized Gold trans-pQTL bridges including LINC02987→GIP (1.36 Mb desert), LINC00511→GAST/GHRL, MEG3→PLA2G1B/CTRB1 & CASC19→IL15 (d). Note: Static Panel a displays pre-release v2.1.0 banner and SomaScan 7K label n = 6,365 vs. ENSG-audited n = 6,542 in the interactive Module 14 table.',
    zh_t: 'Figure 18 · 多队列人群血浆蛋白组硬件盲区审计、10,000 次置换汇聚与 UKB-PPP 54,219 人编码防火墙 pQTL 遗传图谱（Module 14 · v2.2.0）',
    zh_d: '经 ENSG 核查的 Olink Explore 3072/HT、SomaScan 7K、Mag-Net 囊泡质谱与 Neat 质谱覆盖审计，实证商业亲和平台对 Gold 级 Track-A 微肽存在 100.0% 盲区（0/110），对全量 Track-A 在 Olink HT 为 98.87%（262/265；Olink 3072 与 SomaScan 7K 为 100.0%），同时质谱于人血浆检出 Gold 微肽 IDI2-AS1（Q9NZ38）并覆盖 541/993 Track-B 宿主（a）；10,000 次匹配背景置换揭示 Track-B 在 Wang 2026（OR = 0.33，q = 0.0082）、Ding 2026（OR = 0.52，q = 0.033）与 Oh 2025（OR = 0.44，名义 P = 0.0095，q = 0.064）衰老时钟中呈正交耗竭，而下游效应蛋白汇聚于 Kjærgaard 2026 胰岛素抵抗（连续 MWU q = 0.033；五平台 Fisher OR = 4.28，名义 P = 0.0057，q = 0.133；b）；UKB-PPP pQTL 富集检验（±0 kb FE = 1.38×，名义 P = 0.044，BH-FDR q = 0.159）与 GENCODE v46 防火墙筛出 56 条 Tier-1 非编码 pQTL 遗传关联（Eldjarn ST36 超级多效性 0/56；c）；核心 Gold 遗传关联桥含 LINC02987→GIP（1.36 Mb 基因荒漠）、LINC00511→GAST/GHRL、MEG3→PLA2G1B/CTRB1 与 CASC19→IL15（d）。注：静态图保留了预发布 v2.1.0 标题与 SomaScan 7K 标注 n = 6,365，交互表采用 ENSG 校正后的 n = 6,542。'
  },
  {
    fn: 'Fig19_EvoRegen_ENCODE_ChromatinLock_x_EvoCardioGI_x_UKBPPP_450DPI.png',
    pdf: true,
    svg: true,
    en_t: 'Figure 19 · Three-Way Synthesis: EvoRegen Human ENCODE Fetal/Adult Chromatin Lock × EvoCardioGI-PepAtlas × UKB-PPP 54k pQTLs (Module 15 · v2.3.0)',
    en_d: '46 human hg38 ENCODE Fetal vs. Adult DNase tracks reveal postnatal chromatin asymmetry across EvoCardioGI SEPs—fetal-open/postnatally closed in non-regenerative Heart vs. adult-gained/open in regenerative Liver (Track-A OR = 48.2×, P = 4.64 × 10⁻⁸; Gold OR = 24.0×, P = 0.0042; Track-B OR = 14.0×, P = 1.99 × 10⁻¹¹; a); 10,000-permutation tests establish 3.5-fold orthogonal depletion of Track-B hosts (991/993 mapped to GENCODE v46 PC n = 20,036) in 1,614 native hg38 PRC2 BivProm2 promoters (OR = 0.285 [0.28 rounded], q = 1.7 × 10⁻¹²) alongside 6-organ balance (17× Liver vs. 0.35× Heart; b); 27/56 (48.2%) Tier-1 isolated UKB-PPP pQTL SNPs overlap active ENCODE DNase peaks (Panel c red lollipops + ★ mark Gold Track-A status independent of β sign; slate = non-Gold; c); top 12 of 29 rare three-way PRC2 BivProm2 × Secreted SEP × Human Plasma bridges including Top-24 cardiac locks GAS1 (Semaglutide +0.36) and PITX2, where "(Tier-1)" denotes Evolutionary Tier-1 Mammalian-Conserved (d).',
    zh_t: 'Figure 19 · 三维实证整合：跨物种再生图谱（EvoRegen）人类 ENCODE 胎/成人染色质锁 × EvoCardioGI 微肽图谱 × UKB-PPP 54k pQTL（Module 15 · v2.3.0）',
    zh_d: '46 套人类 hg38 ENCODE 胎期对比成人期 DNase-seq 峰揭示 EvoCardioGI 微肽在非再生心脏呈胎期开放·出生后闭锁、而在再生肝脏呈出生后新开放的显著不对称（Track-A OR = 48.2×，P = 4.64 × 10⁻⁸；Gold OR = 24.0×，P = 0.0042；Track-B OR = 14.0×，P = 1.99 × 10⁻¹¹；a）；10,000 次置换证实 Track-B 宿主（991/993 映射至 GENCODE v46 编码背景 n = 20,036）在 1,614 个原生 PRC2 BivProm2 启动子中呈 3.5 倍正交耗竭（OR = 0.285，q = 1.7 × 10⁻¹²）及六器官开闭比（肝 17× 对比心 0.35×；b）；27/56（48.2%）Tier-1 孤立 UKB-PPP pQTL 哨兵变异直接位于 ENCODE 开放调控峰（图 c 红色棒图与 ★ 标记 Gold 级 Track-A 位点，与 β 正负号无关；c）；29 个罕见三维跨界桥梁中的前 12 位含 Top-24 心脏闭锁基因 GAS1（司美格鲁肽 +0.36）与 PITX2（图中 Tier-1 指哺乳动物保守演化层级；d）。'
  }
];

/* ==================== #plasma: Module 14 (UKB-PPP 54k Plasma Proteome & Genetic pQTL Bridges) ==================== */
function downloadMod14Tier1Csv() {
  const M14 = window.MOD14_DATA; if (!M14) return;
  const rows = M14.pillar3_pqtl_firewall.tier1_isolated_pqtls || [];
  if (!rows.length) return;
  const cols = Object.keys(rows[0]);
  if (typeof exportCSV === 'function') exportCSV(rows, cols, 'evocardiogi_mod14_ukbppp_tier1_isolated_pqtls_v2_2');
  else _saveBlob('evocardiogi_mod14_ukbppp_tier1_isolated_pqtls_v2_2.csv', [cols.join(','), ...rows.map(r => cols.map(c => JSON.stringify(r[c] ?? '')).join(','))].join('\n'));
}

function downloadMod14ConvergentCsv() {
  const M14 = window.MOD14_DATA; if (!M14) return;
  const rows = M14.pillar2_population_convergence.top_convergent_proteins || [];
  if (!rows.length) return;
  const cols = Object.keys(rows[0]);
  if (typeof exportCSV === 'function') exportCSV(rows, cols, 'evocardiogi_mod14_multicohort_convergent_hubs_v2_2');
  else _saveBlob('evocardiogi_mod14_multicohort_convergent_hubs_v2_2.csv', [cols.join(','), ...rows.map(r => cols.map(c => JSON.stringify(r[c] ?? '')).join(','))].join('\n'));
}

function _parsePyListStr(str) {
  if (!str) return [];
  if (Array.isArray(str)) return str;
  return String(str).replace(/^\[|\]$/g, '').split(',').map(s => s.trim().replace(/^['"]|['"]$/g, '')).filter(Boolean);
}

function _buildMod14EnrichmentGeneMap(M14) {
  const em = (M14.pillar2_population_convergence && M14.pillar2_population_convergence.enrichment_matrix) || [];
  const map = {};
  const addTag = (sym, key) => {
    if (!map[sym]) map[sym] = new Set();
    map[sym].add(key);
  };
  for (const row of em) {
    const sig = String(row.signature || '');
    const genes = _parsePyListStr(row.overlap_genes);
    for (const g of genes) {
      if (sig.includes('Wang2026_OrganClock')) addTag(g, 'Wang2026');
      else if (sig.includes('Oh2025_OrganClock')) addTag(g, 'Oh2025');
      else if (sig.includes('Ding2026_CellAging')) addTag(g, 'Ding2026');
      else if (sig.includes('AcuteClamp_Insulin')) addTag(g, 'IR_Clamp');
      else if (sig.includes('Eldjarn2023_IBD')) addTag(g, 'deCODE_IBD');
      else if (sig.includes('Shah2024_HeartFailure')) addTag(g, 'Shah2024_HF');
    }
  }
  return map;
}

function filterMod14ByProtein(protSym) {
  const qEl = document.getElementById('mod14Search');
  const modeSel = document.getElementById('mod14ViewMode');
  if (modeSel) modeSel.value = 'tier1_pqtl';
  if (qEl) qEl.value = protSym;
  renderMod14PlasmaPqtlTab();
  showModToast(L(`Filtered Module 14 Tier-1 pQTLs by ${protSym}`, `已按血浆蛋白 ${protSym} 筛选模块 14 Tier-1 pQTL`));
}

function renderMod14PlasmaPqtlTab() {
  translateStaticControls();
  const M14 = window.MOD14_DATA; if (!M14) return;
  const kpiEl = document.getElementById('mod14KpiGrid');
  const tbl = document.getElementById('mod14DynamicTable');
  const subNote = document.getElementById('mod14SubNote');
  const provFoot = document.getElementById('mod14ProvenanceFoot');
  const modeSel = document.getElementById('mod14ViewMode');
  const qEl = document.getElementById('mod14Search');
  if (!kpiEl || !tbl) return;
  const mode = (modeSel && modeSel.value) ? modeSel.value : 'tier1_pqtl';
  const q = (qEl && qEl.value) ? qEl.value.trim().toUpperCase() : '';
  const K = M14.kpi_headline || {};

  // Single source of truth for Figure 18 titles synced with figs[18]
  const tFig = document.getElementById('mod14FigTitle'), dFig = document.getElementById('mod14FigDesc');
  const tSt = document.getElementById('mod14StudioTitle'), dSt = document.getElementById('mod14StudioDesc');
  if (tFig && figs[18]) tFig.textContent = L(figs[18].en_t, figs[18].zh_t);
  if (dFig) dFig.textContent = L(
    'Computed from 13 open-access 2023–2026 plasma cohorts (40 SHA-256 verified files, 717.9 MB) & GENCODE v46 hg38 (seed = 20261215). Note: Static Fig. 18a carries pre-release v2.1.0 banner and SomaScan 7K label n = 6,365 vs. ENSG-audited n = 6,542 in the table below. Click figure to zoom.',
    '实时计算自 13 篇 2023–2026 年开放获取血浆蛋白组附表（40 个 SHA-256 校验文件，717.9 MB）与 GENCODE v46 hg38。注：静态图 18a 保留预发布 v2.1.0 标题与 SomaScan 7K 标注 n = 6,365，下表采用 ENSG 校正后的 n = 6,542。点击图片放大预览。'
  );
  if (tSt) tSt.textContent = L('Module 14 Interactive Studio · Cross-Platform Blind Spot, Convergence & Tier-1 Isolated Non-Coding pQTL Bridges', '模块 14 交互分析工作台 · 跨平台盲区、多队列汇聚与 Tier-1 孤立非编码 pQTL 遗传关联桥');
  if (dSt) dSt.textContent = L('Switch across 4 audited analytical pillars; click any EvoCardioGI host symbol to open its full micropeptide dossier.', '切换四大已核查分析支柱；点击任意 EvoCardioGI 宿主基因符号可直接打开完整微肽档案。');
  const b1 = document.getElementById('btnMod14Tier1Csv'), b2 = document.getElementById('btnMod14ConvCsv');
  if (b1) b1.textContent = L('Tier-1 pQTL CSV (56)', '导出 Tier-1 pQTL CSV (56)');
  if (b2) b2.textContent = L('Convergent Hubs CSV (50)', '导出多域汇聚蛋白 CSV (50)');

  // Accurate KPI cards (fixing 100% Track-A claim -> 100% Gold / 98.87% Olink HT All Track-A)
  const kpis = [
    { v: '100% Gold · 98.9% All', l: L('Track-A Affinity Blind Spot', 'Track-A 商业亲和平台盲区'), s: L('0/110 Gold across Olink 3072, Olink HT & SomaScan 7K · 262/265 (98.87%) All Track-A on Olink HT (100% Olink 3072/SomaScan 7K) · IDI2-AS1 rescued by LC-MS', 'Gold 级微肽在 Olink 3072/HT 与 SomaScan 7K 均 0/110（100% 盲区）；全量 Track-A 在 Olink HT 为 262/265（98.87%，Olink 3072/SomaScan 7K 为 100%）；IDI2-AS1 由质谱检出'), c: COL_POS },
    { v: `${K.trackB_detected_any_n}/993`, l: L('Track-B Dual-Coding Hosts', 'Track-B 双编码血浆检出'), s: L(`${K.trackB_detected_any_pct}% across platforms · +${K.magnet_rescued_trackB_missed_by_olink3072} additionally detected by Mag-Net EV-MS`, `跨平台检出 ${K.trackB_detected_any_pct}% · Mag-Net 囊泡质谱额外补充检出 +${K.magnet_rescued_trackB_missed_by_olink3072} 个`), c: COL_NEG },
    { v: `OR ${K.effectors_ir_5plat_or} / ${K.trackB_wang2026_clock_or}`, l: L('IR Convergence vs. Clock Orthogonality', '胰岛素抵抗汇聚对比时钟正交'), s: L(`Effectors IR continuous MWU q = ${fmtStat(K.effectors_ir_mwu_q, 3)} (5-plat Fisher nom. P = 0.0057, q = 0.133) · Track-B Clock q = ${fmtStat(K.trackB_wang2026_clock_q, 4)}`, `效应蛋白 IR 连续 MWU q = ${fmtStat(K.effectors_ir_mwu_q, 3)}（五平台名义 P = 0.0057，q = 0.133）· Track-B 衰老时钟正交耗竭 q = ${fmtStat(K.trackB_wang2026_clock_q, 4)}`), c: COL_OK },
    { v: `${K.tier1_isolated_pqtl_n} pQTLs`, l: L('Tier-1 Isolated Non-Coding Associations', 'Tier-1 孤立非编码 SEP 遗传关联桥'), s: L(`${K.tier1_isolated_loci_n} loci (${K.tier1_isolated_gold_n} Gold) · ≥25 kb to coding gene · 0/56 Eldjarn ST36 pleiotropy (putative genetic links; colocalization pending)`, `${K.tier1_isolated_loci_n} 位点（${K.tier1_isolated_gold_n} Gold）· 距编码基因 ≥25 kb · 0/56 超级多效性（遗传关联证据，待共定位与扰动验证）`), c: COL_VIO }
  ];
  kpiEl.innerHTML = kpis.map(k => `<div class="kpi-card" style="border-top:3px solid ${k.c};"><div class="kpi-val" style="color:${k.c};">${k.v}</div><div class="kpi-lbl">${k.l}</div><div class="kpi-sub">${k.s}</div></div>`).join('');

  if (mode === 'tier1_pqtl') {
    const allRows = M14.pillar3_pqtl_firewall.tier1_isolated_pqtls || [];
    const rows = allRows.filter(r => !q || [r.sep_symbol, r.rsID, r.target_protein, r.nearest_gencode_pc_gene, r.target_Wang2026_OrganClock, r.target_CZ67_top_disease, r.firewall_tier].some(x => String(x || '').toUpperCase().includes(q)));
    if (subNote) subNote.innerHTML = L(
      `<b>Strict GENCODE v46 Coding-Gene Confounder Firewall (±50 kb, 321 Track-A associations):</b> 56 Tier-1 isolated non-coding SEP pQTL associations (29 intergenic Tier-1 + 27 proximal ≤50 kb Tier-1b; 18 loci, 9 Gold, <b>0/56 Eldjarn ST36 pleiotropy</b>, ≥25 kb from nearest coding gene). Track-A ±0 kb pQTL enrichment vs. 10,000 matched lncRNAs: <b>FE = 1.38×, nominal two-sided P = 0.044 (BH-FDR q = 0.159 across 36 tests; ±250 kb cis-pQTL q = 0.036)</b>. <i>Statistical note:</i> Single-variant pQTL links represent genetic associations (colocalization PP.H4 and experimental perturbation pending; Tier-1b includes distal cis-hub variants such as rs2127870 near FUT8 and rs6063502 near CEBPB). Showing <b>${rows.length} / ${allRows.length}</b> rows.`,
      `<b>严格 GENCODE v46 编码基因混杂防火墙（±50 kb 共 321 条 Track-A 关联）：</b>筛出 56 条 Tier-1 孤立非编码微肽 pQTL 遗传关联（29 条基因间 Tier-1 + 27 条 ≤50 kb 邻近 Tier-1b；18 位点，9 Gold，<b>Eldjarn ST36 超级多效性 0/56</b>，距最近编码基因 ≥25 kb）。Track-A ±0 kb 相对 10,000 次匹配 lncRNA 置换：<b>FE = 1.38×，名义双侧 P = 0.044（36 项检验 BH-FDR q = 0.159；±250 kb cis-pQTL q = 0.036）</b>。<i>统计说明：</i>单变异 pQTL 属人群遗传关联（尚待共定位 PP.H4 与实验扰动确认因果；Tier-1b 含靠近 FUT8 的 rs2127870 与靠近 CEBPB 的 rs6063502）。当前展示 <b>${rows.length} / ${allRows.length}</b> 行。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('SEP Host', '微肽宿主')}</th><th>${L('rsID (hg38) · Tier', '哨兵变异 · 分级')}</th><th class="num">${L('Dist to SEP', '距微肽基因')}</th><th>${L('Nearest Coding Gene', '最近蛋白编码基因')}</th><th>${L('Type', '类型')}</th><th>${L('Target Plasma Protein', '关联血浆蛋白')}</th><th class="num">${L('β ± SE (SD/allele)', 'β ± SE (SD/等位基因)')}</th><th class="num">−log₁₀ <i>P</i></th><th>${L('Multi-Cohort Clinical / Drug Links', '多队列人群临床与药物映射')}</th></tr></thead><tbody>` +
      (rows.length ? rows.map(r => {
        const tags = [];
        if (r.target_IR_Mval_r != null) tags.push(`<span style="background:#fef3c7;color:#92400e;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">${L('IR r', '胰岛素抵抗 r')} = ${modFmtSigned(r.target_IR_Mval_r, 2)}</span>`);
        if (r.target_Sema_STEP1_eff != null) tags.push(`<span style="background:#ecf8f4;color:#046c4e;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">${L('Sema', '司美格鲁肽')} ${modFmtSigned(r.target_Sema_STEP1_eff, 2)} SD</span>`);
        if (r.target_Crohn16yr_HR != null) tags.push(`<span style="background:#fdf2ee;color:#9a2c10;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">${L('CD 16yr HR', '克罗恩 HR')} = ${fmtStat(r.target_Crohn16yr_HR, 2)}</span>`);
        if (r.target_Wang2026_OrganClock) tags.push(`<span style="background:#f3e8ff;color:#6b21a8;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">${escHtml(r.target_Wang2026_OrganClock)} ${L('Clock', '时钟')}</span>`);
        if (r.target_ProtAge204) tags.push(`<span style="background:#eff6ff;color:#035388;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">ProtAge204</span>`);
        if (r.target_CZ67_top_disease) tags.push(`<span style="background:#f1f5f9;color:#334155;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">UKB67: ${escHtml(r.target_CZ67_top_disease)}</span>`);
        const isT1b = String(r.firewall_tier || '').includes('Tier1b');
        const tierChip = isT1b
          ? `<span style="font-size:10.5px;color:${COL_AMB};font-weight:700;">Tier-1b (≤50 kb)</span>`
          : `<span style="font-size:10.5px;color:${COL_OK};font-weight:700;">Tier-1 (Intergenic)</span>`;
        const seTxt = r.se != null ? ` ± ${fmtStat(r.se, 4)}` : '';
        return `<tr>
          <td>${_m14GeneBtn(r.sep_symbol, r.sep_ensg, 'Track-A')}${r.is_gold ? ' <span class="gold">Gold</span>' : ''}</td>
          <td class="mono">${escHtml(r.rsID)}<br><small style="color:var(--subtle);">${escHtml(r.chrom)}:${r.snp_pos_hg38}</small><br>${tierChip}</td>
          <td class="mono num">${_m14Dist(r.dist_to_sep_gene_bp)}</td>
          <td class="mono"><i>${escHtml(r.nearest_gencode_pc_gene)}</i> (${_m14Dist(r.dist_to_nearest_pc_bp)})</td>
          <td>${escHtml(r.pqtl_type)}</td>
          <td><b>${escHtml(r.target_protein)}</b></td>
          <td class="mono num" style="color:${polColor(r.beta)};font-weight:700;">${modFmtSigned(r.beta, 3)}${seTxt}</td>
          <td class="mono num" style="font-weight:700;">${fmtStat(r.neg_log10_p, 2)}</td>
          <td><div style="display:flex;gap:4px;flex-wrap:wrap;">${tags.length ? tags.join('') : `<span style="color:${COL_SUB};">—</span>`}</div></td>
        </tr>`;
      }).join('') : emptyRow(9)) + `</tbody>`;
  } else if (mode === 'blindspot') {
    const allRows = M14.pillar1_blindspot_audit.platform_table || [];
    const rows = allRows.filter(r => !q || r.platform_label.toUpperCase().includes(q) || r.platform_key.toUpperCase().includes(q));
    const fn = M14.pillar1_blindspot_audit.forensic_notes || {};
    if (subNote) subNote.innerHTML = L(
      `<b>UniProt / ENSG Identifier-Disambiguation Audit:</b> ${escHtml(fn.eif2ak3_collision_removed)} Verified human-plasma lncRNA proteins: <b>${escHtml((fn.verified_lncrna_plasma_proteins || []).join(' · '))}</b>. Mag-Net EV-MS additionally detects <b>103 Track-B hosts missed by Olink 3072</b> (e.g., ${escHtml((fn.magnet_rescued_examples || []).slice(0, 10).join(', '))}). Note: Olink Explore HT covers 3/265 non-Gold Track-A hosts (98.87% blind spot), while 0/110 Gold SEPs are covered on any affinity panel (100.0%). Showing <b>${rows.length} / ${allRows.length}</b> platforms.`,
      `<b>UniProt / ENSG 标识符消歧核查：</b>已剔除 Track-A <code>EIF2AK3</code>（<code>ENSG00000287686</code>）与经典激酶 <code>PERK</code>（<code>ENSG00000172071</code>）同名碰撞；真实人血浆 lncRNA 蛋白实证包括 <b>${escHtml((fn.verified_lncrna_plasma_proteins || []).join(' · '))}</b>；Mag-Net 囊泡质谱额外补充检出 <b>103 个被 Olink 3072 遗漏的 Track-B 双编码宿主</b>（如 ${escHtml((fn.magnet_rescued_examples || []).slice(0, 10).join('、'))}）。注：Olink Explore HT 覆盖 3/265 非 Gold Track-A 宿主（盲区 98.87%），而全部 110 个 Gold 级微肽在商业亲和平台覆盖均为 0/110（100.0% 盲区）。当前展示 <b>${rows.length} / ${allRows.length}</b> 个平台。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('Plasma Platform', '血浆蛋白平台')}</th><th class="num">${L('Measured Genes', '实测基因数')}</th><th class="num">${L('GENCODE PC', '编码背景覆盖')}</th><th class="num">${L('Track-A Gold (n = 110)', 'Track-A Gold (n = 110)')}</th><th class="num">${L('Track-A All (n = 265)', 'Track-A 全部 (n = 265)')}</th><th class="num">${L('Track-A Blind Spot', 'Track-A 盲区')}</th><th class="num">${L('Track-B Dual-Coding (993)', 'Track-B 双编码 (993)')}</th><th class="num">${L('Effectors (43)', '效应蛋白 (43)')}</th></tr></thead><tbody>` +
      (rows.length ? rows.map(r => `<tr>
        <td><b>${escHtml(r.platform_label)}</b></td>
        <td class="mono num">${Number(r.unique_hgnc).toLocaleString('en-US')}</td>
        <td class="mono num">${fmtStat(r.gencode_pc_cov_pct, 1)}%</td>
        <td class="mono num" style="font-weight:700;color:${r.trackA_gold_hit > 0 ? COL_OK : COL_POS};">${r.trackA_gold_hit} (${fmtStat(r.trackA_gold_pct, 1)}%)</td>
        <td class="mono num">${r.trackA_all_hit} (${fmtStat(r.trackA_all_pct, 1)}%)</td>
        <td class="mono num" style="font-weight:800;color:${COL_POS};">${fmtStat(r.trackA_blindspot_pct, 2)}%</td>
        <td class="mono num" style="color:${COL_NEG};font-weight:700;">${r.trackB_hit} (${fmtStat(r.trackB_pct, 1)}%)</td>
        <td class="mono num" style="color:${COL_OK};font-weight:700;">${r.effectors_hit} (${fmtStat(r.effectors_pct, 1)}%)</td>
      </tr>`).join('') : emptyRow(8)) + `</tbody>`;
  } else if (mode === 'convergence') {
    const emGeneMap = _buildMod14EnrichmentGeneMap(M14);
    const allHubs = M14.pillar2_population_convergence.top_convergent_proteins || [];
    const hubs = allHubs.filter(r => {
      if (!q) return true;
      const extraTags = emGeneMap[r.symbol] ? [...emGeneMap[r.symbol]].join(' ') : '';
      return [r.symbol, r.evogi_role, r.CZ67_diseases, r.Wang2026_OrganClock, r.Oh2025_OrganClock, extraTags].some(x => String(x || '').toUpperCase().includes(q));
    });
    if (subNote) subNote.innerHTML = L(
      `<b>10,000-Permutation Matched-Platform Background Highlights (Nominal P &amp; BH-FDR q):</b> (1) Unbiased Track-B hosts (n = 993) show significant orthogonal depletion in aging clocks: Wang 2026 (OR = 0.33, P = 3.0×10⁻⁴, <b>q = 0.0082</b>), Ding 2026 (OR = 0.52, P = 0.0037, <b>q = 0.033</b>), and Oh 2025 (OR = 0.44, nominal P = 0.0095, <b>BH-FDR q = 0.064</b> — suggestive, not FDR &lt; 0.05). (2) Downstream effectors converge on <b>Kjærgaard 2026 Insulin Resistance</b>: continuous MWU passes FDR (P = 0.0012, <b>q = 0.033</b>), while discrete 5-platform Fisher (OR = 4.28, nominal P = 0.0057, <b>q = 0.133</b>) and acute clamp Fisher (OR = 3.78, nominal P = 0.0098, <b>q = 0.133</b>) are nominally significant. (3) Relay kinases (n = 35) are null in circulation (all q = 1.0) except secreted activator <b>FAM20A</b> (IR r = −0.505). Showing <b>${hubs.length} / ${allHubs.length}</b> hubs.`,
      `<b>10,000 次严格匹配背景置换要点（同步报告名义 P 与 BH-FDR q）：</b>（1）无偏 Track-B 宿主（n = 993）在衰老时钟中呈正交耗竭：Wang 2026（OR = 0.33，P = 3.0×10⁻⁴，<b>q = 0.0082</b>）、Ding 2026（OR = 0.52，P = 0.0037，<b>q = 0.033</b>），Oh 2025 为名义显著（OR = 0.44，名义 P = 0.0095，<b>BH-FDR q = 0.064</b>，未达 q &lt; 0.05）；（2）下游效应蛋白汇聚于 <b>Kjærgaard 2026 胰岛素抵抗</b>：连续 MWU 通过 FDR（P = 0.0012，<b>q = 0.033</b>），离散五平台 Fisher（OR = 4.28，名义 P = 0.0057，<b>q = 0.133</b>）与急性钳夹（OR = 3.78，名义 P = 0.0098，<b>q = 0.133</b>）为名义显著；（3）胞内接力激酶在循环血浆呈阴性（全部 q = 1.0），惟分泌激酶激活子 <b>FAM20A</b> 与胰岛素抵抗负相关（r = −0.505）。当前展示 <b>${hubs.length} / ${allHubs.length}</b> 个汇聚蛋白。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('Protein', '蛋白')}</th><th>${L('EvoCardioGI Role', 'EvoCardioGI 角色')}</th><th class="num">${L('Domains', '命中域')}</th><th class="num">${L('IR M-val r', '胰岛素抵抗 r')}</th><th class="num">${L('Sema STEP1 (Wt-Indep, SD)', '司美格鲁肽（体重独立，SD）')}</th><th class="num">${L("Crohn's 16yr HR", '16 年克罗恩 HR')}</th><th>${L('UKB 67-Dis / IBD / HF', 'UKB 67 病 / IBD / 心衰')}</th><th>${L('Aging Clocks (ProtAge / Wang / Oh / Ding)', '衰老时钟（ProtAge / Wang / Oh / Ding）')}</th></tr></thead><tbody>` +
      (hubs.length ? hubs.map(r => {
        const extra = emGeneMap[r.symbol] || new Set();
        const sema = r.Sema_STEP1_Obesity_eff != null
          ? `${modFmtSigned(r.Sema_STEP1_Obesity_eff, 3)}` + (r.Sema_STEP1_WeightIndep_eff != null ? ` (<b>${modFmtSigned(r.Sema_STEP1_WeightIndep_eff, 3)}</b>)` : '')
          : '—';
        const irParts = [];
        if (r.IR_All5Plat_Mval_r != null) irParts.push(modFmtSigned(r.IR_All5Plat_Mval_r, 3));
        if (extra.has('IR_Clamp')) irParts.push(`<span style="font-size:11px;color:${COL_AMB};">[${L('Clamp', '钳夹')}]</span>`);
        const disParts = [];
        if (r.CZ67_n_diseases) disParts.push(`<b>${r.CZ67_n_diseases}</b> <small>${escHtml(r.CZ67_diseases || '')}</small>`);
        if (extra.has('deCODE_IBD')) disParts.push(`<span style="background:#fdf2ee;color:#9a2c10;padding:1px 5px;border-radius:4px;font-size:11px;font-weight:700;">deCODE IBD</span>`);
        if (extra.has('Shah2024_HF')) disParts.push(`<span style="background:#eff6ff;color:#035388;padding:1px 5px;border-radius:4px;font-size:11px;font-weight:700;">Shah 2024 HF</span>`);
        const clkParts = [];
        if (r.Argentieri2024_ProtAge204) clkParts.push('ProtAge204');
        if (r.Wang2026_OrganClock) clkParts.push(`Wang2026 (${r.Wang2026_OrganClock})`);
        else if (extra.has('Wang2026')) clkParts.push('Wang2026 Clock');
        if (r.Oh2025_OrganClock) clkParts.push(`Oh2025 (${r.Oh2025_OrganClock})`);
        else if (extra.has('Oh2025')) clkParts.push('Oh2025 Clock');
        if (extra.has('Ding2026')) clkParts.push('Ding2026 CellAging');
        const trHint = String(r.evogi_role || '').includes('TrackB') ? 'Track-B' : null;
        return `<tr>
          <td>${_m14GeneBtn(r.symbol, null, trHint, true)}</td>
          <td><small>${escHtml(String(r.evogi_role || '').replace(/_/g, ' '))}</small></td>
          <td class="mono num" style="font-weight:800;color:${COL_OK};">${r.n_pop_domains}/6</td>
          <td class="mono num">${irParts.length ? irParts.join(' ') : '—'}</td>
          <td class="mono num">${sema}</td>
          <td class="mono num" style="color:${r.Crohn16yr_HR ? COL_POS : COL_SUB};font-weight:${r.Crohn16yr_HR ? '700' : '400'};">${r.Crohn16yr_HR ? fmtStat(r.Crohn16yr_HR, 2) : '—'}</td>
          <td>${disParts.length ? disParts.join(' · ') : '—'}</td>
          <td><small>${escHtml(clkParts.join(' · ') || '—')}</small></td>
        </tr>`;
      }).join('') : emptyRow(8)) + `</tbody>`;
  } else {
    const p4 = M14.pillar4_trackB_and_rare_exwas || {};
    // Surface ALL 20 dhindsa_rare_trackB_top + ALL 15 dhindsa_rare_kinases + ALL 20 cis + ALL 20 trans!
    const kinRows = (p4.dhindsa_rare_kinases || []).map(r => ({
      cat: L('Dhindsa Rare Kinase', 'Dhindsa 罕见变异激酶'), gene: r.gene, trackHint: null, target: r.protein,
      variant: `${r.model} (n = ${r.n_carriers})`, beta: r.beta, sig: `P = ${fmtPPlain(r.p_val)}`,
      note: `${r.cis_trans} · ${r.panel} · pan P = ${fmtPPlain(r.pan_p)}`
    }));
    const rareTbRows = (p4.dhindsa_rare_trackB_top || []).map(r => ({
      cat: L('Dhindsa Rare Track-B', 'Dhindsa 罕见变异 Track-B'), gene: r.gene, trackHint: 'Track-B', target: r.protein,
      variant: `${r.model} (n = ${r.n_carriers})`, beta: r.beta, sig: `P = ${fmtPPlain(r.p_val)}`,
      note: `${r.cis_trans} · ${r.panel} · WES n = ${Number(r.n_samples || 0).toLocaleString('en-US')}`
    }));
    const cisRows = (p4.top_trackB_cis_bridges || []).map(r => ({
      cat: L('UKB-PPP Track-B cis-pQTL', 'UKB-PPP Track-B 顺式 pQTL'), gene: r.sep_symbol, trackHint: 'Track-B', target: r.target_protein,
      variant: r.rsID, beta: r.beta, sig: `−log₁₀ P = ${fmtStat(r.neg_log10_p, 1)}`,
      note: [r.target_IR_Mval_r != null ? `IR r = ${modFmtSigned(r.target_IR_Mval_r, 3)}` : '', r.target_Sema_STEP1_eff != null ? `Sema = ${modFmtSigned(r.target_Sema_STEP1_eff, 3)} SD` : '', r.target_Crohn16yr_HR != null ? `CD16yr HR = ${fmtStat(r.target_Crohn16yr_HR, 2)}` : '', r.target_Wang2026_OrganClock ? `${r.target_Wang2026_OrganClock} Clock` : ''].filter(Boolean).join(' · ') || '—'
    }));
    const trRows = (p4.top_trackB_trans_bridges || []).map(r => ({
      cat: L('UKB-PPP Track-B trans-pQTL', 'UKB-PPP Track-B 反式 pQTL'), gene: r.sep_symbol, trackHint: 'Track-B', target: r.target_protein,
      variant: r.rsID, beta: r.beta, sig: `−log₁₀ P = ${fmtStat(r.neg_log10_p, 1)}`,
      note: [r.target_IR_Mval_r != null ? `IR r = ${modFmtSigned(r.target_IR_Mval_r, 3)}` : '', r.target_Sema_STEP1_eff != null ? `Sema = ${modFmtSigned(r.target_Sema_STEP1_eff, 3)} SD` : '', r.target_Crohn16yr_HR != null ? `CD16yr HR = ${fmtStat(r.target_Crohn16yr_HR, 2)}` : '', r.target_Wang2026_OrganClock ? `${r.target_Wang2026_OrganClock} Clock` : ''].filter(Boolean).join(' · ') || '—'
    }));
    const fullRows = [...kinRows, ...rareTbRows, ...cisRows, ...trRows];
    const allRows = fullRows.filter(r => !q || [r.cat, r.gene, r.target, r.variant, r.note].some(x => String(x || '').toUpperCase().includes(q)));
    if (subNote) subNote.innerHTML = L(
      `<b>Track-B Dual-Coding pQTLs &amp; Dhindsa 2023 Rare-Variant Collapsing (n = 50,829 WES):</b> 74 Track-B hosts carry direct cis-pQTLs; 152 carry non-pleiotropic in-gene trans-pQTLs (including <b>ZHX3 / EYA1 → GFRAL</b>, the GDF15 receptor); <b>91 Track-B hosts (345 associations; top 20 shown below)</b> &amp; <b>3 Relay Kinases (FAM20A, IRAK4, CHEK2→FLT3LG)</b> show rare LoF/damaging collapsing pQTL associations (P &lt; 10⁻⁶). Showing <b>${allRows.length} / ${fullRows.length}</b> records.`,
      `<b>Track-B 双编码 pQTL 与 Dhindsa 2023 罕见变异坍塌（n = 50,829 外显子组）：</b>74 个 Track-B 宿主携带顺式 cis-pQTL，152 个携带非多效性基因内反式 trans-pQTL（含 <b>ZHX3 / EYA1 → GFRAL</b>，即 GDF15 受体）；<b>91 个 Track-B 宿主（345 条关联，下表展示前 20 条）</b>与 <b>3 个接力激酶（FAM20A、IRAK4、CHEK2→FLT3LG）</b>具有罕见功能损伤变异血浆蛋白遗传关联（P &lt; 10⁻⁶）。当前展示 <b>${allRows.length} / ${fullRows.length}</b> 条记录。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('Evidence Class', '证据类别')}</th><th>${L('Host / Kinase', '宿主 / 激酶')}</th><th>${L('Target Plasma Protein', '关联血浆蛋白')}</th><th>${L('Variant / Model', '变异 / 模型')}</th><th class="num">β (SD)</th><th class="num">${L('Significance', '显著性')}</th><th>${L('Clinical / Mechanistic Context', '临床与机制注释')}</th></tr></thead><tbody>` +
      (allRows.length ? allRows.map(r => `<tr>
        <td><small><b>${escHtml(r.cat)}</b></small></td>
        <td>${_m14GeneBtn(r.gene, null, r.trackHint)}</td>
        <td><b>${escHtml(r.target)}</b></td>
        <td class="mono">${escHtml(r.variant)}</td>
        <td class="mono num" style="font-weight:700;color:${polColor(r.beta)};">${modFmtSigned(r.beta, 3)}</td>
        <td class="mono num">${escHtml(r.sig)}</td>
        <td><small>${escHtml(r.note)}</small></td>
      </tr>`).join('') : emptyRow(7)) + `</tbody>`;
  }

  if (provFoot) {
    const ps = M14.provenance_summary || {};
    provFoot.innerHTML = L(
      `<b>Provenance &amp; Scope Boundary:</b> ${ps.n_landmark_cohorts_ingested} open-access cohorts ingested (${ps.n_verified_files} SHA-256 verified files, ${ps.total_verified_mb} MB) + ${escHtml(ps.gencode_reference)}. Note: ${escHtml(ps.scope_boundary_deng2025)}`,
      `<b>数据溯源与透明边界：</b>已实测抓取并 SHA-256 校验 ${ps.n_landmark_cohorts_ingested} 篇开放获取血浆蛋白组附表（${ps.n_verified_files} 文件，${ps.total_verified_mb} MB）及 GENCODE v46 hg38（63,086 基因；20,036 蛋白编码基因；19,230 lncRNA）。边界声明：Deng <i>Cell</i> 2025（PMID: 39579765）属非开放获取出版且其 GitHub 仅公开分析脚本，同尺度的 UKB-PPP 53k–54k Olink 3072 数据已通过 6 篇开放获取文献附表完整覆盖。`
    );
  }
  renderMod14CausalNetworkSVG();
}

/* ==================== Module 14 Interactive Genetic pQTL Network SVG (WCAG AA + CVD-Safe + Accessible) ==================== */
function renderMod14CausalNetworkSVG() {
  const wrap = document.getElementById('mod14CausalSvgWrap');
  const M14 = window.MOD14_DATA;
  if (!wrap || !M14) return;
  const nt = document.getElementById('mod14NetTitle'), nd = document.getElementById('mod14NetDesc');
  if (nt) nt.textContent = L(
    'Interactive Candidate Genetic pQTL Network · Tier-1 Isolated Gold Loci → UKB-PPP 54k Plasma Proteins → Clinical & Drug Outcomes',
    '交互式人群遗传 pQTL 关联网络 · Tier-1 孤立 Gold 级微肽位点 → UKB-PPP 54k 血浆蛋白 → 人群临床与药物结局'
  );
  if (nd) nd.textContent = L(
    'Click (or press Enter/Space on) any Gold SEP locus on the left to open its dossier, or any plasma protein in the middle to filter the table below. Edge thickness scales with −log₁₀ P; edge color encodes β direction (terracotta β > 0, sapphire β < 0). Putative genetic associations; colocalization & perturbation pending.',
    '点击（或按 Enter/Space）左侧任意 Gold 级微肽位点可打开完整微肽档案，点击中间血浆蛋白可按蛋白筛选下表。连线粗细编码 −log₁₀ P，颜色编码 β 方向（赤陶红 β > 0，深蓝 β < 0）。注：单变异 pQTL 属遗传关联证据，待共定位与功能扰动验证。'
  );

  const raw = (M14.pillar3_pqtl_firewall.tier1_isolated_pqtls || []).filter(r => r.is_gold && r.pqtl_type === 'trans' && r.n_target_clinical_links >= 1);
  // Select curated flagship subset (up to 10 edges, prioritizing 1 flagship per Gold locus first so LINC01116, LINC02987, LINC00511, MEG3, CASC19, DLEU1, DLEU2 are all represented!)
  const priority = ['LINC02987', 'LINC01116', 'LINC00511', 'MEG3', 'CASC19', 'DLEU1', 'DLEU2', 'LINC01270', 'PRKCQ-AS1'];
  const sorted = [...raw].sort((a, b) => {
    const ia = priority.indexOf(a.sep_symbol), ib = priority.indexOf(b.sep_symbol);
    if (ia !== ib) return (ia < 0 ? 99 : ia) - (ib < 0 ? 99 : ib);
    if (a.dist_to_sep_gene_bp !== b.dist_to_sep_gene_bp) return a.dist_to_sep_gene_bp - b.dist_to_sep_gene_bp;
    return Number(b.neg_log10_p) - Number(a.neg_log10_p);
  });

  const seen = new Set(), edges = [], perSep = {};
  // Pass 1: top 1 flagship bridge per Gold locus
  for (const r of sorted) {
    if (perSep[r.sep_symbol]) continue;
    const k = r.sep_symbol + '|' + r.target_protein;
    seen.add(k); perSep[r.sep_symbol] = 1;
    edges.push(r);
    if (edges.length >= 10) break;
  }
  // Pass 2: fill remaining up to 10 edges (max 2 per Gold locus)
  if (edges.length < 10) {
    for (const r of sorted) {
      const k = r.sep_symbol + '|' + r.target_protein;
      if (seen.has(k) || (perSep[r.sep_symbol] || 0) >= 2) continue;
      seen.add(k); perSep[r.sep_symbol] = (perSep[r.sep_symbol] || 0) + 1;
      edges.push(r);
      if (edges.length >= 10) break;
    }
  }

  // CVD-safe & WCAG AA (>= 6.3:1 on light tints) outcome palette + distinct dash patterns (NO red collision with β > 0!)
  const outcomes = [
    { id: 'Clock', lbl: L('Organ Aging Clocks (Wang 2026)', '器官衰老时钟（Wang 2026）'), col: '#035388', bg: '#eff6ff', dash: '8,3,2,3' },
    { id: 'IR',    lbl: L('Insulin Resistance (Kjærgaard 2026)', '胰岛素抵抗（Kjærgaard 2026）'), col: '#92400e', bg: '#fef9ec', dash: 'none' },
    { id: 'Sema',  lbl: L('Semaglutide STEP 1/2 (Maretty 2025)', '司美格鲁肽响应（Maretty 2025）'), col: '#046c4e', bg: '#ecf8f4', dash: '6,3' },
    { id: 'CD',    lbl: L("16-yr Crohn's Disease (Feng 2025)", '16 年克罗恩病（Feng 2025）'), col: '#6b21a8', bg: '#f5f0ff', dash: '2,3' }
  ];
  const outIdx = Object.fromEntries(outcomes.map((o, i) => [o.id, i]));

  // Reduce crossings: compute barycenter order for middle proteins based on connected outcomes, then order left SEPs by their connected proteins
  const getOuts = e => {
    const o = [];
    if (e.target_Wang2026_OrganClock) o.push('Clock');
    if (e.target_IR_Mval_r != null) o.push('IR');
    if (e.target_Sema_STEP1_eff != null) o.push('Sema');
    if (e.target_Crohn16yr_HR != null) o.push('CD');
    return o;
  };
  const protList = [...new Set(edges.map(e => e.target_protein))];
  const protBary = p => {
    const pe = edges.filter(x => x.target_protein === p);
    const oids = [...new Set(pe.flatMap(getOuts))];
    if (!oids.length) return 1.5;
    return oids.reduce((s, id) => s + outIdx[id], 0) / oids.length;
  };
  const prots = [...protList].sort((a, b) => protBary(a) - protBary(b) || a.localeCompare(b));
  const protRank = Object.fromEntries(prots.map((p, i) => [p, i]));

  const sepList = [...new Set(edges.map(e => e.sep_symbol))];
  const sepBary = s => {
    const se = edges.filter(x => x.sep_symbol === s);
    return se.reduce((acc, e) => acc + protRank[e.target_protein], 0) / Math.max(1, se.length);
  };
  const seps = [...sepList].sort((a, b) => sepBary(a) - sepBary(b));

  const W = 1080, topY = 64, legendH = 54;
  const contentH = Math.max(350, prots.length * 42 + 40);
  const H = topY + contentH + legendH;
  const xL = 18, wL = 258, xM = 420, wM = 232, xR = 794, wR = 268;
  const yMap = (arr, top = topY + 14, bot = topY + contentH - 22) =>
    Object.fromEntries(arr.map((k, i) => [k, arr.length === 1 ? (top + bot) / 2 : top + i * (bot - top) / (arr.length - 1)]));
  const yS = yMap(seps), yP = yMap(prots), yO = yMap(outcomes.map(o => o.id), topY + 42, topY + contentH - 50);

  // Domain-normalized edge width scaling across displayed -log10 P and |beta|
  const nlps = edges.map(e => Number(e.neg_log10_p || 10));
  const minNlp = Math.min(...nlps), maxNlp = Math.max(...nlps);
  const nlpSpan = Math.max(1, maxNlp - minNlp);
  const betas = edges.map(e => Math.abs(Number(e.beta || 0)));
  const maxBeta = Math.max(0.05, ...betas);

  const svgParts = [];
  svgParts.push(`<defs>
    <filter id="m14NodeShadow" x="-12%" y="-25%" width="124%" height="165%"><feDropShadow dx="0" dy="2" stdDeviation="3" flood-color="#13202a" flood-opacity="0.08"/></filter>
    <style>
      .m14-edge{transition:stroke-opacity .18s ease,stroke-width .18s ease}
      .m14-edge:hover{stroke-opacity:1!important}
      .m14-click{cursor:pointer}
      .m14-click:hover rect:first-of-type,.m14-click:focus-visible rect:first-of-type{stroke-width:2.4px}
      .m14-click:focus-visible{outline:none}
    </style>
  </defs>`);

  // Column header pills (generous padding so ZH never grazes pill corners!)
  svgParts.push(`<g><rect x="${xL}" y="10" width="${wL}" height="30" rx="10" fill="#fdf2ee" stroke="rgba(181,56,18,0.22)"/><text x="${xL + wL / 2}" y="26" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="700" fill="#9a2c10">${escHtml(L('Gold Track-A Loci (Tier-1, ≥25 kb to PC)', 'Gold 非编码微肽位点（Tier-1，距编码基因 ≥25 kb）'))}</text></g>`);
  svgParts.push(`<g><rect x="${xM}" y="10" width="${wM}" height="30" rx="10" fill="#ecf8f4" stroke="rgba(4,108,78,0.22)"/><text x="${xM + wM / 2}" y="26" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="700" fill="#046c4e">${escHtml(L('UKB-PPP 54k Plasma Proteins', 'UKB-PPP 54k 反式关联血浆蛋白'))}</text></g>`);
  svgParts.push(`<g><rect x="${xR}" y="10" width="${wR}" height="30" rx="10" fill="#f1f5f9" stroke="#cbd5e1"/><text x="${xR + wR / 2}" y="26" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="700" fill="#1e293b">${escHtml(L('Human Clinical & Drug Outcomes', '人群临床 / 药物 / 衰老结局'))}</text></g>`);

  // Edges L -> M and M -> R (ALL edges carry rich tooltips!)
  for (const e of edges) {
    const y1 = yS[e.sep_symbol], y2 = yP[e.target_protein];
    const betaNum = Number(e.beta || 0);
    const nlpNum = Number(e.neg_log10_p || 10);
    const col = betaNum >= 0 ? '#b53812' : '#035388';
    // Meaningful linear stroke scaling [1.6, 5.2] px combining -log10 P (70%) and |beta| (30%)
    const nlpNorm = (nlpNum - minNlp) / nlpSpan;
    const betaNorm = Math.min(1, Math.abs(betaNum) / maxBeta);
    const sw = 1.6 + (0.7 * nlpNorm + 0.3 * betaNorm) * 3.6;
    const op = 0.56 + 0.34 * betaNorm;
    const lmTip = `${e.sep_symbol} (${e.rsID}) → ${e.target_protein}: β = ${modFmtSigned(betaNum, 3)} SD/allele, −log₁₀ P = ${fmtStat(nlpNum, 2)}`;
    svgParts.push(`<path class="m14-edge" d="M ${xL + wL} ${y1} C ${xL + wL + 72} ${y1}, ${xM - 72} ${y2}, ${xM} ${y2}" fill="none" stroke="${col}" stroke-width="${sw.toFixed(2)}" stroke-opacity="${op.toFixed(2)}" stroke-linecap="round"><title>${escHtml(lmTip)}</title></path>`);

    const outs = getOuts(e);
    for (const oid of outs) {
      const oObj = outcomes.find(x => x.id === oid);
      let detail = '';
      if (oid === 'IR') detail = `Insulin Resistance (Kjærgaard 2026): r = ${modFmtSigned(e.target_IR_Mval_r, 3)}`;
      else if (oid === 'Sema') detail = `Semaglutide STEP 1/2 (Maretty 2025): ${modFmtSigned(e.target_Sema_STEP1_eff, 3)} SD`;
      else if (oid === 'CD') detail = `16-yr Pre-Diagnostic Crohn's Disease (Feng 2025): HR = ${fmtStat(e.target_Crohn16yr_HR, 2)}`;
      else if (oid === 'Clock') detail = `Organ Aging Clock (Wang 2026): ${e.target_Wang2026_OrganClock}`;
      const mrTip = `${e.target_protein} → ${oObj.lbl} · ${detail}`;
      const dashAttr = oObj.dash !== 'none' ? ` stroke-dasharray="${oObj.dash}"` : '';
      svgParts.push(`<path class="m14-edge" d="M ${xM + wM} ${y2} C ${xM + wM + 68} ${y2}, ${xR - 68} ${yO[oid]}, ${xR} ${yO[oid]}" fill="none" stroke="${oObj.col}" stroke-width="2.1" stroke-opacity="0.72"${dashAttr} stroke-linecap="round"><title>${escHtml(mrTip)}</title></path>`);
    }
  }

  // Left Gold SEP Nodes (clickable + keyboard Enter/Space accessible, showing PC distance range across multi-SNP loci!)
  for (const s of seps) {
    const sEdges = edges.filter(x => x.sep_symbol === s);
    const pcDists = sEdges.map(x => Number(x.dist_to_nearest_pc_bp || 0)).filter(n => n > 0);
    const minD = Math.min(...pcDists), maxD = Math.max(...pcDists);
    const pcLbl = (pcDists.length > 1 && Math.abs(maxD - minD) >= 1000)
      ? `${L('PC', '距编码')} ${_m14Dist(minD)}–${_m14Dist(maxD)}`
      : `${L('PC', '距编码')} ${_m14Dist(minD || sEdges[0].dist_to_nearest_pc_bp)}`;
    const y = yS[s];
    const hit = findAtlasPeptide(s, sEdges[0].sep_ensg, 'Track-A');
    const ensg = hit ? hit.ensg : (sEdges[0].sep_ensg || '');
    const aria = L(`Inspect ${s} micropeptide dossier (${pcLbl})`, `查看 ${s} 微肽档案（${pcLbl}）`);
    svgParts.push(`<g class="m14-node m14-click" data-id="${escHtml(ensg)}" role="button" tabindex="0" aria-label="${escHtml(aria)}" onkeydown="if(event.key==='Enter'||event.key===' '){event.preventDefault();this.dispatchEvent(new MouseEvent('click',{bubbles:true}));}" filter="url(#m14NodeShadow)"><title>${escHtml(aria)}</title><rect x="${xL}" y="${y - 16}" width="${wL}" height="32" rx="9" fill="#ffffff" stroke="#b53812" stroke-width="1.4"/><rect x="${xL}" y="${y - 16}" width="5" height="32" rx="2.5" fill="#b53812"/><text x="${xL + 14}" y="${y + 1}" dominant-baseline="middle" font-size="12" font-weight="800" font-style="italic" fill="#8f2219">${escHtml(s)}</text><text x="${xL + wL - 10}" y="${y + 1}" text-anchor="end" dominant-baseline="middle" font-size="10.5" fill="#475569">${escHtml(pcLbl)}</text></g>`);
  }

  // Middle Plasma Protein Nodes (interactive: click/Enter filters Module 14 table to this protein!)
  for (const p of prots) {
    const e = edges.find(x => x.target_protein === p);
    const y = yP[p];
    const aria = L(`Filter Tier-1 pQTL table by plasma protein ${p} (−log₁₀ P = ${fmtStat(e.neg_log10_p, 1)})`, `按血浆蛋白 ${p} 筛选 Tier-1 pQTL 表（−log₁₀ P = ${fmtStat(e.neg_log10_p, 1)}）`);
    svgParts.push(`<g class="m14-node m14-click" role="button" tabindex="0" aria-label="${escHtml(aria)}" onclick="filterMod14ByProtein('${escHtml(p)}')" onkeydown="if(event.key==='Enter'||event.key===' '){event.preventDefault();filterMod14ByProtein('${escHtml(p)}');}" filter="url(#m14NodeShadow)"><title>${escHtml(aria)}</title><rect x="${xM}" y="${y - 15}" width="${wM}" height="30" rx="9" fill="#ffffff" stroke="#046c4e" stroke-width="1.35"/><rect x="${xM}" y="${y - 15}" width="5" height="30" rx="2.5" fill="#046c4e"/><text x="${xM + 14}" y="${y + 1}" dominant-baseline="middle" font-size="12" font-weight="800" fill="#04523b">${escHtml(p)}</text><text x="${xM + wM - 10}" y="${y + 1}" text-anchor="end" dominant-baseline="middle" font-size="10.5" fill="#475569">−log₁₀P ${fmtStat(e.neg_log10_p, 1)}</text></g>`);
  }

  // Right Outcome Nodes (ALL 4 pass WCAG AA >= 6.3:1!)
  for (const o of outcomes) {
    const y = yO[o.id];
    svgParts.push(`<g filter="url(#m14NodeShadow)"><title>${escHtml(o.lbl)}</title><rect x="${xR}" y="${y - 20}" width="${wR}" height="40" rx="10" fill="${o.bg}" stroke="${o.col}" stroke-width="1.6"/><text x="${xR + wR / 2}" y="${y + 1}" text-anchor="middle" dominant-baseline="middle" font-size="11.8" font-weight="800" fill="${o.col}">${escHtml(o.lbl)}</text></g>`);
  }

  // Explicit Bilingual SVG Footer Legend Bar
  const ly = topY + contentH + 6;
  svgParts.push(`<g>
    <rect x="${xL}" y="${ly}" width="${W - 36}" height="40" rx="8" fill="#faf9f6" stroke="#dfe3e8"/>
    <line x1="${xL + 14}" y1="${ly + 14}" x2="${xL + 38}" y2="${ly + 14}" stroke="#b53812" stroke-width="3" stroke-linecap="round"/>
    <text x="${xL + 44}" y="${ly + 15}" dominant-baseline="middle" font-size="11" font-weight="600" fill="#13202a">${escHtml(L('β > 0 (positive trans-pQTL)', 'β > 0（正向反式 pQTL）'))}</text>
    <line x1="${xL + 205}" y1="${ly + 14}" x2="${xL + 229}" y2="${ly + 14}" stroke="#035388" stroke-width="3" stroke-linecap="round"/>
    <text x="${xL + 235}" y="${ly + 15}" dominant-baseline="middle" font-size="11" font-weight="600" fill="#13202a">${escHtml(L('β < 0 (inverse trans-pQTL)', 'β < 0（负向反式 pQTL）'))}</text>
    <line x1="${xL + 395}" y1="${ly + 14}" x2="${xL + 419}" y2="${ly + 14}" stroke="#475569" stroke-width="1.6" stroke-linecap="round"/>
    <line x1="${xL + 425}" y1="${ly + 14}" x2="${xL + 449}" y2="${ly + 14}" stroke="#475569" stroke-width="4.8" stroke-linecap="round"/>
    <text x="${xL + 457}" y="${ly + 15}" dominant-baseline="middle" font-size="11" font-weight="600" fill="#13202a">${escHtml(L(`Width ∝ −log₁₀ P (${fmtStat(minNlp, 1)}–${fmtStat(maxNlp, 1)}) & |β|`, `线宽 ∝ −log₁₀ P（${fmtStat(minNlp, 1)}–${fmtStat(maxNlp, 1)}）与 |β|`))}</text>
    <text x="${xL + 14}" y="${ly + 31}" dominant-baseline="middle" font-size="10.5" fill="#475569">${escHtml(L(`Showing curated subset of ${edges.length} flagship Gold trans-pQTLs (of 56 Tier-1 associations). PC = distance to nearest GENCODE v46 protein-coding gene. Right edges use distinct dash patterns per outcome.`, `展示 56 条 Tier-1 关联中精选的 ${edges.length} 条 Gold 级旗舰反式 pQTL。PC = 距最近 GENCODE v46 蛋白编码基因距离；右侧连线以不同虚线样式区分临床结局。`))}</text>
  </g>`);

  const svgAria = L('Candidate genetic pQTL network linking Gold non-coding micropeptide loci to UKB-PPP 54k plasma proteins and clinical outcomes', '连接 Gold 级非编码微肽位点、UKB-PPP 54k 血浆蛋白与临床结局的人群遗传 pQTL 关联网络图');
  wrap.innerHTML = `<svg role="img" aria-label="${escHtml(svgAria)}" viewBox="0 0 ${W} ${H}" style="width:100%;min-width:760px;max-width:1120px;height:auto;display:block;margin:4px auto 0;font-family:inherit;">${svgParts.join('')}</svg>`;
}

/* ==================== #evoregen: Module 15 (ENCODE Chromatin Lock, PRC2 BivProm2, AlphaGenome, Three-Way) ==================== */
function downloadMod15ThreeWayCsv() {
  const M15 = window.MOD15_DATA; if (!M15) return;
  const rows = M15.pillar4_threeway_bivprom2_plasma_bridges || [];
  if (rows.length && typeof exportCSV === 'function') exportCSV(rows, Object.keys(rows[0]), 'evocardiogi_mod15_threeway_bivprom2_plasma_bridges_v2_3');
  else if (rows.length) {
    const cols = Object.keys(rows[0]);
    _saveBlob('evocardiogi_mod15_threeway_bivprom2_plasma_bridges_v2_3.csv', [cols.join(','), ...rows.map(r => cols.map(c => JSON.stringify(r[c] ?? '')).join(','))].join('\n'));
  }
}

function downloadMod15EncodePqtlCsv() {
  const M15 = window.MOD15_DATA; if (!M15) return;
  const rows = M15.pillar3_tier1_pqtl_chromatin || [];
  if (rows.length && typeof exportCSV === 'function') exportCSV(rows, Object.keys(rows[0]), 'evocardiogi_mod15_tier1_pqtl_encode_chromatin_v2_3');
  else if (rows.length) {
    const cols = Object.keys(rows[0]);
    _saveBlob('evocardiogi_mod15_tier1_pqtl_encode_chromatin_v2_3.csv', [cols.join(','), ...rows.map(r => cols.map(c => JSON.stringify(r[c] ?? '')).join(','))].join('\n'));
  }
}

// CVD-safe chromatin badges (Terracotta-amber vs Sapphire-blue vs Violet vs Slate) + scientifically accurate Chinese translation!
function _m15Badge(st) {
  const m = {
    Fetal_Locked_Postnatal_Closed: ['#fdf2ee', '#9a2c10', 'rgba(181,56,18,0.28)', L('🔒 Postnatal-Closed', '🔒 胎期开放·出生后闭锁')],
    Adult_Gained_Postnatal_Open:   ['#eff6ff', '#035388', 'rgba(3,83,136,0.28)',  L('🔓 Postnatal-Open', '🔓 成人期新开放')],
    Constitutive_Open:             ['#f5f0ff', '#6b21a8', 'rgba(107,33,168,0.28)', L('◎ Constitutive Open', '◎ 持续开放')],
    Constitutive_Closed:           ['#f1f5f9', '#475569', '#cbd5e1',             L('○ Closed', '○ 持续关闭')]
  }[st] || ['#f1f5f9', '#475569', '#cbd5e1', st || '—'];
  return `<span style="background:${m[0]};color:${m[1]};border:1px solid ${m[2]};padding:2px 7px;border-radius:6px;font-size:11px;font-weight:700;white-space:nowrap;">${m[3]}</span>`;
}

function _m15HumanizeGroup(g) {
  const map = {
    TrackA_All_265:                ['Track-A All (265 hosts)', 'Track-A 全部（265 宿主）'],
    TrackA_Gold_110:               ['Track-A Gold (110 hosts)', 'Track-A Gold（110 宿主）'],
    TrackB_All_993:                ['Track-B All (993 hosts)', 'Track-B 全部（993 宿主）'],
    TrackB_All_993_Unbiased:       ['Track-B All (993 hosts; 991 PC-mapped)', 'Track-B 全部（993 宿主；991 映射）'],
    TrackB_Tier1_Mammalian:        ['Track-B Tier-1 Mammalian', 'Track-B Tier-1 哺乳类保守'],
    EvoCardioGI_Relay_Kinases_35:  ['Relay Kinases (35)', '接力激酶（35）'],
    EvoCardioGI_Effectors_43:      ['Downstream Effectors (43)', '下游效应蛋白（43）'],
    ROT_Human_hg38_BivProm2_1614:  ['Human hg38 PRC2 BivProm2 (1,614)', '人类 hg38 PRC2 BivProm2（1,614）'],
    ROT_Vertebrate_BivProm2_171:   ['Vertebrate Conserved BivProm2 (171)', '脊椎动物保守 BivProm2（171）'],
    ROT_CardiacClosing_BivProm2_117: ['Cardiac-Closing BivProm2 (117)', '心脏出生后闭锁 BivProm2（117）'],
    ROT_Top24_SharpestClosing:     ['Top-24 Sharpest Cardiac-Closing', 'Top-24 最强心脏闭锁']
  };
  return map[g] ? L(map[g][0], map[g][1]) : String(g || '').replace(/^ROT_/, '').replace(/_/g, ' ');
}

function renderMod15EvoRegenTab() {
  translateStaticControls();
  const M15 = window.MOD15_DATA; if (!M15) return;
  const kpiEl = document.getElementById('mod15KpiGrid');
  const tbl = document.getElementById('mod15DynamicTable');
  const subNote = document.getElementById('mod15SubNote');
  const modeSel = document.getElementById('mod15ViewMode');
  const qEl = document.getElementById('mod15Search');
  if (!kpiEl || !tbl) return;
  const mode = (modeSel && modeSel.value) ? modeSel.value : 'threeway';
  const q = (qEl && qEl.value) ? qEl.value.trim().toUpperCase() : '';
  const K = M15.kpi_headline || {};

  // Single source of truth synced with figs[19] (no ROT_EvoRegen jargon!)
  const tF = document.getElementById('mod15FigTitle'), dF = document.getElementById('mod15FigDesc');
  const tS = document.getElementById('mod15StudioTitle'), dS = document.getElementById('mod15StudioDesc');
  if (tF && figs[19]) tF.textContent = L(figs[19].en_t, figs[19].zh_t);
  if (dF) dF.textContent = L(
    'Computed from 46 human hg38 ENCODE Fetal vs. Adult DNase-seq BEDs (6 organs), 1,614 native hg38 PRC2 BivProm2 promoters & 56 Tier-1 UKB-PPP pQTLs. Panel c red lollipops + ★ denote Gold Track-A status (independent of β sign); Panel d (Tier-1) denotes Evolutionary Tier-1. Click image to zoom.',
    '实时计算自 46 套人类 hg38 ENCODE 胎期对比成人期六器官 DNase-seq 峰、1,614 个原生 hg38 PRC2 BivProm2 启动子及 56 条 Tier-1 UKB-PPP pQTL。注：图 c 红色棒图与 ★ 标记 Gold 级 Track-A（与 β 正负号无关）；图 d Tier-1 指哺乳类保守演化层级。点击图片放大预览。'
  );
  if (tS) tS.textContent = L('Module 15 Interactive Explorer · Heart-vs-Liver Postnatal Chromatin Lock, PRC2 Orthogonality & Three-Way Bridges', '模块 15 交互工作台 · 人类心-肝出生后染色质锁、PRC2 双价启动子正交性与三维桥梁');
  if (dS) dS.textContent = L('Filter across 4 audited epigenetic pillars (including all 29 AlphaGenome predicted enhancer/promoter loci in Pillar II); click any host symbol to open its dossier.', '切换四大已核查表观遗传支柱（支柱 II 完整展示全部 29 个 AlphaGenome 预测增强子/启动子近邻位点）；点击任意宿主符号打开微肽档案。');
  const b1 = document.getElementById('btnMod15ThreeWayCsv'), b2 = document.getElementById('btnMod15EncodeCsv');
  if (b1) b1.textContent = L('Three-Way Bridges CSV (29)', '导出三维桥梁 CSV (29)');
  if (b2) b2.textContent = L('ENCODE pQTL CSV (56)', '导出 ENCODE pQTL CSV (56)');

  const kpis = [
    { v: 'OR 48.2×', l: L('Heart vs. Liver Postnatal Chromatin Lock', '心脏对比肝脏出生后染色质闭锁'), s: L('Track-A Heart 17:6 Postnatal-Closed vs. Liver 34:2 Postnatal-Open (P = 4.64 × 10⁻⁸)', 'Track-A 心脏 17:6 胎期开放·出生后闭锁对比肝脏 34:2 成人新开放（P = 4.64 × 10⁻⁸）'), c: COL_POS },
    { v: `OR ${fmtStat(K.bivprom2_trackB_hg38_or, 3)}`, l: L('PRC2 BivProm2 Orthogonality', 'PRC2 双价启动子正交耗竭'), s: L('Track-B 25/991 vs. 79.7 expected in hg38 BivProm2 (q = 1.7 × 10⁻¹²)', 'Track-B 在 1,614 个人类原生 BivProm2 呈 3.5× 耗竭（25/991，q = 1.7 × 10⁻¹²）'), c: COL_VIO },
    { v: `${K.tier1_pqtl_in_encode_dnase_n}/${K.tier1_pqtl_total_n}`, l: L('Tier-1 pQTLs in ENCODE DNase', 'Tier-1 pQTL 命中 ENCODE 开放峰'), s: L('48.2% of isolated SEP pQTL SNPs sit in active human DNase (±500 bp)', '48.2% 孤立非编码微肽哨兵变异直接落入人类 DNase 开放峰（±500 bp）'), c: COL_OK },
    { v: `${K.trackB_bivprom2_overlap_n} Bridges`, l: L('Rare Three-Way BivProm2 × SEP', '罕见 PRC2 × 微肽 × 血浆三维桥梁'), s: L(`${K.trackB_bivprom2_plasma_detected_n} detected in plasma · Top-24 Cardiac Locks GAS1 (+0.36 Sema) & PITX2`, `${K.trackB_bivprom2_plasma_detected_n} 个已在人血浆检出 · 含 Top-24 心脏闭锁基因 GAS1（+0.36 Sema）与 PITX2`), c: COL_NEG }
  ];
  kpiEl.innerHTML = kpis.map(k => `<div class="kpi-card" style="border-top:3px solid ${k.c};"><div class="kpi-val" style="color:${k.c};">${k.v}</div><div class="kpi-lbl">${k.l}</div><div class="kpi-sub">${k.s}</div></div>`).join('');

  if (mode === 'threeway') {
    const allRows = M15.pillar4_threeway_bivprom2_plasma_bridges || [];
    const rows = allRows.filter(r => !q || [r.symbol, r.bivprom2_tiers, r.heart_chromatin_state, r.liver_chromatin_state, r.detected_plasma_platforms].some(x => String(x || '').toUpperCase().includes(q)));
    if (subNote) subNote.innerHTML = L(
      `<b>29 Rare Three-Way Bridges:</b> Dual-coding Track-B hosts that simultaneously carry EvoRegen PRC2 BivProm2 developmental chromatin locks AND encode secreted non-canonical SEPs (<b>${K.trackB_bivprom2_plasma_detected_n}/29</b> detected in human plasma; <b>GAS1</b> is a Top-24 sharpest cardiac-closing locus upregulated by Semaglutide +0.36 SD; <b>SHD</b> &amp; <b>NLGN4X</b> are fetal-open/postnatally closed in Heart yet adult-gained open in Liver; note canonical TSS BivProm2 lock vs. ±2.5 kb sORF window can differ on GAS1/PITX2). Showing <b>${rows.length} / ${allRows.length}</b> bridges.`,
      `<b>29 个罕见三维跨界桥梁：</b>同时受跨物种再生图谱（EvoRegen）PRC2 BivProm2 发育锁控制、且编码分泌微肽的 Track-B 双编码宿主（其中 <b>${K.trackB_bivprom2_plasma_detected_n}/29</b> 已在人血浆蛋白组中被检出；<b>GAS1</b> 同属 Top-24 最强心脏闭锁基因且受司美格鲁肽上调 +0.36 SD；<b>SHD</b> 与 <b>NLGN4X</b> 呈现「心胎期开放·出生后闭锁 / 肝成人新开放」反转；注 GAS1/PITX2 经典启动子 BivProm2 锁与 ±2.5 kb sORF 窗口可能不同）。当前展示 <b>${rows.length} / ${allRows.length}</b> 条桥梁。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('Host Gene', '宿主基因')}</th><th>${L('PRC2 BivProm2 Tiers', 'PRC2 BivProm2 层级')}</th><th>${L('Heart ENCODE', '人类心脏染色质')}</th><th>${L('Liver ENCODE', '人类肝脏染色质')}</th><th>${L('Plasma Platforms', '人血浆检出平台')}</th><th class="num">${L('Domains', '表型域')}</th><th class="num">${L('Sema STEP1 (SD)', '司美格鲁肽 (SD)')}</th><th class="num">${L('Dir A r / Dir B r', '方向 A r / 方向 B r')}</th></tr></thead><tbody>` +
      (rows.length ? rows.map(r => `<tr>
        <td>${_m14GeneBtn(r.symbol, null, 'Track-B')}</td>
        <td><small><b>${escHtml(r.bivprom2_tiers)}</b></small></td>
        <td>${_m15Badge(r.heart_chromatin_state)}</td>
        <td>${_m15Badge(r.liver_chromatin_state)}</td>
        <td><small>${escHtml(r.detected_plasma_platforms === 'None (Blind Spot)' ? L('None (Blind Spot)', '无（盲区）') : r.detected_plasma_platforms)}</small></td>
        <td class="mono num" style="font-weight:700;">${r.n_pop_domains}/6</td>
        <td class="mono num" style="color:${r.sema_step1_eff != null ? COL_OK : COL_SUB};font-weight:${r.sema_step1_eff != null ? '700' : '400'};">${r.sema_step1_eff != null ? modFmtSigned(r.sema_step1_eff, 3) : '—'}</td>
        <td class="mono num">${r.dirA_r != null ? modFmtSigned(r.dirA_r, 3) : '—'} / ${r.dirB_r != null ? modFmtSigned(r.dirB_r, 3) : '—'}</td>
      </tr>`).join('') : emptyRow(8)) + `</tbody>`;
  } else if (mode === 'tier1_encode') {
    const allRows = M15.pillar3_tier1_pqtl_chromatin || [];
    const rows = allRows.filter(r => !q || [r.sep_symbol, r.rsID, r.target_protein, r.snp_in_encode_adult_dnase, r.snp_in_encode_fetal_dnase, fmtOrganList(r.snp_in_encode_adult_dnase), fmtOrganList(r.snp_in_encode_fetal_dnase)].some(x => String(x || '').toUpperCase().includes(q)));
    if (subNote) subNote.innerHTML = L(
      `<b>Human ENCODE DNase-seq Fine Annotation of all 56 Tier-1 UKB-PPP pQTLs (±500 bp):</b> <b>27/56 (48.2%)</b> sentinel SNPs directly intersect human Fetal or Adult open-chromatin peaks (e.g., Gold <b>LINC00511 rs11653006 → GHRL</b> sits inside an Adult Human Heart DNase peak; <b>MEG3</b> sORF is fetal-open/postnatally closed in Heart &amp; constitutive-open in Liver; <b>LINC02987 → GIP</b> sORF is adult-gained open in Liver). Showing <b>${rows.length} / ${allRows.length}</b> associations.`,
      `<b>全部 56 条 Tier-1 UKB-PPP pQTL 哨兵变异的人类 ENCODE 开放染色质精细注释（±500 bp）：</b><b>27/56（48.2%）</b>直接位于胎期或成人期人类 DNase 开放调控峰内（如 Gold <b>LINC00511 rs11653006 → GHRL</b> 直接位于成人人类心脏开放峰内；<b>MEG3</b> 微肽启动子呈心胎期开放·出生后闭锁 / 肝持续开放；<b>LINC02987 → GIP</b> 微肽在肝脏出生后新开放）。当前展示 <b>${rows.length} / ${allRows.length}</b> 条关联。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('SEP Host', '微肽宿主')}</th><th>${L('rsID → Target', '变异 → 血浆蛋白')}</th><th class="num">−log₁₀ <i>P</i></th><th>${L('SNP in Adult ENCODE DNase', '变异命中成人 ENCODE 峰')}</th><th>${L('SNP in Fetal ENCODE DNase', '变异命中胎期 ENCODE 峰')}</th><th>${L('Heart sORF State', '心脏微肽染色质状态')}</th><th>${L('Liver sORF State', '肝脏微肽染色质状态')}</th></tr></thead><tbody>` +
      (rows.length ? rows.map(r => `<tr>
        <td>${_m14GeneBtn(r.sep_symbol, null, 'Track-A')}${r.is_gold ? ' <span class="gold">Gold</span>' : ''}</td>
        <td class="mono">${escHtml(r.rsID)} → <b>${escHtml(r.target_protein)}</b></td>
        <td class="mono num" style="font-weight:700;">${fmtStat(r.neg_log10_p, 2)}</td>
        <td><small style="color:${r.snp_in_encode_adult_dnase && r.snp_in_encode_adult_dnase !== 'None' ? COL_OK : COL_SUB};font-weight:${r.snp_in_encode_adult_dnase && r.snp_in_encode_adult_dnase !== 'None' ? '700' : '400'};">${escHtml(fmtOrganList(r.snp_in_encode_adult_dnase))}</small></td>
        <td><small style="color:${r.snp_in_encode_fetal_dnase && r.snp_in_encode_fetal_dnase !== 'None' ? COL_NEG : COL_SUB};">${escHtml(fmtOrganList(r.snp_in_encode_fetal_dnase))}</small></td>
        <td>${_m15Badge(r.sep_heart_chromatin_state)}</td>
        <td>${_m15Badge(r.sep_liver_chromatin_state)}</td>
      </tr>`).join('') : emptyRow(7)) + `</tbody>`;
  } else if (mode === 'chromatin_organs') {
    const allRows = M15.pillar1_encode_chromatin_dynamics.organ_summary || [];
    const rows = allRows.filter(r => !q || [r.organ, fmtOrgan(r.organ), r.group, _m15HumanizeGroup(r.group)].some(x => String(x || '').toUpperCase().includes(q)));
    if (subNote) subNote.innerHTML = L(
      `<b>6-Organ Human Fetal vs. Adult ENCODE DNase Dynamics (±2.5 kb around sORF):</b> Non-regenerative Heart is the only organ showing a net postnatal closing lock on Track-A SEPs (0.35× Adult:Fetal ratio, 6 vs. 17), contrasting with regenerative Liver (17× Adult:Fetal ratio, 34 vs. 2; exact Fisher <b>OR = 48.2, P = 4.64 × 10⁻⁸</b>). <i>ENCODE depth note:</i> Merged Adult/Fetal BED pools differ across organs (Heart 0.92× vs. Liver 2.31× total peaks); interpret unadjusted ratios alongside organ-level baseline accessibility. Showing <b>${rows.length} / ${allRows.length}</b> rows.`,
      `<b>人类六器官胎期对比成人期 ENCODE DNase 动态表（sORF ±2.5 kb）：</b>非再生心脏是全部六个器官中唯一对 Track-A 微肽呈现出生后净闭锁的器官（成人新开放:出生后闭锁 = 6:17 = 0.35×），与再生肝脏形成鲜明对比（34:2 = 17×，精确 Fisher 检验 <b>OR = 48.2，P = 4.64 × 10⁻⁸</b>）。<i>测序深度提示：</i>ENCODE 成人/胎期合并峰总数在各器官间存在基线差异（心脏 0.92× 对比肝脏 2.31×），解读时请结合各器官全基因组开放基线。当前展示 <b>${rows.length} / ${allRows.length}</b> 行。`
    );
    tbl.innerHTML = `<thead><tr><th>${L('Organ', '器官')}</th><th>${L('EvoCardioGI Group', '微肽分组')}</th><th class="num">${L('Fetal Open %', '胎期开放')}</th><th class="num">${L('Adult Open %', '成人开放')}</th><th class="num">${L('Postnatal-Closed (Fetal Open)', '胎期开放·出生后闭锁')}</th><th class="num">${L('Postnatal-Open (Adult Gained)', '成人期新开放')}</th><th class="num">${L('Constitutive Open', '持续开放')}</th><th class="num">${L('Open / Lock Ratio', '新开放 / 闭锁比')}</th></tr></thead><tbody>` +
      (rows.length ? rows.map(r => `<tr>
        <td><b>${escHtml(fmtOrgan(r.organ))}</b></td>
        <td>${escHtml(_m15HumanizeGroup(r.group))}</td>
        <td class="mono num">${fmtStat(r.fetal_any_pct, 1)}% (${r.fetal_any_n})</td>
        <td class="mono num">${fmtStat(r.adult_any_pct, 1)}% (${r.adult_any_n})</td>
        <td class="mono num" style="color:${COL_POS};font-weight:700;">${r.fetal_locked_closed_n} (${fmtStat(r.fetal_locked_closed_pct, 1)}%)</td>
        <td class="mono num" style="color:${COL_NEG};font-weight:700;">${r.adult_gained_open_n} (${fmtStat(r.adult_gained_open_pct, 1)}%)</td>
        <td class="mono num">${r.constitutive_open_n} (${fmtStat(r.constitutive_open_pct, 1)}%)</td>
        <td class="mono num" style="font-weight:800;color:${r.postnatal_open_to_lock_ratio < 1 ? COL_POS : COL_OK};">${fmtRatio(r.postnatal_open_to_lock_ratio)}</td>
      </tr>`).join('') : emptyRow(8)) + `</tbody>`;
  } else {
    // Pillar II: PRC2 BivProm2 10,000-perm tests (FIXING IMPOSSIBLE OR=0.000 [0.81-231.4] CIs!) + ALL 29 AlphaGenome predicted loci!
    const allPRows = M15.pillar2_bivprom2_enrichment || [];
    const pRows = allPRows.filter(r => !q || [r.query, _m15HumanizeGroup(r.query), r.biv_set, _m15HumanizeGroup(r.biv_set)].some(x => String(x || '').toUpperCase().includes(q)));
    const allAg = M15.alphagenome_p7g_proximal_seps || [];
    const agRows = allAg.filter(a => !q || [a.sep_symbol, a.rot_locus_id, a.rot_organ, fmtOrgan(a.rot_organ), a.rot_nearest_gene, a.rot_type].some(x => String(x || '').toUpperCase().includes(q)));

    if (subNote) subNote.innerHTML = L(
      `<b>10,000-Permutation PRC2 BivProm2 Tests (GENCODE v46 PC = 20,036; 991/993 Track-B mapped) &amp; All ${allAg.length} AlphaGenome Predicted Regulatory Loci:</b> Closest AlphaGenome predicted enhancers/promoters include <b>MIRLET7BHG</b> (769 bp from Heart NFI Enhancer ENH_Heart_01/PPARA), <b>LINC00963</b> (2.25 kb from Kidney NFI Enhancer), <b>ZIC3</b> (4.84 kb from BIV_ZIC3), <b>HOXA11-AS</b> (57.2 kb from BIV_EVX1), and <b>STC2</b> (94.0 kb from BIV_NKX2-5). <i>Zero-overlap CI policy:</i> When observed overlap = 0 (expected &lt; 0.5), exact Fisher <i>P</i> is reported and Haldane–Anscombe continuity-corrected Woolf bounds are omitted to prevent impossible intervals excluding OR = 0.`,
      `<b>10,000 次 PRC2 BivProm2 置换检验（GENCODE v46 编码背景 n = 20,036；991/993 Track-B 宿主映射）与全部 ${allAg.length} 个 AlphaGenome 预测调控元件近邻：</b>最近预测增强子/启动子包括 <b>MIRLET7BHG</b>（距心脏 ENH_Heart_01/PPARA 769 bp）、<b>LINC00963</b>（2.25 kb）、<b>ZIC3</b>（4.84 kb）、<b>HOXA11-AS</b>（57.2 kb）与 <b>STC2</b>（94.0 kb）。<i>零重叠置信区间规范：</i>当观测重叠 = 0（期望 &lt; 0.5）时，仅报告精确 Fisher <i>P</i> 值与 <code>0 observed (OR = 0)</code>，不展示排除点估计值的连续性校正 Woolf 区间。`
    );

    const permBody = pRows.length
      ? pRows.map(r => {
          const ov = Number(r.ov || 0);
          let orCell = '';
          if (ov === 0) {
            orCell = `<span style="color:${COL_SUB};">${L('0 observed (OR = 0; Fisher P = ', '0 重叠（OR = 0；Fisher P = ')}${fmtP(r.fisher_p)}${L(')', '）')}</span>`;
          } else {
            const orVal = Number(r.or);
            const lo = Number(r.ci_lo), hi = Number(r.ci_hi);
            const ciTxt = (!Number.isNaN(lo) && !Number.isNaN(hi) && lo <= orVal && orVal <= hi)
              ? ` [${fmtStat(lo, 3)}–${fmtStat(hi, 3)}]`
              : '';
            orCell = `${fmtStat(orVal, 3)}${ciTxt}`;
          }
          return `<tr>
            <td><b>${escHtml(_m15HumanizeGroup(r.query))}</b></td>
            <td>${escHtml(_m15HumanizeGroup(r.biv_set))}</td>
            <td class="mono num">${ov} / ${r.q_n}</td>
            <td class="mono num">${fmtStat(r.exp, 2)}</td>
            <td class="mono num" style="font-weight:700;color:${r.fdr_bh < 0.05 ? COL_NEG : COL_SUB};">${orCell}</td>
            <td class="mono num">${fmtP(r.fisher_p)}</td>
            <td class="mono num" style="font-weight:${r.fdr_bh < 0.05 ? '800' : '400'};color:${r.fdr_bh < 0.05 ? COL_NEG : COL_SUB};">${fmtP(r.fdr_bh)}</td>
          </tr>`;
        }).join('')
      : emptyRow(7, L('No matching PRC2 BivProm2 enrichment rows.', '未找到匹配的 PRC2 BivProm2 置换检验行。'));

    const agHeaderRow = `<tr style="background:#f5f0ff;"><td colspan="7" style="font-weight:800;color:${COL_VIO};padding:10px 14px;">${L(`AlphaGenome Predicted Regulatory Enhancers & Promoters Proximal to Secreted Micropeptides (${agRows.length} / ${allAg.length} loci)`, `AlphaGenome 预测调控增强子/启动子近邻微肽位点（共展示 ${agRows.length} / ${allAg.length} 个位点）`)}</td></tr>`;
    const agSubHead = `<tr style="background:#f8fafc;"><th style="position:static;">${L('SEP Host', '微肽宿主')}</th><th style="position:static;">${L('Regulatory Locus ID', '调控元件编号')}</th><th style="position:static;">${L('Predicted Element Type', '预测调控元件类型')}</th><th style="position:static;">${L('Organ', '器官')}</th><th style="position:static;">${L('Nearest Gene', '最近锚定基因')}</th><th class="num" style="position:static;">${L('Distance', '距离')}</th><th style="position:static;">${L('Track / Status', '轨道 / 状态')}</th></tr>`;
    const agBody = agRows.length
      ? agRows.map(a => `<tr>
          <td>${_m14GeneBtn(a.sep_symbol, null, a.host_track)}${a.is_gold ? ' <span class="gold">Gold</span>' : ''}</td>
          <td class="mono"><b>${escHtml(a.rot_locus_id)}</b></td>
          <td><small>${escHtml(String(a.rot_type || '').replace(/_/g, ' '))}</small></td>
          <td>${escHtml(fmtOrgan(a.rot_organ))}</td>
          <td class="mono"><i>${escHtml(a.rot_nearest_gene)}</i></td>
          <td class="mono num" style="font-weight:700;color:${COL_OK};">${_m14Dist(a.dist_bp)}</td>
          <td><span class="pill ${a.host_track === 'Track-A' ? 'pill-cardio' : 'pill-t1'}" style="font-size:11px;">${escHtml(a.host_track)}</span></td>
        </tr>`).join('')
      : emptyRow(7, L('No matching AlphaGenome regulatory loci.', '未找到匹配的 AlphaGenome 预测调控位点。'));

    tbl.innerHTML = `<thead><tr><th>${L('Query Set', '查询集合')}</th><th>${L('PRC2 BivProm2 Target Set', 'PRC2 BivProm2 目标集')}</th><th class="num">${L('Overlap / N', '重叠 / 总数')}</th><th class="num">${L('Expected', '零模型期望')}</th><th class="num">${L('OR (95% CI)', 'OR（95% CI）')}</th><th class="num">${L('Fisher P', 'Fisher P')}</th><th class="num">BH-FDR <i>q</i></th></tr></thead><tbody>` + permBody + agHeaderRow + agSubHead + agBody + `</tbody>`;
  }
}
