// Derived from EvoCardioGI-PepAtlas v2.0 © Z. Yu et al. MIT. See LICENSE.
const DATA = window.EVOCARDIOGI_ATLAS || {meta:{}, organ_pairs:[], peptides:[], feedback_loops:[]};
const urlLang = (new URLSearchParams(window.location.search).get('lang') || '').toLowerCase();
let currentLang = (urlLang === 'zh') ? 'zh' : 'en';
let selectedOrgan = 'all';
let lastBatchResults = [];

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

const I18N = {
  en: {
    brand_sub: 'Human & Primate Heart ⇄ Digestive–Liver Bidirectional Non-Canonical Secreted Micropeptide & Kinome Atlas',
    tab_overview: '14-Organ Circuit',
    tab_explorer: 'Micropeptide Search',
    tab_feedback: 'Feedback Loops',
    tab_wetlab: "'5+1' Uncoupling & PRM",
    tab_kinome: 'ROC, Kinome & Scanner',
    tab_convergence: 'Convergence & RPPA',
    tab_figures: '18 Figures & API',
    hero_badge: 'OUP NAR DATABASE ISSUE & BIORXIV · EVOLUTIONARILY STRATIFIED HEART ⇄ DIGESTIVE–LIVER SECRETED MICROPEPTIDE ATLAS (v2.0)',
    hero_title: 'Decoding Bidirectional Non-Canonical Secreted Micropeptides and Conserved Kinase Phospho-Switches Across the Human Heart–Gut–Liver Axis',
    hero_desc: 'Integrating 4-gate soluble secretome triage (Mature TM = 0) across 28,540 translated sORFs, 4-covariate-residualized modeling across 5,612 paired biopsies from 919 GTEx donors, 70 primary Ribo-seq libraries, 1.56M cardiac single cells, 14,976 Visium spots, 15,991 AlphaFold Kinome triads, 1,263 human RPPA phosphoproteomes, and falsifiable "5+1" causal uncoupling.',
    hero_ph: 'Search gene symbol / ORF ID / ENSG / amino-acid motif (e.g., PPP1R14B-AS1, CCDC144NL-AS1, DLEU1, STE, HOTAIRM1)...',
    btn_search: 'Search Atlas →',
    hot_leads: 'Featured Leads:',
    circuit_title: 'Same-Donor 14-Organ Bidirectional Endocrine Micropeptide Circuit (Click Any Organ Node to Filter)',
    circuit_desc: 'Bezier stroke width encodes significant Track-A non-coding cross-organ axes (BH-FDR < 0.05) across 919 GTEx v8 donors residualized for age, sex, RIN, and ischemic time.',
    btn_reset_organs: 'Reset All Organs',
    focus_desc: 'Excludes ubiquitous nuclear housekeeping RNAs (MALAT1/NEAT1/SNHG); requires 54-tissue Yanai τ ≥ 0.35 and soluble Mature TM = 0.',
    dirA_hdr: '● Direction A · Cardio-SEPs (Heart / Vasculature → Digestive & Liver) Top Leads',
    dirB_hdr: '● Direction B · Entero/Hepato-SEPs (Digestive & Liver → Heart NR4A3 / FAO) Top Leads',
    exp_title: 'Bidirectional Secreted Micropeptide Multi-Omics Search & Export Engine',
    exp_desc: 'Click any candidate row to inspect residue-level SP cleavage, Kyte–Doolittle hydropathy curve, 14-organ GTEx TPM, 8-cohort clinical forest plot, 1.56M scRNA/Visium niches, and construct CDSs.',
    btn_exp_csv: 'Export Filtered CSV',
    btn_exp_fasta: 'Export Mature FASTA',
    lbl_kw: 'Keyword / Gene / ORF / Motif',
    lbl_scope: 'Endocrine Specificity Scope',
    opt_scope_gold: 'Gold Organ-Enriched SEPs (Recommended)',
    opt_scope_tracka: 'Track-A All Independent Non-Coding Hosts',
    opt_scope_all: 'All Soluble SEP Hosts (Track-A + Track-B, n=1,258)',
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
    exp_hint: 'Click any row to open full holographic dossier & construct sequences',
    fb_title: 'Same-Donor Coupled Bidirectional Micropeptide Feedback Loops (Cardio-SEP ⇄ Entero/Hepato-SEP)',
    fb_desc: 'Pairs of non-canonical secreted micropeptides significantly co-varying within the same GTEx donors after residualizing age, sex, and bilateral RIN & ischemic time (BH-FDR < 0.05).',
    opt_fb_gold: 'Gold Organ-Enriched Feedback Pairs (Gold ⇄ Gold)',
    opt_fb_all: 'Top 350 Track-A Coupled Feedback Loops',
    wetlab_title: 'Falsifiable Dual-Tier "5+1" RNA/Peptide Uncoupling Truth Matrix, Transmembrane Gating & Plasma PRM-MS Studio',
    wetlab_desc: 'Pairs Tier-I native full-length exonic cDNA (FL-WT vs. codon-unaltered single-nt FL-ΔATG) with Tier-II flank-stripped vectors (Kozak-WT / ΔSP / SLiM-Mut) and ≥95% HPLC synthetic/pSer peptides to enforce the unique [+, −, +, −, −, +] truth signature.',
    btn_wetlab_tsv: "Download '5+1' Order Sheet (.tsv)",
    btn_wetlab_fasta: "Download '5+1' Construct FASTA",
    kin_title: 'Multi-Cohort Clinical Diagnostic ROC (5-Fold CV, n = 1,262) & AlphaFold Kinome Mediation Atlas (15,991 Triads)',
    kin_desc: 'Integrates stratified 5-fold cross-validated diagnostic panels with paired-donor Sobel mediation across 377 catalytic Ser/Thr and extracellular secreted kinases (FAM20C, ACVR1B, TGFBR1, STK4, ULK1).',
    scanner_title: 'Zero-Upload Browser-RAM Multi-FASTA Sequence Scanner (DNA / RNA / AA) + Live Hydropathy & Auto-"5+1" Designer',
    scanner_desc: 'Paste single or multi-FASTA DNA, RNA, or amino-acid sequences (24–140 aa). Evaluates Gate 1 Anti-mTP, Gate 2 SP h-core KD8 ≥ 1.48 + cleavage, Gate 3 Mature TM = 0 (max KD19 < 1.60), and Gate 4 FAM20C/MAPK/CDK SLiMs with live Kyte–Doolittle plotting and instant construct generation.',
    btn_scan_csv: 'Export Batch Scan CSV',
    privacy_note: '🔒 100% Local Browser RAM Execution · 0 Bytes Uploaded · Full Sequence Privacy',
    btn_run_scan: 'Run 4-Gate & Kinome Motif Scan →',
    f9_card_t: 'Figure 9 · Phylostratigraphic Asymmetry (OR = 270.2), 643.4× Semantic Convergence & Cross-Stress XGBoost (450-DPI)',
    f9_card_d: '79.1% primate-emerged Gold micropeptides (vs. 97.5% conserved Track-B internal control) converge onto 98.9% conserved kinases, enabling zero-shot cross-organ disease transfer.',
    f10_card_t: 'Figure 10 · Human TCGA RPPA Site-Specific Phosphoproteome Coupling (n = 1,263) & Multivariable Cox Survival (n = 1,737)',
    f10_card_d: '692 phospho-couplings across 51 validated RPPA phospho-antibodies oppose an AMPK_pT172/ACC_pS79 protective pole against an AKT_pT308/JNK risk pole (adjusted PFI HR = 1.62).',
    xgb_title: 'Orthology-Free 16-Module Pathway-Projected XGBoost Cross-Organ Disease Transfer Matrix (6 Biopsy Cohorts, n = 1,262)',
    xgb_desc: 'Head-to-head ROC-AUC comparison of conserved Kinome/Effector pathway projection versus raw micropeptide-ID XGBoost across within-cohort 5-fold CV and zero-shot cross-organ transfer.',
    opt_xgb_all: 'All Evaluation Regimes (36 Pairs)',
    opt_xgb_cross: 'Zero-Shot Cross-Organ Transfer (24 Pairs)',
    opt_xgb_cv: 'Within-Cohort 5-Fold CV (6 Cohorts)',
    opt_xgb_same: 'Same-Organ Cross-Cohort Validation (6 Pairs)',
    rppa_title: 'Human RPPA Site-Specific Phospho-Coupling Explorer (n = 1,263 Tumors)',
    rppa_desc: 'Spearman rank couplings between secreted micropeptide hosts / mediating kinases and AMPK_pT172, ACC_pS79, AKT_pT308, 4EBP1_pS65, and JNK_pT183/Y185.',
    surv_title: 'Age-, Sex- & AJCC Stage-Adjusted Multivariable Cox Forest Table (n = 1,737)',
    surv_desc: 'Newton–Raphson Breslow partial-likelihood hazard ratios (HR per 1-SD and 95% CI) across OS and PFI endpoints.',
    gal_title: 'Camera-Ready 18-Figure High-Resolution Gallery (1:1 Graphical Abstract + Figures 1–17 · 450-DPI RGB & TrueType Vector PDF)',
    gal_desc: 'Zero top title banners, uniform Arial typography, lowercase bold panel labels, and Okabe–Ito colorblind-safe palettes; click any figure to inspect full-resolution.',
    api_title: 'Rate-Limit-Free Programmatic Access (Verified SQLite SQL & Python Static JSON Recipes)',
    api_desc: 'All 18 indexed tables in EvoCardioGI_PepAtlas_v2.0.sqlite and static CORS JSON bundles can be queried offline or over HTTPS with zero authentication.',
    dep_title: 'Zero-Cost Multi-Mirror Hosting & 5–10 Year Persistence Architecture (GitHub Pages / Cloudflare CDN / Zenodo DOI)',
    dep_desc: 'Zero backend database or container decay; static HTML5 + Vanilla ES6 + pre-compiled JSON/SQLite bundles support unlimited concurrent users at < 50 ms latency.',
    btn_close_modal: '✕ Close Dossier'
  },
  zh: {
    brand_sub: '人类与灵长类「心脏 ⇄ 胃肠肝」双向非经典分泌微肽与激酶磷酸化开关交互数据库',
    tab_overview: '14器官总览',
    tab_explorer: '双向微肽检索',
    tab_feedback: '同供体互馈环',
    tab_wetlab: '5+1解耦与PRM台',
    tab_kinome: 'ROC/激酶组/扫描器',
    tab_convergence: '演化趋同 & RPPA',
    tab_figures: '18幅组图与API',
    hero_badge: 'OUP NAR DATABASE ISSUE & BIORXIV · 跨物种演化分层「心脏 ⇄ 消化·肝脏」分泌微肽与激酶开关图谱 (v2.0)',
    hero_title: '解码人类与灵长类「心脏 ⇄ 食管·胃·肠·肝·胰」双向暗分泌组与保守激酶磷酸化开关网络',
    hero_desc: '整合 28,540 个翻译 sORF 四重可溶性外泌门控（Mature TM=0）、GTEx v8 同供体 14 器官（919 人 / 5,612 转录组）四协变量残差化双向模型、70 套原代 Ribo-seq、155.9 万心脏单细胞 + 14,976 空间位点、15,991 条 AlphaFold 激酶中介轴、1,263 例人类 RPPA 磷酸化蛋白组及可证伪「5+1」因果解耦工作台。',
    hero_ph: '搜索基因名 / ORF编号 / ENSG / 氨基酸基序（如 PPP1R14B-AS1, CCDC144NL-AS1, DLEU1, STE, HOTAIRM1）...',
    btn_search: '立即检索微肽图谱 →',
    hot_leads: '核心靶点直达：',
    circuit_title: '同供体 14 器官「心血管 ⇄ 胃肠肝胰」双向内分泌微肽交互网络（点击任一器官节点实时过滤）',
    circuit_desc: '贝塞尔弧线粗细代表 GTEx v8 同供体（残差校正年龄/性别/RIN/缺血时间后）BH-FDR < 0.05 的独立非编码分泌微肽显著通路数。',
    btn_reset_organs: '重置全部器官',
    focus_desc: '严格剔除泛表达核管家 RNA（MALAT1/NEAT1/SNHG），要求 54 组织 Yanai τ ≥ 0.35 且成熟区零跨膜螺旋（Mature TM = 0）。',
    dirA_hdr: '● Direction A · 心源外泌微肽 (Heart / Vasculature → Digestive & Liver) Top Leads',
    dirB_hdr: '● Direction B · 肝/肠源外泌微肽 (Digestive & Liver → Heart NR4A3 / FAO) Top Leads',
    exp_title: '双向可溶性分泌微肽多组学检索引擎与一键导出',
    exp_desc: '点击任意候选行即可查看氨基酸信号肽切割点、Kyte–Doolittle 疏水曲线、14 器官 GTEx 表达谱、8 大疾病队列森林图、156 万单细胞/空间生态位及构建体 CDS。',
    btn_exp_csv: '导出筛选 CSV',
    btn_exp_fasta: '导出成熟肽 FASTA',
    lbl_kw: '关键词 / 基因 / ORF / 基序',
    lbl_scope: '内分泌特异度层级',
    opt_scope_gold: 'Gold 器官富集内分泌微肽 (推荐)',
    opt_scope_tracka: 'Track-A 全部独立非编码宿主',
    opt_scope_all: '全库可溶分泌微肽宿主 (n=1,258)',
    lbl_dir: '跨器官作用方向',
    opt_dir_all: '双向全部 (Heart ⇄ GI/Liver)',
    opt_dir_a: 'Direction A: 心脏/血管 → 胃肠肝',
    opt_dir_b: 'Direction B: 胃肠肝 → 心脏',
    lbl_evo: '跨物种演化层级',
    opt_evo_all: '全部演化层级',
    opt_evo_t1: 'Tier-1: 哺乳动物保守 (含小鼠同源/青基首选)',
    opt_evo_t2: 'Tier-2: 灵长类新生保守 (NHP-Conserved)',
    opt_evo_t3: 'Tier-3: 人类特异从头起源',
    lbl_evid: '翻译组与质谱证据',
    opt_evid_all: '全部 Ribo-seq 翻译验证',
    opt_evid_ms: 'Nature 2026 质谱确证 Peptidein',
    opt_evid_ribo: '原代心/成纤维/肝 Ribo-seq RPF+',
    lbl_org: '限定源或靶器官',
    opt_org_all: '全部 14 个器官',
    exp_hint: '点击任意行弹出全息多组学档案与质粒/PRM序列',
    fb_title: '同供体「心源微肽 ⇄ 胃肠肝微肽」双向互馈内分泌环路（10,259 对显著环路）',
    fb_desc: '在同一 GTEx 供体内同时校正年龄、性别及心-消双侧 RIN 与缺血时间后显著共变（BH-FDR < 0.05）的非经典分泌微肽配对。',
    opt_fb_gold: '黄金器官特异微肽互馈对 (Gold ⇄ Gold)',
    opt_fb_all: 'Top 350 Track-A 显著互馈环路',
    wetlab_title: '可证伪双层级「5+1」RNA/微肽因果解耦真值矩阵、跨膜信号与临床血浆 PRM-MS 设计工作台',
    wetlab_desc: '配对 Tier-I 天然全长外显子 cDNA (FL-WT vs 单碱基零密码子改写 FL-ΔATG) 与 Tier-II 去侧翼密码子优化载体 (Kozak-WT / ΔSP / SLiM-Mut) + ≥95% 合成成熟肽/pSer 肽回补，唯一满足 [+, −, +, −, −, +] 真值签名。',
    btn_wetlab_tsv: '下载 5+1 订购总表 (.tsv)',
    btn_wetlab_fasta: '下载 5+1 构建体 FASTA',
    kin_title: '多队列临床疾病 5 折交叉验证诊断 ROC (n = 1,262) 与 AlphaFold Kinome 激酶中介图谱 (15,991 条三元组)',
    kin_desc: '融合 5 折交叉验证多微肽诊断组合与 377 个催化活性 Ser/Thr 及胞外分泌激酶（FAM20C、ACVR1B、TGFBR1、STK4、ULK1）同供体跨器官 Sobel 因果中介模型。',
    scanner_title: '零上传浏览器内存 Multi-FASTA 批量扫描器（DNA / RNA / AA）+ 实时疏水切割图与自动「5+1」设计器',
    scanner_desc: '支持单条或多条 FASTA 格式 DNA、RNA 或氨基酸序列（24–140 aa），100% 本地浏览器 RAM 完成四重可溶性外泌门控与 FAM20C / MAPK / CDK 基序判定，实时绘制 Kyte–Doolittle 曲线并生成 5+1 验证序列。',
    btn_scan_csv: '导出批量扫描 CSV',
    privacy_note: '🔒 100% 本地浏览器内存运算 · 0 字节网络上传 · 序列隐私绝对安全',
    btn_run_scan: '执行四重外泌与激酶基序扫描 →',
    f9_card_t: 'Figure 9 · 演化地层不对称 (OR = 270.2)、643.4 倍语义趋同与跨胁迫 XGBoost 迁移 (450-DPI)',
    f9_card_d: '上游 79.1% 灵长类新生黄金微肽（对比 97.5% 保守 Track-B 内参）汇聚接入 98.9% 保守激酶，赋能零样本跨器官疾病迁移识别。',
    f10_card_t: 'Figure 10 · 人类 TCGA RPPA 位点特异磷酸化蛋白组耦合 (n = 1,263) 与多因素生存验证 (n = 1,737)',
    f10_card_d: '51 种验证磷酸化抗体检出 692 项耦合，揭示 AMPK_pT172/ACC_pS79 能量保护极与 AKT_pT308/JNK 促炎风险极拮抗（校正 PFI HR = 1.62）。',
    xgb_title: '无直系同源依赖的 16 模块通路投影 XGBoost 跨器官疾病迁移矩阵（6 大活检队列, n = 1,262）',
    xgb_desc: '头对头对比保守激酶-效应通路投影空间与原始微肽 ID 空间在队列内 5 折交叉验证及零样本跨器官迁移中的 ROC-AUC。',
    opt_xgb_all: '全部评估模式 (36 对)',
    opt_xgb_cross: '零样本跨器官迁移 (24 对)',
    opt_xgb_cv: '队列内 5 折交叉验证 (6 队列)',
    opt_xgb_same: '同器官跨独立队列验证 (6 对)',
    rppa_title: '人类 RPPA 位点特异磷酸化耦合检索器 (n = 1,263 肿瘤)',
    rppa_desc: '检索分泌微肽宿主与古老中介激酶对 AMPK_pT172、ACC_pS79、AKT_pT308、4EBP1_pS65、JNK_pT183/Y185 的实测 Spearman 耦合。',
    surv_title: '年龄、性别与 AJCC 分期多因素校正 Cox 生存预后榜单 (n = 1,737)',
    surv_desc: 'Newton–Raphson Breslow 偏似然精确回归（每 1-SD 风险比 HR 及 95% CI）。',
    gal_title: '正式终稿 18 幅出版级高清组图画廊（1:1 图文摘要 + Figures 1–17 · 450-DPI RGB & TrueType 矢量 PDF）',
    gal_desc: '零顶部标题横幅、全图统一 Arial 字体、小写粗体面板标号 a–d、Okabe–Ito 色盲安全配色；点击任意组图全屏高清放大检视。',
    api_title: '零限流程序化访问接口（经实测校验的 SQLite SQL 与 Python 静态 JSON 调用示例）',
    api_desc: 'EvoCardioGI_PepAtlas_v2.0.sqlite（31 张索引关系表）与静态 CORS JSON 数据包支持离线或 HTTPS 免鉴权调用。',
    dep_title: '零成本全球多镜像部署与 5–10 年永久在线架构（GitHub Pages / Cloudflare CDN / Zenodo DOI）',
    dep_desc: '无后端服务器容器衰减风险；纯静态 HTML5 + Vanilla ES6 + 预编译 JSON/SQLite 支持无限并发访问与亚 50 ms 响应。',
    btn_close_modal: '✕ 关闭档案'
  }
};

function L(enStr, zhStr) { return currentLang === 'en' ? enStr : zhStr; }
function drawHydropathyCanvas(canvasId, seq, cpos) {
  const cv = document.getElementById(canvasId);
  if (!cv) return;
  const ctx = cv.getContext('2d');
  const W = cv.width, H = cv.height;
  ctx.clearRect(0, 0, W, H);
  const padL = 38, padR = 14, padT = 16, padB = 24;
  const pw = W - padL - padR, ph = H - padT - padB;
  const vals = seq.split('').map(a => KD_MAP[a] ?? 0);
  const sm = vals.map((_, i) => {
    let s = 0, c = 0;
    for (let k = Math.max(0, i-2); k <= Math.min(vals.length-1, i+2); k++) { s += vals[k]; c++; }
    return s / c;
  });
  const xOf = i => padL + (i / Math.max(1, seq.length - 1)) * pw;
  const yOf = v => padT + ((4.5 - v) / 9.0) * ph;

  const cx = xOf(Math.min(seq.length-1, cpos));
  ctx.fillStyle = 'rgba(254, 226, 226, 0.65)';
  ctx.fillRect(padL, padT, cx - padL, ph);
  ctx.fillStyle = 'rgba(220, 252, 231, 0.55)';
  ctx.fillRect(cx, padT, padL + pw - cx, ph);

  ctx.strokeStyle = '#cbd5e1'; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(padL, yOf(0)); ctx.lineTo(padL+pw, yOf(0)); ctx.stroke();
  ctx.strokeStyle = '#f97316'; ctx.setLineDash([4, 3]);
  ctx.beginPath(); ctx.moveTo(padL, yOf(1.48)); ctx.lineTo(padL+pw, yOf(1.48)); ctx.stroke();
  ctx.setLineDash([]);

  ctx.strokeStyle = '#dc2626'; ctx.lineWidth = 1.6;
  ctx.beginPath(); ctx.moveTo(cx, padT); ctx.lineTo(cx, padT+ph); ctx.stroke();

  ctx.strokeStyle = '#0f172a'; ctx.lineWidth = 2;
  ctx.beginPath();
  sm.forEach((v, i) => { const x = xOf(i), y = yOf(v); if (i===0) ctx.moveTo(x,y); else ctx.lineTo(x,y); });
  ctx.stroke();

  ctx.fillStyle = '#475569'; ctx.font = '10px sans-serif';
  ctx.fillText('+4.5', 4, padT + 8);
  ctx.fillText('1.48', 4, yOf(1.48) - 2);
  ctx.fillText(' 0.0', 4, yOf(0) + 3);
  ctx.fillText('-4.5', 4, padT + ph);
  ctx.fillText(`SP (1..${cpos})`, padL + 4, padT + 12);
  ctx.fillText(`Mature (${seq.length - cpos} aa, TM=0)`, cx + 6, padT + 12);
}

function buildSlimMutCds(wtNt, matSeq) {
  const m = matSeq.match(/S.[ED]/);
  if (m) {
    // Mutate first Ser in FAM20C S-x-E/D to Ala (GCC) in mature region
    const serOffsetCodons = 1 + (wtNt.length - 6 - FLAG3_HIBIT_NT.length) / 3 - matSeq.length + m.index;
    const ntPos = 6 + Math.max(1, Math.round(serOffsetCodons) - 1) * 3;
    if (ntPos + 3 <= wtNt.length - FLAG3_HIBIT_NT.length) {
      return {label: `FAM20C Phospho-Null (${m[0]}→A${m[0].slice(1)}@${m.index+1})`, nt: wtNt.slice(0, ntPos) + 'GCC' + wtNt.slice(ntPos + 3)};
    }
  }
  return {label: 'Kinase-Motif / Start-Null Control', nt: wtNt.replace(/^GCCACCATG/, 'GCCACCATT')};
}

function initWetlabStudio() {
  const cPeps = DATA.peptides.filter(p => p.construct);
  const sel = document.getElementById('wetlabSelect');
  sel.innerHTML = cPeps.map(p => `<option value="${p.orf_uid}">${p.symbol} (${p.orf_id}) · ${p.is_goldA?'Heart→GI':'GI→Heart'} · ${p.evo_tier.split(':')[0]}${p.is_ms_peptidein?' ★MS':''}</option>`).join('');
}

function getSelectedWetlabPeptide() {
  const uid = document.getElementById('wetlabSelect').value;
  return DATA.peptides.find(x => x.orf_uid === uid) || DATA.peptides.find(x => x.construct);
}

function renderWetlabStudio() {
  const p = getSelectedWetlabPeptide();
  if (!p || !p.construct) return;
  const c = p.construct;
  const slimMut = buildSlimMutCds(c.wt_nt, p.mature_seq);
  const prmPep = c.prm || p.mature_seq.slice(0, Math.min(14, p.mature_seq.length));

  document.getElementById('wetlabDetailArea').innerHTML = `
    <div style="display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin-bottom:16px;">
      <div class="construct-card"><div style="font-size:13px;color:var(--subtle);">${L('Host & Evolutionary Stratum', '宿主与演化层级')}</div><div style="font-weight:800;font-size:15px;margin-top:2px;"><i>${p.symbol}</i> (${p.evo_tier.split(':')[0]})</div><div style="font-size:13px;color:var(--muted);">mm39: ${p.mouse_ortholog || L('Primate-specific', '灵长类特异')}</div></div>
      <div class="construct-card"><div style="font-size:13px;color:var(--subtle);">${L('Cleavage & Soluble Mature Chain', '信号肽切割与成熟肽')}</div><div style="font-weight:800;font-size:15px;margin-top:2px;">1..${p.cleavage_site} ✂ ${p.mature_len} aa</div><div style="font-size:13px;color:var(--muted);">MW: ${c.mw_kda} kDa (Mature TM = 0)</div></div>
      <div class="construct-card"><div style="font-size:13px;color:var(--subtle);">${L('Net Charge (pH 7.4) & Hydropathy', '生理电荷与水溶性')}</div><div style="font-weight:800;font-size:15px;margin-top:2px;">Charge: ${c.charge}</div><div style="font-size:13px;color:var(--muted);">GRAVY: ${c.gravy}</div></div>
      <div class="construct-card"><div style="font-size:13px;color:var(--subtle);">${L('30-kDa Plasma ¹³C/¹⁵N PRM-MS Peptide', '30-kDa 血浆超滤 + ¹³C/¹⁵N PRM 靶肽')}</div><div class="mono" style="font-weight:700;font-size:13px;margin-top:3px;word-break:break-all;">${prmPep} (S/N≥10, dotp≥0.90)</div></div>
    </div>
    <div class="table-wrap" style="margin-bottom:16px;">
      <table class="atlas-tbl">
        <thead>
          <tr>
            <th>${L("Falsifiable '5+1' Construct Arm", '可证伪「5+1」实验干预组')}</th>
            <th>${L('Native Host lncRNA Folding', '天然宿主 lncRNA 折叠')}</th>
            <th>${L('Intracellular Peptide', '胞内微肽合成')}</th>
            <th>${L('Secreted Mature Ligand', '胞外分泌成熟配体')}</th>
            <th>${L('Truth Signature (H1 Secreted SLiM | H2 Host RNA | H3 Intra-Pep | H4 Motif-Indep.)', '排他真值签名 (H1 分泌基序配体 | H2 宿主RNA | H3 胞内滞留 | H4 基序无关)')}</th>
          </tr>
        </thead>
        <tbody>
          <tr><td><b>Arm 1 · Tier-I FL-WT-HiBiT</b> (${L('Native full-length exons', '天然全长外显子 cDNA')})</td><td><span class="pill pill-t1">Intact (+)</span></td><td><span class="pill pill-t1">Present (+)</span></td><td><span class="pill pill-gi">Secreted (+)</span></td><td class="mono"><b>H1:(+)</b> | H2:(+) | H3:(+) | H4:(+)</td></tr>
          <tr><td><b>Arm 2 · Tier-I FL-ΔATG</b> (${L('Single-nt ATG→ATT, 0 codon rewrite', '仅单碱基 ATG→ATT，零密码子改写')})</td><td><span class="pill pill-t1">&gt;99.9% Intact (+)</span></td><td>Absent (−)</td><td>Absent (−)</td><td class="mono"><b>H1:(−)</b> | H2:(+) | H3:(−) | H4:(−) · <i>${L('Rules out cis/trans lncRNA scaffold', '排除宿主 lncRNA 非编码折叠效应')}</i></td></tr>
          <tr><td><b>Arm 3 · Tier-II Kozak-sORF-WT</b> (${L('Flank-stripped optimized', '剥离非编码侧翼纯编码框')})</td><td>Absent (−)</td><td><span class="pill pill-t1">Present (+)</span></td><td><span class="pill pill-gi">Secreted (+)</span></td><td class="mono"><b>H1:(+)</b> | H2:(−) | H3:(+) | H4:(+)</td></tr>
          <tr><td><b>Arm 4 · Tier-II Kozak-sORF-ΔSP</b> (${L('Signal peptide deleted', '切除信号肽内质网阻断')})</td><td>Absent (−)</td><td><span class="pill pill-t1">Retained (+)</span></td><td>ER-Blocked (−)</td><td class="mono"><b>H1:(−)</b> | H2:(−) | H3:(+) | H4:(−) · <i>${L('Rules out intracellular retention', '排除胞内未分泌微肽滞留效应')}</i></td></tr>
          <tr><td><b>Arm 5 · Tier-II Kozak-SLiM-Mut</b> (${slimMut.label})</td><td>Absent (−)</td><td>Present (+)</td><td>Motif-Null</td><td class="mono"><b>H1:(−)</b> | H2:(−) | H3:(−) | H4:(+) · <i>${L('Proves FAM20C / docking motif necessity', '坐实磷酸化或对接基序必要性')}</i></td></tr>
          <tr><td><b>Arm 6 · FL-ΔATG + ≥95% Synthetic Mature / pSer Peptide (10–100 nM)</b></td><td><span class="pill pill-t1">Intact (+)</span></td><td>Exogenous</td><td><span class="pill pill-gi">Restored (+)</span></td><td class="mono"><b>H1:(+)</b> | H2:(+) | H3:(−) | H4:(+) · <i>${L('Chemically defined extracellular rescue', '外源纯化成熟配体充分性回补')}</i></td></tr>
        </tbody>
      </table>
    </div>
    <div style="display:grid;grid-template-columns:1fr 1fr;gap:12px;margin-bottom:14px;">
      <div class="construct-card" style="border-left:4px solid var(--cardio);">
        <div style="font-weight:800;font-size:12.5px;color:var(--cardio);">${L('Transmembrane Track A · Surface Receptor Orthosteric vs. Allosteric BS³ + MST', '跨膜机制 A · 细胞膜受体正构激动 vs 变构增敏 (BS³ + MST)')}</div>
        <div style="font-size:13px;color:var(--muted);margin-top:4px;">${L('Membrane-impermeable BS³ surface crosslinking + recombinant ACVR1B / TGFBR1 ectodomain MST titration (± sub-threshold 0.5 ng/mL Activin A / TGF-β1) → p-SMAD2/3 & STK4 → NR4A3 nuclear lock.', '活细胞非透膜 BS³ 交联 + 重组 ACVR1B/TGFBR1 胞外域 MST 滴定（对比 ± 0.5 ng/mL Activin A / TGF-β1），区分直接正构激动与变构增敏 → p-SMAD2/3 & STK4 → NR4A3 核滞留。')}</div>
      </div>
      <div class="construct-card" style="border-left:4px solid var(--sapphire);">
        <div style="font-weight:800;font-size:12.5px;color:var(--sapphire);">${L('Transmembrane Track B · 4°C/37°C Endocytosis + LKB1/CaMKK2 Epistasis & Plasma PRM-MS', '跨膜机制 B · 4°C/37°C 内吞阻滞 + LKB1/CaMKK2 上位性与血浆 PRM-MS')}</div>
        <div style="font-size:13px;color:var(--muted);margin-top:4px;">${L('4 °C arrest vs. 37 °C ± Pitstop-2 (15 μM) / Dynasore (40 μM) + STK11 siRNA vs. STO-609 (10 μM) for ULK1_pS555–AMPK_pT172–ACC_pS79; plasma 30-kDa MWCO + C18 SPE + ¹³C/¹⁵N Orbitrap PRM-MS (CV < 15%).', '4 °C 阻滞 vs 37 °C ± Pitstop-2/Dynasore 联合 STK11 siRNA vs STO-609 解析 ULK1–AMPK_pT172–ACC_pS79；血浆经 30-kDa 超滤 + C18 + ¹³C/¹⁵N Orbitrap PRM-MS 定量 (CV < 15%)。')}</div>
      </div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;"><b>Arm 6 · ≥95% RP-HPLC Synthetic Mature / pSer Secreted Peptide (H2N-Mature-OH)</b><button class="btn-outline" onclick="navigator.clipboard.writeText('${p.mature_seq}')">${L('Copy Mature AA', '复制成熟肽')}</button></div>
      <div class="code-pre">${p.mature_seq}</div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;"><b>Arm 3 · Tier-II Kozak-sORF-WT-3×Flag-HiBiT CDS</b><button class="btn-outline" onclick="navigator.clipboard.writeText('${c.wt_nt}')">${L('Copy WT CDS', '复制 WT CDS')}</button></div>
      <div class="code-pre">${c.wt_nt}</div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;"><b>Arm 2 · Translation-Null ΔATG (ATG→ATT) CDS</b><button class="btn-outline" onclick="navigator.clipboard.writeText('${c.datg_nt}')">${L('Copy ΔATG CDS', '复制 ΔATG CDS')}</button></div>
      <div class="code-pre">${c.datg_nt}</div>
    </div>
    <div class="construct-card" style="margin-bottom:10px;">
      <div style="display:flex;justify-content:space-between;align-items:center;"><b>Arm 4 · ER-Blocked ΔSP-3×Flag-HiBiT CDS</b><button class="btn-outline" onclick="navigator.clipboard.writeText('${c.dsp_nt}')">${L('Copy ΔSP CDS', '复制 ΔSP CDS')}</button></div>
      <div class="code-pre">${c.dsp_nt}</div>
    </div>
    <div class="construct-card">
      <div style="display:flex;justify-content:space-between;align-items:center;"><b>Arm 5 · Kozak-SLiM-Mut (${slimMut.label}) CDS</b><button class="btn-outline" onclick="navigator.clipboard.writeText('${slimMut.nt}')">${L('Copy SLiM-Mut CDS', '复制基序突变 CDS')}</button></div>
      <div class="code-pre">${slimMut.nt}</div>
    </div>`;
}

function exportWetlabOrderTSV() {
  const p = getSelectedWetlabPeptide();
  if (!p || !p.construct) return;
  const c = p.construct;
  const sm = buildSlimMutCds(c.wt_nt, p.mature_seq);
  const rows = [
    ['Arm', 'Construct_Name', 'Host_Symbol', 'ORF_ID', 'Sequence_Type', 'Sequence', 'Expected_H1_Readout'],
    ['Arm_1_Spec', `${p.symbol}_TierI_FL_WT_HiBiT`, p.symbol, p.orf_id, 'Native_Exonic_cDNA_Spec', `Clone full-length native exonic ${p.ensg} cDNA + C-term HiBiT before stop codon`, 'Positive (+)'],
    ['Arm_2_Spec', `${p.symbol}_TierI_FL_dATG`, p.symbol, p.orf_id, 'Single_Nt_ATG_to_ATT_Spec', `Mutate sORF start ATG->ATT in full-length ${p.ensg} cDNA (0 internal codon rewrite)`, 'Negative (-)'],
    ['Arm_3_CDS', `${p.symbol}_TierII_Kozak_WT_3xFlag_HiBiT`, p.symbol, p.orf_id, 'DNA_CDS', c.wt_nt, 'Positive (+)'],
    ['Arm_4_CDS', `${p.symbol}_TierII_Kozak_dSP_3xFlag_HiBiT`, p.symbol, p.orf_id, 'DNA_CDS', c.dsp_nt, 'Negative (-)'],
    ['Arm_5_CDS', `${p.symbol}_TierII_Kozak_SLiM_Mut`, p.symbol, p.orf_id, 'DNA_CDS', sm.nt, 'Negative (-)'],
    ['Arm_6_Peptide', `${p.symbol}_Synthetic_Mature_HPLC95`, p.symbol, p.orf_id, 'Synthetic_AA', p.mature_seq, 'Rescue Positive (+)'],
    ['PRM_Heavy_IS', `${p.symbol}_13C15N_Orbitrap_PRM`, p.symbol, p.orf_id, 'Heavy_PRM_Peptide', c.prm || p.mature_seq.slice(0,14), 'S/N>=10, dotp>=0.90, CV<15%']
  ];
  const tsv = rows.map(r => r.join('\t')).join('\n');
  const blob = new Blob([tsv], {type:'text/tab-separated-values;charset=utf-8;'});
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = `${p.symbol}_${p.orf_id}_5plus1_Order_Sheet.tsv`; a.click();
}

function exportWetlabFASTA() {
  const p = getSelectedWetlabPeptide();
  if (!p || !p.construct) return;
  const c = p.construct;
  const sm = buildSlimMutCds(c.wt_nt, p.mature_seq);
  const fa = [
    `>${p.symbol}|${p.orf_id}|Arm3_Kozak_WT_3xFlag_HiBiT_CDS\n${c.wt_nt}`,
    `>${p.symbol}|${p.orf_id}|Arm2_Kozak_dATG_TranslationNull_CDS\n${c.datg_nt}`,
    `>${p.symbol}|${p.orf_id}|Arm4_Kozak_dSP_ERBlocked_CDS\n${c.dsp_nt}`,
    `>${p.symbol}|${p.orf_id}|Arm5_Kozak_SLiM_Mut_CDS\n${sm.nt}`,
    `>${p.symbol}|${p.orf_id}|Arm6_Mature_Secreted_Peptide_${p.mature_len}aa\n${p.mature_seq}`
  ].join('\n');
  const blob = new Blob([fa], {type:'text/plain;charset=utf-8;'});
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = `${p.symbol}_${p.orf_id}_5plus1_Constructs.fasta`; a.click();
}

function renderMod5KinomeTab() {
  const M5 = window.EVOCARDIOGI_MOD5;
  if (!M5 || !document.getElementById('mod5SummaryGrid')) return;
  const rocs = Object.entries(M5.panel_rocs || {}).map(([k, v]) => `
    <div class="leader-item" style="cursor:default;">
      <div><div style="font-weight:800;font-size:13px;">${k}</div><div style="font-size:13px;color:var(--muted);">${L('Panel Leads:', '核心组合：')} ${(v.leads||[]).slice(0,5).join(', ')}</div></div>
      <div style="text-align:right;"><span class="pill pill-cardio">5-Fold CV AUC = ${v.auc.toFixed(3)}</span><div class="mono" style="font-size:13px;color:var(--subtle);margin-top:2px;">95% CI ${v.ci_low.toFixed(3)}–${v.ci_high.toFixed(3)}</div></div>
    </div>`).join('');
  const trs = [...(M5.top_dirB_triads||[]).slice(0,4), ...(M5.top_dirA_triads||[]).slice(0,4)].map(t => `
    <div class="leader-item" onclick="openBySymbol('${t.secreted_micropeptide}')">
      <div><div style="font-weight:800;font-size:12.5px;">${t.source_organ.replace('Small_Intestine_','')} <i>${t.secreted_micropeptide}</i> → ${t.target_organ} <b>${t.target_kinase}</b> (${t.afk_kinase_group.split('_')[0]})</div>
      <div style="font-size:13px;color:var(--muted);">${L('Effector:', '效应轴：')} ${t.target_effector_axis} · n=${t.n_paired_donors}</div></div>
      <div style="text-align:right;"><span class="pill pill-gi">${L('Mediated', '中介率')} ${t.proportion_mediated_pct}%</span><div class="mono" style="font-size:13px;margin-top:2px;">Sobel Z=${t.sobel_mediation_z>0?'+':''}${t.sobel_mediation_z}</div></div>
    </div>`).join('');
  document.getElementById('mod5SummaryGrid').innerHTML = `
    <div><div style="font-weight:800;font-size:13.5px;margin-bottom:8px;color:var(--cardio);">${L('● Stratified 5-Fold Cross-Validated Multi-Micropeptide Diagnostic ROC', '● 五大人类临床队列 5 折交叉验证多微肽诊断 ROC')}</div><div class="leader-list">${rocs}</div></div>
    <div><div style="font-weight:800;font-size:13.5px;margin-bottom:8px;color:var(--gi);">${L(`● AlphaFold Kinome Paired-Donor Sobel Mediation Triads (${(M5.n_mediation_triads||15991).toLocaleString()} Total)`, `● AlphaFold Kinome 同供体跨器官激酶中介三元组 (共 ${(M5.n_mediation_triads||15991).toLocaleString()} 条)`)}</div><div class="leader-list">${trs}</div></div>`;
  runInlineKinomePredictor();
}

function loadScannerPreset(idx) {
  const el = document.getElementById('seqPredInput');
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
  const lines = text.trim().split(/\r?\n/);
  const entries = [];
  let curHdr = 'Query_1', curSeq = [];
  for (const ln of lines) {
    const t = ln.trim();
    if (!t) continue;
    if (t.startsWith('>')) {
      if (curSeq.length) entries.push({id: curHdr, raw: curSeq.join('')});
      curHdr = t.slice(1).trim().split(/\s+/)[0].replace(/[^\w:.-]/g,'_').replace(/^-/,'_') || `Query_${entries.length+1}`;
      curSeq = [];
    } else {
      curSeq.push(t);
    }
  }
  if (curSeq.length) entries.push({id: curHdr, raw: curSeq.join('')});
  return entries.slice(0, 100);
}

function evaluateOneSequence(entry) {
  const raw = entry.raw.toUpperCase().replace(/[^A-Z]/g, '');
  let inputMode = 'AA';
  let seq = raw;
  if (/^[ATCGUN]+$/.test(raw) && raw.length >= 60) {
    inputMode = raw.includes('U') ? 'RNA→AA' : 'DNA→AA';
    const dna = raw.replace(/U/g, 'T');
    const atgIdx = dna.indexOf('ATG');
    const start = atgIdx >= 0 ? atgIdx : 0;
    let pep = '';
    for (let i = start; i + 3 <= dna.length; i += 3) {
      const aa = CODON_STD[dna.slice(i, i + 3)] || 'X';
      if (aa === '*') break;
      pep += aa;
    }
    seq = pep;
  }
  if (seq.length < 20 || seq.length > 200) {
    return {id: entry.id, valid: false, msg: `Length ${seq.length} aa outside [20, 200] micropeptide window`};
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
  let maxMatKd19 = -9;
  if (mat.length >= 19) {
    for (let i = 0; i <= mat.length - 19; i++) {
      let s = 0; for (let k = 0; k < 19; k++) s += (KD_MAP[mat[i + k]] ?? 0);
      if (s / 19 > maxMatKd19) maxMatKd19 = s / 19;
    }
  } else {
    let s = 0; for (let k = 0; k < mat.length; k++) s += (KD_MAP[mat[k]] ?? 0);
    maxMatKd19 = s / Math.max(1, mat.length);
  }
  const g3 = maxMatKd19 < 1.60 && mat.length >= 12;
  const passAll = g1 && g2 && g3 && seq.length >= 24 && seq.length <= 140;

  const fam20c = [...mat.matchAll(/S.[ED]/g)].map(m => `${m[0]}@${m.index + 1}`);
  const dmotif = [...mat.matchAll(/[KR]{2,4}.{1,6}[LIVM].[LIVMF]/g)].map(m => `${m[0]}@${m.index + 1}`);
  const rxl    = [...mat.matchAll(/[RK].L.{0,1}[FYLIVMP]/g)].map(m => `${m[0]}@${m.index + 1}`);
  const agc    = [...mat.matchAll(/(?:[RK].[RK]..[ST]|[RK].{2}[ST])/g)].map(m => `${m[0]}@${m.index + 1}`);
  const cmgc   = [...mat.matchAll(/[ST]P/g)].map(m => `${m[0]}@${m.index + 1}`);

  // Auto back-translate for '5+1' construct preview & PRM tryptic candidate
  const optCds = 'GCCACC' + seq.split('').map(a => AA_TO_OPT_CODON[a] || 'GCC').join('') + FLAG3_HIBIT_NT;
  const datgCds = optCds.replace(/^GCCACCATG/, 'GCCACCATT');
  const dspCds = 'GCCACCATG' + mat.split('').map(a => AA_TO_OPT_CODON[a] || 'GCC').join('') + FLAG3_HIBIT_NT;
  const tryptic = mat.split(/(?<=[KR])(?!P)/).filter(f => f.length >= 7 && f.length <= 22)[0] || mat.slice(0, Math.min(15, mat.length));

  return {
    id: entry.id, valid: true, inputMode, seq, len: seq.length, cpos: bestPos, mat, matLen: mat.length,
    g1, nArg, nAcid, g2, maxKd, g3, maxMatKd19, passAll, fam20c, dmotif, rxl, agc, cmgc,
    optCds, datgCds, dspCds, tryptic
  };
}

function runInlineKinomePredictor() {
  const el = document.getElementById('seqPredInput');
  if (!el) return;
  const entries = parseMultiFastaEntries(el.value);
  if (!entries.length) return;
  const res = entries.map(evaluateOneSequence);
  lastBatchResults = res;
  const badge = ok => ok ? '<span style="color:#106b70;font-weight:800;">PASS ✓</span>' : '<span style="color:#dc2626;font-weight:800;">FAIL ✕</span>';

  let batchTableHtml = '';
  if (res.length > 1) {
    batchTableHtml = `<div class="table-wrap" style="margin-bottom:14px;"><table class="atlas-tbl">
      <thead><tr><th>Query ID</th><th>Mode / Len</th><th>Gate 1 (Anti-mTP)</th><th>Gate 2 (KD8≥1.48 & SP)</th><th>Gate 3 (Mature TM=0)</th><th>FAM20C / Kinome SLiMs</th><th>4-Gate Verdict</th></tr></thead>
      <tbody>` + res.map((r, idx) => !r.valid
        ? `<tr><td><b>${r.id}</b></td><td colspan="6" style="color:#dc2626;">${r.msg}</td></tr>`
        : `<tr style="cursor:pointer;" onclick="renderSingleScanFocus(${idx})">
            <td><b>${r.id}</b></td>
            <td class="mono">${r.inputMode} (${r.len} aa)</td>
            <td class="mono">${badge(r.g1)}</td>
            <td class="mono">${badge(r.g2)} (KD8=${r.maxKd.toFixed(2)}, 1..${r.cpos})</td>
            <td class="mono">${badge(r.g3)} (KD19=${r.maxMatKd19.toFixed(2)})</td>
            <td class="mono">${[...r.fam20c.map(x=>'FAM20C:'+x), ...r.dmotif.map(x=>'MAPK:'+x), ...r.rxl.map(x=>'RxL:'+x), ...r.cmgc.map(x=>'CMGC:'+x)].join('; ') || '3D Surface'}</td>
            <td>${r.passAll ? '<span class="pill pill-gi">SOLUBLE SEP (4/4)</span>' : '<span class="pill pill-cardio">REJECTED</span>'}</td>
          </tr>`).join('') + `</tbody></table></div>`;
  }

  document.getElementById('seqPredOut').innerHTML = batchTableHtml + '<div id="singleScanFocusBox"></div>';
  const firstValidIdx = res.findIndex(x => x.valid);
  if (firstValidIdx >= 0) renderSingleScanFocus(firstValidIdx);
}

function renderSingleScanFocus(idx) {
  const r = lastBatchResults[idx];
  if (!r || !r.valid) return;
  const badge = ok => ok ? '<span style="color:#106b70;font-weight:800;">PASS ✓</span>' : '<span style="color:#dc2626;font-weight:800;">FAIL ✕</span>';
  const box = document.getElementById('singleScanFocusBox');
  if (!box) return;
  box.innerHTML = `
    <div style="display:grid;grid-template-columns:1.25fr 0.95fr;gap:16px;" class="construct-card">
      <div style="font-size:12.5px;">
        <div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <span><b>${r.id}</b> · ${r.inputMode} (${r.len} aa)</span>
          <span>${r.passAll ? '<span class="pill pill-gi">SOLUBLE SECRETED MICROPEPTIDE (4/4 GATES PASS)</span>' : '<span class="pill pill-cardio">NON-SECRETED / MEMBRANE-RETAINED</span>'}</span>
        </div>
        <b>Gate 1 (Anti-mTP):</b> ${badge(r.g1)} (N24 Arg=${r.nArg}, Asp/Glu=${r.nAcid}) &nbsp;|&nbsp;
        <b>Gate 2 (SP KD8 ≥ 1.48):</b> ${badge(r.g2)} (KD8=<b>${r.maxKd.toFixed(2)}</b>, <b>1..${r.cpos} ✂ ${r.matLen} aa</b>) &nbsp;|&nbsp;
        <b>Gate 3 (Mature TM = 0):</b> ${badge(r.g3)} (max KD19=<b>${r.maxMatKd19.toFixed(2)}</b> &lt; 1.60)
        <div class="seq-box" style="margin-top:8px;padding:9px 12px;font-size:13px;"><span class="seq-sp">${r.seq.slice(0,r.cpos)}</span> <span style="color:#fbbf24;font-weight:800;">✂</span> <span class="seq-mat">${r.mat}</span></div>
        <div style="margin-top:8px;">
          <b>Gate 4 (AlphaFold Kinome SLiMs):</b> FAM20C (<code>S-x-E/D</code>): <b>${r.fam20c.join(', ') || 'None'}</b> | MAPK (<code>D-motif</code>): <b>${r.dmotif.join(', ') || 'None'}</b> | CDK (<code>RxL</code>): <b>${r.rxl.join(', ') || 'None'}</b> | AGC/CAMK: <b>${r.agc.join(', ') || 'None'}</b> | CMGC (<code>S/T-P</code>): <b>${r.cmgc.join(', ') || 'None'}</b>
        </div>
        <div style="margin-top:8px;display:flex;gap:8px;flex-wrap:wrap;">
          <button class="btn-outline" onclick="navigator.clipboard.writeText('${r.optCds}')">${L('Copy Auto-Designed Kozak-WT-HiBiT CDS', '复制自动生成 Kozak-WT-HiBiT CDS')}</button>
          <button class="btn-outline" onclick="navigator.clipboard.writeText('${r.datgCds}')">${L('Copy ΔATG Control CDS', '复制 ΔATG 对照 CDS')}</button>
          <button class="btn-outline" onclick="navigator.clipboard.writeText('${r.dspCds}')">${L('Copy ΔSP Control CDS', '复制 ΔSP 对照 CDS')}</button>
          <span class="mono" style="align-self:center;color:var(--muted);">PRM Candidate: <b>${r.tryptic}</b></span>
        </div>
      </div>
      <div>
        <div style="font-size:12px;font-weight:800;margin-bottom:6px;">${L('Live Browser-RAM Kyte–Doolittle Hydropathy & Cleavage Profile', '实时浏览器内存 Kyte–Doolittle 疏水与切割曲线')} (${r.id})</div>
        <canvas id="scannerKdCanvas" width="440" height="175" style="width:100%;height:auto;background:#fff;border-radius:8px;border:1px solid var(--border);"></canvas>
      </div>
    </div>`;
  setTimeout(() => drawHydropathyCanvas('scannerKdCanvas', r.seq, r.cpos), 15);
}

function exportScannerBatchCSV() {
  if (!lastBatchResults.length) runInlineKinomePredictor();
  const hdr = ['query_id','input_mode','precursor_len_aa','gate1_anti_mtp','gate2_sp_kd8','cleavage_site','mature_len_aa','gate3_mature_max_kd19','pass_all_4_gates','fam20c_sxe','mapk_dmotif','cdk_rxl','cmgc_sp_tp','mature_seq','prm_candidate'];
  const lines = [hdr.join(',')].concat(lastBatchResults.filter(r=>r.valid).map(r => [
    r.id, r.inputMode, r.len, r.g1, r.maxKd.toFixed(3), r.cpos, r.matLen, r.maxMatKd19.toFixed(3), r.passAll,
    r.fam20c.join(';'), r.dmotif.join(';'), r.rxl.join(';'), r.cmgc.join(';'), r.mat, r.tryptic
  ].map(v => JSON.stringify(v)).join(',')));
  const blob = new Blob([lines.join('\n')], {type:'text/csv;charset=utf-8;'});
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = 'EvoCardioGI_Custom_4Gate_BatchScan.csv'; a.click();
}

function renderMod6ConvergenceTab() {
  const M6 = window.MOD6_CONVERGENCE_RPPA;
  if (!M6) return;
  const kpiEl = document.getElementById('mod6KpiGrid');
  if (kpiEl) {
    const kpis = currentLang === 'en' ? [
      {num: 'OR = 270.2', lbl: 'Phylostratigraphic Asymmetry', sub: '79.1% Primate Gold SEPs vs. 98.9% Conserved Kinases (P=2.4e-99)'},
      {num: '643.4×', lbl: 'Cross-Organ Functional Convergence', sub: 'Gene ID Jaccard 0.001 vs. Kinome/GO 0.643 (1,407 Pairs)'},
      {num: 'AUC 0.952', lbl: 'Zero-Shot Cross-Organ XGBoost Peak', sub: 'NASH Liver → UC Colon (vs. Raw SEP ID 0.472, n=1,262)'},
      {num: 'HR = 1.62', lbl: 'Human RPPA Phospho-Axis Survival', sub: 'n=1,220 Triple-Matched PFI KM P=4.6e-18 | Cox P=4.2e-23'}
    ] : [
      {num: 'OR = 270.2', lbl: '上下游演化地层不对称度', sub: '黄金微肽 79.1% 灵长类新生 vs 激酶 98.9% 保守 (P=2.4e-99)'},
      {num: '643.4×', lbl: '跨器官功能语义趋同倍数', sub: '微肽 ID Jaccard 0.001 vs 激酶/通路 0.643 (1,407 对趋同)'},
      {num: 'AUC 0.952', lbl: '零样本跨器官 XGBoost 峰值', sub: 'NASH 肝 → UC 结肠 (对比原始微肽 ID 0.472, n=1,262)'},
      {num: 'HR = 1.62', lbl: '人类 RPPA 磷酸化轴预后风险', sub: 'n=1,220 三组学配对 PFI KM P=4.6e-18 | Cox P=4.2e-23'}
    ];
    kpiEl.innerHTML = kpis.map(k => `<div class="kpi-card light"><div class="kpi-num">${k.num}</div><div class="kpi-lbl">${k.lbl}</div><div class="kpi-sub">${k.sub}</div></div>`).join('');
  }
  const flt = (document.getElementById('mod6XgbFilter')||{}).value || 'all';
  const rows = (M6.xgboost.transfer_matrix||[])
    .filter(r => flt === 'all' || r.evaluation_regime === flt)
    .sort((a,b) => b.auc_pathway_projected_xgb - a.auc_pathway_projected_xgb);
  const xtbl = document.getElementById('mod6XgbTable');
  if (xtbl) {
    xtbl.innerHTML = (currentLang === 'en'
      ? `<thead><tr><th>Train Cohort (Organ)</th><th>Test Cohort (Organ)</th><th>Evaluation Regime</th><th>Pathway XGBoost AUC (95% CI)</th><th>Raw SEP ID AUC</th><th>ΔAUC Gain</th><th>Top Conserved Modules</th></tr></thead><tbody>`
      : `<thead><tr><th>训练队列 (器官)</th><th>测试队列 (器官)</th><th>评估模式</th><th>通路投影 XGBoost AUC</th><th>原始微肽 ID AUC</th><th>ΔAUC 增益</th><th>核心保守模块</th></tr></thead><tbody>`) +
      rows.slice(0, 18).map(r => `<tr>
        <td><b>${r.train_cohort}</b> <span style="color:var(--muted);font-size:13px;">${r.train_organ} (n=${r.n_train})</span></td>
        <td><b>${r.test_cohort}</b> <span style="color:var(--muted);font-size:13px;">${r.test_organ} (n=${r.n_test})</span></td>
        <td><span class="pill ${r.evaluation_regime.includes('Cross_Organ')?'pill-gi':'pill-cardio'}">${r.evaluation_regime.replace(/_/g,' ')}</span></td>
        <td class="mono" style="font-weight:800;color:#0369a1;">${r.auc_pathway_projected_xgb.toFixed(3)} (${r.ci95_low_pathway.toFixed(2)}–${r.ci95_high_pathway.toFixed(2)})</td>
        <td class="mono" style="color:var(--subtle);">${r.auc_raw_micropeptide_id_xgb.toFixed(3)}</td>
        <td class="mono" style="font-weight:700;color:${r.delta_auc_pathway_minus_raw>=0?'#058c65':'#dc4c18'};">${r.delta_auc_pathway_minus_raw>=0?'+':''}${r.delta_auc_pathway_minus_raw.toFixed(3)}</td>
        <td class="mono" style="font-size:13px;">${(r.top_xgboost_gain_modules||'').split(';').slice(0,2).join('; ')}</td>
      </tr>`).join('') + `</tbody>`;
  }
  const rq = ((document.getElementById('mod6RppaSearch')||{}).value || '').trim().toUpperCase();
  const rgrid = (M6.tcga_rppa_survival.fig10a_grid||[])
    .filter(x => !rq || x.gene.toUpperCase().includes(rq) || x.phospho.toUpperCase().includes(rq))
    .sort((a,b) => Math.abs(b.pangi_rho) - Math.abs(a.pangi_rho));
  const rtbl = document.getElementById('mod6RppaTable');
  if (rtbl) {
    rtbl.innerHTML = (currentLang === 'en'
      ? `<thead><tr><th>SEP Host / Kinase</th><th>RPPA Phospho-Antibody</th><th>Pan-GI/Liver ρ (n=1,263)</th><th>BH-FDR</th><th>LIHC ρ (n=181)</th></tr></thead><tbody>`
      : `<thead><tr><th>微肽宿主 / 激酶</th><th>RPPA 磷酸化抗体</th><th>泛消化道 ρ (n=1,263)</th><th>BH-FDR</th><th>LIHC ρ (n=181)</th></tr></thead><tbody>`) +
      rgrid.slice(0, 28).map(x => `<tr>
        <td><b style="font-style:${x.is_sep?'italic':'normal'};">${x.gene}</b> <span class="pill ${x.is_sep?'pill-cardio':'pill-gi'}" style="font-size:13px;">${x.is_sep?'SEP':'Kinase'}</span></td>
        <td class="mono">${x.phospho}</td>
        <td class="mono" style="font-weight:800;color:${x.pangi_rho>=0?'#b91c1c':'#0369a1'};">${x.pangi_rho>=0?'+':''}${x.pangi_rho.toFixed(3)}</td>
        <td class="mono">${x.pangi_fdr.toExponential(2)}</td>
        <td class="mono">${x.lihc_rho>=0?'+':''}${x.lihc_rho.toFixed(3)}</td>
      </tr>`).join('') + `</tbody>`;
  }
  const stbl = document.getElementById('mod6SurvTable');
  if (stbl) {
    stbl.innerHTML = (currentLang === 'en'
      ? `<thead><tr><th>Prognostic Axis / Feature</th><th>Endpoint (n / Events)</th><th>Adjusted Cox HR (95% CI)</th><th>Cox P</th></tr></thead><tbody>`
      : `<thead><tr><th>预后轴 / 靶点</th><th>终点 (样本 / 事件)</th><th>校正 Cox HR (95% CI)</th><th>校正 P 值</th></tr></thead><tbody>`) +
      (M6.tcga_rppa_survival.curated_forest_12||[]).map(s => `<tr>
        <td><b>${s.label}</b></td>
        <td class="mono">${s.endpoint} (${s.n}/${s.events})</td>
        <td class="mono" style="font-weight:800;color:${s.hr>=1?'#b91c1c':'#0369a1'};">${s.hr.toFixed(2)} (${s.ci_low.toFixed(2)}–${s.ci_high.toFixed(2)})</td>
        <td class="mono">${s.cox_p.toExponential(2)}</td>
      </tr>`).join('') + `</tbody>`;
  }
}


function renderMod7FirewallBlock() {
  const M7 = window.MOD7_CAUSAL_FIREWALLS;
  const tbl = document.getElementById('mod7DynamicTable');
  if (!M7 || !tbl) return;
  document.getElementById('mod7CardTitle').textContent = L(
    '6-Covariate Microenvironment Purity Firewall, Dual-Axis ABI DeLong Gain & Leave-Kinase-Out Ablation (n = 2,525)',
    '六协变量微环境细胞纯度防火墙、双轴拮抗指数 ABI 增量增益与激酶家族因果消融 (n = 2,525)'
  );
  document.getElementById('mod7CardDesc').textContent = L(
    'Simultaneous stromal, myeloid/T-cell, vascular, parenchymal lineage, age & sex residualization across 1,263 RPPA phosphoproteomes & 1,262 non-oncologic biopsies (Figure 12; Table S11).',
    '在 1,263 例人类 RPPA 磷酸化组与 1,262 例非肿瘤活检中同时残差剥离成纤维基质、髓系/T 细胞、血管内皮、实质谱系、年龄与性别混杂（Figure 12；Table S11）。'
  );
  const mode = (document.getElementById('mod7ViewMode') || {}).value || 'purity';
  if (mode === 'purity') {
    tbl.innerHTML = `<thead><tr><th>${L('Predictor / SEP Host','微肽宿主 / 开关')}</th><th>${L('Phospho-Site / FAO Target','磷酸化位点 / 代谢靶轴')}</th><th>Raw ρ</th><th>${L('6-Covariate Partial ρ','六协变量偏相关 ρ')}</th><th>BH-FDR</th><th>${L('Effect Retained','效应保留率')}</th></tr></thead><tbody>` +
      (M7.pillarA_tcga_rppa_6cov_firewall || []).map(r => `<tr>
        <td><b>${r.gene}</b></td><td class="mono">${r.phospho}</td>
        <td class="mono">${r.raw_rho>=0?'+':''}${r.raw_rho.toFixed(3)}</td>
        <td class="mono" style="font-weight:800;color:${r.purity_adj_fdr<0.05?(r.purity_adj_rho>=0?'#0369a1':'#dc4c18'):'#94a3b8'};">${r.purity_adj_rho>=0?'+':''}${r.purity_adj_rho.toFixed(3)}</td>
        <td class="mono">${r.purity_adj_fdr.toExponential(2)}</td>
        <td class="mono"><b>${r.retention_pct.toFixed(1)}%</b></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'delong') {
    tbl.innerHTML = `<thead><tr><th>Cohort (n)</th><th>${L('Canonical Biomarker','经典临床标志物')}</th><th>${L('Baseline AUC','基线 5折 AUC')}</th><th>+ Dual-Axis ABI AUC</th><th>ΔAUC (DeLong P)</th><th>cNRI / Cohen's d</th></tr></thead><tbody>` +
      (M7.pillarB_incremental_biomarker_delong || []).map(r => `<tr>
        <td><b>${r.cohort}</b> (${r.n})</td><td>${r.std_biomarker}</td>
        <td class="mono">${r.auc_std.toFixed(3)}</td>
        <td class="mono" style="font-weight:800;color:#058c65;">${r.auc_plus_abi.toFixed(3)}</td>
        <td class="mono">${r.delta_auc>=0?'+':''}${r.delta_auc.toFixed(3)} (P=${r.delong_p.toExponential(2)})</td>
        <td class="mono">cNRI=${r.cnri>=0?'+':''}${r.cnri.toFixed(2)} | d=${r.cohens_d_abi.toFixed(2)}</td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'etiology') {
    tbl.innerHTML = `<thead><tr><th>Cohort (n)</th><th>${L('Clinical Etiology / SABV / Endpoint','病因亚型 / SABV 性别 / 前瞻终点')}</th><th>ROC-AUC / ρ</th><th>Cohen's d</th><th>P-value</th></tr></thead><tbody>` +
      (M7.pillarC_etiology_sabv_prospective || []).map(r => `<tr>
        <td><b>${r.cohort}</b> (${r.n_samples})</td><td>${r.target_or_comparator}</td>
        <td class="mono" style="font-weight:800;color:#0369a1;">${Number(r.raw_metric).toFixed(3)}</td>
        <td class="mono">+${Number(r.delta_or_effect_size).toFixed(3)}</td>
        <td class="mono">${r.raw_p}</td>
      </tr>`).join('') + `</tbody>`;
  } else {
    tbl.innerHTML = `<thead><tr><th>${L('Zero-Shot Transfer Pair','零样本跨器官迁移对')}</th><th>Full 16-Mod</th><th>Core-6 NSFC</th><th>−ULK1/AMPK</th><th>−FAM20C/TGFBR</th><th>−Sobel Kinome</th></tr></thead><tbody>` +
      (M7.pillarD_kinase_family_ablation || []).map(r => `<tr>
        <td><b>${r.pair}</b></td>
        <td class="mono"><b>${r.full_16mod_auc.toFixed(3)}</b></td>
        <td class="mono" style="color:#058c65;font-weight:700;">${r.ablations['Only_Core_NSFC_Switches_(FAM20C+ACVR1B/TGFBR1+ULK1/AMPK+NR4A3/FAO)'].toFixed(3)}</td>
        <td class="mono">${r.ablations['Drop_ULK1_AMPK_FAO_Bioenergetic_Switch'].toFixed(3)}</td>
        <td class="mono">${r.ablations['Drop_FAM20C_and_TGFBR_ACVR1B_Secretory_Receptor'].toFixed(3)}</td>
        <td class="mono">${r.ablations['Drop_Sobel_CrossOrgan_Kinome_Projections'].toFixed(3)}</td>
      </tr>`).join('') + `</tbody>`;
  }
}


function renderMod8EpistasisPrmBlock() {
  const M8 = window.MOD8_EPISTASIS_PRM;
  const tbl = document.getElementById('mod8DynamicTable');
  if (!M8 || !tbl) return;
  document.getElementById('mod8CardTitle').textContent = L(
    'Primate Cardiomyocyte Ribo-seq Ontogeny, Pan-Human 7,303-Sample RPPA Epistasis, NAS/UC Clinical Dissection & Exact Orbitrap 13C/15N-AQUA PRM-MS Studio',
    '灵长类心肌 Ribo-seq 发育成熟谱、泛人类 7,303 例 RPPA 器官特异性与 2×2 上位性、NAS/UC 临床激素升级及 Orbitrap ¹³C/¹⁵N-AQUA 精准 PRM 质谱与引物工作台'
  );
  document.getElementById('mod8CardDesc').textContent = L(
    'Day-30 iPSC-CM translational maturation (92.3% vs 93.4% Adult LV), 27×–96× GI/Liver RPPA selectivity & 2×2 LKB1/ACVR1B/STK4 epistasis (n = 7,303), NAS/PROTECT UC steroid escalation, 84.55% natural DPP4 resistance & exact Orbitrap PRM-MS m/z transitions (Figure 13; Tables S12 & S12B).',
    '涵盖 Day-30 人 iPSC-CM 翻译成熟度验证 (92.3% vs 成人左室 93.4%)、泛人类 31 队列 n=7,303 消化/肝胆 RPPA 选择性 (27×–96×) 与 LKB1/ACVR1B/STK4 2×2 门控上位性、肝脏 NAS 亚项与 PROTECT 溃疡性结肠炎激素升级分层、84.55% 天然抗 DPP4 降解及 Top-8 精确单同位素 PRM 离子对与 ΔATG/SLiM 引物（Figure 13；Tables S12 & S12B）。'
  );
  const mode = (document.getElementById('mod8ViewMode') || {}).value || 'epistasis';
  if (mode === 'epistasis') {
    const specRows = (M8.pillar2_pan_human_organ_specificity || []).slice(0, 7).map(r => `<tr>
      <td><b>${r.gene}</b></td><td class="mono">${r.rppa_target}</td>
      <td class="mono" style="font-weight:800;color:${r.rho_gi_liver>=0?'#0369a1':'#dc4c18'};">${r.rho_gi_liver>=0?'+':''}${r.rho_gi_liver.toFixed(3)} (P=${r.p_gi_liver.toExponential(2)})</td>
      <td class="mono">${r.rho_nongi>=0?'+':''}${r.rho_nongi.toFixed(3)}</td>
      <td class="mono"><b>${r.gi_amplification_ratio.toFixed(1)}×</b></td>
      <td class="mono">Pan ρ=${r.rho_pan>=0?'+':''}${r.rho_pan.toFixed(3)} (n=${r.n_pan})</td>
    </tr>`).join('');
    const epiRows = (M8.pillar2_2x2_biochemical_epistasis || []).slice(0, 4).map(e => `<tr style="background:#f8fafc;">
      <td><b>${e.micropeptide} × ${e.gate}</b></td><td class="mono">${e.rppa_readout} (${e.scope})</td>
      <td class="mono">Low gate ρ=${e.rho_low_gate_tertile>=0?'+':''}${e.rho_low_gate_tertile.toFixed(3)}</td>
      <td class="mono">High gate ρ=${e.rho_high_gate_tertile>=0?'+':''}${e.rho_high_gate_tertile.toFixed(3)}</td>
      <td class="mono"><b>2×2 Int β=${e.ols_interaction_beta.toFixed(3)}</b></td>
      <td class="mono">P_int=${e.ols_interaction_p.toExponential(2)} (n=${e.n_total})</td>
    </tr>`).join('');
    tbl.innerHTML = `<thead><tr><th>${L('Axis / 2×2 Gate','微肽轴 / 2×2 门控因子')}</th><th>${L('RPPA Phospho/Protein','RPPA 磷酸化/靶蛋白')}</th><th>${L('GI/Liver (n=1,270) / Low Gate','消化/肝胆 (n=1,270) / 低门控')}</th><th>${L('24 Non-GI (n=6,033) / High Gate','24非消化器官 (n=6,033) / 高门控')}</th><th>${L('Selectivity / Int β','器官选择倍数 / 交互 β')}</th><th>${L('Pan-Human / Interaction P','泛人类检验 / 交互 P 值')}</th></tr></thead><tbody>` + specRows + epiRows + `</tbody>`;
  } else if (mode === 'prm_primers') {
    tbl.innerHTML = `<thead><tr><th># · Host (ORF)</th><th>${L('DPP4 N-Term Status','DPP4 N端稳定性')}</th><th>${L('Proteotypic AQUA Peptide','特征酶切 AQUA 肽段')}</th><th>z=+2 Light → Heavy m/z</th><th>${L('Top Diagnostic y-Ions','核心定性定量 y 离子对')}</th><th>${L("Arm-2 ΔATG Primer (Tm) & Arm-5 SLiM-Mut","Arm-2 ΔATG 引物 (Tm) 与 Arm-5 基序突变")}</th></tr></thead><tbody>` +
      (M8.top8_prm_and_primers || []).map(p => `<tr>
        <td><b>#${p.priority_rank} ${p.host_symbol}</b><br><span class="mono" style="font-size:13px;color:#64748b;">${p.orf_id} (${p.mature_len_aa} aa, μH=${p.amphipathic_muH})</span></td>
        <td><span style="color:#058c65;font-weight:700;">${p.dpp4_nterm_status}</span></td>
        <td class="mono"><b>${p.prm_aqua_peptide_seq}</b><br><span style="font-size:13px;color:#64748b;">${p.prm_heavy_isotope_mod}</span></td>
        <td class="mono" style="font-weight:800;color:#0369a1;">${Number(p.prm_precursor_mz_z2_light).toFixed(4)} → ${Number(p.prm_precursor_mz_z2_heavy).toFixed(4)}</td>
        <td class="mono" style="font-size:13px;">${(p.prm_top5_y_ion_transitions_mz || '').split(' | ').slice(0,3).join(' | ')}</td>
        <td class="mono" style="font-size:13px;">Fwd: ${p.arm2_delta_atg_fwd_primer_5to3} (Tm=${p.arm2_primer_tm_c}°C)<br><span style="color:#b45309;">SLiM: ${p.arm5_slim_mutation_design}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'ontogeny') {
    const P1 = M8.pillar1_translational_ontogeny || {};
    const PM = P1.primate_ontogeny_moesm6 || {};
    const rows = [
      ['Human Cardiac Young Loci (MOESM6, n=181)', 'Undifferentiated iPSC → Day-30 iPSC-CM → Adult LV', `${P1.young_human_active_in_iPSC_pct}% → ${P1.young_human_active_in_iPSCCM_pct}% → ${P1.young_human_active_in_AdultLV_pct}%`, 'Day-30 human iPSC-CM achieves 98.8% of Adult LV RPF translational competency'],
      ['Cardiac-Quantified SEP Hosts (n=396)', 'Day-30 Human iPSC-CM vs Adult Human LV', `${P1.sep_hosts_ipsccm_competent_pct}% (${P1.sep_hosts_ipsccm_competent_n}/${P1.sep_hosts_in_human_cm_ribo_ontogeny_n})`, 'Empirically validates Day-30 iPSC-CM secretory/receptor assay model'],
      ['Human Maturation Remodeling (n=6,110)', 'Adult LV vs iPSC-CM Pure Translational Control', `${(PM.Human_LV_vs_iPSCCM||{}).ribo_only_or_high_dTE_pct}% (${(PM.Human_LV_vs_iPSCCM||{}).ribo_only_or_high_dTE_n} loci)`, '66/109 cardiac lncRNAs Ribo-regulated; invisible to steady-state RNA-seq alone'],
      ['Chimpanzee & Rhesus Maturation (MOESM6)', 'Adult LV vs iPSC-CM Cross-Primate Ribo-seq', `Chimp ${(PM.Chimp_LV_vs_iPSCCM||{}).ribo_only_or_high_dTE_pct}% | Rhesus ${(PM.Rhesus_LV_vs_iPSCCM||{}).ribo_only_or_high_dTE_pct}%`, 'Conserved primate developmental translational remodeling across Homininae & Cercopithecidae'],
      ['Primary Human DCM LV (n=56 SEPs)', 'Paired Ribo-seq vs Steady-State RNA-seq LFC', `78.57% (${P1.human_dcm_translationally_buffered_or_burst_n}/${P1.human_dcm_ribo_vs_rna_n}) pure Ribo shift`, `Spearman ρ = ${P1.human_dcm_ribo_vs_rna_spearman_rho} (P = ${P1.human_dcm_ribo_vs_rna_spearman_p}, transcriptionally uncoupled)`]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Primate / Human Cardiac Cohort','灵长类 / 人类心脏队列')}</th><th>${L('Developmental / Pathological Contrast','发育阶段 / 病理对比')}</th><th>${L('Ribo-seq Translational Metric','Ribo-seq 核糖体翻译指标')}</th><th>${L('Mechanistic Significance','机制与实验模型意义')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td>${r[1]}</td><td class="mono" style="font-weight:800;color:#0369a1;">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  } else {
    const NAS = M8.pillar3_liver_nas_subgrade_dissection || {};
    const UC = M8.pillar3_protect_uc_calprotectin_and_therapy || {};
    const HF = M8.pillar3_myocardial_ancestry_aging || {};
    const anc = HF.ancestry || {};
    const rows = [
      ['GSE130970 Liver Biopsies (n=78)', 'Simple Steatosis Grade (0–3) vs Dual-Axis ABI', `ρ = +${(NAS.GSE130970_Steatosis_Grade_0_3||{}).rho} (P = ${(NAS.GSE130970_Steatosis_Grade_0_3||{}).p}, NS)`, 'Unconfounded by benign simple hepatic lipid accumulation'],
      ['GSE130970 + GSE135251 (n=294)', 'Lobular Inflammation, Ballooning & Kleiner Fibrosis', `Inflam ρ=+${(NAS.GSE130970_Lobular_Inflammation_0_3||{}).rho} (P=0.016) | Fibrosis ρ=+${(NAS.GSE130970_Kleiner_Fibrosis_Stage_F0_F4||{}).rho} (P=5.6e-4)`, 'Selectively tracks necroinflammatory fibrogenesis across 294 biopsies'],
      ['GSE109142 PROTECT Pediatric UC (n=226)', 'Induction Escalation: Ctrl → 5-ASA → Oral CS → IV CS', `−1.54 SD → −0.08 SD → +0.01 SD → +0.48 SD`, `Baseline Corticosteroid Escalation vs 5-ASA AUC = ${UC.need_corticosteroid_vs_5asa_auc} (d=+${UC.need_corticosteroid_vs_5asa_d}, P=0.0337); PUCAI ρ=+${UC.rho_pucai} (P=0.0020)`],
      ['GSE141910 MAGNet LV Aging & Ancestry (n=356)', 'Premature Myocardial Aging & Caucasian / AA Calibration', `Young HF <50yr (+0.103 SD) > Older NF ≥60yr (−0.287 SD)`, `NPPA+NPPB+ABI: Caucasian AUC=${((anc.Caucasian||{}).auc_nppa_nppb_plus_abi||0).toFixed(3)} (n=234) | African-American AUC=${((anc.African_American||{}).auc_nppa_nppb_plus_abi||0).toFixed(3)} (n=122)`]
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Clinical Biopsy Cohort','临床活检队列')}</th><th>${L('Histological / Therapeutic Endpoint','组织学亚项 / 治疗升级终点')}</th><th>${L('Quantitative Effect Size','定量效应值')}</th><th>${L('Translational Interpretation','临床转化解读')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td>${r[1]}</td><td class="mono" style="font-weight:800;color:#058c65;">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  }
}


function downloadSkyline80Csv() {
  const M9 = window.MOD9_STOICH_SKYLINE;
  if (!M9 || !M9.skyline_all_80_transitions || !M9.skyline_all_80_transitions.length) return;
  const cols = Object.keys(M9.skyline_all_80_transitions[0]);
  const lines = [cols.join(',')];
  M9.skyline_all_80_transitions.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] === undefined || r[c] === null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  const blob = new Blob([lines.join('\n')], {type: 'text/csv;charset=utf-8;'});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'EvoCardioGI_Top8_Skyline_Orbitrap_Exploris480_Scheduled_PRM_80Transitions.csv';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
}

function renderMod9StoichSkylineBlock() {
  const M9 = window.MOD9_STOICH_SKYLINE;
  const tbl = document.getElementById('mod9DynamicTable');
  if (!M9 || !tbl) return;
  document.getElementById('mod9CardTitle').textContent = L(
    'Primate sORF Birth & CRISPR Essentiality, Catalytic Phospho-Stoichiometry & SCD1/P21/Barrier Effectors, Vickers–Elkin DCA & Skyline 80-Transition PRM Studio',
    '灵长类 sORF“转录先行”起源与 CRISPR 必需性、催化磷酸化化学计量与 SCD1/CLAUDIN7 效应蛋白、临床 DCA/PFI 净获益及四肽酶/ARNI 兼容 Skyline 定时 PRM 工作台'
  );
  document.getElementById('mod9CardDesc').textContent = L(
    '89.4% Transcript-First primate birth & 58.9% human lncORF CRISPR KO hit rate, total-protein-independent catalytic stoichiometry & CLAUDIN7/SCD1/FASN/PAI1 effector proteomics (n = 7,303), post-MI Visium IZ/BZ & DCA/PFI utility, and 4-peptidase/ARNI-safe Skyline scheduled PRM-MS export (Figure 14; Tables S13 & S13B).',
    '涵盖 89.4% 同线性转录先行起源与 58.9% 人类心脏 lncORF CRISPR 敲除表型率、扣除总蛋白丰度的真实激酶催化比与 CLAUDIN7/E-Cadherin/FASN/SCD1/PAI-1 效应蛋白实证 (n=7,303)、心梗边界区 9.34× 空间富集与 DCA/PFI 临床获益，以及 7/8 核心微肽天然抗 NEP/诺欣妥干扰与一键导出 80 行 Skyline 定时 PRM 方法表（Figure 14；Tables S13 & S13B）。'
  );
  const btn = document.getElementById('btnSkylineCsv');
  if (btn) btn.textContent = L('Skyline PRM CSV (80 Rows)', '导出 Skyline 定时 PRM 表 (80行)');
  const mode = (document.getElementById('mod9ViewMode') || {}).value || 'stoich_effectors';
  if (mode === 'stoich_effectors') {
    const stRows = (M9.pillar2_stoichiometric_phospho_ratios || []).slice(0, 6).map(r => `<tr>
      <td><b>${r.predictor}</b></td><td class="mono">${r.stoichiometric_ratio} (⊥ Total)</td>
      <td class="mono" style="font-weight:800;color:${r.stoichiometric_rho_gi>=0?'#0369a1':'#dc4c18'};">${r.stoichiometric_rho_gi>=0?'+':''}${r.stoichiometric_rho_gi.toFixed(3)} (P=${r.stoichiometric_p_gi.toExponential(2)})</td>
      <td class="mono">${r.retention_pct_vs_raw.toFixed(1)}% (raw ${r.raw_phospho_rho_gi>=0?'+':''}${r.raw_phospho_rho_gi.toFixed(3)})</td>
      <td class="mono">Pan ρ=${r.stoichiometric_rho_pan>=0?'+':''}${r.stoichiometric_rho_pan.toFixed(3)} (P=${r.stoichiometric_p_pan.toExponential(2)})</td>
      <td>${r.interpretation}</td>
    </tr>`).join('');
    const efRows = (M9.pillar2_downstream_effector_proteins || []).filter(e => Math.abs(e.rho_gi_liver)>=0.075 || Math.abs(e.rho_pan_human)>=0.09).slice(0, 8).map(e => `<tr style="background:#f8fafc;">
      <td><b>${e.predictor}</b></td><td class="mono"><b>${e.effector_protein}</b> (Effector Protein)</td>
      <td class="mono" style="font-weight:800;color:${e.rho_gi_liver>=0?'#058c65':'#dc4c18'};">${e.rho_gi_liver>=0?'+':''}${e.rho_gi_liver.toFixed(3)} (P=${e.p_gi_liver.toExponential(2)})</td>
      <td class="mono">n=${e.n_gi_liver} GI/Liver</td>
      <td class="mono">Pan ρ=${e.rho_pan_human>=0?'+':''}${e.rho_pan_human.toFixed(3)} (P=${e.p_pan_human.toExponential(2)})</td>
      <td>${e.pathway_role}</td>
    </tr>`).join('');
    tbl.innerHTML = `<thead><tr><th>${L('Micropeptide / Axis','微肽 / 双轴指数')}</th><th>${L('Catalytic Ratio / Effector Protein','催化计量比 / 下游效应蛋白')}</th><th>GI/Liver ρ (P)</th><th>${L('Retention / Scope','总蛋白剥离保留率')}</th><th>Pan-Human (n=7,303)</th><th>${L('Mechanistic Role','生化与病理机制')}</th></tr></thead><tbody>` + stRows + efRows + `</tbody>`;
  } else if (mode === 'skyline_pk') {
    const rank1 = (M9.skyline_all_80_transitions || []).filter(r => Number(r.TransitionRank) <= 2 && r.IsotopeLabelType === 'heavy');
    tbl.innerHTML = `<thead><tr><th>ProteinName</th><th>Modified AQUA Sequence</th><th>Precursor m/z (z)</th><th>Fragment (Product m/z)</th><th>iRT → 60m RT (±2m)</th><th>4-Peptidase & ARNI (Sacubitril) Profile</th></tr></thead><tbody>` +
      rank1.map(r => `<tr>
        <td class="mono"><b>${r.ProteinName.split('|')[1]}</b> (${r.ProteinName.split('|')[2]})</td>
        <td class="mono">${r.ModifiedPeptideSequence}</td>
        <td class="mono" style="font-weight:800;color:#0369a1;">${Number(r.PrecursorMz).toFixed(4)} (+${r.PrecursorCharge})</td>
        <td class="mono"><b>${r.FragmentIon}</b> → ${Number(r.ProductMz).toFixed(4)} (+1)</td>
        <td class="mono">iRT ${r.Predicted_iRT} → <b>${r.Scheduled_RT_min_60minGrad} min</b></td>
        <td><span style="color:${r.Peptidase_ARNI_Profile.includes('Shielded')?'#058c65':'#b45309'};font-weight:700;">${r.Peptidase_ARNI_Profile}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'birth_crispr') {
    const B = M9.pillar1_evolutionary_birth_and_crispr || {};
    const rows = [
      ['Human Cardiac lncRNA-ORFs vs uORF/uoORFs (MOESM8)', `${B.human_lncorf_young_pct}% (${B.human_lncorf_young_n}/${B.human_lncorf_total}) vs ${B.human_uorf_young_pct}% (${B.human_uorf_young_n}/${B.human_uorf_total})`, `Fisher OR = ${B.fisher_or_young_lncorf_vs_uorf} (P = ${Number(B.fisher_p_young_lncorf_vs_uorf).toExponential(2)})`, '10.5-fold enrichment of primate/human young translation in lncRNA-ORFs vs mRNA uORFs'],
      ['Transcript-First Ribosomal Recruitment Birth Mode', `${B.young_lncorf_birth_intact_syntenic_pct}% (${B.young_lncorf_birth_intact_syntenic_n}/${B.human_lncorf_young_n}) intact syntenic structure`, `85.5% chimp syntenic RNA (vs 9.4% de novo frame, 1.2% orphan)`, 'Primate micropeptides evolve primarily by recruiting ribosomes onto pre-existing syntenic lncRNAs'],
      ['Genome-Scale Human Cardiac sORF CRISPR KO Screens (MOESM13)', `Overall ${B.crispr_positive_hit_pct_overall}% (${B.crispr_positive_hits_total}/${B.crispr_screened_total}) | lncRNA-ORF ${B.crispr_lncorf_positive_hit_pct}% (${B.crispr_lncorf_positive_hits}/${B.crispr_lncorf_screened})`, `Young Primate CRISPR hit rate = ${B.crispr_young_primate_positive_hit_pct}%`, 'Direct functional knockout phenotypes refute neutral translational noise'],
      ['Young Human/Primate sORF ESMFold & CRISPRi Perturbation', `${B.young_esmfold_ge_0p70_pct}% (n=${B.young_esmfold_n}) pLDDT ≥ 0.70 (mean ${B.young_esmfold_mean_plddt})`, `LINC01405 CRISPRi: ${B.crispri_linc01405_deg_count} DEGs (${B.crispri_linc01405_top_go})`, 'Ordered alpha-helical cores + direct cardiomyocyte translational remodeling']
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Evolutionary / Functional Genomics Dataset','演化与功能基因组数据集')}</th><th>${L('Primary Empirical Rate','核心实证比例')}</th><th>${L('Statistical / Structural Metric','统计检验 / 结构指标')}</th><th>${L('Biological Conclusion','核心生物学结论')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td class="mono" style="font-weight:800;color:#0369a1;">${r[1]}</td><td class="mono">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  } else {
    const V = (M9.pillar3_spatial_visium_and_sc_lineages || {}).top_visium_izbz_induced_gold_seps || [];
    const CD = M9.pillar3_subclinical_microscopic_cd_gse57945 || {};
    const CDR = M9.pillar3_tcga_cdr_pfi_dss_survival || [];
    const rows = [
      ['14,976-Spot Post-MI 10x Visium IZ/BZ Spatial Surge', V.slice(0,3).map(x => `${x.symbol} (${x.izbz_fold_vs_ctrl}×)`).join(' | '), 'Cardiomyoblast & Cardiac ILC niches', 'Focal spatial induction of pro-senescent Cardio-SEPs inside human myocardial infarct border zones'],
      ['Vickers–Elkin 5-Fold OOF DCA (MAGNet HF n=356 & MASLD n=216)', 'HF pt=0.60: NB 0.264 → 0.294 (+2.95/100)', 'Avoids 28.3 HF interventions & 32.3–47.9 liver biopsies / 100', 'Positive clinical decision utility across threshold probabilities beyond NPPA+NPPB & TGFB1+TIMP1'],
      ['GSE57945 5-Stage Endoscopic/Microscopic CD Continuum (n=322)', `Early Microscopic vs Ctrl AUC = ${CD.microscopic_vs_nonibd_auc} (P = ${Number(CD.microscopic_vs_nonibd_p||1).toExponential(2)})`, '−0.25 (Ctrl) → −0.17 (cCD) → −0.03 (Micro) → +0.04 (Macro) → +0.41 (Deep Ulcer)', 'Captures subclinical microscopic mucosal inflammation prior to macroscopic ulceration'],
      ['TCGA-CDR Gold-Standard Clinical Outcomes (GI/Liver)', CDR.map(c => `${c.endpoint.split('_').pop()}: HR=${c.hr_high_vs_low_abi} (P=${c.logrank_p.toExponential(1)})`).join(' | '), 'n = 1,168–1,223 primary patients', 'Consistent prognostic stratification across Progression-Free Interval (PFI), DSS & OS']
    ];
    tbl.innerHTML = `<thead><tr><th>${L('Spatial / Clinical Outcome Benchmark','空间微区 / 临床决策与预后基准')}</th><th>${L('Headline Quantitative Metric','核心定量指标')}</th><th>${L('Clinical Scope / Continuum','临床覆盖范围与梯度')}</th><th>${L('Translational Impact','临床转化价值')}</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td class="mono" style="font-weight:800;color:#058c65;">${r[1]}</td><td class="mono">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  }
}


function downloadTurnkeySop24Csv() {
  const M10 = window.MOD10_NETWORK_SOP;
  if (!M10 || !M10.turnkey_all_24_sop_steps || !M10.turnkey_all_24_sop_steps.length) return;
  const cols = Object.keys(M10.turnkey_all_24_sop_steps[0]);
  const lines = [cols.join(',')];
  M10.turnkey_all_24_sop_steps.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] === undefined || r[c] === null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  const blob = new Blob([lines.join('\n')], {type: 'text/csv;charset=utf-8;'});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'EvoCardioGI_Table_S14B_Turnkey_24Step_BenchToClinic_Experimental_SOP.csv';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
}

function renderMod10NetworkSopBlock() {
  const M10 = window.MOD10_NETWORK_SOP;
  const tbl = document.getElementById('mod10DynamicTable');
  if (!M10 || !tbl) return;
  document.getElementById('mod10CardTitle').textContent = L(
    'Same-Donor 10,259-Loop Evolutionary Rewiring, Start-Codon & PCSK Maturation Grammar, Multivariable Stage/Grade Cox & Eisenberg/Boman/24-Step Turnkey SOP Studio',
    '同供体 10,259 条跨器官反馈回路演化重编程、起始密码子与 PCSK 加工语法、多变量分期校正 Cox 预后及 Eisenberg 成药性与 24 步湿实验标定工作台'
  );
  document.getElementById('mod10CardDesc').textContent = L(
    '87.4% Primate-rewired cross-organ feedback circuits & two-step receptor-to-cytosolic kinome relay (n = 15,991), canonical AUG/near-cognate 5+1 wobble rules & 45.5% PCSK/Furin prohormone cleavage, TNM-stage/grade-adjusted Cox & multi-ancestry 13-SEP parity, and 99.1% non-hemolytic Eisenberg receptor-ligand phase + 24-step bench-to-clinic SOP (Figure 15; Tables S14 & S14B).',
    '集成 87.4% 灵长类重塑跨器官反馈回路与两步式跨膜-胞内激酶接力 (n=15,991)、经典 AUG 富集与近同义密码子 5+1 摆动失活规则及 45.5% PCSK/Furin 双碱性前激素切割、扣除 TNM 分期/分级/年龄/性别的多变量独立 Cox 预后与跨族裔公平性，以及 99.1% Eisenberg 非溶血配体相区、98.2% 低 MHC-II 免疫原性与一键导出 24 步湿实验全流程 QC 标定表（Figure 15；Tables S14 & S14B）。'
  );
  const btn = document.getElementById('btnSop24Csv');
  if (btn) btn.textContent = L('24-Step Wet-Lab SOP CSV', '导出 24 步湿实验 SOP 表');
  const mode = (document.getElementById('mod10ViewMode') || {}).value || 'sop_24';
  if (mode === 'sop_24') {
    const steps = M10.turnkey_all_24_sop_steps || [];
    tbl.innerHTML = `<thead><tr><th>Step</th><th>${L('Module','实验模块')}</th><th>${L('Assay Step','标准实验步骤')}</th><th>${L('Key Reagent / Construct','关键载体 / 试剂')}</th><th>${L('Exact Dosing / Condition','精确剂量与条件')}</th><th>${L('QC Pass Threshold','定量质控红线')}</th></tr></thead><tbody>` +
      steps.map(s => `<tr>
        <td class="mono"><b>${s.Step_ID}</b></td>
        <td class="mono">${s.Experimental_Module.replace(/^Module\d+_/,'')}</td>
        <td><b>${s.Assay_Step_Name}</b><br><span style="font-size:13px;color:#64748b;">${s.Biological_System_or_Matrix}</span></td>
        <td class="mono">${s.Key_Reagent_or_Construct}</td>
        <td>${s.Exact_Dosing_or_Condition}</td>
        <td><span style="color:#058c65;font-weight:700;">${s.QC_Pass_Threshold}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'dev_eisenberg') {
    const D = M10.pillar4_pharmaceutical_developability || {};
    const top8 = D.top8_developability_profiles || [];
    tbl.innerHTML = `<thead><tr><th>Rank · Lead SEP</th><th>Mature Len (Cys)</th><th>Eisenberg &lt;H&gt; / μH</th><th>Boman Affinity (kcal/mol)</th><th>pI (Net Z @ pH 7.4)</th><th>Hemolysis / MHC-II / Alzet 2004 Formulation</th></tr></thead><tbody>` +
      top8.map(x => `<tr>
        <td class="mono"><b>#${x.rank} ${x.symbol}</b> (${x.orf_id})</td>
        <td class="mono">${x.mature_len_aa} aa (Cys=${x.cys_count})</td>
        <td class="mono">${x.eisenberg_H.toFixed(3)} / <b>${x.eisenberg_muH.toFixed(3)}</b></td>
        <td class="mono" style="font-weight:800;color:#0369a1;">+${x.boman_kcal_mol.toFixed(2)} kcal/mol</td>
        <td class="mono">pI ${x.pI.toFixed(2)} (${x.net_charge_pH74>=0?'+':''}${x.net_charge_pH74.toFixed(2)})</td>
        <td><span style="color:#058c65;font-weight:700;">Non-Lytic ✓ | Low MHC-II ✓</span> · <span class="mono">${x.alzet_buffer}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'multivar_cox') {
    const C = M10.pillar3_multivariable_stage_grade_cox || [];
    const A = (M10.pillar3_ancestry_8sep_and_pancardiomyopathy || {}).ancestry_8sep_parity || {};
    const cRows = C.map(c => `<tr>
      <td><b>TCGA-CDR ${c.endpoint_label}</b></td>
      <td class="mono">n=${c.n_patients} (${c.n_events} events)</td>
      <td class="mono" style="font-weight:800;color:#dc4c18;">ABI aHR = ${c.abi_per_sd_aHR.toFixed(3)} (${c.abi_ci95[0].toFixed(3)}–${c.abi_ci95[1].toFixed(3)})</td>
      <td class="mono">Z = +${c.abi_wald_z.toFixed(2)} (P = ${c.abi_multivar_p.toExponential(2)})</td>
      <td>Independent of AJCC Stage III/IV (aHR=${c.ajcc_stage34_aHR.toFixed(2)}), Grade G3/G4, Age & Sex</td>
    </tr>`).join('');
    const aRows = Object.keys(A).map(k => `<tr style="background:#f8fafc;">
      <td><b>MAGNet ${k} Cohort</b></td>
      <td class="mono">n=${A[k].n} (HF=${A[k].n_hf}, NF=${A[k].n_nf})</td>
      <td class="mono" style="font-weight:800;color:#058c65;">13-SEP OOF AUC = ${A[k].sep_panel_oof_auc.toFixed(3)}</td>
      <td class="mono">+NPPA/NPPB AUC = ${A[k].combined_nppa_nppb_sep_oof_auc.toFixed(3)}</td>
      <td>Ancestry-invariant diagnostic parity; PROTECT UC DLEU1 vs PUCAI ρ = −0.366 (P = 6.3e-8)</td>
    </tr>`).join('');
    tbl.innerHTML = `<thead><tr><th>${L('Multivariable / Ancestry Cohort','多变量预后 / 跨族裔队列')}</th><th>Sample Scope</th><th>Primary Adjusted Hazard / OOF AUC</th><th>Significance / Combined Gain</th><th>Clinical Interpretation</th></tr></thead><tbody>` + cRows + aRows + `</tbody>`;
  } else {
    const P1 = M10.pillar1_feedback_circuit_and_kinome_relay || {};
    const P2 = M10.pillar2_initiation_pcsk_and_crispri || {};
    const rows = [
      ['10,259 Same-Donor Paired GTEx Heart ⇄ GI/Liver Loops', `${P1.total_primate_rewired_loops_pct}% (${P1.total_primate_rewired_loops_n}/${P1.n_gtex_same_donor_feedback_loops}) Primate-Rewired`, `41.6% Tier-2⇄Tier-2 | 45.8% Chimeric | 12.6% Tier-1⇄Tier-1`, 'Heart_AA⇄Liver (1,927) & Heart_LV⇄Ileum (1,481) dominate inter-organ coupling'],
      ['15,991 AlphaFold Kinome Two-Step Relay Triads', `Receptor/Secreted Kinases: ${P1.extracellular_mean_proportion_mediated_pct}% mediated (n=${P1.extracellular_receptor_secreted_kinase_triads_n})`, `vs Cytosolic ${P1.intracellular_mean_proportion_mediated_pct}% (MWU P = ${Number(P1.mann_whitney_p_receptor_vs_cytosolic_mediation||1).toExponential(2)})`, 'Extracellular FAM20C/ACVR1B/TGFBR1 entry switches gate CMGC/CAMK/AGC/STE relays'],
      ['Start-Codon Selection & Codon-Matched 5+1 Wobble Rule', `Gold Canonical AUG = ${P2.gold_canonical_atg_pct}% vs 4-Gate ${P2.s2_canonical_atg_pct}%`, `Fisher OR = ${P2.fisher_or_gold_vs_4gate_canonical_atg} (P = ${Number(P2.fisher_p_gold_vs_4gate_canonical_atg||1).toExponential(2)})`, '35.5% near-cognate Gold SEPs covered by silent wobble rules (CTG→CTA, GTG→GTA, TTG→TTA)'],
      ['Bimodal PCSK1/2/Furin Maturation & Primary CF/Liver Ribo-seq', `45.45% (50/110) Two-Step SPase+PCSK vs 54.55% SPase-only`, `CF Ribo+ = ${P2.primary_cardiac_fibroblast_ribo_active_s2_pct}% (176 TGFβ-remodeled) | Liver Ribo+ = ${P2.primary_human_liver_ribo_active_s2_pct}%`, 'Mirrors pro-BNP/proglucagon dibasic maturation; DLEU1 cardiac FB TGF-β1 Ribo LFC = +0.91']
    ];
    tbl.innerHTML = `<thead><tr><th>Systems / Translational Architecture</th><th>Headline Empirical Rate</th><th>Stratified Breakdown / Test</th><th>Mechanistic Principle</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td class="mono" style="font-weight:800;color:#0369a1;">${r[1]}</td><td class="mono">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  }
}


function downloadRtQpcr16Csv() {
  const M11 = window.MOD11_FIREWALL_EAT_QPCR;
  if (!M11 || !M11.turnkey_all_16_qpcr_primers || !M11.turnkey_all_16_qpcr_primers.length) return;
  const cols = Object.keys(M11.turnkey_all_16_qpcr_primers[0]);
  const lines = [cols.join(',')];
  M11.turnkey_all_16_qpcr_primers.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] === undefined || r[c] === null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  const blob = new Blob([lines.join('\n')], {type: 'text/csv;charset=utf-8;'});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'EvoCardioGI_Table_S15B_16Pair_Human_Mouse_SantaLucia_RTqPCR_Primers.csv';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
}

function renderMod11FirewallEatQpcrBlock() {
  const M11 = window.MOD11_FIREWALL_EAT_QPCR;
  const tbl = document.getElementById('mod11DynamicTable');
  if (!M11 || !tbl) return;
  document.getElementById('mod11CardTitle').textContent = L(
    'Same-Donor Whole-Blood Leukocyte Firewall, 1.56M Cardiac Single-Cell Epicardial Adipose (EAT) Sender Niche, HF/MASH/IBD Clinical Drug-Target Coupling & 16-Pair Human/Mouse RT-qPCR Primer Studio',
    '同供体全血白细胞去混杂防火墙、156 万心脏单细胞心外膜脂肪（EAT）内分泌源、心衰/MASH/IBD 临床药物靶点偶联与 16 对人鼠 RT-qPCR 引物工作台'
  );
  document.getElementById('mod11CardDesc').textContent = L(
    '92.5% Whole-Blood leukocyte orthogonality (|blood r| < 0.20, 4.73x solid-organ ratio) & 160 non-malignant normal parenchyma baselines, left-ventricular epicardial adipose tissue (EAT, 26.5%) #1 cardiac endocrine sender niche & 50.0% multi-exon spliced Gold SEPs, clinical couplings to ADRB1/MYH6/SERCA2a, Resmetirom receptor THRB & anti-TNF resistance triad OSM/OSMR/TREM1 (5-fold OOF AUC = 0.807), and 16-pair SantaLucia Tm-calibrated RT-qPCR atlas (Figure 16; Tables S15 & S15B).',
    '集成 92.5% GTEx 同供体全血白细胞正交防火墙（|blood r|<0.20，固相器官信号比 4.73×）与 160 例正常消化/肝实质及 50 对同患者配对基线、156 万心脏单细胞心外膜脂肪（EAT，26.5%）第一分泌源与 50.0% 多外显子剪接结构、1,262 例临床活检中心衰 ADRB1/MYH6/SERCA2a 与 MASH 新药 Resmetirom 受体 THRB 及 IBD 抗 TNF 耐药三联轴 OSM/OSMR/TREM1 偶联（5 折 OOF AUC=0.807），并支持一键导出 16 对人鼠统一 60°C 退火 RT-qPCR 引物表（Figure 16；Tables S15 & S15B）。'
  );
  const btn = document.getElementById('btnQpcr16Csv');
  if (btn) btn.textContent = L('16-Pair Human/Mouse qPCR CSV', '导出 16 对人鼠 qPCR 引物表');
  const mode = (document.getElementById('mod11ViewMode') || {}).value || 'qpcr_16';
  if (mode === 'qpcr_16') {
    const prms = M11.turnkey_all_16_qpcr_primers || [];
    tbl.innerHTML = `<thead><tr><th>ID · Target</th><th>Species / Role</th><th>Forward Primer (5'→3')</th><th>Reverse Primer (5'→3')</th><th>Tm (ΔTm) · Amplicon</th><th>Splice / SOP QC Gate</th></tr></thead><tbody>` +
      prms.map(p => `<tr>
        <td class="mono"><b>${p.Primer_ID}</b><br><i>${p.Target_Symbol}</i></td>
        <td><span style="font-size:13px;font-weight:700;">${p.Species_Assembly}</span><br><span style="font-size:13px;color:#64748b;">${p.Functional_Tier_and_Role}</span></td>
        <td class="mono" style="color:#0369a1;font-weight:700;">${p.Forward_Primer_5to3}</td>
        <td class="mono" style="color:#058c65;font-weight:700;">${p.Reverse_Primer_5to3}</td>
        <td class="mono">${p.Fwd_Tm_C.toFixed(2)}/${p.Rev_Tm_C.toFixed(2)}°C (Δ${p.Delta_Tm_C.toFixed(2)}°) · <b>${p.Amplicon_bp} bp</b></td>
        <td style="font-size:13px;">${p.Splice_or_gDNA_Control_Architecture}</td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'drug_targets') {
    const D = M11.pillar3_clinical_drug_target_couplings || [];
    const O = M11.pillar3_antitnf_refractory_oof_endotype || {};
    const dRows = D.map(d => `<tr>
      <td><b>${d.domain.replace(/_/g,' ')}</b></td>
      <td class="mono"><b><i>${d.target_gene}</i></b></td>
      <td class="mono">${d.cohort_primary}</td>
      <td class="mono" style="font-weight:800;color:${d.rho_primary>=0?'#dc4c18':'#0369a1'};">ρ = ${d.rho_primary>=0?'+':''}${d.rho_primary.toFixed(3)} (P = ${Number(d.p_primary).toExponential(2)})</td>
      <td>${d.mechanism}</td>
    </tr>`).join('');
    const oRows = Object.keys(O).map(k => `<tr style="background:#f8fafc;">
      <td><b>5-Fold OOF Anti-TNF-Refractory Endotype</b></td>
      <td class="mono"><b>SEP-Only Panel</b></td>
      <td class="mono">${k} (n=${O[k].n})</td>
      <td class="mono" style="font-weight:800;color:#058c65;">OOF AUC = ${O[k].oof_roc_auc.toFixed(3)} (d = +${O[k].cohens_d.toFixed(2)}, P = ${Number(O[k].p_val).toExponential(2)})</td>
      <td>Stratifies top-quartile OSM/OSMR/TREM1 primary anti-TNF biologic resistance prior to therapy</td>
    </tr>`).join('');
    tbl.innerHTML = `<thead><tr><th>Clinical Therapeutic Axis</th><th>Target / Panel</th><th>Biopsy Cohort</th><th>Spearman ρ / 5-Fold OOF AUC</th><th>Pharmacological &amp; Translational Mechanism</th></tr></thead><tbody>` + dRows + oRows + `</tbody>`;
  } else if (mode === 'eat_splice') {
    const P2 = M11.pillar2_cardiac_singlecell_eat_and_splicing || {};
    const nb = P2.gold_niche_breakdown || {};
    const mb = P2.master_niche_breakdown || {};
    const rows = Object.keys(nb).map(k => `<tr>
      <td><b>${k.replace(/_/g,' ')}</b></td>
      <td class="mono" style="font-weight:800;color:#0369a1;">${nb[k].pct}% (${nb[k].n}/${P2.gold_named_niche_n} Gold)</td>
      <td class="mono">${mb[k] ? mb[k].pct + '% (' + mb[k].n + ' Master)' : '—'}</td>
      <td>${k.includes('EAT') ? 'Shares fascia-free unobstructed coronary microcirculation with LV myocardium (CASC2)' : (k.includes('Cardiomyo') ? 'Contractile myocardial sender niche (PPP1R14B-AS1; 9.34x post-MI IZ/BZ)' : (k.includes('Pericyte') ? 'Microvascular mural sender gate (TRAF3IP2-AS1 34.5%, CCDC144NL-AS1, ZBTB11-AS1)' : 'Resident vascular/stromal/neuro-immune cardiac micropeptide sender compartment'))}</td>
    </tr>`).join('');
    const exRow = `<tr style="background:#f8fafc;">
      <td><b>Multi-Exon Spliced sORF Architecture (≥2 Exons)</b></td>
      <td class="mono" style="font-weight:800;color:#058c65;">${P2.gold_multi_exon_ge2_pct}% (${P2.gold_multi_exon_ge2_n}/110 Gold)</td>
      <td class="mono">${P2.s2_multi_exon_ge2_pct}% (${P2.s2_multi_exon_ge2_n}/1,554 4-Gate)</td>
      <td>2-exon: 40, 3-exon: 13, 4-exon: 2; enables intron-spanning cDNA-specific RT-qPCR &amp; primate developmental coregulation</td>
    </tr>`;
    tbl.innerHTML = `<thead><tr><th>1.56M Cardiac Single-Cell Sender Niche / Splice Topology</th><th>Gold Endocrine Share</th><th>1,258-Host Master Share</th><th>Anatomical &amp; Molecular Significance</th></tr></thead><tbody>` + rows + exRow + `</tbody>`;
  } else {
    const P1 = M11.pillar1_wholeblood_firewall_and_normal_parenchyma || {};
    const rows = [
      ['Same-Donor GTEx Whole-Blood Leukocyte Firewall (Track-A, n=1,061)', `${P1.trackA_blood_lt020_pct}% (${P1.trackA_blood_lt020_n}/${P1.trackA_sig_axes_n}) |blood r| < 0.20`, `Mean |blood r| = ${P1.trackA_mean_abs_blood_myeloid_r} vs inter-organ ${P1.trackA_mean_abs_interorgan_partial_r} (${P1.trackA_interorgan_to_blood_ratio}×)`, '87.84% < 0.15; rules out passenger circulating leukocyte confounding'],
      ['All-Track Significant Directional Axes Paired with Whole-Blood (n=10,018)', `${P1.all_tracks_blood_lt020_pct}% (${P1.all_tracks_blood_lt020_n}/${P1.all_tracks_sig_axes_n}) |blood r| < 0.20`, `Mean |blood r| = ${P1.all_tracks_mean_abs_blood_myeloid_r}`, 'Heart→GI targets mucosal leak (419) & barrier (108); GI/Liver→Heart targets NR4A3 (236) & FAO (66)'],
      ['160 Non-Malignant Normal Human GI/Liver Parenchyma Tissues (Code 11)', `FAM20C → SERPINE1 ρ = +0.798 (P = 1.48e-36)`, `TGFBR1 → COL1A1 ρ = +0.417 (P = 4.20e-8) | STK11 ↔ PRKAA2 P = 1.97e-6`, 'Confirms kinase-effector relays operate physiologically in non-neoplastic solid-organ parenchyma'],
      ['50 Matched Same-Patient Normal-to-Pathological Human Liver Pairs (n=421)', `Paired Δ = +${P1.matched_same_patient_mean_delta_abi_sd} SD (t = +${P1.matched_same_patient_paired_t}, P = ${Number(P1.matched_same_patient_paired_p).toExponential(2)})`, `Elevated in ${P1.matched_same_patient_elevated_pct}% pairs | Full Cohort AUC = ${P1.unpaired_normal_vs_pathological_abi_auc}`, 'Captures within-donor loss of CASC2/DLEU1/CPT1A/THRB against FASN lipogenic surge']
    ];
    tbl.innerHTML = `<thead><tr><th>Physiological Deconfounding / Homeostatic Benchmark</th><th>Primary Empirical Metric</th><th>Comparative / Paired Test</th><th>Biological Interpretation</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td class="mono" style="font-weight:800;color:#0369a1;">${r[1]}</td><td class="mono">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  }
}


function downloadOrderReady96Well32Csv() {
  const M12 = window.MOD12_SPATIAL_HIPPO_96WELL;
  if (!M12 || !M12.turnkey_all_32_order_ready_items || !M12.turnkey_all_32_order_ready_items.length) return;
  const cols = Object.keys(M12.turnkey_all_32_order_ready_items[0]);
  const lines = [cols.join(',')];
  M12.turnkey_all_32_order_ready_items.forEach(r => {
    lines.push(cols.map(c => {
      const v = String(r[c] === undefined || r[c] === null ? '' : r[c]);
      return v.includes(',') || v.includes('"') ? '"' + v.replace(/"/g, '""') + '"' : v;
    }).join(','));
  });
  const blob = new Blob([lines.join('\n')], {type: 'text/csv;charset=utf-8;'});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'EvoCardioGI_Table_S16B_32Item_OrderReady_Reconstitution_and_96Well_Plate_Blueprint.csv';
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
}

function renderMod12SpatialHippo96WellBlock() {
  const M12 = window.MOD12_SPATIAL_HIPPO_96WELL;
  const tbl = document.getElementById('mod12DynamicTable');
  if (!M12 || !tbl) return;
  document.getElementById('mod12CardTitle').textContent = L(
    '14,976-Spot Post-MI Spatial Bipolarity, 7,303-Sample RPPA Hippo-YAP / NF-κB / FOXO3a / Caveolin-1 Triad, Dual-Organ PGC-1α / PINK1 / Ketone BDH1 & 32-Item Order-Ready 96-Well Blueprint Studio (Milestone v2.0)',
    '14,976 点心梗空间双极化、7,303 例 RPPA Hippo-YAP/NF-κB/FOXO3a/Caveolin-1 蛋白轴、心肝双器官 PGC-1α/PINK1/酮体 BDH1 与 32 项试剂订购及三板 96 孔排布工作台（里程碑 v2.0）'
  );
  document.getElementById('mod12CardDesc').textContent = L(
    '61.2% Post-MI 10x Visium spatial polarization (IZ/BZ stress pole vs healthy-LV/EAT pole) & LINC01405 CRISPRi translational control (P = 7.6e-16), RPPA NF-κB p65_pS536 suppression, Hippo-YAP / FOXO3A_pS318/321 antagonism & Caveolin-1 endocytic coupling (P = 1.3e-75), dual-organ PGC-1α/PINK1/BDH1 & prospective UC IV-steroid rescue (OOF AUC = 0.838) / CD deep ulcer (0.696), and 32-item vendor reconstitution & 3-plate 96-well map (Figure 17; Tables S16 & S16B).',
    '集成 14,976 点心梗空间双极重塑（61.2% 黄金微肽空间极化）与心肌细胞 LINC01405 CRISPRi 翻译调控（P=7.6e-16）、7,303 例 RPPA 炎性衰老开关 NF-κB p65_pS536 抑制与 Hippo-YAP / FOXO3a 出核磷酸化拮抗及 Caveolin-1 内吞微区（P=1.3e-75）、心肝双器官 PGC-1α/PINK1/酮体酶 BDH1 崩解与前瞻性 UC 静脉激素抢救（OOF AUC=0.838）/ CD 深溃疡（0.696），并支持一键导出 32 项试剂精确复溶与三块 96 孔板排布蓝图（Figure 17；Tables S16 & S16B）。'
  );
  const btn = document.getElementById('btnBlueprint32Csv');
  if (btn) btn.textContent = L('32-Item Vendor & 96-Well CSV', '导出 32 项订购与 96 孔排板表');
  const mode = (document.getElementById('mod12ViewMode') || {}).value || 'blueprint_32';
  if (mode === 'blueprint_32') {
    const items = M12.turnkey_all_32_order_ready_items || [];
    tbl.innerHTML = `<thead><tr><th>Item ID · Target</th><th>Category / MW</th><th>Order-Ready Sequence or Construct Spec</th><th>Exact 1.00 mM Stock Reconstitution Recipe</th><th>96-Well Plate Coordinates &amp; SOP Gate</th></tr></thead><tbody>` +
      items.map(x => `<tr>
        <td class="mono"><b>${x.Item_ID}</b><br><i>${x.Target_Symbol}</i></td>
        <td><span style="font-size:13px;font-weight:700;">${x.Reagent_Category.replace(/^\d+_/,'').replace(/_/g,' ')}</span><br><span class="mono" style="font-size:13px;color:#64748b;">${x.Molecular_Weight_or_Size}</span></td>
        <td class="mono" style="font-size:13px;">${x.Exact_Sequence_or_Construct_Spec}</td>
        <td style="color:#0369a1;font-weight:600;font-size:13px;">${x.Master_Stock_Reconstitution_Recipe}</td>
        <td style="font-size:13px;"><b>${x.Plate_and_96Well_Coordinates}</b><br><span style="color:#058c65;">${x.Linked_SOP_and_Pass_Criterion}</span></td>
      </tr>`).join('') + `</tbody>`;
  } else if (mode === 'mito_prosp') {
    const M = M12.pillar3_dual_organ_mito_ketone_mitokines || [];
    const P = M12.pillar3_prospective_ibd_outcomes || {};
    const mRows = M.map(m => `<tr>
      <td><b>${m.cohort}</b></td>
      <td class="mono"><b><i>${m.target_gene}</i></b></td>
      <td class="mono">${m.primary_index}</td>
      <td class="mono" style="font-weight:800;color:${m.rho_primary>=0?'#dc4c18':'#0369a1'};">ρ = ${m.rho_primary>=0?'+':''}${m.rho_primary.toFixed(3)} (P = ${Number(m.p_primary).toExponential(2)})</td>
      <td>${m.mechanism}</td>
    </tr>`).join('');
    const pRows = Object.keys(P).map(k => `<tr style="background:#f8fafc;">
      <td><b>${k.replace(/_/g,' ')}</b></td>
      <td class="mono"><b>15-Gold-SEP OOF</b></td>
      <td class="mono">n=${P[k].n}</td>
      <td class="mono" style="font-weight:800;color:#058c65;">OOF AUC = ${P[k].oof_roc_auc.toFixed(3)} (d = +${P[k].cohens_d.toFixed(2)}, P = ${Number(P[k].p_val).toExponential(2)})</td>
      <td>Prospective pediatric IBD clinical &amp; endoscopic severity stratification</td>
    </tr>`).join('');
    tbl.innerHTML = `<thead><tr><th>Clinical Biopsy Cohort / Trial</th><th>Target / Classifier</th><th>Index / Sample Size</th><th>Spearman ρ / 5-Fold OOF AUC</th><th>Bioenergetic or Prospective Clinical Mechanism</th></tr></thead><tbody>` + mRows + pRows + `</tbody>`;
  } else if (mode === 'rppa_triad') {
    const R = M12.pillar2_rppa_nfkb_hippo_foxo3a_caveolin1 || [];
    tbl.innerHTML = `<thead><tr><th>Predictor SEP / Kinase</th><th>Human RPPA Target</th><th>GI/Liver (n=1,270)</th><th>Pan-Human (n=7,303)</th><th>Post-Translational Mechanism</th></tr></thead><tbody>` +
      R.map(r => `<tr>
        <td class="mono"><b>${r.predictor}</b></td>
        <td class="mono"><b>${r.rppa_target}</b></td>
        <td class="mono" style="font-weight:800;color:${r.rho_gi_liver>=0?'#dc4c18':'#0369a1'};">ρ = ${r.rho_gi_liver>=0?'+':''}${r.rho_gi_liver.toFixed(3)} (P = ${Number(r.p_gi_liver).toExponential(2)})</td>
        <td class="mono">ρ = ${r.rho_pan_human>=0?'+':''}${r.rho_pan_human.toFixed(3)} (P = ${Number(r.p_pan_human).toExponential(2)})</td>
        <td>${r.mechanism}</td>
      </tr>`).join('') + `</tbody>`;
  } else {
    const S = M12.pillar1_spatial_izbz_crispri_and_tevar || {};
    const rows = [
      ['14,976-Spot Post-MI 10x Visium Spatial Detection', `Master ${S.master_spatially_detected_pct}% (${S.master_spatially_detected_n}/1,258) | Gold ${S.gold_spatially_detected_pct}% (${S.gold_spatially_detected_n}/110)`, `${S.gold_bipolar_remodeled_total_pct}% (52/85) Spatially Polarized (≥1.5×)`, '32.94% (28/85) IZ/BZ-induced stress pole (PPP1R14B-AS1, CIRBP-AS1) vs 28.24% (24/85) healthy-LV/EAT pole (PDZRN3-AS1, LINC00630)'],
      ['Human Cardiomyocyte CRISPRi Knockdown (LINC01405, 39,296 Genes)', `Target LFC = ${S.crispri_linc01405_knockdown_lfc} (Padj = 3.79e-4)`, `GO Cytoplasmic Translation P = 7.58e-16`, 'Directly reprograms peptide biosynthetic process (P = 5.09e-11) & structural constituent of ribosome (P = 6.27e-10)'],
      ['Cross-Mammalian Pairwise Myocardial Ribo-seq TEvar Atlas', `Human vs Chimp = 1,016 | Human vs Macaque = 969`, `Human vs Gorilla CM = 778 | Human vs Mouse LV = 417`, 'Quantifies rapid hominoid/primate translational efficiency rewiring grafted onto conserved mammalian cardiac core']
    ];
    tbl.innerHTML = `<thead><tr><th>Spatial / Perturbation / Evolutionary Benchmark</th><th>Primary Quantitative Metric</th><th>Secondary Test / Enrichment</th><th>Mechanistic Significance</th></tr></thead><tbody>` +
      rows.map(r => `<tr><td><b>${r[0]}</b></td><td class="mono" style="font-weight:800;color:#0369a1;">${r[1]}</td><td class="mono">${r[2]}</td><td>${r[3]}</td></tr>`).join('') + `</tbody>`;
  }
}

const figs = [
    {
      fn: 'Graphical_Abstract_EvoCardioGI_PepAtlas_450DPI.png',
      en_t: 'Graphical Abstract · 1:1 Zero-Banner Four-Module Synthesis (2925×2925 px @ 450 DPI)',
      en_d: 'Synthesizes 28,540→1,554→111 4-gate secretome triage (1), 919-donor 14-organ bidirectional circuitry (2), primate messengers converging onto ancient kinase switches & 1,263 RPPA tumors (3), and 7-workspace server & XGBoost transfer (4).',
      zh_t: 'Graphical Abstract · 1:1 方形零顶栏图文摘要 (2925×2925 px @ 450 DPI)',
      zh_d: '四模块浓缩呈现 28,540→1,554→111 四重生物物理外泌筛选（1）、919 位同供体 14 器官双向网络（2）、灵长类微肽汇聚古老激酶开关与 1,263 例 RPPA 验证（3）及零后端七工作区与跨器官 XGBoost 迁移（4）。'
    },
    {
      fn: 'Fig1_PanHuman_Primate_sORF_Secretome_Funnel.png',
      en_t: 'Figure 1 · Pan-Human & Primate sORF Four-Gate Biophysical Secretome Funnel & Evolutionary Tiers',
      en_d: 'Six-stage funnel across 28,540 sORFs (a), Track-A vs. 97.5%-conserved Track-B evolutionary control (b), N-terminal KD8 hydropathy (c), and 70 primary Ribo-seq libraries + MS Peptideins (d).',
      zh_t: 'Figure 1 · 人类与灵长类非经典微肽四重生物物理外泌漏斗与演化分层',
      zh_d: '28,540 个翻译 sORF 四重外泌漏斗（a）、Track-A 与 97.5% 保守 Track-B 演化对照（b）、N 端疏水核分布（c）及 70 套原代 Ribo-seq 与质谱 Peptidein 支持（d）。'
    },
    {
      fn: 'Fig2_GTEx14Organ_Bidirectional_PartialCorr_Atlas.png',
      en_t: 'Figure 2 · Same-Donor 14-Organ 4-Covariate-Residualized Bidirectional Partial Correlation Atlas (n = 919)',
      en_d: '4 cardiovascular × 9 digestive organ density matrix (a), Direction A volcano (b), Direction B volcano (c), and paired ileal HOTAIRM1 → LV NR4A3 regression (d).',
      zh_t: 'Figure 2 · GTEx v8 14 器官同供体（n = 919）四协变量残差化双向偏相关图谱',
      zh_d: '4 心血管 × 9 消化器官显著互作矩阵（a）、心→消火山图（b）、消→心火山图（c）及回肠 HOTAIRM1 → 左室 NR4A3 配对回归（d）。'
    },
    {
      fn: 'Fig3_54Tissue_Specificity_and_Coupled_Feedback_Loops.png',
      en_t: 'Figure 3 · 54-Tissue Yanai τ Endocrine Specificity Quadrants & 10,259 Coupled Feedback Loops',
      en_d: 'Organ dominance vs. 54-tissue Yanai τ ≥ 0.35 isolating 49 Gold Cardio-SEPs and 62 Gold Entero/Hepato-SEPs (a), top coupled loops (b), and 14-organ TPM matrix (c).',
      zh_t: 'Figure 3 · 54 组织内分泌特异度象限、10,259 条双向互馈环路与 14 器官表达谱',
      zh_d: '器官优势比与 Yanai τ ≥ 0.35 分离 49 个心源与 62 个肝肠源黄金微肽（a）、核心互馈环路（b）及 14 器官中位表达谱（c）。'
    },
    {
      fn: 'Fig4_MultiCohort_Clinical_and_RiboSeq_Validation.png',
      en_t: 'Figure 4 · Eight-Cohort Clinical HF, MASLD/NASH & IBD Remodeling + Primary Organ Ribo-seq Validation',
      en_d: 'Differential expression across 4 HF cohorts (a) and 4 MASLD/NASH/IBD cohorts (b), primary LV/fibroblast/liver Ribo-seq CPM (c), and 0–100 Composite Priority Scores (d).',
      zh_t: 'Figure 4 · 8 大人类临床心衰/MASLD/IBD 队列重塑与原代组织翻译组验证',
      zh_d: '心衰队列（a）与 MASLD/NASH/IBD 队列（b）差异重塑、原代左室/成纤维/肝脏 Ribo-seq 丰度（c）及双向综合优先级评分（d）。'
    },
    {
      fn: 'Fig5_SingleCell_156M_and_Spatial_Visium_Niche_Atlas.png',
      en_t: 'Figure 5 · Cellular Origins Across 1.56M Human Cardiac Single Cells & 14,976 Post-MI 10x Visium Spots',
      en_d: '8-lineage cardiac single-cell dot plot (a), 6-niche z-enrichment heatmap (b), and post-MI border/ischemic vs. control Visium spatial remodeling (c).',
      zh_t: 'Figure 5 · 155.9 万人类心脏单细胞谱系溯源与 14,976 位点心梗 10x Visium 空间微环境',
      zh_d: '八大心脏细胞谱系富集点图（a）、六大生态位 z 热图（b）及心梗缺血边界区对比健康左室空间表达重塑（c）。'
    },
    {
      fn: 'Fig6_Lead_Micropeptide_Hydropathy_and_WetLab_Blueprints.png',
      en_t: 'Figure 6 · Signal-Peptide Cleavage Hydropathy Maps of MS Peptideins & Causal Uncoupling Blueprints',
      en_d: 'Kyte–Doolittle cleavage profiles of ZBTB11-AS1 (88→74 aa; a) and PPP1R14B-AS1 (49→22 aa TWS↓AG; b), 1.4–10.8 kDa solubility window (c), and uncoupling matrix (d).',
      zh_t: 'Figure 6 · 质谱确证微肽信号肽切割疏水曲线与双层级因果解耦蓝图',
      zh_d: 'ZBTB11-AS1（a）与 PPP1R14B-AS1（b）切割疏水曲线、1.4–10.8 kDa 理化溶解度窗口（c）及宿主 RNA/微肽因果解耦矩阵（d）。'
    },
    {
      fn: 'Fig7_MultiCohort_Clinical_Diagnostics_and_Multimorbidity.png',
      en_t: 'Figure 7 · Stratified 5-Fold CV Clinical Diagnostic ROC (n = 1,262) & MASLD Kleiner F0–F4 Trajectories',
      en_d: 'Out-of-fold 8-peptide ROC curves up to 0.983 and 0.999 (a, b), single-peptide multimorbidity heatmap (c), and monotonic Kleiner F0→F4 fibrosis progression (d).',
      zh_t: 'Figure 7 · 多队列 5 折交叉验证临床诊断 ROC (n = 1,262) 与 MASLD F0–F4 纤维化演进轨迹',
      zh_d: '5 折交叉验证 8 微肽组合 ROC 曲线（a, b）、单肽共病热图（c）及 216 例人类肝穿刺 Kleiner F0→F4 分期轨迹（d）。'
    },
    {
      fn: 'Fig8_AlphaFold_Kinome_372SerThr_Signaling_and_Motif_Atlas.png',
      en_t: 'Figure 8 · AlphaFold Kinome SLiMs, Extracellular FAM20C Switches & 15,991 Sobel Mediation Triads',
      en_d: 'FAM20C S-x-E/D (16.4%), MAPK D-motif (18.2%) & CDK RxL (21.8%) maps (a), 15,991 kinase family triads (b, c), and hepatic PPP1R14B-AS1 → cardiac ACVR1B/FAM20C/STK4 → NR4A3 triad (d).',
      zh_t: 'Figure 8 · AlphaFold Kinome 激酶识别基序、FAM20C 胞外磷酸化开关与 15,991 条中介三元组',
      zh_d: 'FAM20C S-x-E/D 与 MAPK/CDK 对接基序分布（a）、激酶家族中介分布与核心榜单（b, c）及肝脏 PPP1R14B-AS1→心脏 ACVR1B/FAM20C/STK4→NR4A3 架构（d）。'
    },
    {
      fn: 'Fig9_Evolutionary_Asymmetry_Functional_Convergence_and_CrossStress_ML.png',
      en_t: 'Figure 9 · Phylostratigraphic Asymmetry (OR = 270.2), 643.4× Convergence & Cross-Stress XGBoost Transfer',
      en_d: 'Primate Gold SEPs vs. conserved kinases & Track-B control (a), 10,000-permutation Lin BMA convergence (b, P=0.035), 643.4× UpSet Jaccard (c), and cross-organ XGBoost AUC up to 0.952 (d).',
      zh_t: 'Figure 9 · 演化地层不对称 (OR = 270.2)、643.4 倍功能语义趋同与跨器官 XGBoost 零样本迁移',
      zh_d: '上下游演化不对称与 Track-B 保守内参（a）、万次置换语义趋同检验（b, P=0.035）、643.4 倍跨器官趋同（c）及跨器官 XGBoost 迁移分类（d, 峰值 AUC=0.952）。'
    },
    {
      fn: 'Fig10_TCGA_RPPA_PhosphoSignaling_and_Clinical_Survival_Validation.png',
      en_t: 'Figure 10 · Human TCGA RPPA Site-Specific Phosphoproteome Coupling (n = 1,263) & Cox Survival (n = 1,737)',
      en_d: '692 phospho-couplings across 12 core RPPA antibodies (a), Pan-GI/Liver PFI KM curve (b, P=4.6e-18), TCGA-LIHC OS KM curve (c, P=0.038), and adjusted Cox forest plot (d, HR=1.62).',
      zh_t: 'Figure 10 · 人类 TCGA RPPA 位点特异磷酸化蛋白组耦合 (n = 1,263) 与多因素生存验证 (n = 1,737)',
      zh_d: '12 种核心 RPPA 磷酸化位点耦合点阵（a）、泛消化道/肝脏 PFI 生存曲线（b）、TCGA-LIHC 肝癌 OS 曲线（c）及多因素校正 Cox 森林图（d, HR=1.62）。'
    },
    {
      fn: 'Fig11_Database_Architecture_and_DualTier_Uncoupling_450DPI.png',
      en_t: "Figure 11 · Relational SQLite Schema, 7-Workspace Zero-Backend SPA & Falsifiable '5+1' Transmembrane/PRM Pipeline",
      en_d: 'SQLite v1.4 ER architecture & <50 ms JSON engine (a), 7 bilingual workspaces & zero-upload RAM scanner (b), and 5+1 truth matrix + BS³/MST & 4°C/37°C endocytic + 30-kDa plasma ¹³C/¹⁵N PRM-MS pipeline (c).',
      zh_t: 'Figure 11 · SQLite v1.4 关系架构、七工作区零后端双语 SPA 与可证伪「5+1」跨膜/血浆 PRM-MS 流水线',
      zh_d: 'SQLite v2.0 关系架构与亚 50 ms 静态引擎（a）、七大双语工作区与零上传 RAM 扫描器（b）及 5+1 真值矩阵 + BS³/MST 与 4°C/37°C 内吞 + 30-kDa 血浆 ¹³C/¹⁵N PRM-MS 闭环（c）。'
    }
    ,{
      fn: 'Fig12_CellDeconfounded_Causal_Specificity_and_Antagonistic_Balance_450DPI.png',
      en_t: 'Figure 12 · 6-Covariate Microenvironment Purity Firewall (n = 2,525), Dual-Axis ABI DeLong Gain, SABV/Etiology & Kinase Ablation',
      en_d: '91.7% (11/12) RPPA phospho-couplings & myocardial/hepatic CPT1A-PPARA FAO links survive 6-covariate cell-purity adjustment (a); ABI improves MAGNet HF 5-fold CV AUC over NPPA+NPPB (0.832→0.871, DeLong P=0.0039, cNRI=+0.753; b); ICM/DCM/Male/Female SABV & deep ulcer validation (c); leave-kinase-out & TOP-IDP SLiM loop disorder (+58.5%; d).',
      zh_t: 'Figure 12 · 六协变量微环境纯度防火墙 (n = 2,525)、双轴拮抗指数 ABI 增量诊断、病因/性别分层与激酶因果消融',
      zh_d: '91.7% (11/12) RPPA 磷酸化耦合及心肌/肝脏 CPT1A-PPARA 脂氧化关联在校正基质/免疫/内皮/实质/年龄/性别后高度稳健（a）；ABI 显著提升 MAGNet 心衰较 NPPA+NPPB 的 5 折交叉验证 AUC（0.832→0.871, DeLong P=0.0039, cNRI=+0.753；b）；ICM/DCM、雌雄 SABV 与深溃疡验证（c）；逐族激酶消融与 SLiM 无序环区富集（+58.5%；d）。'
    }
    ,{
      fn: 'Fig13_Primate_Translational_Ontogeny_RPPA_Epistasis_and_PRM_Biophysics_450DPI.png',
      en_t: 'Figure 13 · Primate Cardiomyocyte Ribo-seq Ontogeny, Pan-Human 7,303-Sample RPPA Organ Specificity & 2×2 Epistasis, NAS/UC Clinical Dissection & Exact Orbitrap 13C/15N-AQUA PRM-MS',
      en_d: 'Day-30 human iPSC-CM reaches 92.27% (167/181) RPF translation matching Adult LV (93.37%) while DCM SEPs show pure translational uncoupling (78.57%, ρ=−0.119; a); 27×–96× GI/Liver vs 24 non-GI RPPA selectivity & LKB1/ACVR1B/STK4 2×2 epistasis (n=7,303; b); NAS ballooning/inflammation/fibrosis specificity, PROTECT UC steroid escalation & premature HF aging (c); 84.55% natural DPP4 resistance & exact Light→Heavy Orbitrap PRM-MS transitions (d).',
      zh_t: 'Figure 13 · 灵长类心肌 Ribo-seq 发育成熟谱、泛人类 7,303 例 RPPA 器官特异性与 2×2 生化上位性、NAS/UC 临床分层及 Orbitrap ¹³C/¹⁵N-AQUA 精准 PRM 质谱参数',
      zh_d: 'Day-30 人 iPSC-CM 核糖体翻译激活率达 92.27% (167/181) 逼近成人左室 (93.37%)，扩心病微肽呈纯翻译层解耦 (78.57%, ρ=−0.119；a)；消化/肝胆较 24 个非消化器官呈 27×–96× RPPA 选择性及 LKB1/ACVR1B/STK4 2×2 门控上位性 (n=7,303；b)；NAS 气球样变/小叶炎症/纤维化特异性、PROTECT UC 激素升级与早发心衰偏移（c）；84.55% 天然抗 DPP4 降解优势与精确单同位素 PRM 质荷比（d）。'
    }
    ,{
      fn: 'Fig14_Primate_sORF_Birth_Stoichiometric_RPPA_Effectors_DCA_and_Skyline_PRM_450DPI.png',
      en_t: 'Figure 14 · Primate sORF Transcript-First Birth & CRISPR Essentiality, Catalytic Phospho-Stoichiometry & SCD1/CLAUDIN7 Effector Proteomics, Clinical DCA/PFI & Skyline Scheduled PRM-MS',
      en_d: '89.41% (76/85) of young human cardiac lncRNA-ORFs arise from intact syntenic transcripts (OR=10.48, P=3.9e-38) with 58.89% (53/90) CRISPR KO hit rate (a); total-protein-orthogonalized catalytic phosphorylation & direct CLAUDIN7/E-Cadherin/FASN/SCD1/PAI-1 effector proteomics across n=7,303 (b); 9.34× post-MI Visium IZ/BZ surge of PPP1R14B-AS1, Vickers–Elkin DCA net benefit & TCGA-CDR PFI/DSS/OS (c); 67.3% NEP/MME-shielded (ARNI-unconfounded) PK & 60-min nanoLC Skyline scheduled PRM-MS (d).',
      zh_t: 'Figure 14 · 灵长类 sORF“转录先行”起源与 CRISPR 功能必需性、总蛋白正交催化磷酸化化学计量与 SCD1/CLAUDIN7 效应蛋白组、临床决策曲线 DCA/PFI 及 Skyline 定时 PRM 质谱排程',
      zh_d: '89.41% (76/85) 人类年轻心脏 lncRNA-ORF 经保守同线性转录本招募核糖体起源 (OR=10.48, P=3.9e-38) 且 58.89% (53/90) 具 CRISPR 敲除表型（a）；扣除总激酶丰度的真实催化磷酸化与 CLAUDIN7/E-Cadherin/FASN/SCD1/PAI-1 效应蛋白实证 (n=7,303；b）；心梗边界区 PPP1R14B-AS1 9.34 倍空间诱导、DCA 临床净获益与 PFI/DSS 预后（c）；67.3% 天然抗脑啡肽酶 NEP（不受诺欣妥 ARNI 干扰）与 60 min Skyline 定时 PRM 窗口（d）。'
    }
    ,{
      fn: 'Fig15_Feedback_Network_Initiation_MultivarCox_and_Developability_450DPI.png',
      en_t: 'Figure 15 · Same-Donor 10,259-Loop Evolutionary Rewiring, Start-Codon & PCSK Maturation Grammar, Multivariable Stage/Grade Cox & Pharmaceutical Developability / 24-Step SOP',
      en_d: '87.43% (8,969/10,259) of same-donor Heart ⇄ GI/Liver feedback loops are primate-rewired and extracellular receptor/secreted kinases mediate 59.1% vs 56.1% variance across 15,991 triads (a); 64.55% canonical AUG enrichment (OR=2.19), universal codon-matched 5+1 wobble disruption, 45.45% PCSK/Furin prohormone cleavage & 76.4% primary cardiac fibroblast Ribo-seq competence (b); multivariable Stage/Grade/Age/Sex-adjusted Cox across PFS (P=4.6e-10), OS, PFI, DSS, multi-ancestry 13-SEP fairness & PPCM/RVF (c); 99.09% Eisenberg non-hemolytic receptor-ligand regime, 98.18% low MHC-II immunogenicity & 24-step turnkey SOP (d).',
      zh_t: 'Figure 15 · 同供体 10,259 条跨器官反馈回路演化重编程、起始密码子与 PCSK 前激素加工语法、多变量分期校正 Cox 预后及 Eisenberg 非溶血成药性与 24 步湿实验标定总纲',
      zh_d: '87.43% (8,969/10,259) 人类同供体心⇄胃肠肝反馈回路经灵长类微肽重塑，跨膜/分泌激酶在 15,991 个三元组中呈现更高介导占比（59.1% vs 56.1%，P=8.9e-5；a）；黄金微肽经典 AUG 富集（64.55%，OR=2.19）、通用 5+1 近同义摆动突变规则、45.45% PCSK/Furin 双碱性前体切割及 76.4% 原代心脏成纤维细胞 Ribo-seq 翻译（b）；扣除 TNM 分期/分级/年龄/性别的多变量 Cox 独立预后（PFS P=4.6e-10）、跨族裔 13 微肽公平性与围产期/右心衰泛化（c）；99.09% Eisenberg 非溶血可溶配体相区、98.18% 低 MHC-II 免疫原性及 24 步湿实验全流程 QC 标定（d）。'
    }
    ,{
      fn: 'Fig16_WholeBlood_Firewall_SingleCell_EAT_DrugTargets_and_qPCR_450DPI.png',
      en_t: 'Figure 16 · Same-Donor Whole-Blood Leukocyte Firewall & Normal Parenchyma Pairs, 1.56M Cardiac Single-Cell Epicardial Adipose (EAT) Sender Niche, HF/MASH/IBD Therapy Targets & 16-Pair RT-qPCR Primer Atlas',
      en_d: '92.46% (981/1,061) of Track-A directional axes pass the same-donor GTEx Whole-Blood leukocyte firewall (|blood r|<0.20, 4.73x solid-organ ratio) alongside 160 normal GI/liver tissues & 50 matched liver pairs (Delta=+1.14 SD, P=4.2e-8; a); 1.56M cardiac single-cell sender niches led by left-ventricular epicardial adipose tissue (EAT, 26.5%) & cardiomyoblasts (22.5%) plus 50.0% multi-exon spliced Gold SEPs (b); clinical couplings across 1,262 biopsies to HF ADRB1/MYH6/ATP2A2 (SERCA2a), MASH Resmetirom target THRB, and IBD anti-TNF resistance triad OSM/OSMR/TREM1 (5-fold OOF CD AUC=0.807, UC AUC=0.749; c); 16-pair SantaLucia Tm-calibrated Human Top-8 (|dTm|<=0.09 C) & Mouse mm39 RT-qPCR primers (d).',
      zh_t: 'Figure 16 · 同供体全血白细胞去混杂防火墙与正常实质配对基线、156 万心脏单细胞心外膜脂肪（EAT）内分泌发送生态位、心衰/MASH/IBD 临床药物靶点偶联及 16 对人鼠定量 RT-qPCR 引物图谱',
      zh_d: '92.46% (981/1,061) Track-A 跨器官轴通过 GTEx 同供体全血白细胞防火墙（|blood r|<0.20，固相器官信号比 4.73×），并在 160 例非肿瘤正常消化/肝实质与 50 对同患者正常-病变肝配对中获证（Δ=+1.14 SD，P=4.2e-8；a）；156 万人类心脏单细胞揭示左心室心外膜脂肪（EAT，26.5%）与心肌细胞（22.5%）为前两大微肽分泌源且 50.0% 黄金微肽跨越多外显子剪接位点（b）；1,262 例临床活检揭示 ABI 与心衰 ADRB1/MYH6/ATP2A2 (SERCA2a)、MASH 新药 Resmetirom 靶标 THRB 及 IBD 抗 TNF 原发耐药三联轴 OSM/OSMR/TREM1 强偶联（5 折 OOF CD AUC=0.807，UC AUC=0.749；c）；16 对人核心候选（|ΔTm|≤0.09°C）与小鼠体内模型统一 60°C 退火 RT-qPCR 引物库（d）。'
    }
    ,{
      fn: 'Fig17_SpatialIZBZ_HippoNFkBCav1_MitoKetoneProspective_and_96WellBlueprint_450DPI.png',
      en_t: 'Figure 17 · 14,976-Spot Post-MI Spatial Bipolarity & CRISPRi/TEvar, 7,303-Sample RPPA NF-κB/Hippo-YAP/FOXO3a/Caveolin-1, Dual-Organ PGC-1α/PINK1/Ketone BDH1 & Prospective IBD Outcomes, and 32-Item 96-Well Execution Blueprint',
      en_d: '89.83% Master & 77.27% Gold SEPs spatially resolved across 14,976 post-MI 10x Visium spots with 61.18% bipolar IZ/BZ vs Healthy-LV partitioning, LINC01405 CRISPRi ribosome control (P=7.6e-16) & cross-mammalian TEvar (a); 7,303-sample RPPA suppression of NF-κB p65_pS536, FAM20C/STK4→YAP & DLEU1/FAM20C→FOXO3A_pS318/321⊥FOXO3A antagonism, and Caveolin-1 coupling (P=1.3e-75; b); dual-organ PGC-1α/PINK1/BDH1 ketone fuel loss vs Galectin-3/GDF15 surge & 5-fold OOF UC CS-IV rescue (AUC=0.838), Week-4 non-remission (0.600) and CD deep ulcer (0.696; c); 32-item vendor reconstitution (1.0 mg→1.0 mM exact uL) & 3-plate 96-well layout (d).',
      zh_t: 'Figure 17 · 14,976 点心梗空间双极化与 CRISPRi/TEvar、7,303 例 RPPA NF-κB/Hippo-YAP/FOXO3a/Caveolin-1 蛋白轴、心肝双器官 PGC-1α/PINK1/酮体 BDH1 与前瞻性临床结局及 32 项试剂订购与三板 96 孔排布蓝图',
      zh_d: '14,976 点心梗 10x Visium 空间双极重塑（61.18% 黄金微肽呈梗死边界区 IZ/BZ 应激极 vs 正常心室/心外膜稳态极分离）、心肌细胞 LINC01405 CRISPRi 核糖体翻译调控（P=7.6e-16）与跨物种 TEvar（a）；7,303 例 RPPA 揭示保护微肽强抑炎性衰老总开关 NF-κB p65_pS536、拮抗 FAM20C→YAP 与 FOXO3A_pS318/321⊥FOXO3A 出核失活并偶联 Caveolin-1 内吞微区（P=1.3e-75；b）；心肝双器官线粒体生发 PGC-1α/自噬 PINK1/酮体氧化酶 BDH1 协同崩解与 Galectin-3/GDF15 激增，以及 5 折交叉验证预测 UC 静脉激素抢救（AUC=0.838）、第 4 周未缓解（0.600）与 CD 内镜深溃疡（0.696；c）；32 项试剂精确摩尔复溶体积（1.0 mg→1.0 mM）与三块标准 96 孔板排布总纲（d）。'
    }
    ,{
      fn: 'Fig18_UKBPPP_54k_Population_Plasma_Proteome_and_pQTL_Atlas_450DPI.png',
      en_t: 'Figure 18 · Multi-Cohort Human Plasma Proteome Blind-Spot Audit, 10,000-Permutation Convergence & UKB-PPP (n = 54,219) Coding-Firewall pQTL Atlas (Module 14 · v2.2.0)',
      en_d: 'ENSG-audited cross-platform coverage across Olink Explore 3072/HT, SomaScan 7K, Mag-Net EV-MS & Neat LC-MS proving a 100.0% affinity blind spot on Track-A SEPs (0/110 Gold) while empirically rescuing Gold IDI2-AS1 (Q9NZ38) by LC-MS and 541/993 Track-B dual-coding hosts (a); 10,000-permutation matched-background convergence showing orthogonal depletion of Track-B in Wang 2026 (OR=0.33, q=0.008), Ding 2026 (OR=0.52, q=0.033) & Oh 2025 organ clocks alongside strong downstream effector convergence on insulin resistance (Kjærgaard 2026 MWU q=0.033, OR=4.28; b); chromosome/length-matched UKB-PPP pQTL enrichment (FE=1.38x at 0 kb, p=0.044) & GENCODE v46 confounder firewall isolating 56 Tier-1 non-coding SEP pQTLs with 0/56 Eldjarn ST36 pleiotropy (c); prioritized Gold Track-A trans-pQTL bridges including LINC02987→GIP (1.36 Mb desert), LINC00511→GAST/GHRL, MEG3→PLA2G1B/CTRB1 & CASC19→IL15 (d).',
      zh_t: 'Figure 18 · 多队列人群血浆蛋白组硬件盲区审计、10,000 次置换跨队列汇聚与 UKB-PPP 54,219 人编码基因防火墙 pQTL 因果图谱（Module 14 · v2.2.0）',
      zh_d: '经 ENSG 核查的 Olink Explore 3072/HT、SomaScan 7K、Mag-Net 囊泡质谱与 Neat 质谱覆盖审计，实证商业亲和平台对 Track-A 微肽存在 100.0% 硬件盲区（0/110 Gold），同时证实 Gold 微肽 IDI2-AS1 (Q9NZ38) 已被质谱于人血浆直接检出并覆盖 541/993 Track-B 双编码宿主（a）；10,000 次匹配背景置换揭示 Track-B 在 Wang 2026（OR=0.33, q=0.008）、Ding 2026（OR=0.52, q=0.033）与 Oh 2025 器官衰老时钟中呈正交耗竭，而下游效应蛋白轴强汇聚于 Kjærgaard 2026 胰岛素抵抗（MWU q=0.033, OR=4.28；b）；染色体与长度匹配置换显示 Track-A 显著富集 UKB-PPP pQTL（±0 kb FE=1.38×, p=0.044），经 GENCODE v46 编码基因防火墙筛出 56 条 Tier-1 孤立非编码位点 pQTL（Eldjarn ST36 超级多效性重叠 0/56；c）；核心 Gold 因果桥包括 LINC02987→GIP（1.36 Mb 基因荒漠）、LINC00511→GAST/GHRL、MEG3→PLA2G1B/CTRB1 与 CASC19→IL15（d）。'
    }
    ,{
      fn: 'Fig19_EvoRegen_ENCODE_ChromatinLock_x_EvoCardioGI_x_UKBPPP_450DPI.png',
      en_t: 'Figure 19 · Three-Way Synthesis: ROT_EvoRegen Human ENCODE Fetal/Adult Chromatin Lock × EvoCardioGI-PepAtlas × UKB-PPP 54k pQTLs (Module 15 · v2.3.0)',
      en_d: '46 human hg38 ENCODE Fetal vs. Adult DNase tracks reveal stark postnatal chromatin asymmetry across EvoCardioGI SEPs—fetal-locked/postnatally closed in non-regenerative Heart vs. adult-gained/open in regenerative Liver (Track-A OR=48.2x, p=4.6e-8; Gold OR=24.0x, p=0.0042; Track-B OR=14.0x, p=2.0e-11; a); 10,000-permutation tests establish 3.5-fold orthogonal depletion of Track-B hosts in 1,614 native hg38 PRC2 BivProm2 promoters (OR=0.285, q=1.7e-12) alongside 6-organ balance (17.0x Liver vs 0.35x Heart; b); 27/56 (48.2%) Tier-1 isolated UKB-PPP pQTL SNPs overlap active ENCODE DNase peaks (LINC00511 rs11653006 in Adult Heart; MEG3 Heart Fetal-Locked / Liver Open; LINC02987 Liver Adult-Open; c); 29 rare three-way PRC2 BivProm2 × Secreted SEP × Human Plasma bridges including Top-24 cardiac locks GAS1 (Semaglutide +0.36) and PITX2, plus SHD & HOXB8 (d).',
      zh_t: 'Figure 19 · 三维实证整合：ROT_EvoRegen 人类 ENCODE 胎/成人染色质锁 × EvoCardioGI 微肽图谱 × UKB-PPP 54k pQTL（Module 15 · v2.3.0）',
      zh_d: '46 套人类 hg38 ENCODE 胎期 vs 成人期 DNase-seq 峰揭示 EvoCardioGI 微肽在非再生心脏呈出生后闭锁、而在再生肝脏呈出生后开启的极端不对称（Track-A OR=48.2×, p=4.6×10^-8；Gold OR=24.0×, p=0.0042；Track-B OR=14.0×, p=2.0×10^-11；a）；10,000 次置换证实 Track-B 宿主在 1,614 个人类原生 PRC2 BivProm2 启动子中呈 3.5 倍极显著正交耗竭（OR=0.285, q=1.7×10^-12）及六器官开闭比（肝 17.0× vs 心 0.35×；b）；27/56（48.2%）Tier-1 孤立 UKB-PPP pQTL 哨兵变异直接命中 ENCODE 开放染色质调控峰（LINC00511 rs11653006 直击成人心脏峰，MEG3 心锁肝开，LINC02987 肝出生后开启；c）；29 个同时跨越 PRC2 再生锁、分泌微肽与人血浆的罕见三维桥梁含 Top-24 心脏锁 GAS1（司美格鲁肽 +0.36）、PITX2、SHD 与 HOXB8（d）。'
    }
  ];

function _m14Esc(s){return String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));}
function _m14Fmt(v,d=3){return (v==null||Number.isNaN(Number(v)))?'—':Number(v).toFixed(d);}
function _m14P(v){if(v==null||Number.isNaN(Number(v)))return '—';const n=Number(v);return n<0.001?n.toExponential(2):n.toFixed(4);}
function _m14GeneBtn(sym){
  const s=_m14Esc(sym);
  if(typeof idx==='function' && idx(sym)) return `<button class="gene" data-id="${_m14Esc(idx(sym).ensg)}">${s}</button>`;
  return `<b>${s}</b>`;
}
function _m14Dist(bp){
  if(bp==null) return '—';
  const n=Number(bp);
  if(n===0) return '0 bp (in-gene)';
  if(n>=1e6) return (n/1e6).toFixed(2)+' Mb';
  if(n>=1e3) return (n/1e3).toFixed(1)+' kb';
  return n+' bp';
}

function downloadMod14Tier1Csv(){
  const M14=window.MOD14_DATA; if(!M14) return;
  const rows=M14.pillar3_pqtl_firewall.tier1_isolated_pqtls||[];
  if(!rows.length) return;
  const cols=Object.keys(rows[0]);
  if(typeof exportCSV==='function') exportCSV(rows,cols,'evocardiogi_mod14_ukbppp_tier1_isolated_pqtls_v2_2');
}
function downloadMod14ConvergentCsv(){
  const M14=window.MOD14_DATA; if(!M14) return;
  const rows=M14.pillar2_population_convergence.top_convergent_proteins||[];
  if(!rows.length) return;
  const cols=Object.keys(rows[0]);
  if(typeof exportCSV==='function') exportCSV(rows,cols,'evocardiogi_mod14_multicohort_convergent_hubs_v2_2');
}

function renderMod14PlasmaPqtlTab(){
  const M14=window.MOD14_DATA; if(!M14) return;
  const kpiEl=document.getElementById('mod14KpiGrid');
  const tbl=document.getElementById('mod14DynamicTable');
  const subNote=document.getElementById('mod14SubNote');
  const provFoot=document.getElementById('mod14ProvenanceFoot');
  const modeSel=document.getElementById('mod14ViewMode');
  const qEl=document.getElementById('mod14Search');
  if(!kpiEl||!tbl) return;
  const mode=(modeSel&&modeSel.value)?modeSel.value:'tier1_pqtl';
  const q=(qEl&&qEl.value)?qEl.value.trim().toUpperCase():'';
  const K=M14.kpi_headline;

  // Bilingual titles & controls
  const tFig=document.getElementById('mod14FigTitle'), dFig=document.getElementById('mod14FigDesc');
  const tSt=document.getElementById('mod14StudioTitle'), dSt=document.getElementById('mod14StudioDesc');
  if(tFig) tFig.textContent=L('Figure 18 · Multi-Cohort Population Plasma Proteome Blind-Spot Audit, 10,000-Permutation Convergence & UKB-PPP (n = 54,219) pQTL Atlas','Figure 18 · 多队列人群血浆蛋白盲区审计、10,000 次置换汇聚与 UKB-PPP 54,219 人编码防火墙 pQTL 因果图谱');
  if(dFig) dFig.textContent=L('Computed from 13 landmark 2023–2026 plasma cohorts (40 SHA-256 verified files, 717.9 MB) & GENCODE v46 hg38 (seed = 20261215). Click figure to zoom.','100% 实时计算自 13 篇 2023–2026 年高分人群血浆蛋白组文献原始附表（40 个 SHA-256 校验文件，717.9 MB）与 GENCODE v46 hg38。点击图片放大预览。');
  if(tSt) tSt.textContent=L('Module 14 Interactive Studio · Cross-Platform Blind Spot, Convergence & Tier-1 Human pQTL Causal Bridges','Module 14 交互分析工作台 · 跨平台盲区、多队列人群汇聚与 Tier-1 人类 pQTL 因果桥');
  if(dSt) dSt.textContent=L('Switch between 4 audited pillars; click any EvoCardioGI host symbol to open its full micropeptide dossier.','切换四大已核查支柱；点击任意 EvoCardioGI 宿主基因符号可直接打开完整微肽档案。');
  const b1=document.getElementById('btnMod14Tier1Csv'), b2=document.getElementById('btnMod14ConvCsv');
  if(b1) b1.textContent=L('Tier-1 pQTL CSV (56)','导出 Tier-1 pQTL CSV (56)');
  if(b2) b2.textContent=L('Convergent Hubs CSV (50)','导出多域汇聚蛋白 CSV (50)');

  // KPI cards
  const kpis=[
    {v:'100.0%',l:L('Track-A Affinity Blind Spot','Track-A 商业亲和盲区'),s:L('0/110 Gold on Olink 3072 & SomaScan 7K · IDI2-AS1 rescued by LC-MS','Olink 3072 / SomaScan 7K 覆盖 0/110 Gold · IDI2-AS1 由质谱检出'),c:'#b91c1c'},
    {v:`${K.trackB_detected_any_n}/993`,l:L('Track-B Dual-Coding Hosts','Track-B 双编码血浆检出'),s:L(`${K.trackB_detected_any_pct}% across platforms · +${K.magnet_rescued_trackB_missed_by_olink3072} rescued by Mag-Net EV-MS`,`跨平台检出 ${K.trackB_detected_any_pct}% · Mag-Net 囊泡质谱补盲 +${K.magnet_rescued_trackB_missed_by_olink3072} 个`),c:'#1d4ed8'},
    {v:`OR ${K.effectors_ir_5plat_or} / ${K.trackB_wang2026_clock_or}`,l:L('IR Convergence vs. Clock Orthogonality','胰岛素抵抗汇聚 vs. 时钟正交'),s:L(`Effectors IR MWU q=${K.effectors_ir_mwu_q.toFixed(3)} · Track-B Clock q=${K.trackB_wang2026_clock_q}`,`效应蛋白 IR 连续检验 q=${K.effectors_ir_mwu_q.toFixed(3)} · Track-B 衰老时钟正交耗竭 q=${K.trackB_wang2026_clock_q}`),c:'#0f766e'},
    {v:`${K.tier1_isolated_pqtl_n} pQTLs`,l:L('Tier-1 Isolated Non-Coding SEPs','Tier-1 孤立非编码 SEP 因果桥'),s:L(`${K.tier1_isolated_loci_n} loci (${K.tier1_isolated_gold_n} Gold) · >25 kb to PC · 0/56 Eldjarn ST36 pleiotropy`,`${K.tier1_isolated_loci_n} 位点（${K.tier1_isolated_gold_n} Gold）· 距编码基因 >25 kb · 0/56 超级多效性`),c:'#15803d'}
  ];
  kpiEl.innerHTML=kpis.map(k=>`<div class="kpi-card" style="border-top:3px solid ${k.c};"><div class="kpi-val" style="color:${k.c};">${k.v}</div><div class="kpi-lbl">${k.l}</div><div class="kpi-sub">${k.s}</div></div>`).join('');

  if(mode==='tier1_pqtl'){
    const rows=(M14.pillar3_pqtl_firewall.tier1_isolated_pqtls||[]).filter(r=>!q||[r.sep_symbol,r.rsID,r.target_protein,r.nearest_gencode_pc_gene,r.target_Wang2026_OrganClock].some(x=>String(x||'').toUpperCase().includes(q)));
    if(subNote) subNote.innerHTML=L(
      `<b>Strict GENCODE v46 Confounder Firewall (±50 kb, 321 total Track-A associations):</b> 56 Tier-1 isolated non-coding SEP pQTLs (18 loci, 9 Gold, <b>0/56 Eldjarn ST36 pleiotropy</b>, ≥25 kb from nearest coding gene) · 51 Tier-2 shared antisense/divergent loci (&lt;25 kb) · 214 Tier-3 coding-body/MHC/pleiotropic hits excluded from causal claims. Track-A genomic enrichment vs 10,000 chr/length-matched lncRNAs: <b>FE = 1.38× (p = 0.044) at ±0 kb</b>.`,
      `<b>严格 GENCODE v46 编码基因混杂防火墙（±50 kb 共 321 条 Track-A 关联）：</b>筛出 56 条 Tier-1 孤立非编码微肽 pQTL（18 个位点，9 个 Gold，<b>Eldjarn ST36 超级多效性重叠 0/56</b>，距最近编码基因 ≥25 kb）；其余 51 条 Tier-2 共享反义位点与 214 条 Tier-3 编码体/MHC/多效性混杂已严格分层隔离。Track-A 精确基因体（±0 kb）相对 10,000 次染色体与长度匹配 lncRNA 零模型显著富集 <b>FE = 1.38×（p = 0.044）</b>。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('SEP Host','微肽宿主')}</th><th>${L('rsID (hg38)','哨兵变异')}</th><th>${L('Dist to SEP','距微肽基因')}</th><th>${L('Nearest Coding Gene','最近蛋白编码基因')}</th><th>${L('Type','类型')}</th><th>${L('Target Plasma Protein','调控血浆蛋白')}</th><th>β</th><th>-log₁₀P</th><th>${L('Multi-Cohort Clinical / Drug Links','多队列人群临床与药物映射')}</th></tr></thead><tbody>`+
      rows.map(r=>{
        const tags=[];
        if(r.target_IR_Mval_r!=null) tags.push(`<span style="background:#fef3c7;color:#92400e;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">IR r=${Number(r.target_IR_Mval_r)>=0?'+':''}${Number(r.target_IR_Mval_r).toFixed(2)}</span>`);
        if(r.target_Sema_STEP1_eff!=null) tags.push(`<span style="background:#d1fae5;color:#065f46;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">Sema ${Number(r.target_Sema_STEP1_eff)>=0?'+':''}${Number(r.target_Sema_STEP1_eff).toFixed(2)}</span>`);
        if(r.target_Crohn16yr_HR!=null) tags.push(`<span style="background:#fee2e2;color:#991b1b;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">CD16yr HR=${Number(r.target_Crohn16yr_HR).toFixed(2)}</span>`);
        if(r.target_Wang2026_OrganClock) tags.push(`<span style="background:#ede9fe;color:#5b21b6;padding:2px 6px;border-radius:6px;font-size:11px;font-weight:700;">${_m14Esc(r.target_Wang2026_OrganClock)} Clock</span>`);
        const bCol=Number(r.beta)>=0?'#b91c1c':'#1d4ed8';
        return `<tr><td>${_m14GeneBtn(r.sep_symbol)}${r.is_gold?' <span class="gold">Gold</span>':''}</td><td class="mono">${_m14Esc(r.rsID)}<br><small style="color:#64748b;">${_m14Esc(r.chrom)}:${r.snp_pos_hg38}</small></td><td class="mono">${_m14Dist(r.dist_to_sep_gene_bp)}</td><td class="mono">${_m14Esc(r.nearest_gencode_pc_gene)} (${_m14Dist(r.dist_to_nearest_pc_bp)})</td><td>${_m14Esc(r.pqtl_type)}</td><td><b>${_m14Esc(r.target_protein)}</b></td><td class="mono" style="color:${bCol};font-weight:700;">${Number(r.beta)>=0?'+':''}${_m14Fmt(r.beta,3)}</td><td class="mono" style="font-weight:700;">${_m14Fmt(r.neg_log10_p,2)}</td><td><div style="display:flex;gap:4px;flex-wrap:wrap;">${tags.length?tags.join(''):'<span style="color:#94a3b8;">—</span>'}</div></td></tr>`;
      }).join('')+`</tbody>`;
  } else if(mode==='blindspot'){
    const rows=(M14.pillar1_blindspot_audit.platform_table||[]).filter(r=>!q||r.platform_label.toUpperCase().includes(q)||r.platform_key.toUpperCase().includes(q));
    const fn=M14.pillar1_blindspot_audit.forensic_notes;
    if(subNote) subNote.innerHTML=L(
      `<b>UniProt / ENSG Forensic Audit:</b> ${fn.eif2ak3_collision_removed} Verified human-plasma lncRNA proteins: <b>${fn.verified_lncrna_plasma_proteins.join(' · ')}</b>. Mag-Net EV-MS rescues <b>103 Track-B hosts missed by Olink 3072</b> (e.g., ${fn.magnet_rescued_examples.slice(0,10).join(', ')}).`,
      `<b>UniProt / ENSG 法医级核查：</b>已剔除 Track-A <code>EIF2AK3</code>（<code>ENSG00000287686</code>）与经典激酶 <code>PERK</code>（<code>ENSG00000172071</code>）同名碰撞；真实人血浆 lncRNA 蛋白实证包括 <b>${fn.verified_lncrna_plasma_proteins.join(' · ')}</b>；Mag-Net 囊泡质谱额外补盲 <b>103 个被 Olink 3072 遗漏的 Track-B 双编码宿主</b>（如 ${fn.magnet_rescued_examples.slice(0,10).join(', ')}）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('Plasma Platform','血浆蛋白平台')}</th><th>${L('Measured Genes','实测基因数')}</th><th>${L('GENCODE PC','编码背景覆盖')}</th><th>${L('Track-A Gold (n=110)','Track-A Gold (110)')}</th><th>${L('Track-A All (n=265)','Track-A 全部 (265)')}</th><th>${L('Track-A Blind Spot','Track-A 盲区')}</th><th>${L('Track-B Dual-Coding (993)','Track-B 双编码 (993)')}</th><th>${L('Effectors (43)','效应蛋白 (43)')}</th></tr></thead><tbody>`+
      rows.map(r=>`<tr><td><b>${_m14Esc(r.platform_label)}</b></td><td class="mono">${r.unique_hgnc.toLocaleString('en-US')}</td><td class="mono">${r.gencode_pc_cov_pct.toFixed(1)}%</td><td class="mono" style="font-weight:700;color:${r.trackA_gold_hit>0?'#15803d':'#b91c1c'};">${r.trackA_gold_hit} (${r.trackA_gold_pct.toFixed(1)}%)</td><td class="mono">${r.trackA_all_hit} (${r.trackA_all_pct.toFixed(1)}%)</td><td class="mono" style="font-weight:800;color:#b91c1c;">${r.trackA_blindspot_pct.toFixed(2)}%</td><td class="mono" style="color:#1d4ed8;font-weight:700;">${r.trackB_hit} (${r.trackB_pct.toFixed(1)}%)</td><td class="mono" style="color:#0f766e;font-weight:700;">${r.effectors_hit} (${r.effectors_pct.toFixed(1)}%)</td></tr>`).join('')+`</tbody>`;
  } else if(mode==='convergence'){
    const hubs=(M14.pillar2_population_convergence.top_convergent_proteins||[]).filter(r=>!q||[r.symbol,r.evogi_role,r.CZ67_diseases,r.Wang2026_OrganClock,r.Oh2025_OrganClock].some(x=>String(x||'').toUpperCase().includes(q)));
    if(subNote) subNote.innerHTML=L(
      `<b>10,000-Permutation Matched-Platform Background Highlights:</b> (1) Unbiased Track-B hosts (n=993) are <b>significantly depleted</b> in canonical organ/cell aging clocks (Wang 2026 OR=0.33, q=0.0082; Ding 2026 OR=0.52, q=0.033; Oh 2025 OR=0.44, p=0.0095) → orthogonal signal layer (7/9 = 77.8% GTEx organ-origin match). (2) Downstream effectors converge strongly on <b>Kjærgaard 2026 Insulin Resistance</b> (continuous MWU p=0.0012, q=0.033; 5-plat OR=4.28, p=0.0057; acute clamp OR=3.78, p=0.0098). (3) Relay kinases (n=35) are null in circulation (all q=1.0) except secreted activator <b>FAM20A</b> (IR r=-0.505).`,
      `<b>10,000 次严格匹配背景置换要点：</b>（1）无偏 Track-B 宿主在三大独立器官/细胞衰老时钟中呈 2–3 倍显著耗竭（Wang 2026 OR=0.33, q=0.0082；Ding 2026 OR=0.52, q=0.033；Oh 2025 OR=0.44, p=0.0095）→ 属非冗余正交调控层（重叠蛋白 7/9 = 77.8% 组织起源一致）；（2）下游效应蛋白强汇聚于 <b>Kjærgaard 2026 胰岛素抵抗</b>（连续 MWU p=0.0012, q=0.033；五平台 OR=4.28, p=0.0057；钳夹 OR=3.78）；（3）胞内接力激酶在循环血浆呈整体阴性（全部 q=1.0），惟分泌激酶激活子 <b>FAM20A</b> 与胰岛素抵抗强负相关（r=-0.505）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('Protein','蛋白')}</th><th>${L('EvoCardioGI Role','EvoCardioGI 角色')}</th><th>${L('Domains','命中域')}</th><th>${L('IR M-val r','胰岛素抵抗 r')}</th><th>${L('Sema STEP1 (Wt-Indep)','司美格鲁肽 (体重独立)')}</th><th>${L('Crohn 16yr HR','16年克罗恩 HR')}</th><th>${L('UKB 67-Dis','UKB 67病预测')}</th><th>${L('Aging Clock','衰老时钟')}</th></tr></thead><tbody>`+
      hubs.map(r=>{
        const sema=r.Sema_STEP1_Obesity_eff!=null?`${Number(r.Sema_STEP1_Obesity_eff)>=0?'+':''}${_m14Fmt(r.Sema_STEP1_Obesity_eff,3)}`+(r.Sema_STEP1_WeightIndep_eff!=null?` (<b>${Number(r.Sema_STEP1_WeightIndep_eff)>=0?'+':''}${_m14Fmt(r.Sema_STEP1_WeightIndep_eff,3)}</b>)`:''):'—';
        const clk=[r.Argentieri2024_ProtAge204?'ProtAge204':'',r.Wang2026_OrganClock||r.Oh2025_OrganClock||''].filter(Boolean).join(' · ')||'—';
        return `<tr><td>${_m14GeneBtn(r.symbol)}</td><td><small>${_m14Esc(r.evogi_role)}</small></td><td class="mono" style="font-weight:800;color:#0f766e;">${r.n_pop_domains}/6</td><td class="mono">${r.IR_All5Plat_Mval_r!=null?(Number(r.IR_All5Plat_Mval_r)>=0?'+':'')+_m14Fmt(r.IR_All5Plat_Mval_r,3):'—'}</td><td class="mono">${sema}</td><td class="mono" style="color:${r.Crohn16yr_HR?'#b91c1c':'#64748b'};font-weight:${r.Crohn16yr_HR?'700':'400'};">${r.Crohn16yr_HR?_m14Fmt(r.Crohn16yr_HR,2):'—'}</td><td>${r.CZ67_n_diseases?`<b>${r.CZ67_n_diseases}</b> <small>${_m14Esc(r.CZ67_diseases||'')}</small>`:'—'}</td><td><small>${_m14Esc(clk)}</small></td></tr>`;
      }).join('')+`</tbody>`;
  } else {
    const p4=M14.pillar4_trackB_and_rare_exwas;
    const kinRows=(p4.dhindsa_rare_kinases||[]).map(r=>({cat:'Dhindsa Rare Kinase',gene:r.gene,target:r.protein,variant:r.model+` (n=${r.n_carriers})`,beta:r.beta,sig:`p=${_m14P(r.p_val)}`,note:`${r.cis_trans} · ${r.panel} · pan_p=${_m14P(r.pan_p)}`}));
    const cisRows=(p4.top_trackB_cis_bridges||[]).slice(0,12).map(r=>({cat:'UKB-PPP Track-B cis-pQTL',gene:r.sep_symbol,target:r.target_protein,variant:r.rsID,beta:r.beta,sig:`-log10P=${_m14Fmt(r.neg_log10_p,1)}`,note:[r.target_IR_Mval_r!=null?`IR=${r.target_IR_Mval_r}`:'',r.target_Sema_STEP1_eff!=null?`Sema=${r.target_Sema_STEP1_eff}`:'',r.target_Crohn16yr_HR!=null?`CD16yr HR=${r.target_Crohn16yr_HR}`:'',r.target_Wang2026_OrganClock?`${r.target_Wang2026_OrganClock} Clock`:''].filter(Boolean).join(' · ')||'—'}));
    const trRows=(p4.top_trackB_trans_bridges||[]).slice(0,12).map(r=>({cat:'UKB-PPP Track-B trans-pQTL',gene:r.sep_symbol,target:r.target_protein,variant:r.rsID,beta:r.beta,sig:`-log10P=${_m14Fmt(r.neg_log10_p,1)}`,note:[r.target_IR_Mval_r!=null?`IR=${r.target_IR_Mval_r}`:'',r.target_Sema_STEP1_eff!=null?`Sema=${r.target_Sema_STEP1_eff}`:'',r.target_Crohn16yr_HR!=null?`CD16yr HR=${r.target_Crohn16yr_HR}`:'',r.target_Wang2026_OrganClock?`${r.target_Wang2026_OrganClock} Clock`:''].filter(Boolean).join(' · ')||'—'}));
    const allRows=[...kinRows,...cisRows,...trRows].filter(r=>!q||[r.cat,r.gene,r.target,r.variant,r.note].some(x=>String(x||'').toUpperCase().includes(q)));
    if(subNote) subNote.innerHTML=L(
      `<b>Track-B Dual-Coding pQTLs &amp; Dhindsa 2023 Rare-Variant Collapsing (n = 50,829 WES):</b> 74 Track-B hosts carry direct cis-pQTLs; 152 carry non-pleiotropic in-gene trans-pQTLs (including <b>ZHX3 / EYA1 → GFRAL</b>, the GDF15 receptor); <b>91 Track-B hosts (345 associations)</b> &amp; <b>3 Relay Kinases (FAM20A, IRAK4, CHEK2→FLT3LG)</b> show rare LoF/damaging collapsing pQTLs (p &lt; 10⁻⁶).`,
      `<b>Track-B 双编码 pQTL 与 Dhindsa 2023 罕见变异坍塌（n = 50,829 外显子组）：</b>74 个 Track-B 宿主携带直接同源 cis-pQTL，152 个携带非多效性基因内 trans-pQTL（含 <b>ZHX3 / EYA1 → GFRAL</b>，即 GDF15 受体）；<b>91 个 Track-B 宿主（345 条关联）</b>与 <b>3 个核心接力激酶（FAM20A、IRAK4、CHEK2→FLT3LG）</b>具有罕见功能损伤变异血浆蛋白因果效应（p &lt; 10⁻⁶）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('Evidence Class','证据类别')}</th><th>${L('Host / Kinase','宿主 / 激酶')}</th><th>${L('Target Plasma Protein','调控血浆蛋白')}</th><th>${L('Variant / Model','变异 / 模型')}</th><th>β</th><th>${L('Significance','显著性')}</th><th>${L('Clinical / Mechanistic Context','临床与机制注释')}</th></tr></thead><tbody>`+
      allRows.map(r=>`<tr><td><small><b>${_m14Esc(r.cat)}</b></small></td><td>${_m14GeneBtn(r.gene)}</td><td><b>${_m14Esc(r.target)}</b></td><td class="mono">${_m14Esc(r.variant)}</td><td class="mono" style="font-weight:700;color:${Number(r.beta)>=0?'#b91c1c':'#1d4ed8'};">${Number(r.beta)>=0?'+':''}${_m14Fmt(r.beta,3)}</td><td class="mono">${_m14Esc(r.sig)}</td><td><small>${_m14Esc(r.note)}</small></td></tr>`).join('')+`</tbody>`;
  }

  if(provFoot){
    const ps=M14.provenance_summary;
    provFoot.innerHTML=L(
      `<b>Provenance &amp; Scope Boundary:</b> ${ps.n_landmark_cohorts_ingested} open-access cohorts ingested (${ps.n_verified_files} SHA-256 verified files, ${ps.total_verified_mb} MB) + ${ps.gencode_reference}. Note: ${ps.scope_boundary_deng2025}`,
      `<b>数据溯源与透明边界：</b>已实测抓取并 SHA-256 校验 ${ps.n_landmark_cohorts_ingested} 篇高分血浆蛋白组附表（${ps.n_verified_files} 文件，${ps.total_verified_mb} MB）及 ${ps.gencode_reference}。边界声明：Deng <i>Cell</i> 2025 (PMID:39579765) 属非开放获取出版且其 GitHub 仅公开分析脚本，同尺度的 UKB-PPP 53k–54k Olink 3072 数据已通过 6 篇开放获取顶刊附表完整覆盖。`
    );
  }
  renderMod14CausalNetworkSVG();
}

function renderMod14CausalNetworkSVG(){
  const wrap=document.getElementById('mod14CausalSvgWrap');
  const M14=window.MOD14_DATA;
  if(!wrap||!M14) return;
  const nt=document.getElementById('mod14NetTitle'), nd=document.getElementById('mod14NetDesc');
  if(nt) nt.textContent=L('Interactive Human Genetic Causal Network · Tier-1 Isolated Gold Loci → UKB-PPP 54k Plasma Proteins → Clinical Outcomes','交互式人类遗传因果网络图 · Tier-1 孤立 Gold 微肽位点 → UKB-PPP 54k 血浆蛋白 → 人群临床与药物结局');
  if(nd) nd.textContent=L('Click any Gold SEP locus node on the left to inspect its full micropeptide dossier. Red edges: β > 0; Blue edges: β < 0.','点击左侧任意 Gold 微肽基因座节点即可弹出完整微肽档案。红色连线表示正向 trans-pQTL (β > 0)，蓝色表示负向 (β < 0)。');

  const raw=(M14.pillar3_pqtl_firewall.tier1_isolated_pqtls||[]).filter(r=>r.is_gold && r.pqtl_type==='trans' && r.n_target_clinical_links>=1);
  // Curated deduplicated set of flagship Gold -> Target pairs (up to 10 cleanest bridges)
  const seen=new Set(), edges=[];
  const priority=['LINC02987','LINC00511','MEG3','CASC19','DLEU1','DLEU2','LINC01116','LINC01270'];
  const sorted=[...raw].sort((a,b)=>{
    const ia=priority.indexOf(a.sep_symbol), ib=priority.indexOf(b.sep_symbol);
    if(a.dist_to_sep_gene_bp!==b.dist_to_sep_gene_bp) return a.dist_to_sep_gene_bp-b.dist_to_sep_gene_bp;
    if(ia!==ib) return (ia<0?99:ia)-(ib<0?99:ib);
    return Number(b.neg_log10_p)-Number(a.neg_log10_p);
  });
  const perSep={};
  for(const r of sorted){
    const k=r.sep_symbol+'|'+r.target_protein;
    if(seen.has(k) || (perSep[r.sep_symbol]||0)>=2) continue;
    seen.add(k); perSep[r.sep_symbol]=(perSep[r.sep_symbol]||0)+1;
    edges.push(r);
    if(edges.length>=10) break;
  }
  const seps=[...new Set(edges.map(e=>e.sep_symbol))];
  const prots=[...new Set(edges.map(e=>e.target_protein))];
  const outcomes=[
    {id:'IR',lbl:L('Insulin Resistance (Kjærgaard 2026)','胰岛素抵抗 (Kjærgaard 2026)'),col:'#d97706'},
    {id:'Sema',lbl:L('Semaglutide STEP 1/2 (Maretty 2025)','司美格鲁肽响应 (Maretty 2025)'),col:'#059669'},
    {id:'CD',lbl:L("16-yr Crohn's Disease (Feng 2025)",'16年克罗恩病 (Feng 2025)'),col:'#dc2626'},
    {id:'Clock',lbl:L('Organ Aging Clocks (Wang 2026)','器官衰老时钟 (Wang 2026)'),col:'#6d28d9'}
  ];
  const W=1040, H=Math.max(368, prots.length*40+74);
  const xL=20, wL=224, xM=402, wM=220, xR=764, wR=256;
  const yMap=(arr,top=58,bot=H-26)=>Object.fromEntries(arr.map((k,i)=>[k, arr.length===1?(top+bot)/2 : top+i*(bot-top)/(arr.length-1)]));
  const yS=yMap(seps), yP=yMap(prots), yO=yMap(outcomes.map(o=>o.id), 82, H-62);

  const svgParts=[];
  svgParts.push(`<defs>
    <filter id="m14NodeShadow" x="-12%" y="-25%" width="124%" height="165%"><feDropShadow dx="0" dy="2.5" stdDeviation="3.5" flood-color="#0d2630" flood-opacity="0.09"/></filter>
    <style>.m14-edge{transition:stroke-opacity .18s ease,stroke-width .18s ease}.m14-edge:hover{stroke-opacity:.96!important}.m14-node{transition:transform .18s ease}.m14-node:hover rect{stroke-width:2px}</style>
  </defs>`);
  // Column headers as crisp tinted pills
  svgParts.push(`<g><rect x="${xL}" y="8" width="${wL}" height="26" rx="13" fill="#fdf0ec"/><text x="${xL+wL/2}" y="22" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" fill="#991b1b">${L('Gold Track-A SEP Loci (≥31 kb to PC)','Gold 非编码微肽位点 (距编码基因 ≥31 kb)')}</text></g>`);
  svgParts.push(`<g><rect x="${xM}" y="8" width="${wM}" height="26" rx="13" fill="#e6f4f2"/><text x="${xM+wM/2}" y="22" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" fill="#0d6e7a">${L('UKB-PPP 54k Plasma Proteins','UKB-PPP 54k 反式调控血浆蛋白')}</text></g>`);
  svgParts.push(`<g><rect x="${xR}" y="8" width="${wR}" height="26" rx="13" fill="#f3f4f6"/><text x="${xR+wR/2}" y="22" text-anchor="middle" dominant-baseline="middle" font-size="11" font-weight="700" fill="#334155">${L('Human Clinical & Drug Outcomes','人群临床 / 药物 / 衰老结局')}</text></g>`);

  // Edges L -> M and M -> R
  for(const e of edges){
    const y1=yS[e.sep_symbol], y2=yP[e.target_protein];
    const col=Number(e.beta)>=0?'#b83227':'#1d4ed8';
    const sw=Math.max(1.8, Math.min(4.2, Number(e.neg_log10_p)/9));
    svgParts.push(`<path class="m14-edge" d="M ${xL+wL} ${y1} C ${xL+wL+78} ${y1}, ${xM-78} ${y2}, ${xM} ${y2}" fill="none" stroke="${col}" stroke-width="${sw.toFixed(1)}" stroke-opacity="0.62" stroke-linecap="round"><title>${_m14Esc(e.sep_symbol)} (${_m14Esc(e.rsID)}) → ${_m14Esc(e.target_protein)}: β=${_m14Fmt(e.beta,3)}, -log10P=${_m14Fmt(e.neg_log10_p,1)}</title></path>`);
    const outs=[];
    if(e.target_IR_Mval_r!=null) outs.push('IR');
    if(e.target_Sema_STEP1_eff!=null) outs.push('Sema');
    if(e.target_Crohn16yr_HR!=null) outs.push('CD');
    if(e.target_Wang2026_OrganClock) outs.push('Clock');
    for(const oid of outs){
      const oc=outcomes.find(x=>x.id===oid).col;
      svgParts.push(`<path class="m14-edge" d="M ${xM+wM} ${y2} C ${xM+wM+62} ${y2}, ${xR-62} ${yO[oid]}, ${xR} ${yO[oid]}" fill="none" stroke="${oc}" stroke-width="1.9" stroke-opacity="0.48" stroke-linecap="round"/>`);
    }
  }
  // Left SEP Nodes (clickable via data-id!)
  for(const s of seps){
    const e=edges.find(x=>x.sep_symbol===s);
    const y=yS[s];
    const pcD=_m14Dist(e.dist_to_nearest_pc_bp);
    const ensg=(typeof idx==='function'&&idx(s))?idx(s).ensg:'';
    svgParts.push(`<g class="m14-node" data-id="${_m14Esc(ensg)}" style="cursor:pointer;" filter="url(#m14NodeShadow)"><rect x="${xL}" y="${y-16}" width="${wL}" height="32" rx="10" fill="#ffffff" stroke="#b83227" stroke-width="1.35"/><rect x="${xL}" y="${y-16}" width="5" height="32" rx="2.5" fill="#b83227"/><text x="${xL+14}" y="${y+1}" dominant-baseline="middle" font-size="12" font-weight="800" fill="#8f2219">${_m14Esc(s)}</text><text x="${xL+wL-10}" y="${y+1}" text-anchor="end" dominant-baseline="middle" font-size="10" fill="#64748b">PC ${pcD}</text></g>`);
  }
  // Middle Protein Nodes
  for(const p of prots){
    const e=edges.find(x=>x.target_protein===p);
    const y=yP[p];
    svgParts.push(`<g class="m14-node" filter="url(#m14NodeShadow)"><rect x="${xM}" y="${y-14.5}" width="${wM}" height="29" rx="9" fill="#ffffff" stroke="#0d6e7a" stroke-width="1.25"/><rect x="${xM}" y="${y-14.5}" width="5" height="29" rx="2.5" fill="#0d6e7a"/><text x="${xM+14}" y="${y+1}" dominant-baseline="middle" font-size="11.8" font-weight="800" fill="#09525c">${_m14Esc(p)}</text><text x="${xM+wM-10}" y="${y+1}" text-anchor="end" dominant-baseline="middle" font-size="9.8" fill="#50656d">-logP ${_m14Fmt(e.neg_log10_p,1)}</text></g>`);
  }
  // Right Outcome Nodes
  for(const o of outcomes){
    const y=yO[o.id];
    svgParts.push(`<g filter="url(#m14NodeShadow)"><rect x="${xR}" y="${y-19}" width="${wR}" height="38" rx="11" fill="#ffffff" stroke="${o.col}" stroke-width="1.5"/><rect x="${xR}" y="${y-19}" width="${wR}" height="38" rx="11" fill="${o.col}" fill-opacity="0.09"/><text x="${xR+wR/2}" y="${y+1}" text-anchor="middle" dominant-baseline="middle" font-size="11.5" font-weight="800" fill="${o.col}">${_m14Esc(o.lbl)}</text></g>`);
  }
  wrap.innerHTML=`<svg viewBox="0 0 ${W} ${H}" style="width:100%;max-width:1080px;height:auto;display:block;margin:4px auto 0;font-family:inherit;">${svgParts.join('')}</svg>`;
}

function downloadMod15ThreeWayCsv(){
  const M15=window.MOD15_DATA; if(!M15) return;
  const rows=M15.pillar4_threeway_bivprom2_plasma_bridges||[];
  if(rows.length && typeof exportCSV==='function') exportCSV(rows,Object.keys(rows[0]),'evocardiogi_mod15_threeway_bivprom2_plasma_bridges_v2_3');
}
function downloadMod15EncodePqtlCsv(){
  const M15=window.MOD15_DATA; if(!M15) return;
  const rows=M15.pillar3_tier1_pqtl_chromatin||[];
  if(rows.length && typeof exportCSV==='function') exportCSV(rows,Object.keys(rows[0]),'evocardiogi_mod15_tier1_pqtl_encode_chromatin_v2_3');
}

function _m15Badge(st){
  const m={
    'Fetal_Locked_Postnatal_Closed':['#fee2e2','#991b1b',L('Fetal-Locked','胎期锁闭')],
    'Adult_Gained_Postnatal_Open':['#d1fae5','#065f46',L('Adult-Open','成人开启')],
    'Constitutive_Open':['#dbeafe','#1e40af',L('Const-Open','持续开放')],
    'Constitutive_Closed':['#f1f5f9','#475569',L('Closed','关闭')]
  }[st]||['#f1f5f9','#475569',st||'—'];
  return `<span style="background:${m[0]};color:${m[1]};padding:2px 7px;border-radius:6px;font-size:11px;font-weight:700;white-space:nowrap;">${m[2]}</span>`;
}

function renderMod15EvoRegenTab(){
  const M15=window.MOD15_DATA; if(!M15) return;
  const kpiEl=document.getElementById('mod15KpiGrid');
  const tbl=document.getElementById('mod15DynamicTable');
  const subNote=document.getElementById('mod15SubNote');
  const modeSel=document.getElementById('mod15ViewMode');
  const qEl=document.getElementById('mod15Search');
  if(!kpiEl||!tbl) return;
  const mode=(modeSel&&modeSel.value)?modeSel.value:'threeway';
  const q=(qEl&&qEl.value)?qEl.value.trim().toUpperCase():'';
  const K=M15.kpi_headline;

  const tF=document.getElementById('mod15FigTitle'), dF=document.getElementById('mod15FigDesc');
  const tS=document.getElementById('mod15StudioTitle'), dS=document.getElementById('mod15StudioDesc');
  if(tF) tF.textContent=L('Figure 19 · Three-Way Synthesis: ROT_EvoRegen Human ENCODE Chromatin Lock × EvoCardioGI × UKB-PPP 54k pQTLs','Figure 19 · 三维整合图谱：ROT_EvoRegen 人类 ENCODE 胎/成人染色质锁 × EvoCardioGI × UKB-PPP 54k pQTL');
  if(dF) dF.textContent=L('Computed from 46 human hg38 ENCODE Fetal vs. Adult DNase-seq BEDs (6 organs), 1,614 native PRC2 BivProm2 promoters & 56 Tier-1 UKB-PPP pQTLs. Click image to zoom.','100% 实测计算自 46 套人类 hg38 ENCODE 胎期 vs 成人期六器官 DNase-seq 峰、1,614 个原生 PRC2 BivProm2 启动子及 56 条 Tier-1 UKB-PPP pQTL。点击图片放大预览。');
  if(tS) tS.textContent=L('Module 15 Interactive Explorer · Heart-vs-Liver Postnatal Chromatin Lock, PRC2 Orthogonality & Three-Way Bridges','Module 15 交互工作台 · 人类心-肝出生后染色质锁、PRC2 双价启动子正交性与三维桥梁');
  if(dS) dS.textContent=L('Filter across 4 audited epigenetic pillars; click any EvoCardioGI host symbol to open its micropeptide dossier.','切换四大已核查表观遗传支柱；点击任意 EvoCardioGI 宿主基因符号可直接打开微肽档案。');
  const b1=document.getElementById('btnMod15ThreeWayCsv'), b2=document.getElementById('btnMod15EncodeCsv');
  if(b1) b1.textContent=L('Three-Way Bridges CSV (29)','导出三维桥梁 CSV (29)');
  if(b2) b2.textContent=L('ENCODE pQTL CSV (56)','导出 ENCODE pQTL CSV (56)');

  const kpis=[
    {v:'OR 48.2×',l:L('Heart vs. Liver Chromatin Lock','心脏 vs 肝脏出生后染色质锁'),s:L('Track-A Heart 17:6 Locked vs Liver 34:2 Open (p = 4.6e-8)','Track-A 心脏 17:6 闭锁 vs 肝脏 34:2 开启 (p = 4.6×10⁻⁸)'),c:'#b91c1c'},
    {v:`OR ${K.bivprom2_trackB_hg38_or.toFixed(2)}`,l:L('PRC2 BivProm2 Orthogonality','PRC2 双价启动子正交耗竭'),s:L('Track-B 25/991 vs 79.7 exp in hg38 BivProm2 (q = 1.7e-12)','Track-B 在 1,614 人类原生 BivProm2 呈 3.5× 耗竭 (q = 1.7×10⁻¹²)'),c:'#4338ca'},
    {v:`${K.tier1_pqtl_in_encode_dnase_n}/${K.tier1_pqtl_total_n}`,l:L('Tier-1 pQTLs in ENCODE DNase','Tier-1 pQTL 命中 ENCODE 调控峰'),s:L('48.2% of isolated SEP pQTL SNPs sit in active human DNase (±500 bp)','48.2% 孤立非编码微肽哨兵变异直接落入人类 DNase 开放峰'),c:'#0f766e'},
    {v:`${K.trackB_bivprom2_overlap_n} Bridges`,l:L('Rare Three-Way BivProm2 × SEP','罕见 PRC2 × 微肽 × 血浆桥梁'),s:L(`${K.trackB_bivprom2_plasma_detected_n} detected in plasma · Top-24 Cardiac Locks GAS1 (+0.36 Sema) & PITX2`,`${K.trackB_bivprom2_plasma_detected_n} 个已在人血浆检出 · 含 Top-24 心脏锁 GAS1 (+0.36 Sema) 与 PITX2`),c:'#7c3aed'}
  ];
  kpiEl.innerHTML=kpis.map(k=>`<div class="kpi-card" style="border-top:3px solid ${k.c};"><div class="kpi-val" style="color:${k.c};">${k.v}</div><div class="kpi-lbl">${k.l}</div><div class="kpi-sub">${k.s}</div></div>`).join('');

  if(mode==='threeway'){
    const rows=(M15.pillar4_threeway_bivprom2_plasma_bridges||[]).filter(r=>!q||[r.symbol,r.bivprom2_tiers,r.heart_chromatin_state,r.liver_chromatin_state,r.detected_plasma_platforms].some(x=>String(x||'').toUpperCase().includes(q)));
    if(subNote) subNote.innerHTML=L(
      `<b>29 Rare Three-Way Bridges:</b> Dual-coding Track-B hosts that simultaneously carry ROT_EvoRegen PRC2 BivProm2 developmental locks AND encode secreted non-canonical SEPs (${K.trackB_bivprom2_plasma_detected_n}/29 detected in human plasma; <b>GAS1</b> is a Top-24 sharpest cardiac-closing lock upregulated by Semaglutide +0.36; <b>SHD</b> &amp; <b>NLGN4X</b> are Fetal-Locked in Heart yet Adult-Open in Liver).`,
      `<b>29 个罕见三维跨界桥梁：</b>同时受 ROT_EvoRegen PRC2 BivProm2 发育锁控制、且在 EvoCardioGI 中编码分泌微肽的 Track-B 双编码宿主（其中 <b>${K.trackB_bivprom2_plasma_detected_n}/29</b> 已在人血浆蛋白组中被检出；<b>GAS1</b> 同属 Top-24 最强心脏闭锁基因且被司美格鲁肽显著上调 +0.36；<b>SHD</b> 与 <b>NLGN4X</b> 呈现典型“心胎期锁闭 / 肝成人开启”反转）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('Host Gene','宿主基因')}</th><th>${L('PRC2 BivProm2 Tiers','PRC2 BivProm2 层级')}</th><th>${L('Heart ENCODE','人类心脏染色质')}</th><th>${L('Liver ENCODE','人类肝脏染色质')}</th><th>${L('Plasma Platforms','人血浆检出平台')}</th><th>${L('Domains','表型域')}</th><th>${L('Sema STEP1','司美格鲁肽')}</th><th>${L('EvoCardioGI r','跨器官 r')}</th></tr></thead><tbody>`+
      rows.map(r=>`<tr><td>${_m14GeneBtn(r.symbol)}</td><td><small><b>${_m14Esc(r.bivprom2_tiers)}</b></small></td><td>${_m15Badge(r.heart_chromatin_state)}</td><td>${_m15Badge(r.liver_chromatin_state)}</td><td><small>${_m14Esc(r.detected_plasma_platforms)}</small></td><td class="mono" style="font-weight:700;">${r.n_pop_domains}/6</td><td class="mono" style="color:${r.sema_step1_eff?'#059669':'#94a3b8'};font-weight:${r.sema_step1_eff?'700':'400'};">${r.sema_step1_eff!=null?(Number(r.sema_step1_eff)>=0?'+':'')+_m14Fmt(r.sema_step1_eff,3):'—'}</td><td class="mono">${r.dirA_r!=null?_m14Fmt(r.dirA_r,3):'—'} / ${r.dirB_r!=null?_m14Fmt(r.dirB_r,3):'—'}</td></tr>`).join('')+`</tbody>`;
  } else if(mode==='tier1_encode'){
    const rows=(M15.pillar3_tier1_pqtl_chromatin||[]).filter(r=>!q||[r.sep_symbol,r.rsID,r.target_protein,r.snp_in_encode_adult_dnase,r.snp_in_encode_fetal_dnase].some(x=>String(x||'').toUpperCase().includes(q)));
    if(subNote) subNote.innerHTML=L(
      `<b>Human ENCODE DNase-seq Fine Annotation of all 56 Tier-1 UKB-PPP pQTLs (±500 bp):</b> <b>27/56 (48.2%)</b> sentinel SNPs directly intersect human Fetal or Adult open-chromatin peaks (e.g., Gold <b>LINC00511 rs11653006 → GHRL</b> sits directly inside an Adult Human Heart DNase peak; <b>MEG3</b> sORF is Fetal-Locked in Heart &amp; Constitutive-Open in Liver; <b>LINC02987 → GIP</b> sORF is Adult-Gained Open in Liver).`,
      `<b>全部 56 条 Tier-1 UKB-PPP pQTL 哨兵变异的人类 ENCODE 开放染色质精细注释（±500 bp）：</b><b>27/56（48.2%）</b>直接命中胎期或成人期人类 DNase 开放调控峰（如 Gold <b>LINC00511 rs11653006 → GHRL</b> 直接位于成人人类心脏开放峰内；<b>MEG3</b> 微肽启动子呈心胎期锁闭 / 肝持续开放；<b>LINC02987 → GIP</b> 微肽在肝脏出生后显著开启）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('SEP Host','微肽宿主')}</th><th>${L('rsID → Target','变异 → 血浆蛋白')}</th><th>-log₁₀P</th><th>${L('SNP in Adult ENCODE DNase','变异命中成人 ENCODE 峰')}</th><th>${L('SNP in Fetal ENCODE DNase','变异命中胎期 ENCODE 峰')}</th><th>${L('Heart sORF State','心脏微肽状态')}</th><th>${L('Liver sORF State','肝脏微肽状态')}</th></tr></thead><tbody>`+
      rows.map(r=>`<tr><td>${_m14GeneBtn(r.sep_symbol)}${r.is_gold?' <span class="gold">Gold</span>':''}</td><td class="mono">${_m14Esc(r.rsID)} → <b>${_m14Esc(r.target_protein)}</b></td><td class="mono" style="font-weight:700;">${_m14Fmt(r.neg_log10_p,2)}</td><td><small style="color:${r.snp_in_encode_adult_dnase!=='None'?'#065f46':'#94a3b8'};font-weight:${r.snp_in_encode_adult_dnase!=='None'?'700':'400'};">${_m14Esc(r.snp_in_encode_adult_dnase)}</small></td><td><small style="color:${r.snp_in_encode_fetal_dnase!=='None'?'#1d4ed8':'#94a3b8'};">${_m14Esc(r.snp_in_encode_fetal_dnase)}</small></td><td>${_m15Badge(r.sep_heart_chromatin_state)}</td><td>${_m15Badge(r.sep_liver_chromatin_state)}</td></tr>`).join('')+`</tbody>`;
  } else if(mode==='chromatin_organs'){
    const rows=(M15.pillar1_encode_chromatin_dynamics.organ_summary||[]).filter(r=>!q||r.organ.toUpperCase().includes(q)||r.group.toUpperCase().includes(q));
    if(subNote) subNote.innerHTML=L(
      `<b>6-Organ Human Fetal vs. Adult ENCODE DNase Dynamics (±2.5 kb around sORF):</b> Non-regenerative Heart is the ONLY human organ showing a net postnatal chromatin-closing lock on Track-A SEPs (0.35× Adult:Fetal ratio, 6 vs 17), in stark contrast to regenerative Liver (17.0× Adult:Fetal ratio, 34 vs 2; exact Fisher <b>OR = 48.2, p = 4.64×10⁻⁸</b>).`,
      `<b>人类六器官胎期 vs 成人期 ENCODE DNase 动态表（sORF ±2.5 kb）：</b>非再生心脏是全部六个器官中唯一对 Track-A 微肽呈现出生后净闭锁的器官（成人开启:胎期闭锁 = 6:17 = 0.35×），与再生肝脏形成鲜明对比（34:2 = 17.0×，精确检验 <b>OR = 48.2, p = 4.64×10⁻⁸</b>）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('Organ','器官')}</th><th>${L('EvoCardioGI Group','微肽分组')}</th><th>${L('Fetal Open %','胎期开放')}</th><th>${L('Adult Open %','成人开放')}</th><th>${L('Fetal-Locked (Closed)','胎期锁闭 (出生后关)')}</th><th>${L('Adult-Gained (Opened)','成人开启 (出生后开)')}</th><th>${L('Constitutive Open','持续开放')}</th><th>${L('Open / Lock Ratio','开启/闭锁比')}</th></tr></thead><tbody>`+
      rows.map(r=>`<tr><td><b>${_m14Esc(r.organ)}</b></td><td>${_m14Esc(r.group)}</td><td class="mono">${r.fetal_any_pct.toFixed(1)}% (${r.fetal_any_n})</td><td class="mono">${r.adult_any_pct.toFixed(1)}% (${r.adult_any_n})</td><td class="mono" style="color:#b91c1c;font-weight:700;">${r.fetal_locked_closed_n} (${r.fetal_locked_closed_pct.toFixed(1)}%)</td><td class="mono" style="color:#059669;font-weight:700;">${r.adult_gained_open_n} (${r.adult_gained_open_pct.toFixed(1)}%)</td><td class="mono">${r.constitutive_open_n} (${r.constitutive_open_pct.toFixed(1)}%)</td><td class="mono" style="font-weight:800;color:${r.postnatal_open_to_lock_ratio<1?'#b91c1c':'#0f766e'};">${r.postnatal_open_to_lock_ratio!=null?r.postnatal_open_to_lock_ratio.toFixed(2)+'×':'—'}</td></tr>`).join('')+`</tbody>`;
  } else {
    const pRows=(M15.pillar2_bivprom2_enrichment||[]).filter(r=>!q||r.query.toUpperCase().includes(q)||r.biv_set.toUpperCase().includes(q));
    const ag=M15.alphagenome_p7g_proximal_seps||[];
    if(subNote) subNote.innerHTML=L(
      `<b>10,000-Permutation PRC2 BivProm2 Tests (GENCODE v46 PC = 20,036) + AlphaGenome P7G Proximal SEPs:</b> Closest AlphaGenome causal enhancers/promoters: <b>MIRLET7BHG</b> (769 bp from Heart NFI_Enhancer ENH_Heart_01/PPARA), <b>LINC00963</b> (2.25 kb from Kidney NFI_Enhancer), <b>ZIC3</b> (4.84 kb from BIV_ZIC3), <b>HOXA11-AS</b> (57.2 kb from BIV_EVX1), <b>STC2</b> (94.0 kb from BIV_NKX2-5).`,
      `<b>10,000 次 PRC2 BivProm2 置换检验（GENCODE PC = 20,036）与 AlphaGenome 因果位点近邻：</b>最近 AlphaGenome 心脏 NFI 增强子/PRC2 近邻包括 <b>MIRLET7BHG</b>（距心脏 ENH_Heart_01/PPARA 仅 769 bp）、<b>LINC00963</b>（2.25 kb）、<b>ZIC3</b>（4.84 kb）、<b>HOXA11-AS</b>（57.2 kb）与 <b>STC2</b>（距 BIV_NKX2-5 94.0 kb）。`
    );
    tbl.innerHTML=`<thead><tr><th>${L('Query Set','查询集合')}</th><th>${L('ROT BivProm2 Target','ROT BivProm2 目标集')}</th><th>${L('Overlap / N','重叠 / 总数')}</th><th>${L('Expected','零模型期望')}</th><th>OR (95% CI)</th><th>Fisher P</th><th>BH-FDR q</th></tr></thead><tbody>`+
      pRows.map(r=>`<tr><td><b>${_m14Esc(r.query)}</b></td><td>${_m14Esc(r.biv_set)}</td><td class="mono">${r.ov} / ${r.q_n}</td><td class="mono">${r.exp}</td><td class="mono" style="font-weight:700;color:${r.fdr_bh<0.05?'#1d4ed8':'#475569'};">${r.or!=null?Number(r.or).toFixed(3):'0'} [${r.ci_lo}–${r.ci_hi}]</td><td class="mono">${_m14P(r.fisher_p)}</td><td class="mono" style="font-weight:${r.fdr_bh<0.05?'800':'400'};color:${r.fdr_bh<0.05?'#1d4ed8':'#64748b'};">${_m14P(r.fdr_bh)}</td></tr>`).join('')+`</tbody>`;
  }
}

  