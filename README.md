# EvoCardioGI-PepAtlas (v2.0.1)

**An Evolutionarily Stratified Multi-Omics Atlas and Zero-Backend Interactive Web Server of Bidirectional Non-Canonical Secreted Micropeptides Across the Human & Primate Heart–Digestive–Liver Axis**

[![Live Portal](https://img.shields.io/badge/Live_Web_Portal-GitHub_Pages-16a34a?style=flat-square&logo=github)](https://evocardiogi-pepatlas.github.io/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25224068.svg)](https://doi.org/10.5281/zenodo.25224068)
[![Version](https://img.shields.io/badge/Release-v2.0.1-0369a1?style=flat-square)](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io/releases/tag/v2.0.1)
[![Architecture](https://img.shields.io/badge/Web_Server-Zero--Backend_Static_SPA-059669?style=flat-square)](https://evocardiogi-pepatlas.github.io/)
[![GitHub Pages](https://img.shields.io/badge/GitHub_Pages-Live_CI%2FCD-2563eb?style=flat-square&logo=githubactions&logoColor=white)](https://evocardiogi-pepatlas.github.io/)
[![sORFs Screened](https://img.shields.io/badge/Translated_sORFs-28%2C540-334155?style=flat-square)](https://evocardiogi-pepatlas.github.io/data/evocardiogi_atlas_v1.json)
[![Gold Endocrine SEPs](https://img.shields.io/badge/Gold_Endocrine_SEPs-111_(49_Cardio_%7C_62_GI%2FLiver)-dc4c18?style=flat-square)](https://evocardiogi-pepatlas.github.io/)
[![AlphaFold Kinome](https://img.shields.io/badge/AlphaFold_Kinome_Triads-15%2C991_(FDR%3C0.05)-7e22ce?style=flat-square)](./assets/mod5_kinome_data.js)
[![Code License](https://img.shields.io/badge/Code_License-MIT-0f766e?style=flat-square)](./LICENSE)
[![Data License](https://img.shields.io/badge/Data_License-CC_BY_4.0-b45309?style=flat-square)](./LICENSE)
[![Citation](https://img.shields.io/badge/Cite-CITATION.cff-be123c?style=flat-square)](./CITATION.cff)

> **Live Web Server**: [https://evocardiogi-pepatlas.github.io/](https://evocardiogi-pepatlas.github.io/)  
> **Permanent Zenodo DOI**: [`10.5281/zenodo.25224068`](https://doi.org/10.5281/zenodo.25224068) (All versions) · [`10.5281/zenodo.25224069`](https://doi.org/10.5281/zenodo.25224069) (`v2.0.1`)  
> **Open JSON API**: [https://evocardiogi-pepatlas.github.io/data/evocardiogi_atlas_v1.json](https://evocardiogi-pepatlas.github.io/data/evocardiogi_atlas_v1.json)  
> **Bilingual Interactive Portal (English / 中文双语一键切换)** · Zero server maintenance · Offline & CDN compatible · Ready for *Nucleic Acids Research* Database Issue, *bioRxiv*, and Zenodo DOI archiving.

## 1. Scientific Overview | 数据库核心概览

**EvoCardioGI-PepAtlas** decodes bidirectional blood-borne non-canonical secreted micropeptides (`sORF/lncORF-SEPs`, 24–140 aa) mediating inter-organ communication between **4 cardiovascular compartments** (`Heart_LV`, `Heart_AA`, `Artery_Coronary`, `Artery_Aorta`), **circulating Whole Blood**, and **9 digestive/hepatobiliary organs** (`Liver`, `Small_Intestine_Ileum`, `Colon_Transverse`, `Colon_Sigmoid`, `Stomach`, `Pancreas`, `Esophagus_Mucosa`, `Esophagus_GEJ`, `Esophagus_Muscularis`).

| Atlas Dimension | Quantitative Scale | Key Biological & Translational Highlights |
| :--- | :--- | :--- |
| **Unified Human & Primate sORFs** | `28,540` translated sORFs (`63,187` GENCODE v45 genes) | Integrates GENCODE Phase 1/2 Ribo-seq, 6-species primate/rodent heart translatomes (*Nat Cardiovasc Res* 2024), & *Nature* 2026 MS Peptideins |
| **4-Gate Soluble Secretome (`TM = 0`)** | `1,554` soluble SEPs (`1,258` hosts; `362` Track-A non-coding) | `73.2%` (`265/362`) of independent lncRNA/pseudogene SEPs are `Tier-2 Primate-Emerged`; `97` are `Tier-1 Mammalian-Conserved` |
| **Gold Organ-Enriched Endocrine Leads** | `111` directional leads (`110` hosts: `49` Cardio + `62` GI/Liver) | Stringent `54`-tissue Yanai `Tau >= 0.35`, nuclear housekeeping RNAs excluded, BH-FDR < `0.05` |
| **Paired-Donor 14-Organ Modeling** | `919` GTEx v8 donors (`5,612` paired transcriptomes) | `644` Dir A (Heart→GI/Liver) & `417` Dir B (GI/Liver→Heart) Track-A axes + `10,259` coupled feedback loops (residualized for AGE, SEX, SMRIN, SMTSISCH) |
| **Single-Cell & Spatial Niches** | `1,559,010` human cardiac cells/nuclei + `14,976` Visium spots | Deconvolves endothelial (`S1PR1-DT`), pericyte (`TRAF3IP2-AS1`), fibroblast (`FAM131B-AS2`), & MI border-zone (`CCDC144NL-AS1` `5.4x`, `PPP1R14B-AS1` `12.4x`) niches |
| **Multi-Cohort Clinical ROC Panels** | `6` diagnostic biopsy cohorts (`n = 1,262` clinical samples) | 5-fold CV 8-peptide Gold panels: Failing LV `AUC = 0.983`, MAGNet HF `0.869`, Ulcerative Colitis `0.999`, Ileal Crohn's `0.725`, MASLD F3–F4 `0.696` |
| **AlphaFold Kinome Mediation Atlas** | `15,991` cross-organ Sobel triads (`398` Ser/Thr & secreted kinases) | `18/110` (`16.4%`) Gold mature SEPs carry `FAM20C` `S-x-E/D` switches; `20` carry MAPK `D-motifs`; resolves `PPP1R14B-AS1 → ACVR1B/FAM20C/STK4 → NR4A3` |

## 2. Seven Interactive Web Workspaces | 七大交互式功能模块

1. **14-Organ Bidirectional Anatomical Circuit Explorer**: Interactive SVG Bezier organ network with 1-click organ pair filtering and Gold Endocrine priority leaderboards.
2. **Multi-Omics Micropeptide Search & Filter Engine**: Instant search across `1,258` hosts by symbol, ORF ID, peptide motif, evolutionary tier (`Tier-1/2/3`), Ribo-seq/MS evidence, and CSV/FASTA export.
3. **Holographic Candidate Dossier Modal**: Residue-level cleavage site viewer, HTML5 Canvas Kyte–Doolittle hydropathy curve, 14-organ TPM profile, clinical forest plots, and single-cell/spatial niche tags.
4. **Same-Donor Coupled Feedback Loop Registry**: Interactive browser of paired Cardio-SEP ⇄ Entero/Hepato-SEP reciprocal endocrine loops.
5. **Wet-Lab Four-Construct & Synthetic Peptide Studio**: Ready-to-order human codon-optimized `Kozak-WT-3xFlag-HiBiT`, translation-dead `Kozak-Delta-ATG`, secretion-deficient `Kozak-Delta-SP`, and `>=95%` HPLC synthetic mature peptides + PRM-MS transitions.
6. **Clinical Diagnostics, AlphaFold Kinome Explorer & Live 4-Gate Predictor**: Interactive ROC benchmark explorer, cross-organ kinase mediation browser, and zero-upload client-side predictor scanning custom DNA/RNA/AA sequences for signal peptides, `FAM20C` `S-x-E/D` phospho-switches, MAPK `D-motifs`, and CDK `RxL` grooves.
7. **Evolutionary Functional Convergence, Cross-Stress XGBoost & TCGA RPPA/Survival Explorer (`v2.0.0`)**: Interactive exploration of dual-layer phylostratigraphic asymmetry (`OR = 270.2`), `643.4x` cross-organ functional convergence, `36`-pair pathway-projected `XGBoost` transfer benchmarks (`n = 1,262`), `TCGA RPPA` site-specific phospho-couplings (`n = 1,263`), multivariable `Cox` survival rankings (`n = 1,737`), and `10` zoomable `450-DPI` figures.

## 3. Repository Structure | 仓库目录结构

```text
EvoCardioGI-PepAtlas/
├── index.html                        # Bilingual zero-backend Single-Page Application (offline & CDN ready)
├── assets/
│   ├── atlas_data.js                 # Pre-compiled zero-CORS multi-omics micropeptide database engine
│   └── mod5..mod12_*_data.js         # Kinome, convergence, RPPA, causal firewall, epistasis & spatial JS bundles
├── data/
│   ├── evocardiogi_atlas_v1.json     # Open-access programmatic JSON API (CORS-enabled via _headers)
│   └── mod6..mod13_*.json            # Modular convergence, RPPA, PRM-MS, Hippo/spatial & chamber/pancreas APIs
├── figures/
│   ├── Graphical_Abstract_*.png      # 450-DPI Graphical Abstract
│   └── Fig1..Fig17_*.{png,pdf}       # Seventeen 450-DPI publication figures and vector PDFs
├── .github/
│   └── workflows/
│       └── deploy-pages.yml          # Automated asset validation + GitHub Pages CI/CD deployment workflow
├── CITATION.cff                      # GitHub native "Cite this repository" & Zenodo citation metadata (CFF v1.2.0)
├── .zenodo.json                      # Automated Zenodo DOI archive metadata descriptor
├── _headers                          # Cloudflare Pages / Netlify HTTP security & open JSON CORS headers
├── .nojekyll                         # Disables Jekyll processing on GitHub Pages
├── CNAME.example                     # Template for binding a custom academic domain
├── DEPLOY_GUIDE.md                   # Step-by-step Chinese/English deployment & Zenodo DOI guide
└── LICENSE                           # Dual MIT (Code) & CC BY 4.0 (Curated Data) open-science license
```

## 4. Zero-Cost Deployment in Under 3 Minutes | 零成本极速上线指南

### Option A: GitHub Pages with Automated GitHub Actions (Recommended for Journals)
1. Create a new public GitHub repository named `EvoCardioGI-PepAtlas` and push all files in this directory to the `main` branch.
2. Open **Settings → Pages** in your GitHub repository, and under **Build and deployment → Source**, select **GitHub Actions**.
3. The bundled [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml) workflow automatically validates the JSON API & figures and deploys the live site to [`https://evocardiogi-pepatlas.github.io/`](https://evocardiogi-pepatlas.github.io/).
   *(Branch-based deployment `Deploy from a branch -> main / root` is also supported automatically via `.nojekyll`.)*

### Option B: Cloudflare Pages Direct Upload (30-Second Global CDN)
1. Log in to Cloudflare Dashboard → **Workers & Pages → Create → Pages → Upload assets**.
2. Drag and drop `EvoCardioGI_PepAtlas_GitHub_Release_v2.0.zip` (or this folder) and click **Deploy site** to obtain `https://evocardiogi-pepatlas.pages.dev` with global HTTPS acceleration and CORS-enabled JSON API headers (`_headers`).

### Option C: Local Offline Execution (Zero Server Required)
Unzip the package and double-click `index.html` in Chrome, Safari, Edge, or Firefox—all search, Canvas hydropathy plotting, and sequence prediction functions run 100% offline without `file://` CORS errors.

## 5. Programmatic JSON API Access | 编程读取开放 JSON 数据

Bioinformaticians can load the full curated atlas directly in **Python** or **R**:

```python
import json
from pathlib import Path

with open(Path("data/evocardiogi_atlas_v1.json"), "r", encoding="utf-8") as f:
    atlas = json.load(f)

print("Top-level keys:", list(atlas.keys()))
```

```r
library(jsonlite)
atlas <- fromJSON("data/evocardiogi_atlas_v1.json")
names(atlas)
```

## 6. Citation & Zenodo Permanent DOI | 学术引用规范

GitHub automatically parses [`CITATION.cff`](./CITATION.cff) to provide one-click **APA** and **BibTeX** citations via the **"Cite this repository"** button in the top-right sidebar. After enabling this repository in [Zenodo](https://zenodo.org) and publishing GitHub Release `v2.0.0`, Zenodo automatically reads [`.zenodo.json`](./.zenodo.json) and mints a permanent `10.5281/zenodo.*` DOI.

```bibtex
@dataset{yu2026evocardiogi,
  author       = {Yu, Z.},
  title        = {{EvoCardioGI-PepAtlas: An Evolutionarily Stratified Atlas and Interactive Web Server of Bidirectional Non-Canonical Secreted Micropeptides Across the Human Heart-Digestive-Liver Axis}},
  year         = {2026},
  version      = {2.0.1},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25224068},
  url          = {https://evocardiogi-pepatlas.github.io/}
}
```


## What's New in v2.0.0 (Evolutionary Functional Convergence & TCGA RPPA/Survival)
- **Dual-Layer Evolutionary Asymmetry (`Table_S8A`, `Fig9a`)**: Quantifies primate-emerged innovation in upstream Track-A secreted micropeptides (`73.2%` ORFs / `74.3%` hosts; `79.1%` Gold SEPs) vs. mammalian/vertebrate conservation in downstream mediating Ser/Thr kinases (`98.94%`, `373/377`; Fisher `OR = 270.2`, `P = 2.4e-99`).
- **Non-Homologous Kinome/GO Semantic Convergence (`Fig9b-c`)**: Across `5,995` Gold mature micropeptide pairs (mean sequence identity `19.31%`), `1,407` non-homologous pairs (`SeqID < 20%`) converge onto shared mediating kinases and effector pathways (`10,000`-permutation `P = 0.035`; `643.4x` cross-organ functional Jaccard convergence over micropeptide-ID overlap).
- **Orthology-Free Pathway-Projected `XGBoost` (`Table_S8B`, `Fig9d`)**: Benchmarks conserved kinase-pathway projection against naive micropeptide-ID transfer across `6` clinical biopsy cohorts (`n = 1,262`), reaching zero-shot cross-organ `ROC-AUC = 0.952` (`NASH Liver -> UC Colon`) and `0.811` (`Failing Heart -> UC Colon`).
- **TCGA PanCanAtlas RPPA Phosphoproteome & Clinical Survival (`Table_S9`, `Fig10a-d`)**: Pairs `1,263` triple-matched primary digestive/liver tumors (`51` site-specific RPPA phospho-antibodies) and `1,737` `TCGA-CDR` survival profiles (`692` significant mRNA-phosphoprotein couplings at `FDR < 0.05`; Integrated `SEP-FAM20C-AMPK` Phospho-Axis `PFI` `Log-rank P = 4.6e-18`, multivariable `Age/Sex/Stage`-adjusted `Cox HR = 1.62`, `P = 4.2e-23`).
