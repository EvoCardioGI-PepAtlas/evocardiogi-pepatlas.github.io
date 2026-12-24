# EvoCardioGI-PepAtlas (v2.3.0)

[![Official Portal](https://img.shields.io/badge/Official_Portal-evocardiogi--pepatlas.github.io-16a34a?style=flat-square&logo=github)](https://evocardiogi-pepatlas.github.io/)
[![Live Mirror](https://img.shields.io/badge/Live_Mirror-yuzy1996.github.io%2FEvoCardioGI--PepAtlas-15803d?style=flat-square&logo=github)](https://yuzy1996.github.io/EvoCardioGI-PepAtlas/)
[![Zenodo v2.3.0 DOI](https://img.shields.io/badge/Zenodo_v2.3.0_DOI-10.5281%2Fzenodo.25233980-0369a1?style=flat-square&logo=zenodo)](https://doi.org/10.5281/zenodo.25233980)
[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25224068.svg)](https://doi.org/10.5281/zenodo.25224068)
[![SQLite](https://img.shields.io/badge/SQLite-pepatlas.sqlite_%2817_tables%2C_2_views%29-0f766e?style=flat-square&logo=sqlite)](https://evocardiogi-pepatlas.github.io/pepatlas.sqlite)
[![Figures](https://img.shields.io/badge/Publication_Figures-20_Plates_%28PNG%2FPDF%2FSVG%29-6d28d9?style=flat-square)](https://evocardiogi-pepatlas.github.io/#resources)
[![License: MIT + CC BY 4.0](https://img.shields.io/badge/License-MIT_%2B_CC_BY_4.0-b45309?style=flat-square)](./LICENSE)

**EvoCardioGI-PepAtlas** is an open-access, evolutionarily stratified multi-omics database and zero-backend interactive web server (**Modules 1–15**) cataloging bidirectional non-canonical secreted micropeptides (SEPs), cross-organ kinase relays, population plasma pQTL genetics, and developmental chromatin locks across the human **heart–digestive–liver axis**.

- **Official Web Portal (Canonical)**: [https://evocardiogi-pepatlas.github.io/](https://evocardiogi-pepatlas.github.io/)
- **Synchronized Live Mirror**: [https://yuzy1996.github.io/EvoCardioGI-PepAtlas/](https://yuzy1996.github.io/EvoCardioGI-PepAtlas/) *(byte-identical static mirror)*
- **Zenodo Persistent Archives**: v2.3.0 Version DOI [`10.5281/zenodo.25233980`](https://doi.org/10.5281/zenodo.25233980) · Concept DOI (all versions) [`10.5281/zenodo.25224068`](https://doi.org/10.5281/zenodo.25224068)
- **Open Bulk Downloads**: [`pepatlas.sqlite`](https://evocardiogi-pepatlas.github.io/pepatlas.sqlite) (17 tables, 2 views) · [`evocardiogi_atlas_v1.json`](https://evocardiogi-pepatlas.github.io/data/evocardiogi_atlas_v1.json) · [`mod5`](https://evocardiogi-pepatlas.github.io/data/mod5_kinome_v1_1.json)–[`mod15`](https://evocardiogi-pepatlas.github.io/data/mod15_evoregen_chromatin_v2_3.json) JSON APIs · [20 Figures (`#resources`)](https://evocardiogi-pepatlas.github.io/#resources)
- **Usability & Offline Access**: No login or backend required. Open `index.html` locally with its sibling folders (`assets/`, `data/`, `figures/`) for offline browsing; switch EN/ZH via the top-right toggle or `?lang=zh`; press `/` to focus search and `Esc` to close dialogs.

---

## Database Summary & Reconciled Counts (v2.3.0)

To avoid denominator ambiguity between ORF-level catalogs, unique host-gene records, and directional organ-axis rows, all headline v2.3.0 quantities are reconciled below:

| Layer / Resource | Quantity | Denominator & Reconciliation Note |
|---|---:|---|
| Translated non-canonical sORFs surveyed | **28,540** | Pan-human and non-human primate Ribo-seq translated sORF catalog |
| Soluble secreted micropeptides (4-gate triage) | **1,554** | sORF-level total represented in the portal by **1,258** unique host genes (`EIF2AK3` maps to 2 distinct Ensembl IDs: `ENSG00000287686` Track-A & `ENSG00000172071` Track-B) |
| Independent non-coding Track-A SEPs | **362** ORFs / **265** hosts | `362` translated Track-A sORFs collapsed to `265` unique representative hosts (`265` Track-A + `993` Track-B = `1,258` hosts) |
| Directional Gold endocrine leads | **111** leads / **110** hosts | **49** Direction A (Cardio → GI/Liver) + **62** Direction B (GI/Liver → Cardio) = `111` directional rows across `110` unique hosts (**1 bidirectional overlap**: `ENSG00000247934` / `c12riboseqorf212`, qualifying in both `Artery_Aorta → Liver` and `Stomach → Artery_Aorta`) |
| MS-confirmed Peptideins | **16** ORFs / **13** hosts | `16` mass-spectrometry-confirmed sORFs mapping to `13` unique representative host records (`is_ms_peptidein = 1`) |
| GTEx v8 paired-donor modeling | **5,612** samples / **919** donors | `14` tissues (`4` cardiovascular, `9` digestive/liver, `1` whole blood); `36` CV×GI organ pairs (`644` Dir A + `417` Dir B = `1,061` Track-A significant pairs, BH-FDR < 0.05) |
| Bidirectional coupled feedback loops | **350** detailed / **10,259** total | `350` public loop records (`180` Gold–Gold pairs) exported in `pepatlas.sqlite` & JSON out of `10,259` study-wide loops (BH-FDR < 0.05) |
| Single-cell, spatial, clinical & kinome | **1.56M** cells / **14,976** spots | `1,559,010` cardiac single cells/nuclei, `14,976` Visium spots, `n = 1,262` multi-cohort clinical ROC diagnostics, `15,991` AlphaFold Kinome mediation triads (`Mod5`), `61` wet-lab plasmid/PRM blueprints |
| Module 14 — Population plasma & UKB-PPP 54k pQTLs | **13** cohorts / **56** Tier-1 pQTLs | `n = 54,219` UKB-PPP adults + 12 additional 2023–2026 cohorts (`7` platforms audited: `100.0%` affinity blind spot on Track-A Gold `0/110`, `98.87%` on Track-A All `3/265` via Olink HT); `50` convergent plasma proteins; `56` isolated Tier-1 coding-firewall candidate pQTL bridges across `18` Track-A loci (`9` Gold) |
| Module 15 — EvoRegen ENCODE chromatin lock | **46** DNase tracks / **29** bridges | `46` human hg38 ENCODE Fetal vs Adult DNase-seq tracks (`6` organs × `3` groups = `18` summary strata), `1,614` PRC2 `BivProm2` regeneration-lock promoters, `29` three-way chromatin–plasma bridges (`21` plasma-detected) |
| Relational SQLite & open data files | **17** tables / **2** views / **20** figures | `pepatlas.sqlite`, `12` strict RFC-8259 JSON bundles (`evocardiogi_atlas_v1.json` + `mod5`–`mod15`), and `20` figure plates (`Graphical_Abstract` + `Fig1`–`Fig19`: 20 PNG, 17 Arial Type-42 PDF, 2 SVG) |

### Scope Notes & Statistical Interpretation Guidelines

- **Module 13 archival JSON scope (`data/mod13_chamber_pancreas_translation_invivo_v2_1.json`)**: Module 13 (atrial/ventricular chamber asymmetry, cardio-pancreatic mediation triads, translation/iron/ECM RPPA summaries, and `Table S17`/`S17b`) is distributed transparently as a downloadable summary JSON bundle (`4.3 KB`) for programmatic inspection. It does not currently have a standalone interactive web route or dedicated SQLite table in v2.3.0.
- **Observational vs. causal framing**: Covariate-residualized partial correlations (`#map`, `#feedback`), Sobel kinome mediation triads (`#kinome`), and isolated UKB-PPP trans-pQTL associations (`#plasma`) identify prioritized candidate axes and genetic links; they do not establish experimental causality without statistical fine-mapping/colocalization and wet-lab perturbation.
- **Missing values & FDR rounding**: In core `evocardiogi_atlas_v1.json`, upstream 4-decimal rounding stores `0.0` for values below `1 × 10⁻⁴` (exact underflow precision is not inferred); the web portal renders these entries as `< 1×10⁻⁴` rather than literal zero. In `pepatlas.sqlite`, unreported clinical cohorts (e.g., `TCGA_GI_Liver`), empty strings (`vis_niche`, `sc_ct`, `top_tissue54`, `mouse_ortholog`), and unpopulated spatial correlations (`vis_r`) are normalized to SQL `NULL` rather than numeric sentinels.

---

## Portal Architecture & Modules (1–15)

| Route | Modules Covered | Key Interactive Capabilities & Datasets | Associated Figures |
|---|---|---|---|
| `#home` | Overview | Global search, example gene chips (`PPP1R14B-AS1`, `DLEU1`, `HOTAIRM1`), three research pillars, featured tissue profiles | `Graphical_Abstract` |
| `#search` | Mod 1–4 | Full-text & sequence explorer across `1,258` hosts (`Track-A`/`B`, `Gold A`/`B`, evolutionary tier, MS proof), peptide dossier modal, CSV/FASTA export | `Fig1`, `Fig4` |
| `#map` | Mod 2–3 | Interactive `4 × 9` CV–GI organ matrix & SVG bidirectional signaling arc diagram (`36` organ pairs, `14`-tissue TPM profiles) | `Fig2`, `Fig3` |
| `#feedback` | Mod 3 | Filterable `350`-loop bidirectional Heart ⇄ GI/Liver feedback browser (`180` Gold–Gold loops) | `Fig3` |
| `#kinome` | Mod 5 | `15,991` AlphaFold Kinome mediation triads, multi-cohort ROC benchmarks, and in-browser 4-gate secretome/SLiM sequence scanner (`data/mod5_kinome_v1_1.json`) | `Fig7`, `Fig8` |
| `#convergence` | Mod 6–12 | Evolutionary asymmetry, cross-stress XGBoost transfer, TCGA RPPA phospho-signaling, 6-covariate firewalls, epistasis, stoichiometry, and spatial Hippo/NF-κB panels (`data/mod6`–`mod12`) | `Fig9`–`Fig17` |
| `#plasma` | Mod 14 | 13-cohort population plasma proteomics blind-spot audit, convergent clinical proteins, interactive SVG candidate pQTL network & `56` Tier-1 isolated pQTLs (`data/mod14_ukbppp_plasma_pqtl_v2_2.json`) | `Fig18` (PNG/PDF/SVG) |
| `#evoregen` | Mod 15 | 46-track human hg38 ENCODE Fetal vs Adult DNase chromatin-lock atlas, `1,614` PRC2 `BivProm2` promoters, and `29` three-way chromatin–plasma bridges (`data/mod15_evoregen_chromatin_v2_3.json`) | `Fig19` (PNG/PDF/SVG) |
| `#wetlab` | Mod 4, 8–12 | `61` turnkey expression plasmid constructs (`WT`/`ΔATG`/`ΔSP`), Orbitrap/Skyline PRM transitions, qPCR primers, and 96-well vendor blueprints | `Fig5`, `Fig6`, `Fig14`–`Fig17` |
| `#resources` | All (Mod 1–15) | Bulk SQLite, CSV, and `12` JSON downloads, BibTeX/APA/`CITATION.cff`, and 20-figure high-resolution lightbox gallery | All `20` plates |

---

## Relational SQLite Schema Dictionary (`pepatlas.sqlite`)

`pepatlas.sqlite` (`PRAGMA user_version = 230`) is deterministically built from `data/evocardiogi_atlas_v1.json`, `data/mod14_ukbppp_plasma_pqtl_v2_2.json`, and `data/mod15_evoregen_chromatin_v2_3.json` with foreign-key constraints, 23 explicit secondary indexes, `ANALYZE` query statistics, and SHA-256 provenance tracking (`PRAGMA integrity_check = ok`, `PRAGMA foreign_key_check = []`). Modules 5–13 remain accessible in full via their strict JSON bundles under `data/`.

| Object | Type | Rows | Primary Key | Foreign Keys | Description & Key Columns |
|---|---|---:|---|---|---|
| `metadata` | table | 29 | `(key)` | — | Release metadata (`release_version`, `edition`, `source`, study-wide denominators) |
| `provenance` | table | 3 | `(file)` | — | SHA-256 digests of the 3 source JSON files (`evocardiogi_atlas_v1.json`, `mod14`, `mod15`) |
| `tissue` | table | 14 | `(name)` | — | Controlled tissue vocabulary (`cardiovascular` 4, `digestive` 9, `blood` 1) |
| `organ_pair` | table | 36 | `(cv, gi)` | `cv → tissue`, `gi → tissue` | Track-A organ-pair summary (`n_dirA`, `n_dirB`, `total`; `CHECK(total = n_dirA + n_dirB)`) |
| `host` | table | 1,258 | `(ensg)` | — | Unique host genes (`ensg`, `symbol` `NOCASE`, `host_biotype`, `host_track`, `mouse_ortholog`) |
| `peptide` | table | 1,258 | `(orf_id)` | `ensg → host` (`UNIQUE`) | Representative secreted sORFs: genomic coordinates (`chrom`, `start`, `end`, `strand`), `evo_tier`, `sep_class`, `sep_score`, `aa_len`, `cleavage_site`, `mature_len`, `aa_seq`, `mature_seq`, `kd8`, `is_ms_peptidein`, `tau54`, `cv_gi_log2`, Ribo-seq metrics, `max_score`, single-cell & spatial fields (`vis_niche`/`vis_r` normalized to `NULL` when absent) |
| `expression` | table | 17,612 | `(ensg, tissue)` | `ensg → host`, `tissue → tissue` | GTEx v8 median TPM matrix (`1,258` hosts × `14` tissues) |
| `top_axis` | table | 2,516 | `(ensg, direction)` | `ensg → host`, `src/tgt → tissue` | Top Direction `A` and `B` cross-organ association per host (`program`, `partial_r`, `bh_fdr`, `n`, `score`, `is_gold`) |
| `clinical` | table | 11,322 | `(ensg, cohort)` | `ensg → host` | Multi-cohort clinical `log2fc` profiles across 9 cohorts (`NULL` where unreported) |
| `cell_profile` | table | 7,284 | `(ensg, cell_type)` | `ensg → host` | Cardiac single-cell / single-nucleus niche expression values (`1,214` hosts × `6` cell types) |
| `validation` | table | 61 | `(ensg)` | `ensg → host` | Turnkey construct & PRM assay JSON records (`mw_kda`, `charge`, `gravy`, `prm`, `wt_nt`, `datg_nt`, `dsp_nt`) |
| `feedback` | table | 350 | `(id)` | `cardio/digestive_organ → tissue`, `*_sep_ensg → host` | Coupled bidirectional feedback loops (`n_same_donors`, `r_coupled_partial`, `p_val`, `fdr_bh`, `is_gold_pair`) |
| `plasma_platform_audit` | table | 7 | `(platform_key)` | — | Module 14 platform coverage & Track-A blind-spot audit (Olink 3072, Olink HT, SomaScan 7K, Mag-Net/MS) |
| `plasma_convergent_protein` | table | 50 | `(symbol)` | — | Module 14 top multi-domain convergent plasma proteins (insulin resistance, semaglutide, Crohn's, aging clocks) |
| `ukbppp_tier1_pqtl` | table | 56 | `(id)` | `sep_ensg → host` | Module 14 isolated Tier-1 coding-firewall UKB-PPP 54k candidate pQTLs (`sep_symbol`, `rsID`, `chrom`, `snp_pos_hg38`, `pqtl_type`, `target_protein`, `beta`, `se`, `neg_log10_p`, clinical links) |
| `evoregen_encode_chromatin_summary` | table | 18 | `(organ, evogi_group)` | — | Module 15 ENCODE hg38 Fetal vs Adult DNase-seq open/lock counts & ratios (`6` organs × `3` SEP groups) |
| `evoregen_threeway_bridge` | table | 29 | `(symbol)` | `ensg → host` | Module 15 three-way `BivProm2` × ENCODE chromatin × plasma proteomics bridges (`heart/liver_chromatin_state`, `detected_plasma_platforms`, `n_pop_domains`, `sema_step1_eff`) |
| `gold_candidates` | **view** | 111 | — | — | Joined Gold endocrine leads (`49` Dir A + `62` Dir B across `110` distinct `ensg` hosts) |
| `feedback_details` | **view** | 350 | — | — | Denormalized `feedback` joined with both host symbols, ORF UIDs, and evolutionary tiers |

---

## Programmatic Access

All static JSON files and `pepatlas.sqlite` are served over HTTPS with native CORS (`Access-Control-Allow-Origin: *`) on both GitHub Pages portals.

### Python (`sqlite3` + `json` / `urllib`)

```python
import json, sqlite3, urllib.request

BASE = "https://evocardiogi-pepatlas.github.io"

# 1. Query the live JSON API directly (no auth required)
with urllib.request.urlopen(f"{BASE}/data/mod15_evoregen_chromatin_v2_3.json") as r:
    mod15 = json.loads(r.read().decode("utf-8"))
print("Three-way chromatin-plasma bridges:", len(mod15["pillar4_threeway_bivprom2_plasma_bridges"]))

# 2. Download and query pepatlas.sqlite locally
urllib.request.urlretrieve(f"{BASE}/pepatlas.sqlite", "pepatlas.sqlite")
con = sqlite3.connect("pepatlas.sqlite")
con.execute("PRAGMA foreign_keys = ON;")

rows = con.execute("""
SELECT g.symbol, g.ensg, g.direction, g.src, g.tgt, g.partial_r, g.bh_fdr,
       q.rsID, q.target_protein, q.pqtl_type, q.beta, q.neg_log10_p
FROM gold_candidates g
LEFT JOIN ukbppp_tier1_pqtl q ON g.ensg = q.sep_ensg
ORDER BY q.neg_log10_p DESC NULLS LAST, g.bh_fdr ASC
LIMIT 10;
""").fetchall()
for row in rows:
    print(row)
con.close()
```

### R (`jsonlite` + `DBI` / `RSQLite`)

```r
library(jsonlite)
library(DBI)
library(RSQLite)

base_url <- "https://evocardiogi-pepatlas.github.io"

# 1. Read open JSON bundles directly into R
mod5  <- fromJSON(paste0(base_url, "/data/mod5_kinome_v1_1.json"))
mod14 <- fromJSON(paste0(base_url, "/data/mod14_ukbppp_plasma_pqtl_v2_2.json"))
head(mod14$pillar3_pqtl_firewall$tier1_isolated_pqtls[, c("sep_symbol", "rsID", "target_protein", "beta", "neg_log10_p")])

# 2. Download and query pepatlas.sqlite
download.file(paste0(base_url, "/pepatlas.sqlite"), "pepatlas.sqlite", mode = "wb")
con <- dbConnect(SQLite(), "pepatlas.sqlite")
gold    <- dbGetQuery(con, "SELECT * FROM gold_candidates ORDER BY bh_fdr ASC")
bridges <- dbGetQuery(con, "SELECT * FROM evoregen_threeway_bridge ORDER BY n_pop_domains DESC")
dbDisconnect(con)
```

### `curl` & `sqlite3` CLI

```bash
# Download SQLite database and core/module JSON bundles
curl -fsSLO https://evocardiogi-pepatlas.github.io/pepatlas.sqlite
curl -fsSL  https://evocardiogi-pepatlas.github.io/data/evocardiogi_atlas_v1.json | python3 -m json.tool | head -n 25

# Verify SQLite integrity and inspect Gold lead counts (49 Dir A + 62 Dir B = 111 rows across 110 hosts)
sqlite3 pepatlas.sqlite "
PRAGMA integrity_check;
PRAGMA foreign_key_check;
SELECT direction, COUNT(*) AS n_leads FROM gold_candidates GROUP BY direction;
SELECT COUNT(DISTINCT ensg) AS n_unique_gold_hosts FROM gold_candidates;
"
```

---

## Reproducibility, Offline Packaging & Local Verification

All verification and build scripts use **zero third-party dependencies** (Node.js 20+ and Python 3.9+ standard library only):

```bash
# 1. Run full offline renderer, filter, dossier (1,258 hosts), figure (20 plates) & JSON checks
node checks.cjs

# 2. Deterministically rebuild pepatlas.sqlite and verify integrity, FKs, row counts & SHA-256 provenance
python3 rebuild.py

# 3. Build standalone self-contained HTML edition + offline archive into a temporary directory
python3 package_offline.py /tmp/evocardiogi_offline
```

Every `push` and `pull_request` on `main`/`master` is automatically validated via [`.github/workflows/deploy-pages.yml`](./.github/workflows/deploy-pages.yml) (running `node checks.cjs`, strict RFC-8259 JSON validation across all `data/*.json`, SQLite integrity/FK/provenance verification, and `package_offline.py` smoke testing); deployment to GitHub Pages runs exclusively on `push` to `main`/`master` or `workflow_dispatch`. The `_headers` manifest is retained for Cloudflare Pages / Netlify mirror deployments (GitHub Pages serves `Access-Control-Allow-Origin: *` natively on static files).

### Release History

- **`v2.3.0` (2026-12-15)** — Added Module 15 (`#evoregen`, EvoRegen cross-species regeneration 46-track ENCODE Fetal/Adult DNase chromatin lock × 1,614 PRC2 `BivProm2` × 29 three-way bridges, Fig 19), interactive SVG visualizers in `#map` and `#plasma`, 17-table `pepatlas.sqlite`, open `data/mod5_kinome_v1_1.json` mirror, and NAR FAIR/CI hardening (`10.5281/zenodo.25233980`).
- **`v2.2.0`** — Added Module 14 (`#plasma`, UKB-PPP 54k population plasma proteomics across 13 cohorts and 56 isolated Tier-1 pQTLs, Fig 18) and expanded `pepatlas.sqlite`.
- **`v2.1.0`** — Modular editorial portal architecture (`atlas.js`/`analysis.js`), `data/mod13` summary release, and normalized SQLite distribution.
- **`v2.0.0`** — Integrated Modules 5–12 (AlphaFold Kinome mediation, TCGA RPPA convergence, causal firewalls, epistasis, Skyline PRM, and 96-well wet-lab blueprints).

---

## Citation

Machine-readable citation metadata is provided in [`CITATION.cff`](./CITATION.cff) (CFF 1.2.0) and [`.zenodo.json`](./.zenodo.json).

### APA

> Yu, Z. (2026). *EvoCardioGI-PepAtlas: An Evolutionarily Stratified Atlas and Interactive Web Server of Bidirectional Non-Canonical Secreted Micropeptides Across the Human Heart–Digestive–Liver Axis* (Version 2.3.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25233980 (Concept DOI: https://doi.org/10.5281/zenodo.25224068)

### BibTeX

```bibtex
@dataset{yu_2026_evocardiogi_pepatlas_v2_3_0,
  author       = {Yu, Zhangyi},
  title        = {{EvoCardioGI-PepAtlas: An Evolutionarily Stratified Atlas and Interactive Web Server of Bidirectional Non-Canonical Secreted Micropeptides Across the Human Heart-Digestive-Liver Axis}},
  year         = 2026,
  month        = dec,
  publisher    = {Zenodo},
  version      = {2.3.0},
  doi          = {10.5281/zenodo.25233980},
  url          = {https://evocardiogi-pepatlas.github.io/}
}
```

### Foundational References

- Ruiz-Orera, J., Miller, D. C., Greiner, J., ... van Heesch, S., & Hübner, N. (2024). Evolution of translational control and the emergence of genes and open reading frames in human and non-human primate hearts. *Nature Cardiovascular Research*, 3(10), 1217–1235. https://doi.org/10.1038/s44161-024-00544-7
- Deutsch, E. W., Kok, L. W., Mudge, J. M., ... Prensner, J. R., & van Heesch, S. (2026). Expanding the human proteome with microproteins and peptideins. *Nature*, 654(8119), 813–825. https://doi.org/10.1038/s41586-026-10459-x
- Liu, M., Yu, Z., He, Z., ... Lu, Z., & Wang, L. (2025). Blocking nuclear receptor Nr4a3 unlocks the senescence barrier to promote direct cardiac reprogramming. *Science Advances*, 11(46), eadz4847. https://doi.org/10.1126/sciadv.adz4847

---

## License & Contact

- **Dual License**: Source code (`index.html`, `atlas.*`, `analysis.*`, `rebuild.py`, `package_offline.py`, `checks.cjs`, `.github/workflows/*`) is licensed under the **MIT License**; curated multi-omics datasets (`pepatlas.sqlite`, `data/*.json`, `assets/*_data.js`) and all 20 publication figures (`Graphical_Abstract`, `Fig1`–`Fig19`) are licensed under **CC BY 4.0**. Integrated third-party public resources retain their upstream terms (including AlphaFold Kinome **CC BY-NC 4.0** terms for commercial reuse); see [`LICENSE`](./LICENSE) for full attributions.
- **Maintainer**: Zhangyi Yu ([yzyyu66@gmail.com](mailto:yzyyu66@gmail.com) · ORCID [`0009-0009-6697-2279`](https://orcid.org/0009-0009-6697-2279)), Department of Cardiology, Zhongnan Hospital of Wuhan University.
- **Bug Reports & Feature Requests**: Please open an issue at [GitHub Issues](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io/issues).

---

## 中文概要（v2.3.0）

**EvoCardioGI-PepAtlas（v2.3.0）** 是面向人类与灵长类**心脏—胃肠—肝脏跨器官轴**的演化分层非经典分泌微肽（SEP）多组学图谱与零后端交互式数据库平台（完整覆盖 **Module 1–15**）：

- **双官方在线入口（字节级同步）**：主站 [https://evocardiogi-pepatlas.github.io/](https://evocardiogi-pepatlas.github.io/) · 镜像 [https://yuzy1996.github.io/EvoCardioGI-PepAtlas/](https://yuzy1996.github.io/EvoCardioGI-PepAtlas/)；下载整仓后直接双击 `index.html` 即可离线浏览（`?lang=zh` 直达中文，`/` 快速检索，`Esc` 关闭弹窗）。
- **核心数据口径（v2.3.0 对账）**：从 `28,540` 个已翻译非经典 sORF 出发，经四重分泌筛选获得 `1,554` 个分泌微肽（对应 `1,258` 个独立代表宿主基因，其中 `EIF2AK3` 按 Ensembl ID 分为 2 条）；含 `362` 条独立非编码 Track-A sORF（`265` 个宿主）、`16` 条质谱证实 Peptidein ORF（`13` 个宿主）、`111` 条方向性 Gold 内分泌候选（方向 A 心→胃肠肝 `49` 条 + 方向 B 胃肠肝→心 `62` 条，覆盖 `110` 个独立宿主，双向重叠 `1` 条：`ENSG00000247934`）。整合 GTEx v8 919 名同供体 14 器官 `5,612` 例转录组（公开 `350` 条耦合反馈环细节，研究汇总 `10,259` 条）、`156` 万心脏单细胞、`14,976` 空间 Visium 点、Module 14（13 项人群血浆蛋白组队列与 UKB-PPP 54,219 人 `56` 条 Tier-1 编码防火墙候选 pQTL 桥）及 Module 15（46 套人类 hg38 ENCODE 胎/成人 DNase 染色质锁轨道、`1,614` 个 PRC2 `BivProm2` 启动子与 `29` 条三向染色质–血浆桥）。注：`data/mod13_*.json` 以归档汇总 JSON 形式提供程序化下载，当前无单独网页路由或 SQLite 表；偏相关与候选 pQTL 关联均不等同于实验因果证明。
- **本地数据库与复现**：`pepatlas.sqlite` 包含 **17 张规范化表与 2 个视图**（汇总核心图谱 + Module 14 + Module 15 并附 SHA-256 校验），配套 `12` 个标准 JSON 数据包与 `20` 幅高清图表（PNG/PDF/SVG）。本地可执行 `node checks.cjs`、`python3 rebuild.py` 与 `python3 package_offline.py /tmp/evocardiogi_offline` 一键验证。
- **引用与授权**：永久 Zenodo v2.3.0 DOI [`10.5281/zenodo.25233980`](https://doi.org/10.5281/zenodo.25233980)（Concept DOI [`10.5281/zenodo.25224068`](https://doi.org/10.5281/zenodo.25224068)）；代码采用 **MIT** 授权，图谱数据与研究图表采用 **CC BY 4.0** 授权（上游公共资源遵循各自协议，详见 [`LICENSE`](./LICENSE)）。问题反馈请提交至 [GitHub Issues](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io/issues) 或联系 `yzyyu66@gmail.com`。
