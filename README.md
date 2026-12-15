# EvoCardioGI-PepAtlas (v2.3.0)

[![Live Portal](https://img.shields.io/badge/Live_Web_Portal-GitHub_Pages-16a34a?style=flat-square&logo=github)](https://evocardiogi-pepatlas.github.io/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25224068.svg)](https://doi.org/10.5281/zenodo.25224068)
[![Release](https://img.shields.io/badge/Release-v2.3.0-0369a1?style=flat-square)](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io/releases)
[![SQLite](https://img.shields.io/badge/SQLite-pepatlas.sqlite_(17_tables)-0f766e?style=flat-square)](https://evocardiogi-pepatlas.github.io/pepatlas.sqlite)
[![License: MIT / CC BY 4.0](https://img.shields.io/badge/License-MIT_%2F_CC_BY_4.0-b45309?style=flat-square)](./LICENSE)

> **Official Web Server**: [https://evocardiogi-pepatlas.github.io/](https://evocardiogi-pepatlas.github.io/)  
> **NEW in v2.3.0 (Module 15 + Interactive SVG Visualizers)**: [`#evoregen`](https://evocardiogi-pepatlas.github.io/#evoregen) — ROT_EvoRegen 46-Track Human ENCODE Fetal/Adult Chromatin Lock × PRC2 `BivProm2` × `EvoCardioGI` × UKB-PPP 54k Three-Way Synthesis (Figure 19), plus interactive SVG Cross-Organ Flow Diagram in [`#map`](https://evocardiogi-pepatlas.github.io/#map) and interactive SVG Human Causal Network in [`#plasma`](https://evocardiogi-pepatlas.github.io/#plasma)  
> **Module 14**: [`#plasma`](https://evocardiogi-pepatlas.github.io/#plasma) — UKB-PPP 54,219-Adult Population Plasma Proteome & pQTL Atlas (13 cohorts, 56 Tier-1 isolated pQTLs, Figure 18)  
> **Permanent Zenodo DOI**: [`10.5281/zenodo.25224068`](https://doi.org/10.5281/zenodo.25224068) (Concept DOI, all versions) · **`v2.3.0` Version DOI**: [`10.5281/zenodo.25233980`](https://doi.org/10.5281/zenodo.25233980)  
> **Open JSON API & SQLite**: [`evocardiogi_atlas_v1.json`](https://evocardiogi-pepatlas.github.io/data/evocardiogi_atlas_v1.json) · [`mod14_ukbppp_plasma_pqtl_v2_2.json`](https://evocardiogi-pepatlas.github.io/data/mod14_ukbppp_plasma_pqtl_v2_2.json) · [`mod15_evoregen_chromatin_v2_3.json`](https://evocardiogi-pepatlas.github.io/data/mod15_evoregen_chromatin_v2_3.json) · [`pepatlas.sqlite`](https://evocardiogi-pepatlas.github.io/pepatlas.sqlite)

## 打开与部署

在线访问 [https://evocardiogi-pepatlas.github.io/](https://evocardiogi-pepatlas.github.io/) 或打开网站根目录的 `index.html` 即可离线使用（保留同级所有文件和目录）。首页默认英文，右上角切换中文，查询参数 `?lang=zh` 直接进入中文；按 `/` 定位搜索框，按 `Esc` 关闭档案。

本仓库通过 `.github/workflows/deploy-pages.yml` 自动执行 `node checks.cjs` 回归测试并部署 `index.html`、`atlas.js`、`analysis.js`、`atlas.css`、`analysis.css`、`pepatlas.sqlite` 以及 `assets/`、`data/`、`figures/` 等全量资源至 GitHub Pages。

## 数据边界

- 公开数据快照基于 [EvoCardioGI-PepAtlas](https://github.com/EvoCardioGI-PepAtlas/evocardiogi-pepatlas.github.io) v2.0.0 升级重构为 v2.1.0，由 Z. Yu 等提供数据与研究图表。首页艺术图仅作主题插画，组织矩阵和表达图使用公开记录作图。
- 28,540 个翻译 sORF 和 1,554 个分泌微肽是原项目的汇总数。可检索 1,258 条代表 ORF 记录，每条由 Ensembl ID 标识。EIF2AK3 有两个同名宿主，按 ID 分开保留。Gold A 49 条，Gold B 62 条，双向重叠 1 条，去重后 110 条。反馈环公开明细为 350 条，其中 Gold 配对 180 条，研究汇总 10,259 条。
- 4 × 9 矩阵使用 organ_pairs 的 Track-A 汇总，A 为心血管至消化系统，B 为反向，全血在表达谱中展示。筛选使用宿主记录的同方向最强关联并要求 BH-FDR < 0.05。每个方向最多一条，不可用筛出的宿主数代替矩阵的关联总数。偏相关与预测结果不能证明因果。页面中的 0* 表示来源文件中 FDR 写为 0，不能推断原始精度。
- 公开 JSON 与图表放在 data 和 figures。分析脚本沿用原站模块并调整排版与输入显示。mod5_kinome_data.js 中 40 处非标准 NaN 转为 null。未重新分析实验数据或独立复核论文结论。模块内部分原始术语沿用英文。
- 按原站 LICENSE，代码以 MIT 授权，图谱数据和研究图表为 CC BY 4.0，上游数据各自条款继续适用。保留原 CITATION.cff 和 LICENSE，二次发布时一并署名并标明改动。

## SQLite 与验证

pepatlas.sqlite 根据 data/evocardiogi_atlas_v1.json 创建，未使用或假定有原研究的完整 SQLite。其他专题资料仍在原 JSON 和脚本中。使用 Python 3.9+ 运行 python3 rebuild.py 可重建数据库并核对数量、外键、完整性及反馈环。使用 Node.js 20+ 运行 node checks.cjs 可执行页面模板与筛选逻辑测试。两项均无需安装第三方库。

host 和 peptide 保存宿主与代表 ORF。expression 保存 14 组织中位 TPM。top_axis 保存各方向摘要，缺失来源和目标为 NULL。clinical 的 NULL 为未报告。cell_profile 和 validation 分别保存细胞谱与原始验证条目。gold_candidates 与 feedback_details 为便于联查的视图。metadata 和 provenance 保存原始汇总及核心文件 SHA-256。

```sql
SELECT direction, count(*) FROM gold_candidates GROUP BY direction;
SELECT count(DISTINCT ensg) FROM gold_candidates;
SELECT h.symbol, h.ensg, e.tissue, e.median_tpm
FROM host h JOIN expression e USING(ensg)
WHERE h.symbol='PPP1R14B-AS1' ORDER BY e.median_tpm DESC;
```

