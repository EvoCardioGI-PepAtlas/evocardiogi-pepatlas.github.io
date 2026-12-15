# EvoCardioGI-PepAtlas v1.1 — GitHub Actions 自动部署、Cloudflare 极速上线与 Zenodo DOI 归档指南

## 一、已补全的开源发布套件清单 (`web_database/`)
- `index.html`：高颜值中英双语单页交互式数据库主站（支持离线双击打开与全球 CDN 托管，零后端依赖）
- `assets/atlas_data.js` & `assets/mod5_kinome_data.js`：预编译多组学微肽数据库、临床 ROC 诊断与 AlphaFold Kinome 激酶介导引擎
- `data/evocardiogi_atlas_v1.json`：标准开放获取 JSON API 数据文件
- `figures/Fig1..Fig8_*.png`：全套 8 张 450-DPI 出版级高清主图
- `.github/workflows/deploy-pages.yml`：**GitHub Actions 自动化资产完整性校验 + GitHub Pages 自动构建发布工作流**
- `README.md`：**顶刊级双语仓库主页（含 10 枚 Shields.io 实时徽章、定量规模总表、Python/R API 调用示例与 BibTeX 引用）**
- `CITATION.cff`：**GitHub 官方 `Cite this repository` 学术引用卡片配置文件（CFF v1.2.0 标准）**
- `.zenodo.json`：**Zenodo 自动签发永久 DOI 元数据描述文件**
- `_headers` & `.nojekyll` & `CNAME.example` & `LICENSE`：Cloudflare/Netlify 跨域 API 响应头、Jekyll 豁免标记、自定义域名模板与双开源协议（MIT + CC BY 4.0）

## 二、GitHub 一键上传与自动部署步骤（约 2 分钟）
1. **新建仓库**：登录 GitHub，点击右上角 `+ -> New repository`，命名为 `EvoCardioGI-PepAtlas`，设为 `Public`（先不勾选自动生成 README，以便直接推送本压缩包完整文件）。
2. **命令行推送（完整保留 `.github/` 与 `.nojekyll` 隐藏文件）**：
   ```bash
   unzip EvoCardioGI_PepAtlas_GitHub_Release_v1.1.zip -d EvoCardioGI-PepAtlas
   cd EvoCardioGI-PepAtlas
   git init -b main
   git add -A
   git commit -m "Release EvoCardioGI-PepAtlas v1.1.0 web server and multi-omics JSON API"
   git remote add origin https://github.com/<你的GitHub用户名>/EvoCardioGI-PepAtlas.git
   git push -u origin main
   ```
3. **开启自动部署**：进入 GitHub 仓库 `Settings -> Pages`，在 `Build and deployment -> Source` 下拉框选择 **`GitHub Actions`**。此时 `Actions` 标签页会自动触发 `Deploy EvoCardioGI-PepAtlas to GitHub Pages` 工作流，约 40 秒后自动校验 JSON 与 8 张主图并上线公网网址。
4. **完善个人署名与签发 Zenodo DOI**：
   - 发布正式 DOI 前，可在 `CITATION.cff` 与 `.zenodo.json` 中将 `Yu, Z.` 补充为完整姓名拼音、ORCID 与所在高校/研究所英文全称。
   - 用 GitHub 账号登录 Zenodo -> `GitHub` 设置页开启 `EvoCardioGI-PepAtlas` 开关 -> 回到 GitHub 点击 `Releases -> Draft a new release` 创建 `v1.1.0` 标签并发布，Zenodo 将自动读取 `.zenodo.json` 签发永久可引用 DOI。
