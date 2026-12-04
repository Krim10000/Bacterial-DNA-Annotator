# 🧬 细菌 DNA 注释器

🌐 [Español](README.es.md) · [English](README.md) · **中文**

[![CI](https://github.com/Krim10000/Bacterial-DNA-Annotator/actions/workflows/ci.yml/badge.svg)](https://github.com/Krim10000/Bacterial-DNA-Annotator/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/Krim10000/Bacterial-DNA-Annotator)](https://github.com/Krim10000/Bacterial-DNA-Annotator/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24469732.svg)](https://doi.org/10.5281/zenodo.24469732)
[![Version](https://img.shields.io/badge/version-2.22.2-blue)](CHANGELOG.md)
[![模块](https://img.shields.io/badge/模块-90-blue)](docs/MODULE_REGISTRY.md)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%20|%203.11%20|%203.12-blue)](pyproject.toml)
[![Languages](https://img.shields.io/badge/languages-ES%20|%20EN%20|%20ZH-purple)](#-语言)

**从头**注释细菌基因组，发现此前无人注释过的基因，重建代谢通路，查找让生物体无法存活的缺口，并提出操纵子和启动子。全部计算都在你自己的电脑上完成，通过网页界面操作。

它还会逐步**审计**代谢通路，并检查细胞在给定培养基下能否维持自身子系统
（自创生）；所有结论都带明确证据，且不给出单一评分。

设计上，一个中学生可以放心上手，带着自己数据的研究人员也同样适用：每个结果都会说明它**来自哪里**、具有怎样的**置信度**，以及它**不能**证明什么。

> **你不需要 GPU。** 注释、A/B/C、结构域、膜、复合物、缺口、操纵子和浏览器都能在 CPU 上运行。GPU 是可选的，仅用于结构预测（ESMFold/AlphaFold-Multimer/Boltz）和共进化。它不会把假设变成已确认功能。参见 [`docs/CPU_GPU_LIMITS.md`](docs/CPU_GPU_LIMITS.md) · [`docs/WORK_PLAN.md`](docs/WORK_PLAN.md) · [`docs/UX_SPRINT.md`](docs/UX_SPRINT.md) · [`docs/RMSX.md`](docs/RMSX.md) · [`docs/TAXONOMY_AUTO.md](docs/TAXONOMY_AUTO.md) · [`docs/BENCHMARK_ENV.md](docs/BENCHMARK_ENV.md) · [`docs/BREACH_CLOSURE.md](docs/BREACH_CLOSURE.md) · [`docs/MOBILE_COVERAGE.md](docs/MOBILE_COVERAGE.md) · [`docs/ANNOTATION_PARITY.md](docs/ANNOTATION_PARITY.md) · [`docs/STRUCTURE_VIEWER.md`](docs/STRUCTURE_VIEWER.md) · [`docs/PACKAGING.md](docs/PACKAGING.md) · [`docs/REMOTE_HOMOLOGY.md](docs/REMOTE_HOMOLOGY.md) · [`docs/COMPLEX_HOLDOUT.md](docs/COMPLEX_HOLDOUT.md) · [`docs/OPERON_BENCHMARK.md](docs/OPERON_BENCHMARK.md) · [`docs/EXTERNAL_BENCHMARK.md](docs/EXTERNAL_BENCHMARK.md) · [`docs/BENCHMARK_LAYERS.md`](docs/BENCHMARK_LAYERS.md) · [`docs/MODEL_CLUSTERS_CALIBRATION.md`](docs/MODEL_CLUSTERS_CALIBRATION.md) · [`docs/REGULATION_AUTO.md`](docs/REGULATION_AUTO.md)。

## 🧭 范围一览

> **自创生：** 细菌是一个产生自身组分的反应网络；边界、信息、能量或辅因子
> 中的缺口就是闭合缺口。[`docs/AUTOPOIESIS.md`](docs/AUTOPOIESIS.md)。
>
> **原则：** DNA、RNA 和蛋白质是三种语言；**上下文为王**。序列给出词语，
> 操纵子、结构和谱系给出意义。完整说明：
> [`docs/ENFOQUE_IDIOMAS_CONTEXTO.md`](docs/ENFOQUE_IDIOMAS_CONTEXTO.md)。

目标是从 DNA 序列出发，了解物种、蛋白质、代谢通路、操纵子以及调控环路，
并且始终标注证据和局限。

| 层次 | 状态 |
|---|---|
| 物种 / 分类学 | 🟡 已在 10 个试点基因组实现 |
| 基因、蛋白质和未注释 ORF | ✅ 已实现 |
| 功能 / EC / UniProt | ✅ 自动（`protein_paths.tsv` 中 A/B/C 路径） |
| oriC（ORCA + GC skew） | ✅ 新 FASTA 自动；提供 accession 时可选 DoriC |
| 代谢通路与缺口 | ✅ 已实现 |
| 代谢完整性审计 | ✅ 已实现（K-12 / 枯草芽孢杆菌）；缺口类型 + 至少 2 条独立证据通道的候选酶 |
| 自创生审计 | ✅ 已实现（6 个子系统、4 种状态，无单一评分；需要培养基/条件） |
| 操纵子与启动子 | 🟡 400 个基因组已预计算；新 FASTA 可按规则自动（假说） |
| 膜/转运 | ✅ 安装 HMMER + Pfam 面板后，新 FASTA 自动运行 |
| 调控环路 | 🟡 部分：候选/操作子已有；方向和幅度受 GPU 与实验限制 |
| 蛋白质复合物（CPU） | 🟡 邻域 + K-12 先验 + 同源转移；不预测四级结构 |
| 未知蛋白缩减（400 个基因组） | 🟡 部分：已有廉价过滤和结构门控；结构集尚未完成 |
| DNA 语言模型 | ⛔ 实验性，未评估 |

## 🧩 蛋白质复合物与“subunit”

复合物在 CPU 上运行，**不是**四级结构预测器：

- 人工审编的邻域特征（同一 contig、同一链、≤300 bp）；
- K-12 基因组模型（`scripts/complexes/build_candidates.py`）；
- ComplexPortal K-12 目录和双向同源转移；
- 按物种的可选 ComplexPortal 目录（`fetch_complexportal.py`）。

状态明确：

```text
complex_complete / complex_inferred_complete   绿色 / 蓝色
complex_incomplete / complex_suspected          黄色
complex_candidate                               黄色
complex_ambiguous                               橙色
not_evaluated                                   灰色
```

黄色复合物**不会关闭代谢缺口**。只有当复合物的 EC/Rhea 恰好产生该代谢物时，缺口才与复合物关联。

### DIAMOND 结果中的 “subunit”

DIAMOND 不会说明蛋白质是否为亚基。`subunit_hint` 只表示 Swiss-Prot 产物名称中包含 *subunit* 或 *component*：

```text
subunit_hint = named_subunit
subunit_evidence = product_name_only
```

在 K-12 上对照 ComplexPortal 人工审编目录的测量：

| 指标 | 数值 |
|---|---:|
| 名称含 subunit/component 的蛋白质 | 513 |
| 不在人工审编目录中 | 105（20.5 %） |
| 名称相对目录的精确率 | 79.5 % |
| 名称相对目录的召回率 | 55.8 % |
| 人工审编亚基中名称不含 “subunit” | 44.2 % |

20.5 % 是**不在目录中，并非已证明为假**：其中一些是目录未覆盖的真实亚基（DNA 聚合酶 III、核糖体 L36B、ABC 转运蛋白）。真实假名率需要实验真值。详见 [`docs/SUBUNIT_NAMES.md`](docs/SUBUNIT_NAMES.md) · [`docs/COMPLEX_COVERAGE.md`](docs/COMPLEX_COVERAGE.md)。

命令：

```bash
python scripts/complexes/transfer_orthology.py
python scripts/complexes/fetch_complexportal.py --taxid <taxid>   --functional <genome>/functional.tsv --genes <genome>/genes.tsv
python tools/audit_subunit_names.py
```

转移、质量和系统发育谱：[`docs/COMPLEX_TRANSFER.md`](docs/COMPLEX_TRANSFER.md)。目录限制：[`docs/COMPLEX_CATALOGS.md`](docs/COMPLEX_CATALOGS.md) · [`docs/COMPLEX_MODEL_400.md`](docs/COMPLEX_MODEL_400.md) · [`docs/CPU_GPU_LIMITS.md`](docs/CPU_GPU_LIMITS.md) · [`docs/WORK_PLAN.md`](docs/WORK_PLAN.md) · [`docs/UX_SPRINT.md`](docs/UX_SPRINT.md) · [`docs/RMSX.md`](docs/RMSX.md) · [`docs/TAXONOMY_AUTO.md](docs/TAXONOMY_AUTO.md) · [`docs/BENCHMARK_ENV.md](docs/BENCHMARK_ENV.md) · [`docs/BREACH_CLOSURE.md](docs/BREACH_CLOSURE.md) · [`docs/MOBILE_COVERAGE.md](docs/MOBILE_COVERAGE.md) · [`docs/ANNOTATION_PARITY.md](docs/ANNOTATION_PARITY.md) · [`docs/STRUCTURE_VIEWER.md`](docs/STRUCTURE_VIEWER.md) · [`docs/PACKAGING.md](docs/PACKAGING.md) · [`docs/REMOTE_HOMOLOGY.md](docs/REMOTE_HOMOLOGY.md) · [`docs/COMPLEX_HOLDOUT.md](docs/COMPLEX_HOLDOUT.md) · [`docs/OPERON_BENCHMARK.md](docs/OPERON_BENCHMARK.md) · [`docs/EXTERNAL_BENCHMARK.md](docs/EXTERNAL_BENCHMARK.md) · [`docs/BENCHMARK_LAYERS.md`](docs/BENCHMARK_LAYERS.md) · [`docs/MODEL_CLUSTERS_CALIBRATION.md`](docs/MODEL_CLUSTERS_CALIBRATION.md) · [`docs/REGULATION_AUTO.md`](docs/REGULATION_AUTO.md)。

oriC 的实现、成功率和经验：[`docs/ORIC.md`](docs/ORIC.md)。

完整状态、GPU 限制和 Kaggle 策略：
[`docs/ROADMAP.md`](docs/ROADMAP.md)。

![注释结果](webapp/screenshot_v2_results.png)

> **v1.6.0（2026-12-01）：** 架构重构。GenomeIR 现在是节点、边和回路的唯一来源；
> 每个模块声明一个交付物，并自动生成文档和致谢；图形界面按模块*分支*运行，导航集中在
> 一个注册表中；输出统一保存为 `out/<模块>/<基因组>/`，每次运行附带
> `run_manifest.json`。**科学结果没有改变：** 见
> [`docs/REFACTOR_2026-12.md`](docs/REFACTOR_2026-12.md)。

## ⚡ 在 Ubuntu 上安装（3 步）

```bash
git clone https://github.com/Krim10000/Bacterial-DNA-Annotator.git DNA_TOKEN_BAC
cd DNA_TOKEN_BAC
bash install.sh --full
```

`install.sh --full` 会创建虚拟环境、安装 Python 与系统依赖、下载 Swiss-Prot、Rhea 和 ORCA 模型（约 220 MB）、安装仓库内置的精选面板（离线，约 6 MB），并把**«Anotador de ADN»（DNA 注释器）添加进应用程序菜单**。之后：

- 从“应用程序”中打开 **Anotador de ADN**，或者
- 运行 `./lanzar.sh`（双击同样可用）；
- 用 `bash install.sh --check` 检查安装，或在应用内 *注释* 模式中展开 **🩺 系统状态（首次运行）** 面板。

安装器选项：

| 命令 | 作用 |
|---|---|
| `bash install.sh` | 环境 + 启动器（不装工具、不下载数据） |
| `bash install.sh --full` | **推荐**：工具 + 数据（约 220 MB）+ 内置面板 + 启动器 |
| `bash install.sh --with-tools` | + tRNAscan-SE、barrnap、HMMER、DIAMOND、BLAST+（需要 sudo） |
| `bash install.sh --with-data` | + Swiss-Prot/DIAMOND 库、Rhea 和 ORCA 模型（约 220 MB） |
| `bash install.sh --with-panels` | + 仓库内置精选面板（离线，约 6 MB） |
| `bash install.sh --check` | 仅诊断：缺什么、怎么修 |
| `bash install.sh --dry-run` | 显示将要执行的操作，不改动任何东西 |
| `bash install.sh --uninstall` | 从菜单中移除启动器 |

完整指南、验证与常见问题：[`docs/INSTALL.md`](docs/INSTALL.md)。

在 GNOME 上，第一次运行 `.desktop` 文件时可能需要把它标记为可信（右键 → *允许启动*）。安装器已经把它放在 `~/.local/share/applications`。

### 手动安装

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements-annotator.txt
.venv/bin/python -m streamlit run webapp/app.py
```

打开 <http://localhost:8501>。

### 内置演示（无需下载数据）

在 **🧬 基因组浏览器** 中选择 **`demo`** 基因组，或在起始界面点击 **🧬 浏览演示基因组**。这是 150 kb 的 *Chlorobaculum tepidum* 从头注释结果：用 pyrodigal 预测基因，并按位置邻近性和链方向分组为操纵子。它的用途是让你试用浏览器以及点击后弹出的卡片；它**不是**实验证据，也不用于项目的指标计算。其他模式需要项目数据。

Windows 或 macOS？请使用 Docker：[`docs/INSTALL_DOCKER.md`](docs/INSTALL_DOCKER.md)。

更新与订阅发布说明：[`docs/UPDATES.md`](docs/UPDATES.md)。

## ⏱️ 环境要求与运行时间

| | 最低 | 推荐 |
|---|---|---|
| 系统 | Ubuntu 22.04/24.04、macOS 或 WSL | Ubuntu 24.04 |
| Python | 3.10 | 3.11 或 3.12 |
| 内存 | 8 GB | 16 GB |
| 磁盘 | 10 GB | 25 GB（含全部数据库） |
| CPU | 4 核 | 8 核 |
| GPU | **不需要** | 可选，用于 ESMFold |
| 网络 | 仅首次下载时需要 | — |

在 8 核、无 GPU 的笔记本上的大致耗时：

| 步骤 | 时间 |
|---|---|
| 注释约 5 Mb 的基因组 | 1–3 分钟 |
| 查找未注释的 ORF | 每个基因组约 5 秒 |
| 代谢网络与缺口 | 每个基因组约 2 分钟 |
| 基于规则的操纵子 | 每个基因组约 8 秒 |
| 终止发夹结构 | 每个基因组 1–10 分钟 |
| 比较两个基因组 | 1–5 分钟 |
| ESMFold（Neurosnap API） | 每个蛋白质 1–2 分钟（约 0.04 积分） |
| 训练 DNA 模型 | GPU 上数小时（注释不需要） |

应用会在 **⏱️ 我需要什么，要多久？** 页面中展示同一张表，并附一份术语表，供从未听说过 DIAMOND、HMMER 或操纵子的人参考。

## 🌐 语言

界面提供**西班牙语、英语和简体中文**。语言选择器位于侧边栏顶部，你的选择会保存在本机。也可以直接通过链接访问：

```
http://localhost:8501/?lang=en
http://localhost:8501/?lang=zh
```

**数据不会被翻译**：基因产物、通路和流程标签都按数据源生成的原始形式显示。要新增一门语言，请复制 `webapp/locales/en.json`，翻译其中的值，并在 `webapp/i18n.py` 中加入对应代码；`tests/test_i18n.py` 会检查是否有缺失的键。

## 🖥️ 界面

侧边栏按上下文分组，而不是按文件类型：

| 分组 | 用途 |
|---|---|
| 🧬 **注释** | 上传一个或多个 FASTA，并把其中一个设为活动物种 |
| 🦠 **活动物种** | 已加载基因组的浏览器、代谢通路、sigma（含 3D 与口袋）、调控、结构和组成 |
| 📚 **基因组目录** | 400 个预计算基因组；浏览不会改变活动物种 |
| 🛠️ **工具** | 90 个模块、报告和预计算假设 |
| ⚙️ **系统** | 致谢、许可证和参考基因组 |

### DNA 可点击

在浏览器中，每个基因、操纵子、启动子、发夹结构和代谢疑点都有一张卡片：点击后会显示产物、坐标、链、EC、置信度、−10/−35 框、ΔG、相邻基因以及对该线索的解读。详情并不取代表格，而是对表格的补充。

你还可以按坐标（`1000000-1050000`）、基因（`thrA`）、产物（`protease`）、EC 或反应（`RHEA:12345`）搜索，并用 `?genoma=...&contig=...&pos=...` 分享某个区域的链接。

### 面向研究的下载

每张表都有自己的 TSV/CSV 下载按钮；报告以 Markdown 下载，结构化结果以 JSON 下载。GFF3 文件可以在 Artemis、IGV 或 NCBI 中打开。在 **缺口** 下可以找到用于复核、证据和映射候选的下载项；在 **完整度** 下是必需通路报告。

文件都带有**证据、置信度和状态**列。没有 EC、上下文或实验的结果不会被标为“已确认”。

## 🔬 计算内容

```
FASTA
  ├─ CDS (pyrodigal), tRNA (tRNAscan-SE), rRNA (barrnap)
  ├─ Unannotated ORFs (ghost engine) + optional ESM-2
  ├─ Annotation deserts (≥3 kb without signals)
  ├─ Metabolic network (DIAMOND + Swiss-Prot + Rhea)
  │    └─ gaps, closure by domain/homology, transport
  ├─ 通路完整性审计：缺口类型 + 候选酶
  ├─ Operons: deterministic rules, promoters, hairpins
  ├─ oriC（ORCA）、rRNA（Infernal/Rfam）、蛋白质复合物
  ├─ 口袋、口袋金属、口袋变构
  ├─ 氨基酸成本、分层蛋白质类别、GO 与标签
  ├─ sigma 因子的 3D 结构与口袋
  ├─ 移动元件/防御、膜、分类学、链
  ├─ 自创生审计：6 个子系统、4 种状态（无单一评分）
  └─ 报告 + GFF3 + 可下载 TSV/JSON
```

每个阶段都是幂等的，可以单独运行：

```bash
bash run_pipeline.sh doctor        # check the environment
bash run_pipeline.sh components    # reference truth and components
bash run_pipeline.sh rules         # rule-based operons (8 s)
bash run_pipeline.sh hairpins      # termination hairpins
bash run_pipeline.sh closure       # gap closure
```

结构 CPU 链（无需 GPU；详见
[`docs/PIPELINE_CPU.md`](docs/PIPELINE_CPU.md)）：

```bash
bash run_pipeline.sh sigma_kaggler          # index ESMFold/Kaggler blocks
bash run_pipeline.sh sigma_p2rank           # P2Rank tier A, 4 jobs, resumable
bash run_pipeline.sh sigma_complex_scores out/afm/   # ingest ipTM/PAE
```

不带参数时它**不会**运行全部流程：你需要指定要执行的阶段。

## 🦠 活动物种与目录

GUI 始终区分两个上下文：

- **活动物种**——你正在处理的基因组：浏览器、蛋白质、调控、sigma、结构、组成和代谢通路。
- **基因组目录**——400 个预计算基因组。浏览目录不会改变活动物种；必须显式打开某个目录基因组才能使用它。

活动物种始终显示其来源（`目录`、`已上传 FASTA` 或 `演示`）。Sigma 有独立的 **3D 与口袋**视图；在浏览器中点击 sigma 基因时，会自动显示其 3D 单体和口袋。

## 🧩 模块

`modules/` 下有 **90 个自动发现的模块**，都有契约、自检和致谢。以下 **25 个读取模块**各自只回答一个问题：

- `annotation`、`rrna`、`oric`、`metabolism`、`evidence`、`protein_cost`
- `tf_candidates`、`protein_class`、`ncrna_go`、`regulation`、`labels`、`go_mf_cc`、`go_bp`
- `sigma`、`structure`、`pockets`、`pocket_metals`、`pocket_allostery`
- `complexes`、`mobile`、`ghost`、`taxonomy`、`membrane`、`targets`、`validation`
- **`metabolic_completeness_audit`**、**`autopoiesis_audit`**、**`metabolic_closure_cycle`**、**`autopoiesis_closure_workflow`**（审计、闭合与一键流程）

两项新审计（2026-12）是完整模块，不是读取器：

- **`metabolic_completeness_audit`** —— 按 KEGG 通路反应步骤审计：存在/缺失
  及缺口类型（`enzyme_present`、`missing_enzyme`、`missing_annotation`、
  `missing_transport`、`environment_supplied`、`auxotrophy_candidate`、
  `unknown`）。候选需要 **至少 2 条独立证据通道**，只是验证优先级，绝非
  “功能已证明”。K-12：**49 个 candidate / 2,951 weak**；枯草芽孢杆菌：
  **127 / 2,873**。遮蔽环境留一基准：隐藏基因在 **12/12 个 holdout 中均排第 1**。
- **`autopoiesis_audit`** —— 6 个子系统、4 种状态（`self_maintaining`、
  `partial`、`requires_environment`、`unknown`），**无单一评分**，无培养基时
  不下全局结论。K-12 20/19/3/6；枯草芽孢杆菌 19/21/0/8。致谢 Maturana 与
  Varela，见 `CREDITOS.md`。

详情：[`docs/METABOLIC_COMPLETENESS.md`](docs/METABOLIC_COMPLETENESS.md) ·
[`docs/AUTOPOIESIS_AUDIT.md`](docs/AUTOPOIESIS_AUDIT.md)。

口袋按问题拆分：**`pockets`** 检测几何，**`pocket_metals`** 分类离子证据，**`pocket_allostery`** 分类变构先验。没有“结构大模块”。

注释新的 FASTA 时，先运行核心流程，再按依赖顺序运行**派生模块链**：

```text
protein_cost → tf_candidates → ncrna_go → go_mf_cc → go_bp → labels → sigma
```

如果某个依赖失败，后续模块不会启动；跳过的步骤会说明原因。见 [`docs/FASTA_PIPELINE.md`](docs/FASTA_PIPELINE.md)。

- 模块索引：[`modules/README.md`](modules/README.md)
- 基准：[`benchmarks/registry.tsv`](benchmarks/registry.tsv)
- 来源：[`provenance/sources.tsv`](provenance/sources.tsv)
- 契约：[`docs/MODULES.en.md`](docs/MODULES.en.md)

每个模块都可以脱离 GUI 测试：

```bash
python -m modules --list
python -m modules --plan-fasta
python -m modules --selftest sigma
```

三种界面语言（西班牙语、英语、中文）共用同一目录；未翻译的字符串会回退到西班牙语，不会破坏界面。

## 📦 数据：仓库包含什么、不包含什么

本仓库**不重新分发** RegulonDB、KEGG、DoriC、STRING、DBTBS 或 BATTER：它们采用学术许可或订阅许可。这些数据会通过所示脚本下载到你的机器上，并留在 git 之外。可以再分发的数据库（Rfam、Pfam、UniProt、PDB、AlphaFold DB、Rhea、ChEBI）同样不纳入版本控制，因为它们体积太大：只需下载一次。

- 完整条款：[`DATA_NOTICE.md`](DATA_NOTICE.md)。
- 如何重新生成各个数据库：[`docs/INSTALL.en.md`](docs/INSTALL.en.md) 和
  [`docs/EXTERNAL_SOURCES.md`](docs/EXTERNAL_SOURCES.md)。
- 演示数据：`webapp/samples/demo.fna` 和 `demo1b.fna`。

即使没有项目数据，应用也能**注释 FASTA**。浏览 400 个基因组的模式需要这些数据已经生成或下载；如果缺失，应用会明确提示，并给出相应命令。

## 🖥️ GPU

| 阶段 | GPU | v1.0 中的状态 |
|---|---|---|
| 注释、缺口、操纵子、浏览器 | 否 | ✅ 已包含 |
| 结构筛选（Foldseek、P2Rank、AlphaFill） | 否 | ✅ 已包含 |
| 通过 Neurosnap 的 ESMFold | 否（远程） | ☁️ 可选，消耗积分 |
| 本地 ESMFold | ≥16 GB 显存 | ⛔ 未包含 |
| DNA 模型训练/评估 | A10G | ⚠️ 实验性，未评估 |
| MM/GBSA、ABFE、分子动力学 | GPU | ⛔ 不属于 v1.0 |

详情、证据和费用见 [`docs/GPU_STATUS.en.md`](docs/GPU_STATUS.en.md)。

## 🙏 致谢

**作者：** Camilo Rojas Bravo — 生物技术工程师，毕业于智利圣地亚哥大学（USACH）；目前无机构隶属 — Camilo.Rojas@usach.cl。

**开发协助：** DeepSeek Harness（DSH）与 DeepSeek 模型，**2026 年 11 月**，参与代码审查、界面翻译、文档编写、GUI 测试和打包。科学决策、数据和验证由作者负责。

本项目建立在第三方程序和数据库之上：pyrodigal、DIAMOND、HMMER、Infernal、tRNAscan-SE、barrnap、ViennaRNA、Streamlit、Rhea、RegulonDB、UniProt、Pfam、Rfam、Foldseek、P2Rank、AlphaFill、M-CSA、ESM-2 以及更多。每一项的作者、引用和许可证都列在**致谢**页面和 [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) 中。

## 📄 引用与许可

- 引用请使用 [`CITATION.cff`](CITATION.cff) 或
  [`AUTHORS.md`](AUTHORS.md#cómo-citar)。本版本 DOI：
  [10.5281/zenodo.24469732](https://doi.org/10.5281/zenodo.24469732)。
- 原创代码：**MIT**（[`LICENSE`](LICENSE)、[`LICENSE-SCOPE.md`](LICENSE-SCOPE.md)）。
- 依赖项：各自保留其许可证。**pyrodigal、orcapy、DIAMOND、
  tRNAscan-SE 和 barrnap 为 GPL-3.0**；任何捆绑它们的发行方式
  （Docker 镜像、`.deb`、服务）都必须遵守 GPL-3.0。
- 数据：[`DATA_NOTICE.md`](DATA_NOTICE.md)。

## 📁 目录结构

```
modules/           90 个自发现模块：契约、交付物与文档
  branches.py      声明式模块分支（图形界面的编排器）
webapp/            Streamlit 界面、导航（pages.py）、i18n、浏览器
  locales/         es.json、en.json、zh.json（+ _source.json）
  components/      可点击基因组组件（无需构建）
  samples/         两个演示 FASTA
  panels/          内置 Pfam/Rfam 精选面板（离线安装）
  doctor.py        安装诊断（python -m webapp.doctor）
  onboarding.py    首次运行状态面板与被跳过的层
tools/             开发工具、文档/致谢生成器与审计
  modules/         docgen、sync_credits、generate_registry、audit_contract
docs/              架构、契约、数据布局、i18n、GPU、决策
data/              目录与预计算表（只读；不发布）
out/               按模块/基因组的派生输出 + run_manifest.json
benchmarks/        每模块基准登记表
provenance/        来源登记表（SRC:... ID）
scripts/           按阶段划分的历史脚本（隔离；见 scripts/README.md）
tests/             契约、i18n、GenomeIR、分支与 GUI 测试
install.sh / lanzar.sh / run_pipeline.sh   安装、启动与流水线
docker/            Dockerfile 与 entrypoint（Windows/macOS 使用 Docker）
```

## ⚠️ 已知局限

- 基于序列的操纵子预测上限在 **F1 ≈ 0.78–0.81**；两种独立方法都在此收敛。
- **发夹结构是线索，不是边界**：375 个经人工审编的 K-12 终止子中有 70 个位于其操纵子内部，约 10% 依赖 Rho。
- 操纵子的 **3′** 侧覆盖较差：TTS 覆盖 16% 的边界，而 TSS 为 61%。
- 经人工审编的组件只存在于 *E. coli* K-12；其余情况均从序列预测。
- 本版本中 **DNA 模型未经过评估**（没有 GPU）。它不用于注释。
- 缺口**不能证明**某个酶缺失：它可能是一个未注释的基因、转运、替代路径或假阳性。应用会在每张卡片上说明这一点。
- **候选**只是验证优先级，不是已证明的功能；遮蔽基准是偏向可恢复基因的 in-silico 上限。
- **自创生**按子系统审计，始终依赖声明的培养基；它不是对整个生物体的全局裁决。

## 🇪🇸 西班牙语摘要

基于 Streamlit 的细菌基因组注释器（西班牙语、英语和简体中文），可点击的基因组浏览器，代谢缺口分析，以及 GFF3/TSV/JSON 下载。它在 CPU 上运行；注释不需要 GPU。它**不**重新分发 RegulonDB、KEGG、DoriC、STRING、DBTBS 或 BATTER 的数据：这些数据按其自身条款在本地下载。原创代码为 MIT；第三方工具保留各自的许可证（其中多项为 GPL-3.0）。作者：Camilo Rojas Bravo（生物技术工程师，毕业于 USACH；目前无机构隶属；Camilo.Rojas@usach.cl）。开发协助：DeepSeek Harness 与 DeepSeek，2026 年 11 月。

与 Prokka、Bakta、DRAM、CarveMe 等工具的基准比较：[`docs/BENCHMARK.md`](docs/BENCHMARK.md)。

## 🤝 支持与协作

欢迎通过**基准测试、数据、母语审校、计算资源和代码**参与。当前最需要：
Bakta/Prokka/DFAST 基准、中文术语审校、macOS/WSL2 测试、`protein_query`
以及操纵子验证。

**目前没有捐赠链接**；现阶段计算资源和审校时间比小额捐款更有价值。
详见 [`SUPPORT.md`](SUPPORT.md)。

400 个基因组与新 FASTA 的当前一致性：[`docs/PIPELINE_PARITY.md`](docs/PIPELINE_PARITY.md)。

各流程的交接索引：[`docs/TRANSITION.md`](docs/TRANSITION.md)。

## 🔭 路线图

- **蛋白质查询**：蛋白质 FASTA → 同源物、结构域和功能。
- **未知蛋白缩减**：完成 400 个基因组的无 GPU 过滤和宽泛分类。
- **GPU/Kaggle**：在 Kaggle 上做首轮 ESMFold/共折叠；可选，注释基因组从不依赖它。
- **打包**：macOS 安装器、WSL2 指南和 PyPI。

详情与诚实边界：[`docs/ROADMAP.md`](docs/ROADMAP.md)。

## ⭐ 对你有帮助吗？

如果这个项目为你节省了时间，**请在 GitHub 上给它一颗星**：
[github.com/Krim10000/Bacterial-DNA-Annotator](https://github.com/Krim10000/Bacterial-DNA-Annotator)。
这不花你任何东西，还能帮助更多人发现它。

---

在智利制作，使用真实的数据和真实的生物学问题。如果发现错误，请提交一个 *issue*，附上基因组、阶段和确切的命令。

---

_Última modificación: 2026-12-04._
