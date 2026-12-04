# 🧬 Bacterial DNA annotator

🌐 [Español](README.es.md) · **English** · [中文](README.zh.md)

[![CI](https://github.com/Krim10000/Bacterial-DNA-Annotator/actions/workflows/ci.yml/badge.svg)](https://github.com/Krim10000/Bacterial-DNA-Annotator/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/Krim10000/Bacterial-DNA-Annotator)](https://github.com/Krim10000/Bacterial-DNA-Annotator/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24469732.svg)](https://doi.org/10.5281/zenodo.24469732)
[![Version](https://img.shields.io/badge/version-2.22.0-blue)](CHANGELOG.md)
[![Modules](https://img.shields.io/badge/modules-90-blue)](docs/MODULE_REGISTRY.md)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%20|%203.11%20|%203.12-blue)](pyproject.toml)
[![Languages](https://img.shields.io/badge/languages-ES%20|%20EN%20|%20ZH-purple)](#-languages)

Annotates bacterial genomes **from scratch**, finds genes nobody had annotated
before, rebuilds metabolic pathways, looks for the gaps that keep an organism
from living, and proposes operons and promoters. Everything runs on your own
computer and is driven from a web interface.

It also **audits** metabolic pathways step by step and checks whether a cell
maintains its own subsystems under a declared medium (autopoiesis), with
explicit evidence and no global score.

Built so a high-school student can use it without fear and a researcher with
their own data can use it too: every result states **where it comes from**, with
what **confidence**, and what it does **not** prove.

> **You do not need a GPU.** Annotation, A/B/C, domains, membrane, complexes,
> gaps, operons and the browser run on CPU. The optional GPU is only for
> structure prediction (ESMFold/AlphaFold-Multimer/Boltz) and coevolution.
> It does not turn a hypothesis into a confirmed function.
> See [`docs/CPU_GPU_LIMITS.md`](docs/CPU_GPU_LIMITS.md) · [`docs/WORK_PLAN.md`](docs/WORK_PLAN.md) · [`docs/UX_SPRINT.md`](docs/UX_SPRINT.md) · [`docs/RMSX.md`](docs/RMSX.md) · [`docs/TAXONOMY_AUTO.md](docs/TAXONOMY_AUTO.md) · [`docs/BENCHMARK_ENV.md](docs/BENCHMARK_ENV.md) · [`docs/BREACH_CLOSURE.md](docs/BREACH_CLOSURE.md) · [`docs/MOBILE_COVERAGE.md](docs/MOBILE_COVERAGE.md) · [`docs/ANNOTATION_PARITY.md](docs/ANNOTATION_PARITY.md) · [`docs/STRUCTURE_VIEWER.md`](docs/STRUCTURE_VIEWER.md) · [`docs/PACKAGING.md](docs/PACKAGING.md) · [`docs/REMOTE_HOMOLOGY.md](docs/REMOTE_HOMOLOGY.md) · [`docs/COMPLEX_HOLDOUT.md](docs/COMPLEX_HOLDOUT.md) · [`docs/OPERON_BENCHMARK.md](docs/OPERON_BENCHMARK.md) · [`docs/EXTERNAL_BENCHMARK.md](docs/EXTERNAL_BENCHMARK.md) · [`docs/BENCHMARK_LAYERS.md`](docs/BENCHMARK_LAYERS.md) · [`docs/MODEL_CLUSTERS_CALIBRATION.md`](docs/MODEL_CLUSTERS_CALIBRATION.md) · [`docs/REGULATION_AUTO.md`](docs/REGULATION_AUTO.md).

## 🧭 Scope at a glance

> **Principio:** DNA, RNA and proteins are three languages; **context is king**.
> The sequence gives the words; the operon, structure and lineage give the
> meaning. Full note: [`docs/ENFOQUE_IDIOMAS_CONTEXTO.md`](docs/ENFOQUE_IDIOMAS_CONTEXTO.md).
>
> **Autopoiesis:** a bacterium is a reaction network that produces its own
> components; a gap in the boundary, information, energy or a cofactor is a
> closure gap. Full note: [`docs/AUTOPOIESIS.md`](docs/AUTOPOIESIS.md).

The goal is to go from a DNA sequence to a species, its proteins, metabolic
routes, operons and regulatory loops — always with evidence and limits.

| layer | status |
|---|---|
| Species / taxonomy | 🟡 implemented for 10 pilot genomes |
| Genes, proteins, unannotated ORFs | ✅ implemented |
| Functions / EC / UniProt | ✅ automatic (A/B/C paths in `protein_paths.tsv`) |
| oriC (ORCA + GC skew) | ✅ automatic for new FASTA; DoriC optional with accession |
| Metabolic routes and gaps | ✅ implemented |
| Metabolic completeness audit | ✅ implemented (K-12 / B. subtilis); gap type + candidate enzymes with ≥2 independent channels |
| Autopoiesis audit | ✅ implemented (6 subsystems, 4 states, no global score; requires medium/condition) |
| Operons and promoters | 🟡 precomputed for the 400; rule-based automatic for new FASTA (hypothesis) |
| Membrane/transport | ✅ automatic for new FASTA when HMMER + Pfam panel are installed |
| Regulatory loops | 🟡 partial: candidates/operators; direction/magnitude blocked by GPU and experiments |
| Protein complexes (CPU) | 🟡 neighborhood + K-12 prior + orthology transfer; no quaternary prediction |
| Unknown-protein reduction (400 genomes) | 🟡 partial: cheap filters and structural gating; full structure set pending |
| DNA language model | ⛔ experimental, not evaluated |

## 🧩 Protein complexes and the word “subunit”

Complexes run on CPU and are **not** a quaternary-structure predictor:

- curated neighborhood signatures (same contig, same strand, ≤300 bp);
- K-12 genomic model (`scripts/complexes/build_candidates.py`);
- ComplexPortal K-12 catalog and reciprocal-orthology transfer;
- optional per-species ComplexPortal catalog (`fetch_complexportal.py`).

Statuses are explicit:

```text
complex_complete / complex_inferred_complete   green / blue
complex_incomplete / complex_suspected          yellow
complex_candidate                               yellow
complex_ambiguous                               orange
not_evaluated                                   grey
```

A yellow complex **does not close a metabolic gap**. A gap is associated only
when an EC/Rhea of the complex produces that exact metabolite.

### “subunit” in the DIAMOND hit

DIAMOND does not tell whether a protein is a subunit. `subunit_hint` only means
the Swiss-Prot product name contains *subunit* or *component*:

```text
subunit_hint = named_subunit
subunit_evidence = product_name_only
```

Measured on K-12 against the curated ComplexPortal catalog:

| metric | value |
|---|---:|
| proteins named subunit/component | 513 |
| outside the curated catalog | 105 (20.5 %) |
| name precision vs catalog | 79.5 % |
| name recall vs catalog | 55.8 % |
| curated subunits not named “subunit” | 44.2 % |

The 20.5 % are **outside the catalog, not proven false**: several are real
subunits of complexes the catalog does not cover (DNA polymerase III, ribosomal
L36B, ABC transporters). The exact false-name rate needs experimental truth.
Details: [`docs/SUBUNIT_NAMES.md`](docs/SUBUNIT_NAMES.md) · [`docs/COMPLEX_COVERAGE.md`](docs/COMPLEX_COVERAGE.md).

Commands:

```bash
python scripts/complexes/transfer_orthology.py
python scripts/complexes/fetch_complexportal.py --taxid <taxid>   --functional <genome>/functional.tsv --genes <genome>/genes.tsv
python tools/audit_subunit_names.py
```

Transfer, mass and phylogenetic profile:
[`docs/COMPLEX_TRANSFER.md`](docs/COMPLEX_TRANSFER.md). Catalog limits:
[`docs/COMPLEX_CATALOGS.md`](docs/COMPLEX_CATALOGS.md) · [`docs/COMPLEX_MODEL_400.md`](docs/COMPLEX_MODEL_400.md) · [`docs/CPU_GPU_LIMITS.md`](docs/CPU_GPU_LIMITS.md) · [`docs/WORK_PLAN.md`](docs/WORK_PLAN.md) · [`docs/UX_SPRINT.md`](docs/UX_SPRINT.md) · [`docs/RMSX.md`](docs/RMSX.md) · [`docs/TAXONOMY_AUTO.md](docs/TAXONOMY_AUTO.md) · [`docs/BENCHMARK_ENV.md](docs/BENCHMARK_ENV.md) · [`docs/BREACH_CLOSURE.md](docs/BREACH_CLOSURE.md) · [`docs/MOBILE_COVERAGE.md](docs/MOBILE_COVERAGE.md) · [`docs/ANNOTATION_PARITY.md](docs/ANNOTATION_PARITY.md) · [`docs/STRUCTURE_VIEWER.md`](docs/STRUCTURE_VIEWER.md) · [`docs/PACKAGING.md](docs/PACKAGING.md) · [`docs/REMOTE_HOMOLOGY.md](docs/REMOTE_HOMOLOGY.md) · [`docs/COMPLEX_HOLDOUT.md](docs/COMPLEX_HOLDOUT.md) · [`docs/OPERON_BENCHMARK.md](docs/OPERON_BENCHMARK.md) · [`docs/EXTERNAL_BENCHMARK.md](docs/EXTERNAL_BENCHMARK.md) · [`docs/BENCHMARK_LAYERS.md`](docs/BENCHMARK_LAYERS.md) · [`docs/MODEL_CLUSTERS_CALIBRATION.md`](docs/MODEL_CLUSTERS_CALIBRATION.md) · [`docs/REGULATION_AUTO.md`](docs/REGULATION_AUTO.md).

oriC implementation, success rates and lessons: [`docs/ORIC.md`](docs/ORIC.md).

Full status, GPU limits and Kaggle policy:
[`docs/ROADMAP.en.md`](docs/ROADMAP.en.md).

![Annotation results](webapp/screenshot_v2_results.png)

> **v2.8.0 (2026-12-13):** per-database **terms dialog**: summary, official
> terms, accept checkbox and automatic download of licensed sources
> (RegulonDB, KEGG, BSGatlas, STRING, PRODORIC, DBTBS, BATTER).

> **v2.7.0 (2026-12-12):** one-button **NCBI 400-genome catalogue** build
> (Linux), reproducible `--locked` install, full-capacity requirements doc
> and a local usability session form.

> **v2.6.0 (2026-12-11):** Status page buttons for **every external
> resource** (Pfam, GO, taxonomy/regulation/PWMs/AFDB scripts, data),
> plus links to licensed databases. No more copy-paste commands.

> **v2.5.0 (2026-12-10):** one-click **LMetalSite bootstrap** from
> System → Status: clones the repo, creates the Python 3.8 env and downloads
> the ProtT5-XL weights (~11.3 GB) in a terminal.

> **v2.4.0 (2026-12-09):** KEGG catalogue download is now a **button** in
> System → Status (and a health check); `ipython-genutils` is pinned so the
> 3D viewer no longer fails.

> **v2.3.0 (2026-12-08):** repair buttons that need sudo now **open a
> terminal** so you type your password there; the app never asks for it.
> `fastANI` installs via apt.

> **v2.2.0 (2026-12-07):** LMetalSite's ProtT5-XL model (~11.3 GB) now has
> visible download links in Credits/Status and a `--download-model` flag;
> the model is not redistributed (CC BY-NC-ND 4.0).

> **v2.1.0 (2026-12-06):** one-click **repair** from *Sistema → Estado*
> (`webapp/repair.py`): installs missing Python packages and panels, with
> an optional `sudo -n` attempt for system tools.

> **v2.0.0 (2026-12-06):** Phase 4 completes the GUI redesign — **browser
> 8× faster** (TSV cache + vectorised loaders), an accessibility audit with
> 0 violations, and a usability protocol. **No scientific change.**

> **v1.9.0 (2026-12-05):** Phase 3 — **catalogue with "open as my genome"**,
> compare 2–8 genomes, unified downloads and an **expert mode** with
> benchmarks and API/CLI. **No scientific change.**

> **v1.8.0 (2026-12-04):** Phase 2 of the GUI redesign — **one page per
> question**: Regulation (sigma, labels, regulon, circuits) and Structure
> (pockets, metals, mechanics, 3D) grouped into subviews, with historical
> `?modo=` links redirected. **No scientific change.**

> **v1.7.0 (2026-12-03):** the GUI now has a **Student / Research** profile,
> a single visible context (My genome / Catalogue), navigation by 7 task
> sections, a 3-step annotation wizard, *My analyses* and a three-level result
> template. **No scientific change:** see [`docs/GUI_REDESIGN_2026-12.md`](docs/GUI_REDESIGN_2026-12.md).

> **v1.6.0 (2026-12-01):** architecture refactor. GenomeIR is now the single
> source for nodes, edges and circuits; every module declares one deliverable
> with generated docs and per-module credits; the GUI runs module *branches*
> and navigation lives in one registry; outputs are stored as
> `out/<module>/<genome>/` with a `run_manifest.json` per run. **No scientific
> result changed:** see [`docs/REFACTOR_2026-12.md`](docs/REFACTOR_2026-12.md).

## ⚡ Installing on Ubuntu (3 steps)

```bash
git clone https://github.com/Krim10000/Bacterial-DNA-Annotator.git DNA_TOKEN_BAC
cd DNA_TOKEN_BAC
bash install.sh --full
```

`install.sh --full` creates a virtual environment, installs the Python and
system dependencies, downloads Swiss-Prot, Rhea and the ORCA model (~220 MB),
installs the bundled curated panels (offline, ~6 MB) and adds **«Anotador de
ADN» to the applications menu**. After that:

- open **Anotador de ADN** from Applications, or
- run `./lanzar.sh` (double-clicking works too);
- check everything with `bash install.sh --check` or, inside the app, the
  collapsed **🩺 System status (first run)** panel in the *Annotate* mode.

Installer options:

| command | what it does |
|---|---|
| `bash install.sh` | environment + launcher (no tools or data) |
| `bash install.sh --full` | **recommended**: tools + data (~220 MB) + bundled panels + launcher |
| `bash install.sh --with-tools` | + tRNAscan-SE, barrnap, HMMER, DIAMOND, BLAST+ (asks for sudo) |
| `bash install.sh --with-data` | + Swiss-Prot/DIAMOND DB, Rhea and ORCA model (~220 MB) |
| `bash install.sh --with-panels` | + curated panels bundled in the repo (offline, ~6 MB) |
| `bash install.sh --check` | diagnosis only: what is missing and how to fix it |
| `bash install.sh --dry-run` | shows what it would do, without touching anything |
| `bash install.sh --uninstall` | removes the launcher from the menu |

Full guide, verification and troubleshooting: [`docs/INSTALL.md`](docs/INSTALL.md).

Windows or macOS? Use Docker: [`docs/INSTALL_DOCKER.md`](docs/INSTALL_DOCKER.md).

Updates and how to subscribe to releases: [`docs/UPDATES.md`](docs/UPDATES.md).

On GNOME, the first time you run a `.desktop` file you may have to mark it as
trusted (right-click → *Allow Launching*). The installer already leaves it in
`~/.local/share/applications`.

### Manual alternative

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements-annotator.txt
.venv/bin/python -m streamlit run webapp/app.py
```

Open <http://localhost:8501>.

### Included demo (without downloading data)

In **🧬 Genome browser** choose the **`demo`** genome, or press
**🧬 Explore the browser demo** on the start screen. It is 150 kb of
*Chlorobaculum tepidum* annotated from scratch: genes predicted with pyrodigal
and operons grouped by proximity and strand. It is there to try out the browser
and the cards you get when you click; it is **not** experimental evidence and is
not used in the project metrics. The other modes need the project data.

## ⏱️ Requirements and runtimes

| | minimum | recommended |
|---|---|---|
| System | Ubuntu 22.04/24.04, macOS or WSL | Ubuntu 24.04 |
| Python | 3.10 | 3.11 or 3.12 |
| RAM | 8 GB | 16 GB |
| Disk | 10 GB | 25 GB with all databases |
| CPU | 4 cores | 8 cores |
| GPU | **not needed** | optional, for ESMFold |
| Network | only for the first download | — |

Approximate times on an 8-core laptop without a GPU:

| step | time |
|---|---|
| Annotating a ~5 Mb genome | 1–3 min |
| Searching for unannotated ORFs | ~5 s per genome |
| Metabolic network and gaps | ~2 min per genome |
| Rule-based operons | ~8 s per genome |
| Termination hairpins | 1–10 min per genome |
| Comparing two genomes | 1–5 min |
| ESMFold (Neurosnap API) | 1–2 min per protein (~0.04 credits) |
| Training the DNA model | hours on GPU (not needed for annotation) |

The app shows this same table under **⏱️ What do I need and how long does it
take?**, along with a glossary for anyone who has never heard of DIAMOND, HMMER
or an operon.

## 🌐 Languages

The interface is available in **Spanish, English and Simplified Chinese**. The
selector sits at the top of the sidebar and your choice is remembered on the
machine. You can also link directly:

```
http://localhost:8501/?lang=en
http://localhost:8501/?lang=zh
```

**Data is not translated**: gene products, pathways and pipeline labels are
shown exactly as the source produces them. To add a language, copy
`webapp/locales/en.json`, translate the values and add the code in
`webapp/i18n.py`; `tests/test_i18n.py` checks that no key is missing.

## 🖥️ The interface

The sidebar is grouped by context, not by file type:

| group | what it is for |
|---|---|
| 🧬 **Annotate** | upload one or more FASTA files and turn one into the active species |
| 🦠 **Active species** | browser, metabolic pathways, sigma (with 3D/pockets), regulation, structure and composition of the loaded genome |
| 📚 **Genome catalogue** | the 400 precomputed genomes; browsing does not change the active species |
| 🛠️ **Tools** | 88 modules, reports and precomputed hypotheses |
| ⚙️ **System** | credits, licences and reference genomes |

### DNA is clickable

In the browser, every gene, operon, promoter, hairpin and metabolic suspicion has
a card: clicking it shows the product, coordinates, strand, EC, confidence,
−10/−35 boxes, ΔG, neighbouring genes and the interpretation of that clue. The
detail does not replace the table: it complements it.

You can also search by coordinate (`1000000-1050000`), gene (`thrA`), product
(`protease`), EC or reaction (`RHEA:12345`), and share a link to a region with
`?genoma=...&contig=...&pos=...`.

### Downloads for research

Every table has its TSV/CSV download button; reports download as Markdown and
structured results as JSON. The GFF3 files can be opened in Artemis, IGV or NCBI.
Under **Gaps** you will find the downloads for review, evidence and mapping
candidates; under **Completeness**, the essential-pathway report.

Files carry **evidence, confidence and status** columns. There are no
"confirmed" results without an EC, context or experiment.

## 🔬 What it computes

```
FASTA
  ├─ CDS (pyrodigal), tRNA (tRNAscan-SE), rRNA (barrnap)
  ├─ Unannotated ORFs (ghost engine) + optional ESM-2
  ├─ Annotation deserts (≥3 kb without signals)
  ├─ Metabolic network (DIAMOND + Swiss-Prot + Rhea)
  │    └─ gaps, closure by domain/homology, transport
  ├─ Pathway completeness audit: gap type + candidate enzymes
  ├─ Operons: deterministic rules, promoters, hairpins
  ├─ oriC (ORCA), rRNA (Infernal/Rfam), protein complexes
  ├─ Pockets, pocket metals, pocket allostery
  ├─ Protein cost, layered protein classes, GO and labels
  ├─ Sigma factors with 3D structure and pockets
  ├─ Mobile/defence, membrane, taxonomy, chains
  ├─ Autopoiesis audit: 6 subsystems, 4 states (no global score)
  └─ Report + GFF3 + downloadable TSV/JSON
```

Every stage is idempotent and can be run on its own:

```bash
bash run_pipeline.sh doctor        # check the environment
bash run_pipeline.sh components    # reference truth and components
bash run_pipeline.sh rules         # rule-based operons (8 s)
bash run_pipeline.sh hairpins      # termination hairpins
bash run_pipeline.sh closure       # gap closure
```

Structural CPU chain (no GPU; details in
[`docs/PIPELINE_CPU.md`](docs/PIPELINE_CPU.md)):

```bash
bash run_pipeline.sh sigma_kaggler          # index ESMFold/Kaggler blocks
bash run_pipeline.sh sigma_p2rank           # P2Rank tier A, 4 jobs, resumable
bash run_pipeline.sh sigma_complex_scores out/afm/   # ingest ipTM/PAE
```

With no arguments it does **not** run everything: you have to ask for a stage.

## 🦠 Active species vs catalogue

The GUI keeps two separate contexts:

- **Active species** — the genome you are working on: browser, proteins,
  regulation, sigma, structure, composition and metabolic pathways.
- **Genome catalogue** — the 400 precomputed genomes. Browsing it never changes
  the active species; you must explicitly open a catalogue genome to work with it.

The active species is always visible with its origin (`Catalogue`, `Uploaded
FASTA` or `Demo`). Sigma has its own **3D and pockets** view, and clicking a
sigma gene in the browser shows its 3D monomer and pockets automatically.

## 🧩 Modules

There are **90 auto-discovered modules** under `modules/`, all with contract,
self-test and credits. The **25 reader modules** below answer one question each:

- `annotation`, `rrna`, `oric`, `metabolism`, `evidence`, `protein_cost`
- `tf_candidates`, `protein_class`, `ncrna_go`, `regulation`, `labels`, `go_mf_cc`, `go_bp`
- `sigma`, `structure`, `pockets`, `pocket_metals`, `pocket_allostery`
- `complexes`, `mobile`, `ghost`, `taxonomy`, `membrane`, `targets`, `validation`
- **`metabolic_completeness_audit`**, **`autopoiesis_audit`**, **`metabolic_closure_cycle`**, **`autopoiesis_closure_workflow`** (audits, closure and one-click flow)

The two new audits (2026-12) are full modules, not readers:

- **`metabolic_completeness_audit`** — per reaction step of KEGG pathways:
  present/missing and gap type (`enzyme_present`, `missing_enzyme`,
  `missing_annotation`, `missing_transport`, `environment_supplied`,
  `auxotrophy_candidate`, `unknown`). Candidates need **≥2 independent evidence
  channels**; they are validation priorities, never "function demonstrated".
  K-12: **49 `candidate` / 2,951 weak**; B. subtilis: **127 / 2,873**. Masked
  leave-one-out benchmark: hidden gene at **rank 1 in 12/12 holdouts**.
- **`autopoiesis_audit`** — 6 subsystems with 4 states (`self_maintaining`,
  `partial`, `requires_environment`, `unknown`), **no single score** and no
  global verdict without a medium. K-12 20/19/3/6; B. subtilis 19/21/0/8.
  Credits and acknowledgement to Maturana & Varela in `CREDITOS.md`.

Details: [`docs/METABOLIC_COMPLETENESS.md`](docs/METABOLIC_COMPLETENESS.md) ·
[`docs/AUTOPOIESIS_AUDIT.md`](docs/AUTOPOIESIS_AUDIT.md).

Pockets are split by question: **`pockets`** detects geometry, **`pocket_metals`**
classifies ion evidence and **`pocket_allostery`** classifies allosteric prior.
There is no mega-module for structure.

When a new FASTA is annotated, the core pipeline runs first and then the
**derived module chain** runs in dependency order:

```text
protein_cost → tf_candidates → ncrna_go → go_mf_cc → go_bp → labels → sigma
```

A module does not start if its dependency failed; skipped steps declare the
reason. See [`docs/FASTA_PIPELINE.md`](docs/FASTA_PIPELINE.md).

- Module index: [`modules/README.md`](modules/README.md)
- Benchmarks: [`benchmarks/registry.tsv`](benchmarks/registry.tsv)
- Provenance: [`provenance/sources.tsv`](provenance/sources.tsv)
- Contract: [`docs/MODULES.en.md`](docs/MODULES.en.md)

Every module can be tested without the GUI:

```bash
python -m modules --list
python -m modules --plan-fasta
python -m modules --selftest sigma
```

The three interface languages (Spanish, English, Chinese) share the same
catalogue; untranslated strings fall back to Spanish instead of breaking the
interface.

## 📦 Data: what the repository includes and what it does not

This repository **does not redistribute** RegulonDB, KEGG, DoriC, STRING, DBTBS
or BATTER: they have academic or subscription licenses. They are downloaded on
your machine with the scripts shown and stay out of git. The databases that can
be redistributed (Rfam, Pfam, UniProt, PDB, AlphaFold DB, Rhea, ChEBI) are not
versioned either, because of their size: they are downloaded once.

- Full terms: [`DATA_NOTICE.md`](DATA_NOTICE.md).
- How to regenerate each database: [`docs/INSTALL.en.md`](docs/INSTALL.en.md) and
  [`docs/EXTERNAL_SOURCES.md`](docs/EXTERNAL_SOURCES.md).
- Demo data: `webapp/samples/demo.fna` and `demo1b.fna`.

The app works without project data **to annotate a FASTA**. The modes that
explore the 400 genomes need that data to be generated or downloaded; if it is
missing, the app says so and shows you the command.

## 🖥️ GPU

| stage | GPU | status in v1.0 |
|---|---|---|
| Annotation, gaps, operons, browser | no | ✅ included |
| Structural filters (Foldseek, P2Rank, AlphaFill) | no | ✅ included |
| ESMFold through Neurosnap | no (remote) | ☁️ optional, consumes credit |
| Local ESMFold | ≥16 GB VRAM | ⛔ not included |
| DNA model training/evaluation | A10G | ⚠️ experimental, not evaluated |
| MM/GBSA, ABFE, molecular dynamics | GPU | ⛔ outside v1.0 |

Details, evidence and costs in [`docs/GPU_STATUS.en.md`](docs/GPU_STATUS.en.md).

## 🙏 Credits

**Author:** Camilo Rojas Bravo — Biotechnology Engineer, graduated from the University of Santiago, Chile (USACH); currently without an institutional affiliation — Camilo.Rojas@usach.cl.

**Development assistance:** DeepSeek Harness (DSH) with the DeepSeek model,
**November 2026**, on code review, interface translation, documentation, GUI
testing and packaging. Scientific decisions, data and validation are the
author's responsibility.

This project builds on third-party programs and databases: pyrodigal, DIAMOND,
HMMER, Infernal, tRNAscan-SE, barrnap, ViennaRNA, Streamlit, Rhea, RegulonDB,
UniProt, Pfam, Rfam, Foldseek, P2Rank, AlphaFill, M-CSA, LMetalSite, MIB2, ESM-2 and many more.
Each one has its authorship, its citation and its license on the **Credits**
page, in the central registry [`CREDITOS.md`](CREDITOS.md) and in
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

## 📄 Citation and license

- Cite with [`CITATION.cff`](CITATION.cff) or with
  [`AUTHORS.md`](AUTHORS.md#cómo-citar). DOI for this version:
  [10.5281/zenodo.24469732](https://doi.org/10.5281/zenodo.24469732).
- Original code: **MIT** ([`LICENSE`](LICENSE) and [`LICENSE-SCOPE.md`](LICENSE-SCOPE.md)).
- Dependencies: they keep their own license. **pyrodigal, orcapy, DIAMOND,
  tRNAscan-SE and barrnap are GPL-3.0**; any distribution that bundles them
  (Docker image, `.deb`, service) must comply with the GPL-3.0.
- Data: [`DATA_NOTICE.md`](DATA_NOTICE.md).

## 📁 Structure

```
modules/           90 self-discovered modules: contract, deliverable and docs
  branches.py      declarative module branches (the GUI orchestrator)
webapp/            Streamlit interface, navigation (pages.py), i18n, browser
  locales/         es.json, en.json, zh.json (+ _source.json)
  components/      clickable genome component (no build)
  samples/         two demo FASTA files
  panels/          curated Pfam/Rfam panels included (offline install)
  doctor.py        installation diagnosis (python -m webapp.doctor)
  onboarding.py    first-run status panel and skipped-layer table
tools/             development utilities, doc/credits generators and audits
  modules/         docgen, sync_credits, generate_registry, audit_contract
docs/              architecture, contract, data layout, i18n, GPU, decisions
data/              catalogue and precomputed tables (read-only; not published)
out/               derived outputs per module/genome + run_manifest.json
benchmarks/        per-module benchmark registry
provenance/        source registry with SRC:... identifiers
scripts/           historical scripts by stage (quarantine; see scripts/README.md)
tests/             contract, i18n, GenomeIR, branches and GUI tests
install.sh / lanzar.sh / run_pipeline.sh   installer, launcher and pipeline
docker/            Dockerfile and entrypoint (Windows/macOS via Docker)
```

## ⚠️ Known limits

- Operon prediction from sequence tops out at **F1 ≈ 0.78–0.81**; two independent
  methods converge there.
- **Hairpins are a clue, not a border**: 70 of the 375 curated K-12 terminators
  lie inside their operon and ~10 % are Rho-dependent.
- The **3′** side of operons is poorly covered: TTS cover 16 % of the boundaries
  compared with 61 % for TSS.
- Curated components exist only for *E. coli* K-12; for everything else they are
  predicted from the sequence.
- The **DNA model is not evaluated** in this version (no GPU). It is not used for
  annotation.
- A gap **does not prove** that an enzyme is missing: it may be an unannotated
  gene, transport, an alternative route or a false positive. The app says so on
  every card.
- A **candidate** is a validation priority, not demonstrated function. The
  masked benchmark is an in-silico upper bound biased to recoverable genes.
- **Autopoiesis** is audited per subsystem and always depends on the declared
  medium; it is not a global verdict about the organism.

## 🇪🇸 Resumen en español

Anotador de genomas bacterianos con GUI en Streamlit (español, inglés y chino
simplificado), navegador de genoma clicable, análisis de brechas metabólicas y
descargas en GFF3/TSV/JSON. Funciona en CPU; la GPU no es necesaria para anotar.
No redistribuye datos de RegulonDB, KEGG, DoriC, STRING, DBTBS ni BATTER: se
descargan localmente bajo sus condiciones. El código original es MIT; las
herramientas de terceros conservan su licencia (varias son GPL-3.0). Autor:
Camilo Rojas Bravo (Ingeniero en Biotecnología, titulado de la USACH;
sin afiliación institucional actual; Camilo.Rojas@usach.cl).
Asistencia de desarrollo:
DeepSeek Harness con DeepSeek, noviembre de 2026.

Benchmark against Prokka, Bakta, DRAM, CarveMe and other tools: [`docs/BENCHMARK.md`](docs/BENCHMARK.md).

## 🤝 Support and collaboration

Help is welcome in the form of **benchmarks, data, native-language review,
compute credits and code**. The most useful contributions right now are:
Bakta/Prokka/DFAST benchmarks, Chinese terminology review, macOS/WSL2 testing,
`protein_query`, and operon validation.

There is **no donation link yet**; compute credits and review time are more
valuable at this stage. See [`SUPPORT.md`](SUPPORT.md).

Current parity between the 400 genomes and a new FASTA: [`docs/PIPELINE_PARITY.md`](docs/PIPELINE_PARITY.md).

Handoff index for every process: [`docs/TRANSITION.md`](docs/TRANSITION.md).

## 🔭 Roadmap

- **Protein query**: protein FASTA → homologs, domains and function.
- **Unknown-protein reduction**: finish the GPU-free filters and broad
  categories for the 400 genomes.
- **GPU/Kaggle**: first-pass ESMFold/co-folding on Kaggle; optional, never
  required to annotate a genome.
- **Packaging**: macOS installer, WSL2 guide and PyPI.

Details and honest limits: [`docs/ROADMAP.en.md`](docs/ROADMAP.en.md).

## ⭐ Did it help?

If this project saved you time, **give it a star on GitHub**:
[github.com/Krim10000/Bacterial-DNA-Annotator](https://github.com/Krim10000/Bacterial-DNA-Annotator).
It costs nothing and helps other people find it.

---

Made in Chile, with real data and real biology questions. If you find a bug, open
an *issue* with the genome, the stage and the exact command.

---

_Última modificación: 2026-12-04._
