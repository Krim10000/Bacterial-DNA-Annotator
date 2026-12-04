"""Candidatos a factor de transcripción desde un proteoma, sin exigir anotación.

Capa de detección, no de asignación:

  * HMM de dominio DBD (panel TF) → potencial de unión a ADN;
  * arquitectura de dominios móviles → descarta HTH de transposasa/integrasa;
  * DIAMOND contra Swiss-Prot TF → homología;
  * contexto genómico (operón, sigma, vecinos) → prior, no filtro;
  * componentes no-TF (ribosoma, flagelo, chaperona, enzima, móvil…) → salida
    clasificada, no descartada.

Un candidato no es un TF confirmado ni dice qué regula. La asignación de diana
sigue en `sigma`/`control_graph`.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
from pathlib import Path
from collections import Counter
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

TF_HMM = Path("allostery/work/tf_domains.hmm")
SPROT_DB = Path("allostery/work/sprot_tf.dmnd")
ARCH_HMM = Path("mobile_typing/_work/pfam_panel/panel.hmm")
SPROT_FULL = Path("db/swissprot.dmnd")
CALIBRATION = Path("benchmark/tf_detection/family_calibration.json")
EXTERNAL_DIR = Path("tf_external")
#: Solo estas fuentes pueden rescatar un candidato; las demás son contexto.
TRUSTED_EXTERNAL = {"DeepTFactor"}

SIGMA_RE = re.compile(r"(RNA polymerase sigma|sigma[- ]?[A-Z0-9]* factor|"
                      r"sigma factor)", re.I)
REG_SIGMA_RE = re.compile(
    r"(regulator of sigma|anti-?sigma|sigma regulator|"
    r"sigma factor (?:negative )?regulator|"
    r"sigma factor .*regulatory protein|negative regulatory protein)", re.I)
SENSOR_RE = re.compile(r"(sensor histidine kinase|histidine kinase|"
                       r"sensor kinase|two-component sensor)", re.I)
RR_RE = re.compile(r"(response regulator|two-component)", re.I)
TA_RE = re.compile(r"antitoxin", re.I)
ARCH_RE = re.compile(r"(H-NS|histone-like|Fis\b|IHF|HU\b|StpA)", re.I)
NEG_RE = re.compile(r"(ribosomal|flagellin|flagellar|sporulation|chaperone|"
                    r"septation|transmembrane|transporter|permease|kinase|"
                    r"synthase|dehydrogenase|reductase|hydrolase|protease|"
                    r"(?<!anti)toxin|nuclease|phosphatase|isomerase|ligase|"
                    r"lyase|oxidoreductase)", re.I)
TF_RE = re.compile(r"(transcription|DNA-binding|sigma|response regulator|"
                   r"regulator|repressor|activator|HTH|helix-turn-helix)", re.I)

DBD_OK = ("HTH", "LacI", "TetR_N", "MerR", "DtxR", "Fur", "PadR", "Rrf2",
          "NrdR", "MetJ", "HxlR", "NikR", "CopY", "CsoR", "MarR", "AsnC",
          "IclR", "RpiR", "SorC", "Trp_repressor", "LysR", "DeoR", "UTRA",
          "AraC", "GntR", "AbrB", "Crp", "Fnr", "OmpR", "NarL", "LuxR",
          "Xre", "Cro", "CI", "LexA")
#: HTH de movilidad: no es un TF de regulación.
ARCH_NON_TF = ("DDE_Tnp", "Phage_integrase", "Integrase", "Resolvase",
               "Recombinase", "rve")

COMPONENTS = (
    ("ribosomal", re.compile(r"(ribosomal|\bRps[0-9]+\b|\bRpl[0-9]+\b|\buS[0-9]+\b)", re.I)),
    ("flagellar", re.compile(r"(flagell|Fli[A-Z]|Flg[A-Z]|Hag\b)", re.I)),
    ("sporulation", re.compile(r"(sporulation|\bSpo[0-9A-Z])", re.I)),
    ("chaperone", re.compile(r"(chaperone|GrpE|DnaK|GroEL|Hsp|Clp)", re.I)),
    ("septation", re.compile(r"(septation|EzrA|Fts[AZ]|MinD)", re.I)),
    ("transporter", re.compile(r"(transporter|permease|channel|MFS|ABC|symporter|antiporter)", re.I)),
    ("enzyme", re.compile(r"(kinase|synthase|dehydrogenase|reductase|hydrolase|protease|phosphatase|isomerase|ligase|lyase|oxidoreductase|transferase)", re.I)),
    ("mobile", re.compile(r"(transposase|integrase|recombinase|IS[0-9]|phage)", re.I)),
    ("toxin_antitoxin", re.compile(r"(toxin|antitoxin)", re.I)),
    ("architectural", re.compile(r"(H-NS|histone-like|Fis\b|IHF|HU\b|StpA)", re.I)),
    ("sigma_regulator", re.compile(r"(regulator of sigma|anti-?sigma|sigma regulator)", re.I)),
)
NEG_COMPONENTS = {"ribosomal", "flagellar", "chaperone", "septation",
                  "transporter", "enzyme", "mobile"}

FIELDS = ["genome", "protein_id", "gene", "length", "basic_frac",
          "acidic_frac", "aromatic_frac", "hydrophobic_frac", "tf_candidate",
          "status", "confidence", "evidence", "hmm_dbd", "hmm_evalue",
          "diamond_tf", "diamond_target", "diamond_pident",
          "external_tf", "external_score", "external_source", "mobile_domains",
          "architecture", "component", "component_evidence",
          "tf_family", "family_action", "review_required",
          "complex_id", "complex_name", "complex_status", "complex_confidence",
          "context_operon", "context_sigmas", "context_score",
          "operon_products", "operon_components", "operon_dominant",
          "missing_reason"]


def _composition(seq: str) -> dict[str, float]:
    """Fracciones simples; descriptores, no una decisión de TF."""
    aa = "ACDEFGHIKLMNPQRSTVWY"
    s = "".join(c for c in seq.upper() if c in aa)
    n = max(1, len(s))
    return {
        "basic_frac": round(sum(s.count(c) for c in "KRH") / n, 4),
        "acidic_frac": round(sum(s.count(c) for c in "DE") / n, 4),
        "aromatic_frac": round(sum(s.count(c) for c in "FWY") / n, 4),
        "hydrophobic_frac": round(sum(s.count(c) for c in "AVILMFWY") / n, 4),
    }


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _fasta(path: Path) -> dict[str, str]:
    out, name, buf = {}, None, []
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf)
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def _hmm(faa: Path, panel: Path, prefix: Path, cut_ga: bool = True,
         cpu: int = 2) -> dict[str, dict]:
    dom = prefix.with_suffix(".domtbl")
    cmd = ["hmmsearch", "--domtblout", str(dom), "--noali", "--cpu", str(cpu)]
    cmd += ["--cut_ga"] if cut_ga else ["-E", "1e-5", "--domE", "1e-5"]
    cmd += [str(panel), str(faa)]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-800:])
    best: dict[str, dict] = {}
    for line in dom.read_text(errors="ignore").splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 23:
            continue
        hmm = f[3]
        if not hmm.startswith(DBD_OK):
            continue
        try:
            ev = float(f[12])
            score = float(f[13])
        except ValueError:
            continue
        if f[0] not in best or score > best[f[0]]["score"]:
            best[f[0]] = {"hmm": hmm, "evalue": ev, "score": score,
                          "from": int(f[19]), "to": int(f[20])}
    return best


def _arch(faa: Path, panel: Path, prefix: Path,
          cpu: int = 2) -> dict[str, list[str]]:
    if not panel.exists():
        return {}
    dom = prefix.with_suffix(".domtbl")
    r = subprocess.run(["hmmsearch", "--domtblout", str(dom), "--cut_ga",
                        "--noali", "--cpu", str(cpu), str(panel), str(faa)],
                       capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        return {}
    out: dict[str, list[str]] = {}
    for line in dom.read_text(errors="ignore").splitlines():
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) >= 23:
            out.setdefault(f[0], []).append(f[3])
    return out


def _diamond(faa: Path, db: Path, prefix: Path, evalue: float,
             min_ident: float, min_cov: float, cpu: int = 2) -> dict[str, dict]:
    tsv = prefix.with_suffix(".m8")
    r = subprocess.run(["diamond", "blastp", "-q", str(faa), "-d", str(db),
                        "-o", str(tsv), "--outfmt", "6", "qseqid", "sseqid",
                        "pident", "length", "qlen", "evalue", "bitscore",
                        "qcovhsp", "--max-target-seqs", "1", "--threads", str(cpu),
                        "--quiet"], capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-800:])
    out = {}
    for line in tsv.read_text(errors="ignore").splitlines():
        f = line.split("\t")
        if len(f) < 8:
            continue
        try:
            rec = {"target": f[1], "pident": float(f[2]), "evalue": float(f[5]),
                   "bitscore": float(f[6]), "qcov": float(f[7])}
        except ValueError:
            continue
        if rec["pident"] >= min_ident and rec["qcov"] >= min_cov and rec["evalue"] <= evalue:
            out[f[0]] = rec
    return out


def _context(data_root: Path, genome: str, ids: list[str],
             proteins: dict[str, int],
             descriptions: dict[str, str] | None = None) -> dict[str, dict]:
    """Operón, sigma, vecinos y función de los OTROS genes del operón."""
    op_rows = _read(data_root / "regulation" / genome / "operon_genes.tsv")
    sig_rows = _read(data_root / "sigma" / genome / "sigma_promoters.tsv")
    genes_rows = _read(data_root / "regulation" / genome / "genes.tsv")
    gene_op, op_genes, op_sig = {}, {}, {}
    for r in op_rows:
        gid, op = (r.get("gene_id") or ""), (r.get("operon_id") or "")
        if gid and op:
            gene_op[gid] = op
            op_genes.setdefault(op, []).append(gid)
    for r in sig_rows:
        op, sig = (r.get("operon_id") or ""), (r.get("sigma") or "")
        if op and sig:
            op_sig.setdefault(op, set()).add(sig)
    genes = {g.get("gene_id"): g for g in genes_rows}
    order = sorted(genes_rows, key=lambda g: (g.get("contig", ""),
                                              int(g.get("start", 0) or 0)))
    pos = {g.get("gene_id"): i for i, g in enumerate(order)}
    descriptions = descriptions or {}
    out = {}
    for pid in ids:
        op = gene_op.get(pid, "")
        i = pos.get(pid)
        neigh = []
        if i is not None:
            for j in (i - 2, i - 1, i + 1, i + 2):
                if 0 <= j < len(order):
                    neigh.append(order[j].get("gene_id"))
        siblings = [g for g in op_genes.get(op, []) if g != pid] if op else []
        products, classes = [], []
        for gid in siblings:
            product = (genes.get(gid, {}).get("product") or "")
            desc = descriptions.get(gid, "")
            if product:
                products.append(product[:60])
            cls = _component(desc or product)
            if cls != "other":
                classes.append(cls)
        dominant = ""
        if classes:
            dominant = Counter(classes).most_common(1)[0][0]
        out[pid] = {
            "operon": op,
            "operon_size": len(op_genes.get(op, [])) if op else 0,
            "sigmas": ";".join(sorted(op_sig.get(op, set()))) if op else "",
            "neighbor_tf": "",  # se rellena tras clasificar
            "operon_products": "; ".join(dict.fromkeys(products))[:180],
            "operon_components": ";".join(f"{k}:{v}" for k, v in
                                           Counter(classes).most_common(4)),
            "operon_dominant": dominant,
        }
    return out

def _functional_desc(data_root: Path, genome: str) -> dict[str, str]:
    """Descripción Swiss-Prot desde functional.tsv del pipeline base."""
    for path in (data_root / "annotations_ab_initio" / genome / "functional.tsv",
                 data_root / "regulation" / genome / "functional.tsv"):
        if not path.exists():
            continue
        out = {}
        for line in path.read_text(errors="ignore").splitlines():
            f = line.split("\t")
            if len(f) >= 2:
                out[f[0]] = f[-1]
        return out
    return {}


def _full_sprot_desc(faa: Path, db: Path, prefix: Path, cpu: int) -> dict[str, str]:
    if not db.exists():
        return {}
    tsv = prefix.with_suffix(".m8")
    r = subprocess.run(["diamond", "blastp", "-q", str(faa), "-d", str(db),
                        "-o", str(tsv), "--outfmt", "6", "qseqid", "sseqid",
                        "pident", "length", "qlen", "evalue", "bitscore",
                        "stitle", "--max-target-seqs", "1",
                        "--threads", str(cpu), "--quiet"],
                       capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        return {}
    out = {}
    for line in tsv.read_text(errors="ignore").splitlines():
        f = line.split("\t")
        if len(f) >= 8:
            out[f[0]] = f[7]
    return out


def _phylum(data_root: Path, genome: str) -> str:
    path = data_root / "taxonomy" / "full" / f"{genome}.json"
    if path.exists():
        try:
            lin = json.loads(path.read_text(encoding="utf-8")).get("gtdb_lineage", "")
            m = re.search(r"p__([^;]+)", lin)
            if m:
                return m.group(1).strip()
        except (OSError, ValueError):
            pass
    return {"ecoli_k12": "Pseudomonadota", "paeruginosa": "Pseudomonadota",
            "subtilis": "Bacillota"}.get(genome, "unknown")


def _calibration(data_root: Path) -> dict:
    """Calibración por filo; el archivo local es el canónico versionado."""
    paths = (data_root / CALIBRATION,
             Path(__file__).resolve().parent / "family_calibration.json")
    for path in paths:
        if path.exists():
            try:
                return json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
    return {}


def _component(desc: str) -> str:
    """Clasifica la salida no-TF por descripción/dominio textual."""
    for name, rx in COMPONENTS:
        if desc and rx.search(desc):
            return name
    return "other"


def _family(gene: str, desc: str) -> str:
    g = (gene or "").lower()
    if REG_SIGMA_RE.search(desc):
        return "sigma_regulator"
    if SENSOR_RE.search(desc):
        return "sensor_kinase"
    if g in {"rpod", "rpos", "rpoh", "rpon", "rpoe", "flia", "feci"} or \
            g.startswith("sig") or SIGMA_RE.search(desc):
        return "sigma"
    if RR_RE.search(desc):
        return "response_regulator"
    if TA_RE.search(desc):
        return "antitoxin"
    if ARCH_RE.search(desc):
        return "architectural"
    return "other"


def _external(data_root: Path, genome: str) -> dict[str, dict]:
    """Predicciones externas precalculadas, agregadas por proteína.

    Lee `data/tf_external/<genoma>.tsv` y subcarpetas
    `data/tf_external/<fuente>/<genoma>.tsv`; si varias fuentes llaman TF,
    se guarda la unión y se conservan las fuentes.
    """
    base = data_root / EXTERNAL_DIR
    paths = [base / f"{genome}.tsv"]
    if base.is_dir():
        paths += sorted(base.glob(f"*/{genome}.tsv"))
    out: dict[str, dict] = {}
    for path in paths:
        if not path.exists():
            continue
        for r in _read(path):
            pid = (r.get("protein_id") or r.get("sequence_ID") or "").strip()
            if not pid:
                continue
            source = (r.get("source") or path.parent.name).strip() or "external"
            tf = str(r.get("tf", "")).lower() in {"true", "yes", "1"}
            try:
                score = float(r.get("score", 0) or 0)
            except ValueError:
                score = 0.0
            rec = out.setdefault(pid, {"tf": False, "score": 0.0,
                                       "sources": [], "source": "",
                                       "untrusted_tf": False})
            if tf and source in TRUSTED_EXTERNAL:
                rec["tf"] = True
            elif tf:
                rec["untrusted_tf"] = True
            rec["score"] = max(rec["score"], score)
            if source not in rec["sources"]:
                rec["sources"].append(source)
            rec["source"] = ";".join(rec["sources"])
    return out

def _complex_context(data_root: Path, genome: str) -> dict[str, dict]:
    """Complejo candidato por subunidad; contexto, no confirmación."""
    path = data_root / "complexes" / f"{genome}.complexes.tsv"
    if not path.exists():
        return {}
    out: dict[str, dict] = {}
    for r in _read(path):
        for sub in (r.get("subunits") or "").split(";"):
            if ":" not in sub:
                continue
            gene, pid = sub.split(":", 1)
            if not pid:
                continue
            out.setdefault(pid, {
                "complex_id": r.get("complex_id", ""),
                "complex_name": r.get("name", ""),
                "complex_status": r.get("status", ""),
                "complex_confidence": r.get("confidence", ""),
                "complex_gene": gene,
            })
    return out


def _status(data_root: Path) -> ModuleStatus:
    reasons = []
    for exe in ("hmmsearch", "diamond"):
        if shutil.which(exe) is None:
            reasons.append(f"Falta {exe} en PATH.")
    for p in (data_root / TF_HMM, data_root / SPROT_DB,
              data_root / ARCH_HMM):
        if not p.exists():
            reasons.append(f"Falta {p.relative_to(data_root)}.")
    if reasons:
        return ModuleStatus(False, tuple(reasons))
    return ModuleStatus(True, detail={"hmm": str(data_root / TF_HMM),
                                      "diamond": str(data_root / SPROT_DB)})


def _selftest() -> str:
    assert all(DBD_OK)
    assert any(d.startswith(ARCH_NON_TF) for d in ("DDE_Tnp_1", "Phage_integrase"))
    assert not any("HTH_1".startswith(x) for x in ARCH_NON_TF)
    return "arquitectura TF/transposasa y paneles declarados OK"


def _estimate(_cfg: dict[str, Any] | None = None) -> str:
    return "~2–5 min por proteoma (CPU)"


@credit("SRC:hmmer", "SRC:pfam", "SRC:diamond", "SRC:uniprot", "SRC:foldseek", role="dominios y homología")
@credit("SRC:regulondb", "SRC:prodoric", role="curaduría de TF")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("tf_candidates", False, error="Selecciona un genoma.")
    faa = (ctx.data_root / "annotations_ab_initio" / genome / "proteins.faa")
    if not faa.exists():
        faa = ctx.data_root / "regulation" / genome / "proteins.faa"
    if not faa.exists():
        return ModuleResult("tf_candidates", False,
                            error=f"Sin proteínas para {genome}.")
    outdir = ctx.out_root / "tf_candidates" / genome
    outdir.mkdir(parents=True, exist_ok=True)
    cpu = int(ctx.config.get("threads", 2))
    hmm = _hmm(faa, ctx.data_root / TF_HMM, outdir / "tf", cpu=cpu)
    dia = _diamond(faa, ctx.data_root / SPROT_DB, outdir / "sprot",
                   float(ctx.config.get("evalue", 1e-5)),
                   float(ctx.config.get("min_identity", 40.0)),
                   float(ctx.config.get("min_coverage", 70.0)), cpu=cpu)
    seqs = _fasta(faa)
    ids = list(seqs)
    # La arquitectura solo se consulta para los que ya pasaron HMM o DIAMOND:
    # evita correr 339 HMM sobre todo el proteoma.
    cand_ids = [pid for pid in ids if pid in hmm or pid in dia]
    arch = {}
    if cand_ids:
        subset = outdir / "candidates.faa"
        with subset.open("w") as fh:
            for pid in cand_ids:
                fh.write(f">{pid}\n{seqs[pid]}\n")
        arch = _arch(subset, ctx.data_root / ARCH_HMM, outdir / "arch", cpu=cpu)
    genes = {r.get("gene_id"): r for r in
             _read(ctx.data_root / "regulation" / genome / "genes.tsv")}
    use_arch = bool(ctx.config.get("use_architecture", True))
    # Familia: solo se aplica en filos calibrados con gold.
    family_on = bool(ctx.config.get("family_rescue", True))
    phylum = _phylum(ctx.data_root, genome)
    cal = _calibration(ctx.data_root)
    fam_cfg = (cal.get("phyla") or {}).get(phylum, {})
    family_enabled = bool(family_on and fam_cfg.get("enabled"))
    descriptions: dict[str, str] = {}
    if family_enabled:
        descriptions = _functional_desc(ctx.data_root, genome)
        if not descriptions:
            descriptions = _full_sprot_desc(
                faa, ctx.data_root / SPROT_FULL, outdir / "family", cpu)
    ctx_info = _context(ctx.data_root, genome, ids, {}, descriptions)
    external = _external(ctx.data_root, genome) if ctx.config.get("use_external", True) else {}
    complexes = _complex_context(ctx.data_root, genome) if ctx.config.get("use_complex_context", True) else {}
    rows = []
    for pid in ids:
        mobile = [d for d in arch.get(pid, []) if d.startswith(ARCH_NON_TF)]
        h = hmm.get(pid)
        d = dia.get(pid)
        base = bool(h or d)
        if use_arch and mobile:
            base = bool(d)  # una homología fuerte puede rescatar; el HTH móvil no
        desc = descriptions.get(pid, "")
        product = (genes.get(pid, {}).get("product") or "")
        comp = _component(desc or product)
        fam = _family((genes.get(pid, {}).get("gene_name") or ""), desc) if family_enabled else ""
        action = "not_calibrated" if (family_on and not family_enabled) else "none"
        review = "no"
        if base:
            status, candidate = "candidate", "yes"
            confidence = "high" if (h and d) else "medium"
        elif h and mobile:
            status, candidate, confidence = "unknown", "unknown", "low"
        else:
            status, candidate, confidence = "not_candidate", "no", "low"
        ext = external.get(pid, {})
        ext_tf = bool(ext.get("tf", False))
        if ext_tf and candidate != "yes":
            candidate, status, confidence = "yes", "candidate", "medium"
            action = "external_rescue"
        # Regla por familia: rescate sigma/RR, veto negativo, revisión TA/arquitectónico.
        if family_enabled:
            if fam in {"sigma", "response_regulator"} and not NEG_RE.search(desc):
                if candidate != "yes":
                    action, candidate, status = "rescue", "yes", "candidate"
                    confidence = "medium"
                elif action == "none":
                    action = "family_support"
            elif fam in {"antitoxin", "architectural", "sigma_regulator",
                         "sensor_kinase"} or comp == "sporulation":
                review = "yes"
                if action == "none":
                    action = "review"
            if comp in NEG_COMPONENTS and not (SIGMA_RE.search(desc)
                                               or RR_RE.search(desc)
                                               or TF_RE.search(desc)):
                if candidate == "yes":
                    action, candidate, status = "veto", "no", "not_candidate"
                    confidence = "low"
            if not desc and action == "none":
                action = "no_description"
        evidence = "+".join(x for x in (
            "hmm_dbd" if h else "", "homology" if d else "",
            "architecture" if mobile else "",
            "family" if action in {"rescue", "family_support"} else "",
            "external" if ext_tf else "") if x) or "none"
        ci = ctx_info.get(pid, {})
        comp_feat = _composition(seqs.get(pid, ""))
        rows.append({
            "genome": genome, "protein_id": pid,
            "gene": (genes.get(pid, {}).get("gene_name") or ""),
            "length": len(seqs.get(pid, "")),
            "basic_frac": comp_feat["basic_frac"],
            "acidic_frac": comp_feat["acidic_frac"],
            "aromatic_frac": comp_feat["aromatic_frac"],
            "hydrophobic_frac": comp_feat["hydrophobic_frac"],
            "tf_candidate": candidate, "status": status,
            "confidence": confidence, "evidence": evidence,
            "hmm_dbd": (h or {}).get("hmm", ""),
            "hmm_evalue": (h or {}).get("evalue", ""),
            "diamond_tf": "yes" if d else "no",
            "diamond_target": (d or {}).get("target", ""),
            "diamond_pident": (d or {}).get("pident", ""),
            "external_tf": "yes" if ext_tf else "no",
            "external_score": ext.get("score", ""),
            "external_source": ext.get("source", ""),
            "mobile_domains": ";".join(sorted(set(mobile))),
            "architecture": "non_tf_mobile" if mobile else "tf_like",
            "component": comp, "component_evidence": (desc or product)[:120],
            "tf_family": fam, "family_action": action,
            "review_required": review,
            "complex_id": (complexes.get(pid) or {}).get("complex_id", ""),
            "complex_name": (complexes.get(pid) or {}).get("complex_name", ""),
            "complex_status": (complexes.get(pid) or {}).get("complex_status", ""),
            "complex_confidence": (complexes.get(pid) or {}).get("complex_confidence", ""),
            "context_operon": ci.get("operon", ""),
            "context_sigmas": ci.get("sigmas", ""),
            "context_score": sum((bool(ci.get("operon")), bool(ci.get("sigmas")))),
            "operon_products": ci.get("operon_products", ""),
            "operon_components": ci.get("operon_components", ""),
            "operon_dominant": ci.get("operon_dominant", ""),
            "missing_reason": "" if candidate == "yes" else (
                "familia no calibrada para este filo" if action == "not_calibrated"
                else "HTH móvil sin homología TF" if mobile
                else "sin dominio DBD ni homología TF"),
        })
    table = outdir / "tf_candidates.tsv"
    with table.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    cand = [r for r in rows if r["tf_candidate"] == "yes"]
    summary = {
        "genome": genome,
        "proteins": len(rows),
        "candidates": len(cand),
        "high_confidence": sum(1 for r in cand if r["confidence"] == "high"),
        "unknown": sum(1 for r in rows if r["status"] == "unknown"),
        "by_evidence": {},
        "by_family": {},
        "by_component": {},
        "by_external": {},
        "by_complex": {},
        "by_operon_dominant": {},
        "by_family_action": {},
        "phylum": phylum,
        "family_calibrated": family_enabled,
        "inputs": {"proteins": str(faa)},
        "layers": ["HMM DBD", "arquitectura móvil", "DIAMOND Swiss-Prot TF",
                   "contexto operón/sigma", "familia si el filo está calibrado"],
        "status": "candidato, no TF confirmado",
    }
    for r in rows:
        summary["by_component"][r["component"]] = summary["by_component"].get(
            r["component"], 0) + 1
        if r["complex_id"]:
            summary["by_complex"][r["complex_id"]] = summary["by_complex"].get(
                r["complex_id"], 0) + 1
        if r["external_tf"] == "yes":
            summary["by_external"][r["external_source"] or "external"] = \
                summary["by_external"].get(r["external_source"] or "external", 0) + 1
        dom = r["operon_dominant"] or "sin_dato"
        summary["by_operon_dominant"][dom] = summary["by_operon_dominant"].get(
            dom, 0) + 1
        if r["tf_family"]:
            summary["by_family"][r["tf_family"]] = summary["by_family"].get(
                r["tf_family"], 0) + 1
        summary["by_family_action"][r["family_action"]] = summary["by_family_action"].get(
            r["family_action"], 0) + 1
    for r in cand:
        summary["by_evidence"][r["evidence"]] = summary["by_evidence"].get(
            r["evidence"], 0) + 1
    sm = outdir / "tf_candidates_summary.json"
    sm.write_text(json.dumps(summary, ensure_ascii=False, indent=2),
                  encoding="utf-8")
    ctx.results["tf_candidates"] = [table]
    return ModuleResult("tf_candidates", True,
                        outputs={"candidates": table, "summary": sm},
                        metrics={"proteins": len(rows),
                                 "candidates": len(cand),
                                 "high_confidence": summary["high_confidence"]},
                        warnings=["Un candidato no confirma función ni diana.",
                                  "La capa estructural solo aplica si hay PDB."])


MODULE = Module(
    id="tf_candidates",
    name="Proteínas reguladoras candidatas (TF)",
    summary="Detecta posibles factores de transcripción por dominio, "
            "arquitectura, homología y contexto, sin exigir anotación previa.",
    order=27,
    category="regulación",
    scope="reference_species",
    modes=('species',),
    version="0.1.0",
    requires=("hmmsearch", "diamond"),
    experimental=True,
    input_kind="genome",
    run_label="Detectar TF candidatos",
    options=(
        Option("evalue", "E-value máximo DIAMOND", "float", 1e-5,
               help="Umbral de homología; no es un score de función.", min=0.0),
        Option("min_identity", "Identidad mínima DIAMOND (%)", "float", 40.0,
               min=0.0, max=100.0),
        Option("min_coverage", "Cobertura mínima DIAMOND (%)", "float", 70.0,
               min=0.0, max=100.0),
        Option("threads", "Hilos CPU", "int", 2,
               help="HMMER/DIAMOND por corrida; en lote, 2 por worker.",
               min=1, max=8),
        Option("use_complex_context", "Usar complejos candidatos como contexto",
               "bool", True,
               help="Lee data/complexes/<genoma>.complexes.tsv; no demuestra "
                    "interacción física."),
        Option("use_external", "Usar predicciones externas precalculadas",
               "bool", True,
               help="Lee data/tf_external/<genoma>.tsv (p. ej. DeepTFactor); "
                    "no ejecuta el modelo externo."),
        Option("family_rescue", "Rescate por familia (sigma/RR) en filos calibrados",
               "bool", True,
               help="Solo se activa si el filo tiene gold; antitoxinas y "
                    "arquitectónicos quedan en revisión."),
        Option("use_architecture", "Filtrar HTH de transposasa/integrasa",
               "bool", True,
               help="Si un HTH aparece con dominios móviles, no se usa como "
                    "evidencia TF salvo homología fuerte."),
    ),
    docs="modules/tf_candidates/README.md",
    consumes=("proteins", "genes", "operons", "sigma_promoters",
             "functional_annotation", "complexes", "tf_panel",),
    produces=("tf_candidates",),
    deliverable="tf_candidates",
    run_fn=_run,
    selftest_fn=_selftest,
    estimate_fn=_estimate,
    status_fn=_status,
)
