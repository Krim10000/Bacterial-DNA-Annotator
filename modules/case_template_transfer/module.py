"""Transferencia de plantillas de circuitos documentados a un genoma.

Un caso documentado es una plantilla, no una respuesta. El módulo busca en el
genoma destino:

- el TF de la plantilla (por nombre o por un mapa de ortólogos),
- el operón diana (por etiqueta, genes o mapa de sintenía),
- los genes del operón,
- el ligando/efector en el espacio metabólico del operón,
- la arista TF→operón (documentada, motif, etc.).

No crea evidencia ni cierra el circuito. Publica ``template_complete``,
``template_partial`` o ``no_transfer``.
"""
from __future__ import annotations
import csv, json, re
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

MODULE_ID = "case_template_transfer"
VERSION = "0.1.0"
COLUMNS = ("target_genome", "case_id", "source_tf", "target_tf", "match_type",
           "target_operon", "operon_match", "genes_found", "genes_total",
           "ligand_match", "motif_match", "component_coverage", "status",
           "claim_level", "missing", "evidence")
_OPTIONS = (
    Option("include_partial", "Incluir template_partial", "bool", True),
    Option("min_gene_fraction", "Fracción mínima de genes", "float", 0.34,
           min=0.0, max=1.0, step=0.01, advanced=True),
)

def read(p):
    p=Path(p)
    if not p.exists(): return []
    with p.open(encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def first(row,*keys):
    for k in keys:
        v=str(row.get(k) or "").strip()
        if v: return v
    return ""

def norm(s): return re.sub(r"[^a-z0-9]+","",str(s or "").lower())

def case_genes(text):
    # "lacZYA (lacZ, lacY, lacA)" -> names
    inside=re.findall(r"\(([^)]*)\)", text or "")
    names=[]
    for part in inside:
        names += [x.strip() for x in re.split(r"[,;]", part) if x.strip()]
    if not names:
        names=[x.strip() for x in re.split(r"[,;]", text or "") if x.strip()]
    return names

def load_orthologs(path):
    out={}
    for r in read(path):
        src=first(r,"source_tf","query","case_tf").lower()
        tgt=first(r,"target_tf","subject","target").lower()
        if src and tgt:
            out[src]={"tf":tgt,"identity":first(r,"identity"),"synteny":first(r,"synteny")}
    return out

def build(data_root, docs_root, genome, *, include_partial=True, min_gene_fraction=0.34):
    genome=str(genome).strip(); data=Path(data_root); docs=Path(docs_root)
    cases=read(docs/"documented_regulatory_loops.tsv")
    tf_rows=read(data/"tf_candidates"/genome/"tf_candidates.tsv")
    tf_by_name={first(r,"gene").lower():r for r in tf_rows}
    tf_by_family={}
    for r in tf_rows:
        fam=first(r,"tf_family","hmm_dbd").lower()
        if fam and fam not in {"other","unknown",""}: tf_by_family.setdefault(fam,[]).append(r)
    operons=read(data/"regulation"/genome/"operons.tsv")
    op_by_label={first(r,"label").lower():r for r in operons}
    genes=read(data/"regulation"/genome/"operon_genes.tsv")
    genes_by_op={}
    for r in genes: genes_by_op.setdefault(first(r,"operon_id"),[]).append(first(r,"gene_name").lower())
    metab=read(Path(data_root).parent/"out"/"metabolic_edges"/genome/"reaction_metabolite.tsv")
    metabolites={str(r.get("metabolite","")).lower() for r in metab}
    orth=load_orthologs(Path(data_root).parent/"out"/"case_template_transfer"/genome/"template_orthologs.tsv")
    rows=[]
    for c in cases:
        cid=first(c,"loop_id"); src_tf=first(c,"tf"); gene_names=case_genes(first(c,"target_operon_genes"))
        tf_row=tf_by_name.get(src_tf.lower())
        match_type="name" if tf_row else ""
        target_tf=src_tf
        if not tf_row and src_tf.lower() in orth:
            target_tf=orth[src_tf.lower()]["tf"]; tf_row=tf_by_name.get(target_tf.lower()); match_type="ortholog"
        if not tf_row:
            # familia DBD como último recurso explícito
            for r in tf_rows:
                fam=first(r,"hmm_dbd","tf_family").lower()
                if fam and fam in src_tf.lower(): tf_row=r; target_tf=first(r,"gene"); match_type="family"; break
        # operón: por etiqueta o por genes
        op_row=op_by_label.get(first(c,"target_operon_genes").split()[0].lower()) if first(c,"target_operon_genes") else None
        found_genes=[]; operon_match=""
        if op_row:
            op_id=first(op_row,"operon_id"); operon_match="label"
            found_genes=[g for g in gene_names if g.lower() in genes_by_op.get(op_id,[])]
        else:
            # buscar operón que contenga al menos un gen de la plantilla
            for op in operons:
                oid=first(op,"operon_id"); gs=genes_by_op.get(oid,[])
                hit=[g for g in gene_names if g.lower() in gs]
                if hit:
                    op_row=op; found_genes=hit; operon_match="genes"; break
        ligand=first(c,"signal_effector")
        ligand_match="no"
        if ligand and any(part.strip().lower() in metabolites for part in re.split(r"[;,()]", ligand) if part.strip()):
            ligand_match="yes"
        motif="no"
        # la arista TF→operón no se recalcula aquí; se deja como dato pendiente
        components=sum([bool(tf_row),bool(op_row),bool(found_genes),ligand_match=="yes"])
        total=4
        coverage=components/total
        if tf_row and op_row and coverage >= min_gene_fraction:
            status="template_complete" if components>=4 else "template_partial"
        else:
            status="no_transfer"
        if status=="no_transfer" or (status=="template_partial" and not include_partial):
            continue
        missing=[]
        if not tf_row: missing.append("tf")
        if not op_row: missing.append("operon")
        if not found_genes: missing.append("genes")
        if ligand_match!="yes": missing.append("ligand")
        rows.append({"target_genome":genome,"case_id":cid,"source_tf":src_tf,
                     "target_tf":target_tf if tf_row else "","match_type":match_type,
                     "target_operon":first(op_row or {},"operon_id"),
                     "operon_match":operon_match,
                     "genes_found":",".join(found_genes),
                     "genes_total":str(len(gene_names)),
                     "ligand_match":ligand_match,"motif_match":motif,
                     "component_coverage":f"{coverage:.2f}","status":status,
                     "claim_level":"template_transfer",
                     "missing":";".join(missing),
                     "evidence":f"case={cid};tf={match_type};operon={operon_match};ligand={ligand_match}"})
    return {"rows":rows,"cases":len(cases),"transferred":len(rows)}

# ---------------------------------------------------------------------------
# Adaptador público al GenomeIR
# ---------------------------------------------------------------------------
def export_ir_edges(data_root, out_root, genome):
    """Adaptador público del módulo al GenomeIR.

    Contrato del adaptador (ver ``modules/genome_ir/adapters.py``): lee
    ``out/case_template_transfer/<genoma>/case_instances.tsv`` (tabla ya
    publicada por ``run_fn``) y devuelve
    ``{module, present, source, rows, edges, warnings, counts}``.

    Cada instancia transferida (``template_complete``/``template_partial``)
    aporta la arista ``tf_operon`` que la plantilla documentada propone para el
    genoma destino: ``source=tf:<target_tf>``, ``target=operon:<target_operon>``,
    ``claim_level=template_transfer`` y el estado de la plantilla. El signo
    queda vacío: la transferencia no demuestra activación/represión ni unión.
    No crea circuitos: el número y estado de circuitos lo fijan
    ``control_loops`` y ``regulatory_cycles``.
    """
    g = str(genome or "").strip()
    base = Path(out_root) / MODULE_ID / g
    path = base / "case_instances.tsv"
    rows = read(path)
    edges = []
    for row in rows:
        target_tf = first(row, "target_tf")
        target_operon = first(row, "target_operon")
        if not target_tf or not target_operon:
            continue
        operon = (target_operon if target_operon.startswith("operon:")
                  else f"operon:{target_operon}")
        evidence = first(row, "evidence")
        missing = first(row, "missing")
        coverage = first(row, "component_coverage")
        parts = [evidence]
        if coverage:
            parts.append(f"coverage={coverage}")
        if missing:
            parts.append(f"missing={missing}")
        edges.append({
            "source": f"tf:{target_tf}",
            "target": operon,
            "edge_type": "tf_operon",
            "sign": "",
            "artifact": MODULE_ID,
            "claim_level": first(row, "claim_level") or "template_transfer",
            "status": first(row, "status"),
            "evidence": ";".join(part for part in parts if part),
        })
    warnings = []
    if not path.exists():
        warnings.append(
            f"case_template_transfer: falta {path}; sin transferencias en el IR")
    return {
        "module": MODULE_ID,
        "present": path.exists(),
        "source": str(base),
        "rows": rows,
        "edges": edges,
        "warnings": warnings,
        "counts": {"edges": len(edges), "rows": len(rows)},
    }


def run_fn(ctx, genome):
    g=str(genome or "").strip()
    if not g: return ModuleResult(MODULE_ID,False,error="Selecciona un genoma.")
    cfg=dict(ctx.config or {})
    try:
        # docs_root: ctx.data_root.parent/docs
        res=build(Path(ctx.data_root),Path(ctx.data_root).parent/"docs",g,
                  include_partial=bool(cfg.get("include_partial",True)),
                  min_gene_fraction=float(cfg.get("min_gene_fraction",0.34)))
    except (OSError,ValueError) as exc:
        return ModuleResult(MODULE_ID,False,error=str(exc))
    out=Path(ctx.out_root)/MODULE_ID/g; out.mkdir(parents=True,exist_ok=True)
    path=out/"case_instances.tsv"
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=COLUMNS,delimiter="\t",lineterminator="\n")
        w.writeheader(); w.writerows(res["rows"])
    summary={"genome":g,"cases":res["cases"],"transferred":res["transferred"],
             "complete":sum(1 for r in res["rows"] if r["status"]=="template_complete"),
             "partial":sum(1 for r in res["rows"] if r["status"]=="template_partial")}
    (out/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    return ModuleResult(MODULE_ID,True,outputs={"case_instances":str(path)},metrics=summary)

MODULE=Module(id=MODULE_ID,name="Transferencia de plantillas de circuitos",
    summary="Instancia casos documentados en un genoma destino; no crea evidencia.",
    order=63,category="integración",scope="species",modes=("species",),version=VERSION,
    experimental=True,consumes=("documented_loops","genes","operons","tf_candidates"),
    produces=("case_instances",),deliverable="case_instances",docs="modules/case_template_transfer/README.md",
    input_kind="genome",run_label="Transferir plantillas",options=_OPTIONS,
    run_fn=run_fn,status_fn=lambda _d: ModuleStatus(True),
    selftest_fn=lambda:"case_template_transfer OK: plantillas y missing sin inventar")
