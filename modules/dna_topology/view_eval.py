"""Evaluación del visor 2D y de los contratos que lo alimentan.

No es un benchmark biológico: no hay gold de loops, torsión ni unión. La
evaluación es **contract-level** sobre casos sintéticos etiquetados y sobre el
caso documentado LacI O1 (un solo sitio localizado). Se reportan TP/FP/TN/FN
solo para esos conjuntos controlados, nunca como accuracy biológica.
"""
from __future__ import annotations

from typing import Any

from modules.dna_architectural.nap import (
    NAP_FACTORS,
    classify_occupancy,
    detect_nap_presence,
)
from modules.dna_loop.geometry import Site, pair_geometry
from modules.dna_topology.occupancy import build_occupancy_rows
from modules.dna_topology.torsion import build_torsion_rows
from modules.dna_topology.view2d import (
    CREDITS as VIEW_CREDITS,
    demo_case,
    laci_case,
    laci_loop_case,
    render_case_svg,
)

STATUSES = ("candidate", "no_evidence", "not_checked")


def _to_float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return None


def _site(site_id: str, start: int, end: int, strand: str = "+",
          contig: str = "chr_demo") -> Site:
    return Site(site_id, "region_eval", contig, start, end, strand)


#: Casos sintéticos etiquetados para la geometría de pares.
LOOP_EVAL_CASES: tuple[dict[str, Any], ...] = (
    {
        "case": "same_face_21bp",
        "label": "21 pb = 2 giros; misma cara",
        "a": (100, 120, "+"), "b": (121, 141, "-"),
        "options": {"min_distance_bp": 20, "max_distance_bp": 10000},
        "expected": "candidate",
    },
    {
        "case": "same_face_10_5bp",
        "label": "10.5 pb = 1 giro; misma cara",
        "a": (100, 109, "+"), "b": (110, 120, "+"),
        "options": {"min_distance_bp": 1, "max_distance_bp": 10000},
        "expected": "candidate",
    },
    {
        "case": "opposite_face_26_5bp",
        "label": "26.5 pb ≈ 2.5 giros; cara opuesta",
        "a": (100, 110, "+"), "b": (126, 137, "+"),
        "options": {"min_distance_bp": 1, "max_distance_bp": 10000},
        "expected": "candidate",
    },
    {
        "case": "intermediate_phase",
        "label": "fase intermedia; no compatible",
        "a": (100, 120, "+"), "b": (112, 113, "+"),
        "options": {"min_distance_bp": 1, "max_distance_bp": 10000},
        "expected": "no_evidence",
    },
    {
        "case": "far_distance",
        "label": "distancia fuera de rango",
        "a": (100, 120, "+"), "b": (5000, 5020, "+"),
        "options": {"min_distance_bp": 20, "max_distance_bp": 1000},
        "expected": "no_evidence",
    },
    {
        "case": "orientation_mismatch",
        "label": "orientación requerida no cumplida",
        "a": (100, 120, "+"), "b": (121, 141, "+"),
        "options": {"min_distance_bp": 20, "max_distance_bp": 10000,
                    "required_orientation": "inverted"},
        "expected": "no_evidence",
    },
    {
        "case": "different_contig",
        "label": "contigs distintos; no hay distancia física",
        "a": (100, 120, "+"), "b": (121, 141, "+"),
        "options": {"contig_b": "chr_other"},
        "expected": "not_checked",
    },
    {
        "case": "unknown_strand",
        "label": "hebra desconocida",
        "a": (100, 120, "+"), "b": (121, 141, ""),
        "options": {},
        "expected": "not_checked",
    },
    {
        "case": "invalid_coordinates",
        "label": "coordenadas inválidas",
        "a": (0, 0, "+"), "b": (121, 141, "+"),
        "options": {},
        "expected": "not_checked",
    },
    {
        "case": "boundary_distance",
        "label": "distancia exactamente en el mínimo",
        "a": (100, 120, "+"), "b": (120, 140, "+"),
        "options": {"min_distance_bp": 20, "max_distance_bp": 10000},
        "expected": "candidate",
    },
)


def evaluate_loop_geometry() -> dict[str, Any]:
    """TP/FP/TN/FN de la geometría de pares en casos sintéticos etiquetados."""
    rows: list[dict[str, Any]] = []
    tp = fp = tn = fn = 0
    for case in LOOP_EVAL_CASES:
        a_start, a_end, a_strand = case["a"]
        b_start, b_end, b_strand = case["b"]
        options = dict(case.get("options") or {})
        b_contig = options.pop("contig_b", "chr_demo")
        a = _site("a", a_start, a_end, a_strand)
        b = _site("b", b_start, b_end, b_strand, contig=b_contig)
        result = pair_geometry(a, b, **options)
        actual = str(result.get("status"))
        expected = str(case["expected"])
        expected_pos = expected == "candidate"
        predicted_pos = actual == "candidate"
        if expected_pos and predicted_pos:
            outcome = "TP"
            tp += 1
        elif expected_pos and not predicted_pos:
            outcome = "FN"
            fn += 1
        elif not expected_pos and predicted_pos:
            outcome = "FP"
            fp += 1
        else:
            outcome = "TN"
            tn += 1
        rows.append({
            "case": case["case"], "label": case["label"],
            "expected": expected, "actual": actual,
            "outcome": outcome,
            "distance_bp": result.get("distance_bp"),
            "phase_class": result.get("phase_class"),
            "claim_level": result.get("claim_level"),
        })
    total = len(rows)
    positives = sum(1 for row in rows if row["expected"] == "candidate")
    negatives = total - positives
    baselines = {
        "always_candidate": {
            "tp": positives, "fp": negatives, "tn": 0, "fn": 0,
            "precision": (positives / total) if total else None,
            "recall": 1.0 if positives else None,
        },
        "always_not_checked": {
            "tp": 0, "fp": 0, "tn": negatives, "fn": positives,
            "precision": None,
            "recall": 0.0 if positives else None,
        },
    }
    return {
        "status": "synthetic_contract_eval",
        "n": total,
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "baselines": baselines,
        "accuracy_contract": ((tp + tn) / total) if total else None,
        "precision_contract": (tp / (tp + fp)) if (tp + fp) else None,
        "recall_contract": (tp / (tp + fn)) if (tp + fn) else None,
        "note": ("Solo mide el contrato de estados sobre casos sintéticos; "
                 "no es accuracy biológica ni hay gold de loops."),
        "rows": rows,
    }


NAP_EVAL_ROWS: tuple[dict[str, Any], ...] = (
    {"tf_candidate": "yes", "gene": "hns", "protein_id": "p1",
     "component": "architectural"},
    {"tf_candidate": "yes", "gene": "fis", "protein_id": "p2",
     "component": "architectural"},
    {"tf_candidate": "yes", "gene": "ihfA", "protein_id": "p3",
     "component": "architectural"},
    {"tf_candidate": "yes", "gene": "hupA", "protein_id": "p4",
     "component": "architectural"},
    {"tf_candidate": "yes", "gene": "stpA", "protein_id": "p5",
     "component": "architectural"},
    {"tf_candidate": "yes", "gene": "lexA", "protein_id": "p6",
     "component": "enzyme"},
    {"tf_candidate": "yes", "gene": "rpoS", "protein_id": "p7",
     "component": "sigma_regulator"},
    {"tf_candidate": "yes", "gene": "recA", "protein_id": "p8",
     "component": "enzyme"},
)


def evaluate_nap_presence() -> dict[str, Any]:
    """TP/FP/TN/FN de detección de presencia de NAPs en un set sintético."""
    expected = set(NAP_FACTORS)
    found_rows = detect_nap_presence(list(NAP_EVAL_ROWS))
    found = {row["factor"] for row in found_rows}
    tp = len(found & expected)
    fp = len(found - expected)
    fn = len(expected - found)
    # Negativos a nivel de fila: LexA, RpoS y RecA no son NAPs.
    found_non_nap = [
        row for row in found_rows
        if str(row.get("factor")) not in expected
    ]
    tn = 3 - len(found_non_nap) if len(found_non_nap) <= 3 else 0
    return {
        "status": "synthetic_alias_eval",
        "expected_factors": sorted(expected),
        "found_factors": sorted(found),
        "tp": tp, "fp": fp, "tn": max(0, tn), "fn": fn,
        "found_non_nap": found_non_nap,
        "note": ("Solo evalúa alias/gen de presencia; no evalúa unión. "
                 "La presencia no se convierte en binding."),
        "binding_without_table": classify_occupancy(
            [], table_present=False, region_id="region_eval",
            factor="H-NS"),
    }


def evaluate_no_gold_interfaces() -> dict[str, Any]:
    """Torsión y roadblock sin tabla: no deben inventar candidatos."""
    torsion = build_torsion_rows(
        "g", ["region_eval"], [], [], measurement_table_present=False,
        topo_table_present=False,
    )
    occupancy = build_occupancy_rows(
        "g", ["region_eval"], [], table_present=False)
    torsion_candidates = [row for row in torsion
                          if row.get("status") == "candidate"]
    occupancy_candidates = [row for row in occupancy
                            if row.get("status") == "candidate"]
    return {
        "status": "no_gold",
        "torsion_rows": len(torsion),
        "torsion_false_candidates": len(torsion_candidates),
        "occupancy_rows": len(occupancy),
        "occupancy_false_candidates": len(occupancy_candidates),
        "pass": not torsion_candidates and not occupancy_candidates,
        "note": ("Sin mediciones, ambos mecanismos deben quedar "
                 "not_checked. No hay FP/FN biológico que calcular."),
    }


def evaluate_documented_laci() -> dict[str, Any]:
    """Caso documentado: O1 localizado, O2/O3 not_located; no inventa loop."""
    case = laci_case()
    located = [site_id for site_id, _ in (case.get("sites") or {}).items()]
    missing = [item.get("site_id") for item in case.get("missing_sites") or []]
    loops = case.get("loops") or []
    checks = {
        "one_located_site": located == ["lacO1"],
        "o2_o3_not_located": set(missing) == {"lacO2", "lacO3"},
        "no_loop_claimed": not loops,
        "torsion_not_checked": (case.get("torsion") or {}).get(
            "status") == "not_checked",
    }
    return {
        "status": "documented_case_single_site",
        "located": located,
        "missing": missing,
        "loops": loops,
        "checks": checks,
        "pass": all(checks.values()),
        "note": ("No hay par documentado con coordenadas O2/O3 en este "
                 "repositorio; no se calcula FP/FN de looping biológico."),
    }


def evaluate_documented_laci_loop() -> dict[str, Any]:
    """Caso LacI O1–O2/O1–O3: loop de literatura, geometría no evidencia."""
    case = laci_loop_case()
    sites = case.get("sites") or {}
    loops = {(loop.get("site_a"), loop.get("site_b")): loop
             for loop in (case.get("loops") or [])}
    promoter = case.get("promoter") or {}
    checks = {
        "three_sites": set(sites) == {"lacO1", "lacO2", "lacO3"},
        "promoter_present": bool(promoter),
        "promoter_approx": promoter.get("evidence") ==
        "approx_from_O1_plus11",
        "tss_present": _to_float(promoter.get("tss")) is not None,
        "o2_o3_derived": all(
            sites.get(site, {}).get("evidence") ==
            "derived_from_documented_offsets"
            for site in ("lacO2", "lacO3")),
        "distance_o1_o2": bool(loops.get(("lacO1", "lacO2")))
        and loops[("lacO1", "lacO2")].get("distance_bp") == 401.0,
        "distance_o1_o3": bool(loops.get(("lacO1", "lacO3")))
        and loops[("lacO1", "lacO3")].get("distance_bp") == 92.0,
        "literature_evidence": all(
            loop.get("evidence_kind") == "literature_documented"
            for loop in loops.values()),
        "geometry_not_candidate": all(
            loop.get("status") != "candidate" for loop in loops.values()),
        "claim_is_explicit": all(
            "literature_documented" in str(loop.get("claim_level"))
            for loop in loops.values()),
    }
    return {
        "status": "documented_case_literature_loop",
        "sites": sorted(sites),
        "loops": {f"{a}-{b}": loop.get("distance_bp")
                  for (a, b), loop in loops.items()},
        "checks": checks,
        "pass": all(checks.values()),
        "note": ("O1 verificado; O2/O3 derivados de offsets documentados. "
                 "La geometría simple da no_evidence; el loop es evidencia "
                 "de literatura, no del modelo geométrico."),
    }


def evaluate_view_claims() -> dict[str, Any]:
    """Comprueba que el SVG no presente loops/unión como hechos."""
    svg = render_case_svg(demo_case())
    checks = {
        "has_candidate": "candidate" in svg,
        "has_no_evidence": "no_evidence" in svg,
        "has_not_checked": "not_checked" in svg,
        "says_schematic_not_physical": (
            "no es bending/twisting físico" in svg
            and "no una trayectoria 3D" in svg),
        "says_presence_not_binding": "Presencia ≠ unión" in svg,
        "says_loop_not_demonstrated": (
            "Loop candidato ≠ loop demostrado" in svg),
        "has_claim_level": "geometry_only" in svg,
        "has_credits": "webapp/browser.py" in svg or "webapp/browser.py"
        in "\n".join(VIEW_CREDITS),
    }
    return {
        "status": "view_claim_check",
        "checks": checks,
        "pass": all(checks.values()),
        "note": ("No sustituye una revisión visual; verifica que el texto no "
                 "afirme más de lo que los datos permiten."),
    }


TOOL_COMPARISON: tuple[dict[str, str], ...] = (
    {
        "tool": "Visor 2D propio (este prototipo)",
        "category": "overlay de estados",
        "strengths": "lee el contrato, muestra estados y límites, sin dependencias",
        "limits": "no es un genome browser; sin pan/zoom/BAM; SVG simple",
        "decision": "mantener como prototipo y capa de contrato",
    },
    {
        "tool": "webapp/browser.py del proyecto",
        "category": "navegador 2D",
        "strengths": "integrado en Streamlit; lineal + circular; pistas y clics",
        "limits": "no lee topología; SVG propio con pistas fijas",
        "decision": "combinar: extender con una capa de topología",
    },
    {
        "tool": "JBrowse 2 / IGV",
        "category": "genome browser completo",
        "strengths": "BAM/BED/bigWig, zoom, plugins, estándar",
        "limits": "integración JS/build; arcos personalizados requieren plugin",
        "decision": "usar si se necesita un browser completo",
    },
    {
        "tool": "Circos / pyCirclize / CGView",
        "category": "vista circular",
        "strengths": "figuras circulares publication-ready",
        "limits": "estático; no reemplaza interacción por caso",
        "decision": "usar para figuras; no para el overlay interactivo",
    },
    {
        "tool": "py3Dmol / NGL / Mol*",
        "category": "3D molecular",
        "strengths": "hélices, proteínas, PDB/mmCIF, interacción",
        "limits": "necesita coordenadas 3D; no cruza efectos 2D",
        "decision": "usar para un 3D esquemático o experimental; no ahora",
    },
    {
        "tool": "DNAshapeR / Curves+ / 3DNA / DSSR",
        "category": "forma del ADN",
        "strengths": "parámetros calibrados de surco/roll/twist",
        "limits": "dependencia externa; otra definición de feature",
        "decision": "usar si se necesita precisión; mantener proxies etiquetados",
    },
    {
        "tool": "MACS2 / HOMER / deepTools / IDR",
        "category": "picos ChIP",
        "strengths": "peak calling y control de calidad estándar",
        "limits": "requiere BAM/controles/metadatos",
        "decision": "usar como importador; no reimplementar",
    },
    {
        "tool": "HiC-Pro / cooler / Juicer / Mustache",
        "category": "contactos 3C/Hi-C",
        "strengths": "procesamiento y callers de contactos",
        "limits": "datos y normalización complejos",
        "decision": "usar como importador; aquí solo geometría",
    },
    {
        "tool": "oxDNA / cgDNA / 3SPN2",
        "category": "mecánica del ADN",
        "strengths": "bending/twisting/supercoiling simulados",
        "limits": "otro alcance, cómputo y validación",
        "decision": "módulo aparte; no reimplementar",
    },
)

DECISION = {
    "own": (
        "Mantener el contrato y el prototipo 2D: es pequeño, auditable y "
        "codifica estados/límites que un visor genérico no conoce."
    ),
    "existing": (
        "Para genome browser completo, 3D molecular, forma calibrada, picos "
        "ChIP, contactos Hi-C y mecánica: usar herramientas existentes."
    ),
    "combine": (
        "El camino recomendado es combinar: navegador 2D existente + capa de "
        "topología propia; herramientas externas como productores de tablas."
    ),
    "no_replace": (
        "No reemplazar JBrowse/IGV, Circos, NGL/Mol*, MACS2/HOMER, HiC-Pro "
        "ni oxDNA con código propio."
    ),
}


def run_evaluation() -> dict[str, Any]:
    """Ejecuta la evaluación completa y devuelve un dict serializable."""
    return {
        "loop_geometry": evaluate_loop_geometry(),
        "nap_presence": evaluate_nap_presence(),
        "no_gold_interfaces": evaluate_no_gold_interfaces(),
        "documented_laci": evaluate_documented_laci(),
        "documented_laci_loop": evaluate_documented_laci_loop(),
        "view_claims": evaluate_view_claims(),
        "tool_comparison": list(TOOL_COMPARISON),
        "decision": dict(DECISION),
        "credits": list(VIEW_CREDITS),
    }


def format_markdown(report: dict[str, Any]) -> str:
    """Resumen legible para pegar en documentación o revisar en consola."""
    loop = report["loop_geometry"]
    nap = report["nap_presence"]
    no_gold = report["no_gold_interfaces"]
    laci = report["documented_laci"]
    laci_loop = report["documented_laci_loop"]
    view = report["view_claims"]
    lines = [
        "# Evaluación del visor 2D",
        "",
        "## Geometría de pares (sintético etiquetado)",
        f"- Casos: {loop['n']}",
        f"- TP={loop['tp']} FP={loop['fp']} TN={loop['tn']} "
        f"FN={loop['fn']}",
        f"- accuracy de contrato: {loop['accuracy_contract']}",
        f"- precisión de contrato: {loop['precision_contract']}",
        f"- recall de contrato: {loop['recall_contract']}",
        "",
        "## Presencia de NAPs (sintético)",
        f"- TP={nap['tp']} FP={nap['fp']} TN={nap['tn']} FN={nap['fn']}",
        f"- binding sin tabla: {nap['binding_without_table']}",
        "",
        f"## Interfaces sin gold (status={no_gold['status']})",
        f"- torsión: {no_gold['torsion_rows']} filas, "
        f"{no_gold['torsion_false_candidates']} falsos candidatos",
        f"- roadblock: {no_gold['occupancy_rows']} filas, "
        f"{no_gold['occupancy_false_candidates']} falsos candidatos",
        "",
        "## Caso documentado LacI",
        f"- localizados: {laci['located']}",
        f"- no localizados: {laci['missing']}",
        f"- pasa: {laci['pass']}",
        "",
        "## Caso documentado LacI (loop de literatura)",
        f"- sitios: {laci_loop['sites']}",
        f"- loops: {laci_loop['loops']}",
        f"- pasa: {laci_loop['pass']}",
        "",
        "## Claims del visor",
        f"- pasa: {view['pass']}",
        f"- checks: {view['checks']}",
        "",
        "## Decisión",
    ]
    for key, value in report["decision"].items():
        lines.append(f"- **{key}**: {value}")
    return "\n".join(lines)


if __name__ == "__main__":  # pragma: no cover
    import json
    print(json.dumps(run_evaluation(), ensure_ascii=False, indent=2))
