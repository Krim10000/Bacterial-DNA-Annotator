"""Traducción de los estados técnicos que se muestran en la interfaz.

Los estados son valores de datos (``assigned``, ``ambiguous``, ``unresolved``,
``novel``…): viven en TSV/JSON y **no se traducen en origen**, porque el
pipeline y las descargas deben conservar el valor técnico. Lo que se traduce es
solo la **etiqueta visible**: tablas, métricas y detalles de la GUI.

Diseño
------
- ``STATUS_LABELS`` es el mapa único ``valor_técnico → {"es", "en", "zh"}``.
- ``status_label(value)`` devuelve la etiqueta del idioma activo. Si el valor
  no está en el mapa (dato nuevo, número, ``None``) devuelve el valor original:
  la interfaz nunca se queda vacía ni inventa una traducción.
- ``translate_status_columns(df, columns)`` devuelve una **copia** del
  DataFrame con las columnas indicadas convertidas a etiqueta visible. Las
  columnas no listadas se conservan; el DataFrame original no se muta. Úsalo
  solo en la copia que se pinta (``st.dataframe``), nunca en el TSV que se
  descarga.

Los valores en español (``asignado``, ``sin resolver``…) y los identificadores
de herramienta (``PDB``, ``P2Rank``) se dejan tal cual: no son estados
técnicos del pipeline.
"""
from __future__ import annotations

from typing import Iterable

import pandas as pd

try:  # importación plana cuando la app corre desde webapp/
    from i18n import get_language
except ImportError:  # pragma: no cover - paquete webapp.*
    from webapp.i18n import get_language

#: Estado técnico → etiqueta visible por idioma.
#: El valor en español es la etiqueta que ve el usuario en la interfaz en
#: español; ``en`` y ``zh`` son sus equivalentes naturales, no una transliteración.
STATUS_LABELS: dict[str, dict[str, str]] = {
    # --- estados de asignación / evidencia -------------------------------
    "assigned": {"es": "asignado", "en": "assigned", "zh": "已分配"},
    "ambiguous": {"es": "ambiguo", "en": "ambiguous", "zh": "含糊"},
    "unresolved": {"es": "sin resolver", "en": "unresolved", "zh": "未解析"},
    "candidate": {"es": "candidato", "en": "candidate", "zh": "候选"},
    "incomplete": {"es": "incompleto", "en": "incomplete", "zh": "不完整"},
    "validated": {"es": "validado", "en": "validated", "zh": "已验证"},
    "consensus": {"es": "consenso", "en": "consensus", "zh": "共识"},
    "novel": {"es": "novedoso", "en": "novel", "zh": "新发现"},
    "anomalous": {"es": "anómalo", "en": "anomalous", "zh": "异常"},
    "documented": {"es": "documentado", "en": "documented", "zh": "已记录"},
    "curated": {"es": "curado", "en": "curated", "zh": "精选"},
    "legacy": {"es": "heredado", "en": "legacy", "zh": "遗留"},
    "partial": {"es": "parcial", "en": "partial", "zh": "部分"},
    "unknown": {"es": "desconocido", "en": "unknown", "zh": "未知"},
    # --- fuerzas y grados ------------------------------------------------
    "strong": {"es": "fuerte", "en": "strong", "zh": "强"},
    "medium": {"es": "medio", "en": "medium", "zh": "中"},
    "moderate": {"es": "moderado", "en": "moderate", "zh": "中等"},
    "weak": {"es": "débil", "en": "weak", "zh": "弱"},
    "low": {"es": "bajo", "en": "low", "zh": "低"},
    "high": {"es": "alto", "en": "high", "zh": "高"},
    # --- sospechas y cobertura ------------------------------------------
    "strong_suspicion": {"es": "sospecha fuerte", "en": "strong suspicion",
                         "zh": "高度怀疑"},
    "weak_suspicion": {"es": "sospecha débil", "en": "weak suspicion",
                       "zh": "低度怀疑"},
    "topology_only": {"es": "solo topología", "en": "topology only",
                      "zh": "仅拓扑"},
    "role_suspected": {"es": "rol sospechado", "en": "suspected role",
                       "zh": "角色疑似"},
    "regulator_missing": {"es": "regulador faltante", "en": "missing regulator",
                          "zh": "缺少调控因子"},
    "no_gold": {"es": "sin gold", "en": "no gold", "zh": "无金标准"},
    "signed_loop_candidate": {"es": "candidato de lazo con signo",
                              "en": "signed loop candidate",
                              "zh": "带符号环候选"},
    "theoretical_candidate": {"es": "candidato teórico",
                              "en": "theoretical candidate",
                              "zh": "理论候选"},
    "theoretical_dbd": {"es": "DBD teórico", "en": "theoretical DBD",
                        "zh": "理论 DBD"},
    "known_ligand_match": {"es": "calce de ligando conocido",
                           "en": "known ligand match",
                           "zh": "已知配体匹配"},
    # --- plantillas ------------------------------------------------------
    "template_complete": {"es": "plantilla completa",
                          "en": "complete template", "zh": "模板完整"},
    "template_partial": {"es": "plantilla parcial",
                         "en": "partial template", "zh": "模板部分"},
    # --- booleanos de datos ---------------------------------------------
    "yes": {"es": "sí", "en": "yes", "zh": "是"},
    "no": {"es": "no", "en": "no", "zh": "否"},
    "present": {"es": "presente", "en": "present", "zh": "存在"},
    "absent": {"es": "ausente", "en": "absent", "zh": "缺失"},
    # --- estados de cobertura / evaluación ------------------------------
    "not_checked": {"es": "sin comprobar", "en": "not checked", "zh": "未核查"},
    "no_data": {"es": "sin datos", "en": "no data", "zh": "无数据"},
    "not_evaluated": {"es": "no evaluado", "en": "not evaluated", "zh": "未评估"},
    "not_evaluable": {"es": "no evaluable", "en": "not evaluable", "zh": "无法评估"},
    "no_evidence": {"es": "sin evidencia", "en": "no evidence", "zh": "无证据"},
    "no_ligand": {"es": "sin ligando", "en": "no ligand", "zh": "无配体"},
    "no_pwm": {"es": "sin PWM", "en": "no PWM", "zh": "无 PWM"},
    "no_hit": {"es": "sin hit", "en": "no hit", "zh": "无命中"},
    "hit": {"es": "hit", "en": "hit", "zh": "命中"},
    "no_template": {"es": "sin plantilla", "en": "no template", "zh": "无模板"},
    "uncharacterized": {"es": "no caracterizada", "en": "uncharacterized",
                        "zh": "未表征"},
    "annotated_homolog": {"es": "homólogo anotado", "en": "annotated homolog",
                          "zh": "已注释同源物"},
    # --- complejos -------------------------------------------------------
    "complex_signature": {"es": "firma curada", "en": "curated signature",
                          "zh": "精选特征"},
    "complex_suspected": {"es": "complejo sospechado",
                          "en": "suspected complex", "zh": "疑似复合体"},
    "complex_candidate": {"es": "complejo candidato",
                          "en": "candidate complex", "zh": "候选复合体"},
    "complex_ambiguous": {"es": "complejo ambiguo", "en": "ambiguous complex",
                          "zh": "含糊复合体"},
    "complex_transfer": {"es": "complejo transferido",
                         "en": "transferred complex", "zh": "转移复合体"},
    "not_evaluated_complex": {"es": "no evaluado", "en": "not evaluated",
                              "zh": "未评估"},
    # --- decisión de la matriz metálica ---------------------------------
    "ready": {"es": "listo", "en": "ready", "zh": "就绪"},
    "heterologous": {"es": "heterólogo", "en": "heterologous", "zh": "异源表达"},
    "review_risk": {"es": "revisar riesgo", "en": "review risk",
                    "zh": "复核风险"},
    "exclude_risk": {"es": "excluir por riesgo", "en": "exclude by risk",
                     "zh": "因风险排除"},
    "exploratory": {"es": "exploratorio", "en": "exploratory", "zh": "探索性"},
    "review": {"es": "revisar", "en": "review", "zh": "复核"},
    "bsl_ge_2": {"es": "BSL≥2", "en": "BSL≥2", "zh": "BSL≥2"},
    # --- estados de origen / anotación ----------------------------------
    "shared": {"es": "compartido", "en": "shared", "zh": "共享"},
    "exclusive": {"es": "exclusivo", "en": "exclusive", "zh": "独有"},
    "provisional": {"es": "provisional", "en": "provisional", "zh": "暂定"},
    "missing": {"es": "faltante", "en": "missing", "zh": "缺失"},
    "complete": {"es": "completo", "en": "complete", "zh": "完整"},
    "ok": {"es": "correcto", "en": "ok", "zh": "正常"},
    "not_available": {"es": "no disponible", "en": "not available", "zh": "不可用"},
    # --- decisiones de revisión manual ----------------------------------
    "pending": {"es": "pendiente", "en": "pending", "zh": "待处理"},
    "reviewed_orientative": {"es": "revisado orientativo",
                             "en": "reviewed (orientative)",
                             "zh": "已复核（参考）"},
    "reviewed_supported": {"es": "revisado apoyado",
                           "en": "reviewed (supported)",
                           "zh": "已复核（有支持）"},
    "conflict": {"es": "conflicto", "en": "conflict", "zh": "冲突"},
    "rejected": {"es": "rechazado", "en": "rejected", "zh": "已拒绝"},
    "needs_validation": {"es": "requiere validación",
                         "en": "needs validation", "zh": "需要验证"},
    "construct_mismatch": {"es": "constructo incorrecto",
                           "en": "construct mismatch", "zh": "构建体不匹配"},
    # --- estados de brechas / mapeo / cierres termodinámicos -------------
    "lineage_specific": {"es": "específico de linaje",
                         "en": "lineage-specific", "zh": "谱系特异"},
    "homolog_strong": {"es": "homólogo fuerte", "en": "strong homolog",
                       "zh": "强同源物"},
    "homolog_weak": {"es": "homólogo débil", "en": "weak homolog",
                     "zh": "弱同源物"},
    "homolog_low": {"es": "homólogo bajo", "en": "low homolog",
                    "zh": "低同源物"},
    "no_homolog": {"es": "sin homólogo", "en": "no homolog", "zh": "无同源物"},
    "no_transport": {"es": "sin transporte", "en": "no transport",
                     "zh": "无转运"},
    "t1_bacterial": {"es": "T1 bacteriano", "en": "bacterial T1", "zh": "细菌 T1"},
    "transport_reaction_only": {"es": "solo reacción de transporte",
                                "en": "transport reaction only",
                                "zh": "仅转运反应"},
    "direction_unspecified": {"es": "dirección sin especificar",
                              "en": "direction unspecified",
                              "zh": "方向未指定"},
    "thermo_forward": {"es": "termo adelante", "en": "thermo forward",
                       "zh": "热力学正向"},
    "thermo_reverse": {"es": "termo reverso", "en": "thermo reverse",
                       "zh": "热力学反向"},
    "thermo_reversible": {"es": "termo reversible", "en": "thermo reversible",
                          "zh": "热力学可逆"},
    "thermo_unknown": {"es": "termo desconocido", "en": "thermo unknown",
                       "zh": "热力学未知"},
    "candidate_thermo_forward": {"es": "candidato termo adelante",
                                 "en": "candidate thermo forward",
                                 "zh": "候选热力学正向"},
    "candidate_thermo_reversible": {"es": "candidato termo reversible",
                                    "en": "candidate thermo reversible",
                                    "zh": "候选热力学可逆"},
    "candidate_thermo_unknown": {"es": "candidato termo desconocido",
                                 "en": "candidate thermo unknown",
                                 "zh": "候选热力学未知"},
    "rejected_thermo_reverse": {"es": "rechazado termo reverso",
                                "en": "rejected thermo reverse",
                                "zh": "已拒绝热力学反向"},
    "accepted_candidate": {"es": "candidato aceptado",
                           "en": "accepted candidate", "zh": "已接受候选"},
    "absent_domain": {"es": "dominio ausente", "en": "absent domain",
                       "zh": "结构域缺失"},
    "domain_absent": {"es": "dominio ausente", "en": "domain absent",
                      "zh": "结构域缺失"},
    "domain_present": {"es": "dominio presente", "en": "domain present",
                       "zh": "结构域存在"},
    "domain_confirmed": {"es": "dominio confirmado", "en": "domain confirmed",
                         "zh": "结构域已确认"},
    "direction_reverse": {"es": "dirección reversa", "en": "reverse direction",
                          "zh": "反向"},
    "evidence_high": {"es": "evidencia alta", "en": "high evidence",
                      "zh": "强证据"},
    "evidence_high_no_rhea": {"es": "evidencia alta sin Rhea",
                              "en": "high evidence without Rhea",
                              "zh": "强证据（无 Rhea）"},
    "expanded_rhea": {"es": "Rhea ampliado", "en": "expanded Rhea",
                      "zh": "扩展 Rhea"},
    "high_priority_homology": {"es": "alta prioridad por homología",
                               "en": "high priority by homology",
                               "zh": "按同源性高优先级"},
    "high_priority_low": {"es": "alta prioridad baja",
                          "en": "low high-priority", "zh": "低优先级"},
    "homology_consumer": {"es": "homología de consumo",
                          "en": "consumer homology", "zh": "消耗型同源"},
    "keep_missing": {"es": "mantener faltante", "en": "keep missing",
                     "zh": "保留缺失"},
    "mapping_alt_ec_supported": {"es": "mapeo alt EC con soporte",
                                 "en": "alt EC mapping supported",
                                 "zh": "替代 EC 映射有支持"},
    "mapping_context_different": {"es": "contexto de mapeo distinto",
                                  "en": "different mapping context",
                                  "zh": "映射背景不同"},
    "mapping_context_no_producer": {"es": "mapeo sin productor",
                                    "en": "mapping without producer",
                                    "zh": "映射无生产者"},
    "transport": {"es": "transporte", "en": "transport", "zh": "转运"},
    "ambiguous_dna": {"es": "ADN ambiguo", "en": "ambiguous DNA",
                      "zh": "模糊 DNA"},
}

#: Alias con otra separación (``strong suspicion`` → ``strong_suspicion``).
_NORMALIZED: dict[str, str] = {}
for _key in STATUS_LABELS:
    _NORMALIZED[_key.lower()] = _key
    _NORMALIZED[_key.lower().replace("_", " ")] = _key
    _NORMALIZED[_key.lower().replace("_", "-")] = _key
del _key


def _lookup(value: str) -> str | None:
    text = str(value).strip()
    if not text:
        return None
    key = _NORMALIZED.get(text.lower())
    if key is None:
        key = _NORMALIZED.get(text.lower().replace(" ", "_"))
    return key


def status_label(value) -> object:
    """Etiqueta visible de un estado técnico en el idioma activo.

    - ``None``/``NaN``/valores no textuales se devuelven sin tocar.
    - Un estado desconocido se devuelve **tal cual** (nunca se inventa).
    """
    if value is None:
        return value
    if isinstance(value, float) and pd.isna(value):
        return value
    if not isinstance(value, str):
        return value
    key = _lookup(value)
    if key is None:
        return value
    labels = STATUS_LABELS[key]
    try:
        lang = get_language()
    except Exception:  # pragma: no cover - sin Streamlit/i18n
        lang = "es"
    return labels.get(lang) or labels.get("es") or value


def status_labels(columns: dict[str, str] | None = None) -> dict[str, str]:
    """Mapa ``valor_original → etiqueta_visible`` para poblar filtros.

    Con ``columns=None`` se traducen todos los estados conocidos.
    """
    keys = list(columns) if columns else list(STATUS_LABELS)
    return {key: str(status_label(key)) for key in keys}


def translate_status_columns(
    df: pd.DataFrame, columns: Iterable[str] | str
) -> pd.DataFrame:
    """Copia del DataFrame con las columnas de estado como etiqueta visible.

    Reglas:
    - devuelve **copia**: nunca muta ``df`` y nunca cambia el TSV descargado;
    - las columnas no listadas (o ausentes) se conservan sin cambio;
    - los valores desconocidos se dejan tal cual.
    """
    if not isinstance(df, pd.DataFrame):
        return df
    if isinstance(columns, str):
        columns = (columns,)
    out = df.copy()
    for column in columns:
        if column not in out.columns:
            continue
        series = out[column]
        if series.dtype == object:
            out[column] = series.map(status_label)
        else:
            # Columnas numéricas/categóricas: solo se tocan si son texto.
            try:
                out[column] = series.map(status_label)
            except (TypeError, ValueError):  # pragma: no cover - defensivo
                pass
    return out
