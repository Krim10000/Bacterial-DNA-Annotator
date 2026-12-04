"""Integridad de las etapas CPU de ``run_pipeline.sh``.

Estas pruebas solo leen texto: no ejecutan la pipeline, ni P2Rank, ni ninguno
de los scripts referenciados. Comprueban que:

- cada etapa CPU está declarada en el ``case`` y en la ayuda;
- la ruta que invoca existe en el repositorio;
- ``sigma_p2rank`` queda acotado a tier A con 4 workers y es reanudable por
  diseño del script (no se comprueba ejecutándolo);
- ``sigma_complex_scores`` exige el directorio de scores por argumento.
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "run_pipeline.sh"
DOC = ROOT / "docs" / "PIPELINE_CPU.md"

#: Etapas CPU que deben existir y el script que cada una invoca.
CPU_STAGES = {
    "sigma_kaggler": "scripts/sigma/99_ingest_kaggler.py",
    "sigma_structures": "scripts/sigma/100_enrich_structures.py",
    "sigma_quaternary": "scripts/sigma/101_quaternary_queue.py",
    "sigma_p2rank": "scripts/sigma/102_p2rank_batch.py",
    "sigma_p2rank_b": "scripts/sigma/102_p2rank_batch.py",
    "sigma_complex_inputs": "scripts/sigma/103_prepare_complex_inputs.py",
    "sigma_complex_scores": "scripts/sigma/104_ingest_complex_scores.py",
    "protein_cost": "scripts/genome/123_protein_cost_stats.py",
}

#: El corte de complejos no está instalado: 103 prepara FASTA y 104 ingiere.
COMPLEX_STAGES = {"sigma_complex_inputs", "sigma_complex_scores"}


def _text() -> str:
    assert PIPELINE.is_file(), "falta run_pipeline.sh"
    return PIPELINE.read_text(encoding="utf-8")


def _usage() -> str:
    """Texto de ayuda impreso cuando no se pasa etapa."""
    text = _text()
    assert 'case "$STAGE" in' in text, "run_pipeline.sh no tiene el case de etapas"
    return text.split('case "$STAGE" in', 1)[0]


def _stage_block(stage: str) -> str:
    """Cuerpo del ``case`` para una etapa, hasta el siguiente patrón."""
    text = _text()
    match = re.search(
        rf"^  {re.escape(stage)}\)(.*?)(?=^  [a-z0-9_*]+\)|^esac)",
        text,
        flags=re.MULTILINE | re.DOTALL,
    )
    assert match, f"falta la etapa '{stage}' en run_pipeline.sh"
    return match.group(1)


def test_cpu_stages_declared_in_case():
    for stage, script in CPU_STAGES.items():
        block = _stage_block(stage)
        assert script in block, (
            f"la etapa {stage} no invoca {script}; bloque:\n{block}")


def test_cpu_stage_scripts_exist():
    missing = [script for script in CPU_STAGES.values()
               if not (ROOT / script).is_file()]
    assert not missing, f"scripts referenciados inexistentes: {missing}"


def test_usage_help_lists_cpu_stages():
    usage = _usage()
    missing = [stage for stage in CPU_STAGES if stage not in usage]
    assert not missing, f"la ayuda de run_pipeline.sh no menciona: {missing}"
    assert "cpu:" in usage, "la ayuda no separa la cadena CPU ('cpu:')"


def test_p2rank_stages_are_bounded_and_resumable():
    # Tier A por defecto: 4 workers, no toda la cola A+B.
    block_a = _stage_block("sigma_p2rank")
    assert re.search(r"--tier\s+A\s+--jobs\s+4", block_a), (
        "sigma_p2rank debe usar --tier A --jobs 4")
    block_b = _stage_block("sigma_p2rank_b")
    assert re.search(r"--tier\s+B\s+--jobs\s+4", block_b), (
        "sigma_p2rank_b debe usar --tier B --jobs 4")

    # El script es reanudable porque conserva los *_predictions.csv; la etapa
    # no debe borrarlos ni forzar --force en la invocación.
    script = (ROOT / CPU_STAGES["sigma_p2rank"]).read_text(encoding="utf-8")
    assert "exists()" in script and "force" in script
    invocation = next(line for line in block_a.splitlines()
                      if line.strip().startswith('"$PY"'))
    assert "--force" not in invocation, (
        f"sigma_p2rank no debe forzar el recálculo: {invocation.strip()}")


def test_complex_scores_requires_an_input_directory():
    block = _stage_block("sigma_complex_scores")
    assert "--input" in block
    assert "$ARG" in block, (
        "sigma_complex_scores debe aceptar el directorio de scores como argumento")
    # Sin argumento debe explicar el uso, no fingir que ingirió scores.
    assert "if [ -z \"$ARG\" ]" in block


def test_every_literal_script_reference_exists():
    references = set(re.findall(
        r"scripts/[A-Za-z0-9_./-]+\.(?:py|sh)", _text()))
    assert references, "run_pipeline.sh no referencia ningún script"
    missing = sorted(ref for ref in references if not (ROOT / ref).is_file())
    assert not missing, f"rutas inexistentes en run_pipeline.sh: {missing}"


def test_pipeline_cpu_doc_documents_the_stages():
    assert DOC.is_file(), "falta docs/PIPELINE_CPU.md"
    doc = DOC.read_text(encoding="utf-8")
    missing = [stage for stage in CPU_STAGES if stage not in doc]
    assert not missing, f"PIPELINE_CPU.md no documenta: {missing}"
    assert "reanudable" in doc.lower()
    for stage in COMPLEX_STAGES:
        assert stage in doc, f"PIPELINE_CPU.md no documenta {stage}"
