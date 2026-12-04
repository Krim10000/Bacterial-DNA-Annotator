# ESMFold1 local en CPU (Folding Everywhere)

> **Qué es:** backend **opcional** para plegar proteínas de **50–400 aa** en CPU,
> sin GPU, PyTorch ni Python, usando el binario Rust
> [Folding Everywhere](https://github.com/lingxusb/folding-everywhere) y los pesos
> originales de ESMFold1. También alimenta el **análisis local de aminoácidos**
> de la GUI.

## Para qué sirve (y para qué no)

| Sirve | No sirve |
|---|---|
| Plegar una proteína huérfana de 50–200 aa sin GPU | Plegar todo un catálogo o 400 proteomas |
| Trabajo offline una vez descargados los pesos | Sustituir PDB/AlphaFold DB cuando ya hay estructura |
| Analizar composición, pI, GRAVY, hidrofobicidad y pLDDT | Demostrar función, unión o mecanismo |
| Equipos sin PyTorch/GPU | 400 aa interactivo (puede tardar horas y mucha RAM) |

## Instalación

Desde **Avanzado → 🧬 Plegado local (ESMFold1 CPU)**:

1. Aceptar el aviso de términos (pesos ESMFold1 de Meta, uso no comercial, no se
   redistribuyen).
2. Botón **Abrir instalación en terminal (~8,4 GB)**.
3. El script descarga el binario (~1 MB, MIT), verifica su SHA-256 y baja
   `pytorch_model.bin` (~8,4 GB) con reanudación.

Por CLI:

```bash
bash scripts/install_folding_everywhere.sh --check
bash scripts/install_folding_everywhere.sh --yes
bash scripts/install_folding_everywhere.sh --binary-only
```

Todo queda en `.scratch/folding-everywhere/` (ignorado por git); no se
redistribuye. La página **Sistema → Estado** muestra la comprobación
`ESMFold1 CPU (Folding Everywhere)` con botón de instalación.

## Rendimiento medido en este equipo

Secuencia de **98 aa**, 4 núcleos, CPU:

| Métrica | Valor |
|---|---|
| Tiempo | **12 min 46 s** |
| RAM pico | **7,6 GB** |
| pLDDT medio | 57,8 |
| pTM | 0,338 |
| Disco (pesos) | 8,44 GB |

La referencia del proyecto indica ~4,5 min para 76 aa en 4 núcleos; este equipo
es más lento. Estimación orientativa (cuadrática):

- 50 aa → ~3 min
- 98 aa → ~13 min (medido)
- 200 aa → ~50–60 min
- 400 aa → horas y riesgo de RAM

En la GUI, >200 aa exige confirmación explícita. Para 400 aa se recomienda
ejecutarlo en cola y no en una sesión interactiva.

## Uso en la GUI

1. Pega una secuencia o sube un FASTA (se elige una secuencia).
2. **🔎 Analizar aminoácidos** — longitud, masa, pI, GRAVY, aromaticidad,
   inestabilidad, carga a pH 7, composición e hidrofobicidad Kyte-Doolittle.
   No usa red.
3. **🧬 Plegar (ESMFold1 CPU)** — ejecuta el binario y muestra pLDDT medio, pTM,
   tiempo, pLDDT por residuo, descarga del PDB y visor 3D.
4. Los resultados se cachean en `out_fl/esmfold_cpu/<hash>/`.

> **Honestidad:** pLDDT alto = confianza del modelo, no evidencia experimental.
> Un modelo de baja confianza no debe usarse para afirmar función, interfaz o
> mecanismo.

## Licencia y créditos

- **Código Folding Everywhere:** MIT (Bin Shao).
- **Pesos ESMFold1:** © Meta AI / ESM; condiciones propias, incluido uso no
  comercial. No se incluyen en el repositorio ni se redistribuyen.
- Créditos: **Créditos y herramientas** en la GUI, [`CREDITOS.md`](../CREDITOS.md)
  y [`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md).
- Cita el modelo original: Lin Z. et al., *Science* 2023;379:1123-1130.

## Límites conocidos

- Solo Linux x86_64 en el instalador actual (macOS/Windows usan los binarios
  oficiales de Folding Everywhere).
- ESMFold1, no ESMFold2 (30 GB/25 GB RAM no compensa para 50–400 aa).
- El análisis de aminoácidos es descriptivo; no predice función.

---

_Última modificación: 2026-12-02._

## Seguridad de CPU/RAM

- Solo puede haber **un trabajo pesado** (plegado, análisis, convergencia) a la
  vez: `out_fl/.heavy_job.lock` guarda el PID y la GUI rechaza lanzar otro.
- **Workers por defecto = 1** (serie). Los workers >1 paralelizan
  P2Rank/EnzyMM/función y pueden saturar el equipo.
- LMetalSite se fuerza a **1 worker**.
- El plegado ESMFold1 es siempre serial por RAM.
- Si un lock queda obsoleto (PID muerto), se elimina al intentar el siguiente
  trabajo.

---

_Última modificación: 2026-12-03._
