# Auditoría de datos trackeados en Git

> **Generado:** 2026-12-04 por `python -m tools.audit_data_tracking --write docs/DATA_TRACKING_AUDIT.md`.

Este documento es el inventario de qué hay bajo `data/` en Git y qué
política aplica a cada cosa. La regla base: **Git solo guarda código,
documentación y demos pequeños; los datos del catálogo viven fuera**.

## Estado tras la limpieza (2026-12-04)

- `data/` trackeado: **1 archivo** (`data/README.md`); el resto sigue en disco
  pero fuera de Git.
- Archivos trackeados >100 MB fuera de `data/`: **0**.
- Ignorados trackeados: **151**, todos el snapshot curado de `reports/`
  (excepción deliberada del guard; los reportes nuevos siguen ignorados).
- Guard `tools/check_repo_hygiene.py`: ✅ pasa.

### Inventario previo (antes de la limpieza)

El commit de limpieza destrackeó **5.361 archivos ignorados** que seguían en el
índice: **5.192 de `data/` (2.224,9 MB)** y 169 binarios/derivados fuera de
`data/` (Rfam, checkpoints, archivos comprimidos, etc.). Estos eran los datos
que el repo de desarrollo arrastraba desde antes de la política actual.

| categoría | archivos | MB | destino |
|---|---:|---:|---|
| `licencia` | 4 | 763,5 | fuera de Git; GUI de licencias |
| `publico_descargable` | 1.261 | 1.055,2 | fuera de Git; `setup_data`/doctor |
| `generado` | 3.924 | 394,8 | fuera de Git; regenerar con scripts |
| `redistribuible` | 3 | 11,3 | solo demos pequeños; el único que queda es `data/README.md` |
| `desconocido` | 0 | 0,0 | — |

Además había dos archivos >100 MB fuera de `data/`: `Rfam.cm` (314,1 MB) y
`Rfam.cm.i1m` (221,1 MB); ambos derivados de Rfam y por tanto fuera del índice.

## Resumen actual

| categoría | archivos | MB | política |
|---|---:|---:|---|
| `licencia` | 0 | 0.0 | Mantener fuera de Git. La GUI muestra términos, registra la aceptación en out/licenses/acceptances.json y luego descarga o abre el portal (webapp/licenses.py). |
| `publico_descargable` | 0 | 0.0 | Fuera de Git; descargar con setup_data/doctor y verificar checksum. No fragmentar ni redistribuir. |
| `generado` | 0 | 0.0 | Fuera de Git; regenerar con los scripts del pipeline. Nunca commitear derivados. |
| `redistribuible` | 1 | 0.01 | Puede ir en Git si es pequeño y no contiene datos de terceros restringidos. |
| `desconocido` | 0 | 0.0 | Revisar a mano: si es dato derivado/licenciado, sacarlo de Git; si es un demo propio, documentarlo. |

## Detalle por directorio de `data/`

| directorio | archivos | MB | categoría |
|---|---:|---:|---|
| `(raíz)` | 1 | 0.01 | `redistribuible` |

## Política aplicada

- **Licencias:** `webapp/licenses.py` + **Sistema → Estado → 🔗 Bases
  externas con licencia o registro**. La app muestra términos, registra
  la aceptación en `out/licenses/acceptances.json` (fecha y hash del
  texto) y solo entonces descarga o abre el portal. Los datos quedan en
  `data/` local y **no se commitean**.
- **Bases públicas:** `setup_data`/`Sistema → Estado` las descarga con
  sus propios botones; no se fragmentan ni se redistribuyen.
- **Derivados:** se regeneran con `scripts/`/`run_pipeline.sh`.
- **Demos pequeños:** pueden quedarse en Git si no contienen datos de
  terceros restringidos.
- **`reports/`:** snapshot curado que se publica a propósito; el guard lo
  exceptúa del chequeo de «ignorado trackeado». Los reportes nuevos siguen
  ignorados.

## Purga de historia (2026-12-04)

Además de destrackear, se reescribió la historia del repo de desarrollo para
eliminar los blobs de datos y binarios antiguos:

- backup del `.git` original: `../.git_original_backup_de02294` (2,8 GB);
  **eliminado el 2026-12-04** tras verificar el historial nuevo;
- `.git` del repo: **2,8 GB → ~39 MB** (53 MB tras el checkpoint completo del
  árbol); árbol HEAD **170 MiB**;
- commits alcanzables: **~510**; tag `v1.1.4` reescrito;
- 0 blobs >50 MB en la historia alcanzable; 0 rutas de `data/` salvo
  `data/README.md`;
- la reescritura se hizo sobre un clon limpio y luego se cambió el `.git`;
  el árbol de trabajo y los archivos de `data/` **no se tocaron**.

## Cómo se mantiene

```bash
python -m tools.audit_data_tracking --write docs/DATA_TRACKING_AUDIT.md
python tools/check_repo_hygiene.py   # falla si data/ o >100 MB vuelven al índice
```

El guard de higiene corre en `.githooks/pre-commit` (ver
`tools/install_git_hooks.sh`) y en CI.

---

_Última modificación: 2026-12-04._
