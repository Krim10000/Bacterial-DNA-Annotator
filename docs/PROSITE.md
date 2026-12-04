# PROSITE local (opcional)

> Escaneo de patrones/motivos PROSITE sin Java ni InterProScan. Instalación
> ligera: `ps_scan` (~0,7 MB) + `prosite.dat` (~25 MB) en `.scratch/prosite/`.

## Instalación

Desde **Avanzado → Plegado local → Herramientas**, o por CLI:

```bash
bash scripts/install_prosite.sh --check
bash scripts/install_prosite.sh --yes
```

El doctor muestra `PROSITE local (motivos/sitios)` con botón de reparación.

## Uso

La herramienta `prosite` se puede marcar junto con las demás en el análisis
por lotes. Devuelve `accession`, nombre, descripción y posiciones.

## Límites

- Solo patrones (no perfiles completos ni InterProScan).
- Un motivo de secuencia **no confirma función, mecanismo ni estructura**.
- Datos de ExPASy; revisar sus condiciones de uso. No se redistribuyen.
- No sustituye Pfam/UniProt; añade motivos finos.

---

_Última modificación: 2026-12-03._
