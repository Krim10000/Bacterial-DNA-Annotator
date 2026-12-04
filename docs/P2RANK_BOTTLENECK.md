# Cuello de P2Rank en complejos PDB

## Qué pasó

El batch de 35 PDB complejos (ADN/ligando) avanzó solo 13/35 en ~26 min.

Causa:

```text
p2rank es Java
el wrapper usaba subprocess.run(timeout=120)
al timeout mataba el bash, no el JVM
los JVM quedaban huérfanos
se acumularon procesos
load average llegó a ~58
```

No fue descarga ni etiquetas: fue el detector.

## Por qué P2Rank tarda más aquí

- complejos con varias cadenas;
- ADN/ARN;
- ligandos/heteroátomos;
- Pocket detection sobre más átomos;
- 2 workers compitiendo.

## Corrección

`scripts/structure/29_pocket_features_batch.py` ahora usa:

```text
Popen(start_new_session=True)
timeout
os.killpg(SIGKILL)
```

Así no deja JVM huérfano.

## Estado

```text
batch detenido en 13/35
sin pdb_site_pocket_features_expanded.tsv final
```

## Regla

No relanzar el batch hasta que:

1. la carga del host baje;
2. se use 1 worker;
3. el runner con grupo de procesos esté activo;
4. se verifique que no queden JVM.

---

_Última modificación: 2026-11-27._
