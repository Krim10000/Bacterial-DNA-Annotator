# CPU saturada: alerta, diagnóstico y recuperación

> **Uso:** cuando el agente va a lanzar P2Rank/HMMER/Foldseek/benchmarks, o
> cuando una corrida se vuelve anormalmente lenta.
>
> **Regla de oro:** si la CPU está saturada, **no lanzar otro job pesado**.
> Primero avisar al usuario con métricas y esperar instrucción.

---

## 1. Cuándo se considera saturada

| Señal | Umbral | Lectura |
|---|---|---|
| `load average` 1 min | ≥ `nproc` | carga alta |
| `load average` 1 min | ≥ `2 × nproc` | saturada |
| `load average` 1 min | ≥ `4 × nproc` | severa |
| `%idle` | **< 10 %** | casi sin CPU libre |
| PSI `some avg10` | **> 50 %** | tareas esperando CPU |
| `%nice` | > 50 % | jobs de baja prioridad, pero muchos |

No alcanza con `load`: puede haber I/O. Cruzar con `%idle` y `/proc/pressure/cpu`.

En este equipo:

```text
nproc = 8
load > 8  → alta
load > 16 → saturada
load > 32 → severa
```

---

## 2. Alerta que debe dar el agente

Formato obligatorio:

```text
⚠️ CPU saturada: no lanzo más jobs pesados.

- load: 41.5 / 41.9 / 40.8 (8 cores)
- CPU: usr 42 % · nice 52 % · idle 0.1 %
- PSI some: 71 %
- Jobs nuestros visibles: P2Rank A (2 workers)
- Procesos ajenos probables: navegador, benchmark

Opciones:
1. Esperar a que termine el job actual.
2. Bajar a 1 worker.
3. Pausar/matar P2Rank y relanzar con --missing.
```

El agente **no debe**:

- lanzar otro `102_p2rank_batch.py`;
- lanzar HMMER/Foldseek completos;
- matar procesos sin identificar;
- matar `systemd`, `Xorg`, `gnome-shell`, `pipewire`, `dbus`.

---

## 3. Diagnóstico paso a paso

### 3.1 Métricas base

```bash
uptime
nproc
mpstat 1 3
cat /proc/pressure/cpu
```

### 3.2 Procesos del host

**Importante:** el sandbox del agente usa `bwrap --unshare-pid`; dentro solo
ve `bwrap`, `bash` y `ps`. Para ver los procesos reales hay que correr esto
en una terminal normal del host:

```bash
ps -eo pid,ppid,ni,pcpu,pmem,etime,cmd --sort=-pcpu | head -30
```

o:

```bash
top -b -n1 | head -40
```

### 3.3 P2Rank

```bash
pgrep -af '102_p2rank_batch|cz.siret.prank.program.Main predict'
```

Si hay varios Java sobre el mismo PDB:

```text
Q9ZJZ2, Q9ZKG7, Q9ZL98...
```

hay duplicados.

### 3.4 Padres que respawnean

```bash
ps -eo pid,ppid,cmd | grep -E 'p2rank|102_p2rank' | grep -v grep
```

Si matás solo los Java, el padre puede relanzarlos.

### 3.5 Navegadores y otros

```bash
ps -eo pid,ni,pcpu,pmem,etime,cmd --sort=-pcpu | grep -Ei 'firefox|librewolf|chrome|electron|jupyter|enzymm|foldseek|hmmsearch'
```

---

## 4. Acciones seguras

### 4.1 P2Rank: primero el batch, después los Java

```bash
pkill -f '102_p2rank_batch.py'
pkill -f 'cz.siret.prank.program.Main predict'
```

Verificar:

```bash
pgrep -af '102_p2rank_batch|cz.siret.prank'
```

Si sigue apareciendo Java, hay un padre vivo; matar el PPID correspondiente.

### 4.2 Relanzar con baja prioridad

```bash
cd /home/camilo/Documentos/GitHub/DNA_TOKEN_BAC/dna_poc

nice -n 19 ionice -c3 \
  .venv/bin/python scripts/sigma/102_p2rank_batch.py \
  --tier B --jobs 1 --missing
```

### 4.3 Bajar workers

De `--jobs 8` a `--jobs 1` o `2`. `nice` baja prioridad, pero **no limita
cuántos workers corren**.

### 4.4 Navegadores

Cerrar pestañas/ventanas que no se usen. No cerrar:

- `Xorg`;
- `xfwm4`;
- `pulseaudio`;
- `systemd`;
- `node dsh web` si se está usando el GUI.

---

## 5. Prevención

1. Un solo batch por tier: el lock `.tier_X.lock` lo impide.
2. No lanzar dos `--missing` en paralelo.
3. `--jobs 1` o `2` para CPU compartida.
4. `nice -n 19` + `ionice -c3`.
5. No correr HMMER/Foldseek completos junto con P2Rank.
6. Chequear CPU antes de cada job pesado.
7. Dejar logs y comandos en el reporte.

---

## 6. Checklist del agente

Antes de lanzar un job pesado:

- [ ] `uptime` y `nproc`
- [ ] `%idle` y PSI
- [ ] `pgrep` de P2Rank/HMMER/Foldseek
- [ ] ¿hay duplicados?
- [ ] ¿hay navegador/benchmark ajeno?
- [ ] ¿el usuario autorizó más carga?

Si hay saturación:

- [ ] avisar con métricas
- [ ] no lanzar otro job
- [ ] proponer esperar, bajar workers o pausar
- [ ] esperar respuesta

---

## 7. Frase

**CPU saturada no es “va lento”: es un estado que hay que medir, avisar y
resolver antes de lanzar más trabajos. El agente no mata procesos a ciegas;
primero identifica duplicados, padres que respawnean y procesos ajenos.**

---

_Última modificación: 2026-11-26._
