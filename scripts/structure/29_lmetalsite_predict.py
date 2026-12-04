#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ejecuta LMetalSite local (CPU) sin modificar el código vendorizado.

LMetalSite es CC BY-NC-ND 4.0: este wrapper no altera ni redistribuye el
código; solo carga el módulo, fija ``ProtTrans_path`` en tiempo de ejecución y
activa ``low_cpu_mem_usage`` para reducir el pico de RAM al cargar ProtT5-XL.

Requisitos:
    .scratch/venvs/lmetalsite      (Python 3.8 + torch 1.7.1 + transformers 4.17)
    .scratch/vendor/lmetalsite     (repo oficial)
    .scratch/models/Prot-T5-XL-U50 (config, spiece, pytorch_model.bin)

Uso:
    .scratch/venvs/lmetalsite/bin/python scripts/structure/29_lmetalsite_predict.py \
        --fasta .scratch/lmetalsite_smoke/smoke.fa \
        --out .scratch/lmetalsite_smoke/out \
        --prot-t5 .scratch/models/Prot-T5-XL-U50 \
        --feat-bs 1
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def load_module(script_dir: Path):
    sys.path.insert(0, str(script_dir))
    spec = importlib.util.spec_from_file_location(
        "lmetalsite_predict", script_dir / "LMetalSite_predict.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def patch_low_cpu_mem() -> None:
    """Inyecta ``low_cpu_mem_usage=True`` sin tocar el archivo original."""
    from transformers import T5EncoderModel

    original = T5EncoderModel.from_pretrained.__func__

    @classmethod
    def _patched(cls, *args, **kwargs):
        kwargs.setdefault("low_cpu_mem_usage", True)
        try:
            return original(cls, *args, **kwargs)
        except (TypeError, ImportError, ValueError) as exc:
            print(f"[lmetalsite] low_cpu_mem_usage no disponible: {exc}",
                  file=sys.stderr)
            kwargs.pop("low_cpu_mem_usage", None)
            return original(cls, *args, **kwargs)

    T5EncoderModel.from_pretrained = _patched


def selftest(script_dir: Path) -> str:
    module = load_module(script_dir)
    tmp = ROOT / ".scratch" / "lmetalsite_smoke"
    tmp.mkdir(parents=True, exist_ok=True)
    fasta = tmp / "selftest.fa"
    fasta.write_text(">A\nMKTAYIAKQRQISFVKSHFSRQ\n>B\nMSTNPKPQRK\n",
                     encoding="utf-8")
    info = module.process_fasta(str(fasta))
    assert info not in (-1, 1)
    ids, seqs = info
    assert ids == ["A", "B"] and len(seqs) == 2
    return "lmetalsite wrapper OK"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", type=Path, required=False)
    ap.add_argument("--out", type=Path, required=False)
    ap.add_argument("--lmetalsite-dir", type=Path,
                    default=ROOT / ".scratch" / "vendor" / "lmetalsite" / "script")
    ap.add_argument("--prot-t5", type=Path,
                    default=ROOT / ".scratch" / "models" / "Prot-T5-XL-U50")
    ap.add_argument("--feat-bs", type=int, default=1)
    ap.add_argument("--pred-bs", type=int, default=8)
    ap.add_argument("--gpu", action="store_true")
    ap.add_argument("--threads", type=int, default=1,
                    help="hilos de CPU para torch/OpenMP")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)
    if args.selftest:
        print(selftest(args.lmetalsite_dir))
        return 0
    if not args.fasta or not args.out:
        ap.error("--fasta y --out son obligatorios")

    import os
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = str(max(1, int(args.threads)))
    module = load_module(args.lmetalsite_dir)
    try:
        import torch
        torch.set_num_threads(max(1, int(args.threads)))
    except Exception:  # noqa: BLE001 - torch ya cargado por el modulo
        pass
    module.ProtTrans_path = str(args.prot_t5)
    patch_low_cpu_mem()

    seq_info = module.process_fasta(str(args.fasta))
    if seq_info == -1:
        print("FASTA con formato incorrecto", file=sys.stderr)
        return 1
    if seq_info == 1:
        print("Demasiadas secuencias para LMetalSite", file=sys.stderr)
        return 1

    args.out.mkdir(parents=True, exist_ok=True)
    run_id = args.fasta.stem.replace(" ", "_")
    started = time.time()
    module.main(run_id, seq_info, str(args.out).rstrip("/") + "/",
                args.feat_bs, args.pred_bs, False, args.gpu)
    print(f"[lmetalsite] {len(seq_info[0])} secuencias en "
          f"{time.time() - started:.1f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
