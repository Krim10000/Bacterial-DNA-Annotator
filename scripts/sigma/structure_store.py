#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Acceso reutilizable a estructuras Kaggler/ESMFold y features asociadas.

API:
    store = StructureStore()
    store.get("A0A089QKZ7")        # metadata
    store.read_pdb("A0A089QKZ7")   # texto PDB desde el zip
    store.extract("A0A089QKZ7")    # extrae a cache
    store.features("A0A089QKZ7")   # metadata + ligands/pockets/sites
"""
from __future__ import annotations

import csv
import json
import zipfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CATALOG = ROOT / "data" / "sigma" / "structures" / "kaggler_catalog.tsv"


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class StructureStore:
    def __init__(self, catalog: Path | None = None,
                 kaggler_dir: Path | None = None,
                 cache_dir: Path | None = None) -> None:
        self.catalog_path = catalog or DEFAULT_CATALOG
        self.kaggler_dir = kaggler_dir or ROOT / "data" / "Kaggler"
        self.cache_dir = cache_dir or ROOT / "data" / "sigma" / "structures" / "pdb"
        self._by_acc = {r["accession"]: r for r in _read(self.catalog_path)}
        self._filters = {}
        for r in _read(ROOT / "data" / "metabolism" / "targets" /
                       "FIVE_FILTERS_1000_REVIEW.tsv"):
            if r.get("uniprot") and r["uniprot"] not in self._filters:
                self._filters[r["uniprot"]] = r
        self._alphafill = {}
        for r in _read(ROOT / "data" / "metabolism" / "targets" /
                       "ALPHAFILL_HITS.tsv"):
            if r.get("uniprot"):
                self._alphafill.setdefault(r["uniprot"], []).append(r.get("ligand", ""))
        self._sites = {}
        p = ROOT / "data" / "allostery" / "work" / "uniprot_sites.json"
        if p.exists():
            try:
                for r in json.loads(p.read_text(encoding="utf-8")):
                    if r.get("acc"):
                        self._sites[r["acc"]] = r
            except (OSError, ValueError):
                pass

    def __len__(self) -> int:
        return len(self._by_acc)

    def __contains__(self, acc: str) -> bool:
        return acc in self._by_acc

    def get(self, acc: str) -> dict[str, str] | None:
        return self._by_acc.get(acc)

    def tier(self, acc: str) -> str:
        r = self._by_acc.get(acc)
        return r.get("tier", "?") if r else "?"

    def read_pdb(self, acc: str) -> str | None:
        r = self._by_acc.get(acc)
        if not r:
            return None
        z = self.kaggler_dir / r.get("block", "")
        member = r.get("pdb_member", "")
        if not z.exists() or not member:
            return None
        try:
            with zipfile.ZipFile(z) as zf:
                return zf.read(member).decode("utf-8", "replace")
        except (KeyError, OSError, zipfile.BadZipFile):
            return None

    def extract(self, acc: str) -> Path | None:
        r = self._by_acc.get(acc)
        if not r:
            return None
        out = self.cache_dir / f"{acc}.pdb"
        if out.exists():
            return out
        text = self.read_pdb(acc)
        if text is None:
            return None
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8")
        return out

    def features(self, acc: str) -> dict[str, Any]:
        r = dict(self._by_acc.get(acc, {}))
        f = self._filters.get(acc, {})
        r["alpha_fill_ligands"] = f.get("alphafill_ligands", "")
        r["p2rank_pockets"] = f.get("p2rank_pockets", "")
        r["foldseek_top"] = f.get("foldseek_top", "")
        r["enzymm_templates"] = f.get("enzymm_templates", "")
        if not r["alpha_fill_ligands"]:
            r["alpha_fill_ligands"] = ";".join(
                [x for x in self._alphafill.get(acc, []) if x])
        s = self._sites.get(acc, {})
        r["uniprot_feature_count"] = len(s.get("features", []) or [])
        r["uniprot_feature_types"] = ";".join(
            sorted({x.get("type", "") for x in (s.get("features") or [])}))
        return r

    def tier_members(self, tier: str) -> list[str]:
        return [a for a, r in self._by_acc.items() if r.get("tier") == tier]
