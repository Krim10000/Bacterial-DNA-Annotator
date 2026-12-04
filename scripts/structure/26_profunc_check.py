#!/usr/bin/env python3
"""Comprueba disponibilidad de ProFunc sin enviar datos."""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "webapp"))

from profunc_adapter import check_availability  # noqa: E402

if __name__ == "__main__":
    print(json.dumps(check_availability().as_dict(), indent=2, ensure_ascii=False))
