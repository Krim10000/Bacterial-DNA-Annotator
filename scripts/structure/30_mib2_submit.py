#!/usr/bin/env python3
"""MIB2 (Metal Ion-Binding site prediction) submission + review driver.

Context
-------
Independent contrast to BioMetAll / LMetalSite for the sigma pocket validation
set (18 cases: 9 positives with AlphaFill metal, 9 controls without AlphaFill
metal but with a BioMetAll site).  The structures are local AlphaFold /
ColabFold models (no PDB ID), so the PDB file is uploaded instead of a PDB id.

Server facts (verified 2026-11-27 against the live MIB2 HTML/JS and responses)
-----------------------------------------------------------------------------
* form            : https://combio.life.nctu.edu.tw/MIB2/
* submit endpoint : POST multipart  https://combio.life.nctu.edu.tw/MIB2/structure
                    fields: id (empty), f (PDB file), chain, uniprot (empty),
                            email (empty -> server stores "none", no CAPTCHA),
                            task_name, metal[] (repeated, 18 ions)
                    -> JSON {status, message, name, job_id, task_name, chain,
                             sequence, email, metal, secret}
                    job_id = 32 hex chars + a letter, 33 chars total.
* the job does NOT start until a second POST goes to
  /MIB2/structure/bg with {secret}; it answers {"status":true,"msg":...}
* results landing page GET /MIB2/results/<job_id> is only a lookup form
  (prefilled input); the real document is
  GET /MIB2/structure/<job_id>          -> "This job is still running..." until done
  GET /MIB2/structure/<job_id>?m=<ion>  -> one ion at a time (default Ca2+, m=0)
  ion ids are the same checkbox values used at submission time
  (0 Ca, 1 Cu, 2 Fe3+, 3 Mg, 4 Mn, 5 Zn, 8 Cd, 9 Fe2+, 10 Ni, 11 Hg, 12 Co,
   13 Cu+, 14 Au+, 15 Ba, 17 Pb, 18 Pt, 20 Sm, 21 Sr).
* the finished page carries a "Binding Residues" table
  (No. | Binding Residues | Template | Score | Show/DL) plus a per-residue
  score table.  Residues look like "90D , 91E" (number + chain letter).
* POST /MIB2/structure/check (task_id, output_metal) long-polls / hangs
  (>60 s, 0 bytes), so this driver just GETs the result pages.

Usage
-----
    python3 scripts/structure/30_mib2_submit.py register O32133 \
        --job-id <id> --submitted-at 2026-11-27T14:29:38-03:00
    python3 scripts/structure/30_mib2_submit.py submit --interval 750
    python3 scripts/structure/30_mib2_submit.py review --min-age-hours 5
    python3 scripts/structure/30_mib2_submit.py all --interval 750 \
        --review-delay 18000          # 18 submissions, wait 5 h, then review

State / outputs
---------------
    data/sigma/structures/mib2_jobs.tsv      accession,role,submitted_at,... per submit
    data/sigma/structures/mib2_results.tsv   one summary row per accession
    data/sigma/structures/mib2_sites.tsv     long format: one row per predicted site
    data/sigma/literature/mib2/<acc>_submit.html   raw POST response
    data/sigma/literature/mib2/<acc>_bg.json       job-start response
    data/sigma/literature/mib2/<acc>_results.html  default (Ca2+) result page
    data/sigma/literature/mib2/<acc>_results_m<ion>.html   per-ion result page
    data/sigma/literature/mib2/<acc>_results_tables.json   parsed tables
    data/sigma/literature/mib2/mib2_state.json     heartbeat/phase state

Only new files are written; no project table or code is modified.
"""

from __future__ import annotations

import argparse
import csv
import html as html_mod
import json
import re
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path
from typing import Any

try:
    import requests
except ImportError:  # pragma: no cover
    sys.exit("requests is required (python3 -m pip install requests)")

ROOT = Path(__file__).resolve().parents[2]
PDB_DIR = ROOT / "data/sigma/structures/pdb"
LIT_DIR = ROOT / "data/sigma/literature/mib2"
JOBS_TSV = ROOT / "data/sigma/structures/mib2_jobs.tsv"
RESULTS_TSV = ROOT / "data/sigma/structures/mib2_results.tsv"
SITES_TSV = ROOT / "data/sigma/structures/mib2_sites.tsv"
STATE_JSON = LIT_DIR / "mib2_state.json"

BASE = "https://combio.life.nctu.edu.tw/MIB2"
SUBMIT_URL = f"{BASE}/structure"
BG_URL = f"{BASE}/structure/bg"
RESULT_URL = f"{BASE}/structure"          # /structure/<job_id>
LOOKUP_URL = f"{BASE}/results"            # /results/<job_id> (lookup form only)

UA = ("Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) "
      "Chrome/120.0 Safari/537.36 dna_poc-mib2/1.0")

# 18 metal ions offered by the MIB2 form (checkbox values).
METALS = ["0", "1", "2", "3", "4", "5", "8", "9", "10", "11",
          "12", "13", "14", "15", "17", "18", "20", "21"]

# icon id -> label used by the MIB2 result page selector
ION_NAMES = {"0": "Ca2+", "1": "Cu2+", "2": "Fe3+", "3": "Mg2+", "4": "Mn2+",
             "5": "Zn2+", "8": "Cd2+", "9": "Fe2+", "10": "Ni2+", "11": "Hg2+",
             "12": "Co2+", "13": "Cu+", "14": "Au+", "15": "Ba2+", "17": "Pb2+",
             "18": "Pt2+", "20": "Sm3+", "21": "Sr2+"}

# sigma validation set: 9 AlphaFill-metal positives + 9 no-metal controls.
CASES: list[tuple[str, str]] = [
    ("O32133", "positive"),
    ("P0AAW3", "positive"),
    ("P38423", "positive"),
    ("Q60344", "positive"),
    ("O35045", "positive"),
    ("Q4L3L8", "positive"),
    ("O51044", "positive"),
    ("P94396", "positive"),
    ("Q99342", "positive"),
    ("P9WKQ4", "control"),
    ("Q60348", "control"),
    ("Q57597", "control"),
    ("Q58769", "control"),
    ("P40982", "control"),
    ("P77318", "control"),
    ("P9WLT2", "control"),
    ("Q9ZFU6", "control"),
    ("P67700", "control"),
]

JOBS_COLS = ["accession", "role", "submitted_at", "http_status", "job_id",
             "result_url", "status", "notes"]
RESULTS_COLS = ["accession", "role", "job_id", "result_url", "checked_at",
                "state", "n_metals", "metals", "n_sites", "sites", "notes"]
SITES_COLS = ["accession", "role", "job_id", "ion_id", "ion", "site_rank",
              "n_residues", "residues", "template", "score", "source_page"]

METAL_NAMES = ["Ca", "Cu", "Fe", "Mg", "Mn", "Zn", "Cd", "Ni", "Hg", "Co",
               "Au", "Ba", "Pb", "Pt", "Sm", "Sr"]


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def now_local() -> str:
    """ISO-8601 local timestamp with offset (readable provenance)."""
    return datetime.now().astimezone().isoformat(timespec="seconds")


def parse_ts(ts: str) -> datetime | None:
    try:
        return datetime.fromisoformat(ts)
    except (TypeError, ValueError):
        return None


def log(msg: str) -> None:
    print(f"[{now_local()}] {msg}", flush=True)


def write_state(**kw: Any) -> None:
    LIT_DIR.mkdir(parents=True, exist_ok=True)
    STATE_JSON.write_text(json.dumps({"updated_at": now_local(), **kw},
                                     ensure_ascii=False, indent=2) + "\n",
                          encoding="utf-8")


def read_jobs() -> list[dict[str, str]]:
    if not JOBS_TSV.exists():
        return []
    with JOBS_TSV.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, cols: list[str], rows: list[dict[str, str]],
              sort_key: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tsv.tmp")
    order = {a: i for i, (a, _) in enumerate(CASES)}
    if sort_key == ["accession"]:
        rows = sorted(rows, key=lambda r: (order.get(r.get("accession", ""), 999),
                                           r.get("ion_id", "")))
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (r.get(k) or "") for k in cols})
    tmp.replace(path)


def append_job(row: dict[str, str]) -> None:
    rows = read_jobs()
    # one row per accession: replace an earlier attempt if present
    rows = [r for r in rows if r.get("accession") != row["accession"]]
    rows.append(row)
    write_tsv(JOBS_TSV, JOBS_COLS, rows, sort_key=["accession"])


def session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": UA})
    return s


# --------------------------------------------------------------------------- #
# submission
# --------------------------------------------------------------------------- #
def submit_one(s: requests.Session, acc: str, timeout: int = 600) -> dict[str, str]:
    """POST one PDB to MIB2 and start the job.  Returns a jobs-TSV row."""
    pdb = PDB_DIR / f"{acc}.pdb"
    row = {"accession": acc, "role": dict(CASES).get(acc, ""),
           "submitted_at": now_local(), "http_status": "", "job_id": "",
           "result_url": "", "status": "", "notes": ""}
    if not pdb.is_file():
        row.update(status="error", notes=f"missing PDB {pdb}")
        return row

    payload = [("id", ""), ("chain", "A"), ("uniprot", ""), ("email", ""),
               ("task_name", acc)]
    payload += [("metal[]", m) for m in METALS]

    raw = b""
    status_code = ""
    last_err = ""
    for attempt in range(1, 4):
        try:
            with pdb.open("rb") as fh:
                r = s.post(SUBMIT_URL, data=payload,
                           files={"f": (pdb.name, fh, "chemical/x-pdb")},
                           timeout=timeout, allow_redirects=True)
            status_code = str(r.status_code)
            raw = r.content
            (LIT_DIR / f"{acc}_submit.html").write_bytes(raw)
            if r.status_code >= 500:
                raise RuntimeError(f"HTTP {r.status_code}")
            break
        except Exception as exc:  # network / 5xx -> retry
            last_err = repr(exc)
            log(f"[{acc}] submit attempt {attempt} failed: {last_err}")
            if attempt < 3:
                time.sleep(60 * attempt)
    else:
        row.update(http_status=status_code, status="error",
                   notes=f"submit failed after 3 attempts: {last_err}")
        return row

    try:
        res = json.loads(raw.decode("utf-8", "replace"))
    except ValueError:
        row.update(http_status=status_code, status="error",
                   notes=f"non-JSON response: {raw[:400]!r}")
        return row

    if not res.get("status"):
        msg = str(res.get("emsg") or res.get("message") or res)[:500]
        row.update(http_status=status_code, status="rejected",
                   notes=f"server rejected: {msg}")
        return row

    job_id = str(res.get("job_id") or "")
    secret = str(res.get("secret") or "")
    notes = []
    if res.get("name"):
        notes.append(f"server_file={res['name']}")
    if res.get("email"):
        notes.append(f"email_field={res['email']}")

    # The prediction only starts after this second call.
    bg_msg = ""
    if secret:
        try:
            rb = s.post(BG_URL, data={"secret": secret}, timeout=timeout)
            bg_txt = rb.text
            (LIT_DIR / f"{acc}_bg.json").write_text(bg_txt, encoding="utf-8")
            try:
                bg = json.loads(bg_txt)
                bg_msg = str(bg.get("msg") or bg.get("emsg") or "")
            except ValueError:
                bg_msg = bg_txt[:200]
        except Exception as exc:
            bg_msg = f"bg call failed: {exc!r}"
    else:
        bg_msg = "no secret returned -> job not started"
    notes.append(f"bg={bg_msg}")

    ok = bool(job_id) and secret and "Submit" in bg_msg
    row.update(
        http_status=status_code,
        job_id=job_id,
        result_url=f"{RESULT_URL}/{job_id}",
        status="submitted" if ok else "submitted_unconfirmed",
        notes="; ".join(n for n in notes if n),
    )
    return row


def cmd_submit(args: argparse.Namespace) -> int:
    LIT_DIR.mkdir(parents=True, exist_ok=True)
    s = session()
    rows = read_jobs()
    done = {r["accession"] for r in rows if r.get("job_id")}
    pending = [(a, role) for a, role in CASES if a not in done]
    log(f"submit phase: {len(done)} already registered, {len(pending)} pending")

    consecutive = 0
    for idx, (acc, _role) in enumerate(pending):
        # spacing measured from the previous submission on disk, so re-starts
        # never crowd the server
        prev = [parse_ts(r["submitted_at"]) for r in read_jobs()
                if r.get("submitted_at")]
        prev = [p for p in prev if p is not None]
        if prev:
            due = max(prev) + timedelta(seconds=args.interval)
            wait = (due - datetime.now().astimezone()).total_seconds()
            if wait > 0:
                log(f"sleeping {wait / 60:.1f} min before {acc} "
                    f"(interval {args.interval}s)")
                write_state(phase="submit", status="sleeping",
                            next_accession=acc, next_due=due.isoformat())
                time.sleep(wait)

        log(f"submitting {acc} ({idx + 1}/{len(pending)})")
        write_state(phase="submit", status="posting", next_accession=acc)
        row = submit_one(s, acc)
        append_job(row)
        log(f"[{acc}] http={row['http_status']} job_id={row['job_id']} "
            f"status={row['status']} notes={row['notes'][:160]}")

        if row["status"] in ("rejected", "error"):
            # N systemic failures in a row (bad form, e-mail required, captcha,
            # service down) -> stop instead of hammering the server.
            consecutive += 1
            if consecutive >= args.max_consecutive_errors:
                log("aborting submit phase: "
                    f"{consecutive} consecutive rejections/errors")
                write_state(phase="submit", status="aborted",
                            error=row["notes"])
                return 2
        else:
            consecutive = 0

    write_state(phase="submit", status="done", submitted=len(read_jobs()))
    return 0


def cmd_register(args: argparse.Namespace) -> int:
    """Record a submission made manually (e.g. the smoke-test query)."""
    acc = args.accession
    row = {"accession": acc, "role": dict(CASES).get(acc, ""),
           "submitted_at": args.submitted_at, "http_status": args.http_status,
           "job_id": args.job_id, "result_url": f"{RESULT_URL}/{args.job_id}",
           "status": args.status, "notes": args.notes}
    append_job(row)
    log(f"registered {acc} job_id={row['job_id']} at {row['submitted_at']}")
    return 0


# --------------------------------------------------------------------------- #
# review: parse MIB2 result pages
# --------------------------------------------------------------------------- #
_TAG = re.compile(r"<[^>]+>")
_WS = re.compile(r"\s+")


def cell_text(fragment: str) -> str:
    txt = _TAG.sub(" ", fragment)
    txt = html_mod.unescape(txt).replace("\xa0", " ")
    return _WS.sub(" ", txt).strip()


def parse_tables(html: str) -> list[dict[str, Any]]:
    tables = []
    for t_i, t in enumerate(re.findall(r"<table[^>]*>(.*?)</table>", html,
                                       flags=re.S | re.I)):
        rows = []
        for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", t, flags=re.S | re.I):
            cells = [cell_text(c) for c in
                     re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr,
                                flags=re.S | re.I)]
            cells = [c for c in cells if c != ""]
            if cells:
                rows.append(cells)
        if rows:
            tables.append({"table": t_i, "rows": rows})
    return tables


def page_state(html: str, tables: list[dict[str, Any]]) -> str:
    low = _TAG.sub(" ", html).lower()
    if "still running" in low or "job is running" in low:
        return "running"
    if tables:
        return "done"
    for bad in ("not found", "expired", "error", "failed", "no result"):
        if bad in low:
            return "error"
    return "unknown"


def ion_map(html: str) -> dict[str, str]:
    """ion id -> label, taken from the result-page selector (val="0" ...)."""
    out: dict[str, str] = {}
    for attr, label in re.findall(
            r'<option[^>]*(?:val|value)="(\d+)"[^>]*>(.*?)</option>',
            html, flags=re.S | re.I):
        out[attr] = cell_text(label).replace(" ", "")
    return out or dict(ION_NAMES)


def find_sites_table(tables: list[dict[str, Any]]) -> tuple[list[str], list[list[str]]]:
    """Return (header, rows) of the 'Binding Residues' table, if present."""
    for t in tables:
        rows = t["rows"]
        if not rows:
            continue
        head = " ".join(rows[0]).lower()
        if "binding residue" in head or ("residue" in head and "score" in head
                                         and "template" in head):
            return rows[0], rows[1:]
    return [], []


RES_TOKEN = re.compile(r"(\d{1,4})\s*([A-Za-z])?(?![0-9])")


def parse_residues(cell: str) -> list[str]:
    """'90D , 91E' -> ['90D', '91E']; 'A:90' -> ['A:90']."""
    cell = cell.replace("\xa0", " ").strip()
    out: list[str] = []
    for part in re.split(r"[,;/\s]+", cell):
        part = part.strip().strip(".")
        if not part:
            continue
        m = re.fullmatch(r"([A-Za-z])?[:\-]?(\d{1,4})([A-Za-z])?", part)
        if not m:
            continue
        if m.group(1) and not m.group(3):
            out.append(f"{m.group(1)}:{m.group(2)}")
        elif m.group(3):
            out.append(f"{m.group(2)}{m.group(3)}")
        else:
            out.append(m.group(2))
    return out


def site_rows_of(tables: list[dict[str, Any]]) -> list[list[str]]:
    """Rows shaped like the 'Binding Residues' table.

    The finished page splits header and body in two tables and the columns are
    No. | Binding Residues | Template | Score | Show/DL, e.g.
    ['1', '90D , 91E', '4dskA0', '3.194', '0 / D -->'].
    """
    rows_out: list[list[str]] = []
    for t in tables:
        for r in t["rows"]:
            if len(r) < 4:
                continue
            if not r[0].strip().isdigit():
                continue
            if not any(h in " ".join(r).lower()
                       for h in ("binding residue", "template", "score")):
                pass
            if not parse_residues(r[1]):
                continue
            if not re.fullmatch(r"[-+]?\d+(\.\d+)?", r[-2].strip() or "x"):
                continue
            rows_out.append(r)
    return rows_out


def parse_ion_page(html: str) -> dict[str, Any]:
    """Parse one ?m=<ion> result page."""
    tables = parse_tables(html)
    state = page_state(html, tables)
    sites: list[dict[str, str]] = []
    for r in site_rows_of(tables):
        res = parse_residues(r[1])
        if not res:
            continue
        sites.append({
            "site_rank": r[0].strip(),
            "residues": ",".join(res),
            "n_residues": str(len(res)),
            "template": r[2],
            "score": r[3] if len(r) > 3 else "",
        })
    # metal label: heading "Ca 2+ binding sites prediction results" or selector
    m = re.search(r"([A-Z][a-z]?)\s*(\d?\+?)\s*binding sites prediction",
                  _TAG.sub(" ", html))
    label = f"{m.group(1)}{m.group(2)}" if m else ""
    if not label:
        m2 = re.search(r'<option[^>]*(?:val|value)="\d+"[^>]*selected[^>]*>'
                       r'(.*?)</option>', html, flags=re.S | re.I)
        label = cell_text(m2.group(1)).replace(" ", "") if m2 else ""
    return {"state": state, "tables": tables, "sites": sites, "label": label}


def fetch(s: requests.Session, url: str, dest: Path,
          timeout: int = 180) -> tuple[str, str]:
    """GET url -> (status, error).  Writes the body to dest."""
    last = ""
    for attempt in range(1, 4):
        try:
            r = s.get(url, timeout=timeout)
            dest.write_bytes(r.content)
            return str(r.status_code), ""
        except Exception as exc:
            last = repr(exc)
            log(f"GET {url} attempt {attempt} failed: {last}")
            time.sleep(20 * attempt)
    dest.write_text("")
    return "", last


def review_one(s: requests.Session, row: dict[str, str],
               ion_ids: list[str]) -> tuple[dict[str, str], list[dict[str, str]]]:
    acc = row["accession"]
    job_id = row.get("job_id", "")
    url = row.get("result_url") or f"{RESULT_URL}/{job_id}"
    res = {"accession": acc, "role": row.get("role", ""), "job_id": job_id,
           "result_url": url, "checked_at": now_local(), "state": "",
           "n_metals": "0", "metals": "", "n_sites": "0", "sites": "",
           "notes": ""}
    if not job_id:
        res.update(state="no_job", notes="no job_id registered")
        return res, []

    dest = LIT_DIR / f"{acc}_results.html"
    code, err = fetch(s, url, dest)
    if not code:
        res.update(state="fetch_error", notes=f"GET failed: {err}")
        return res, []

    html = dest.read_text(encoding="utf-8", errors="replace")
    state = page_state(html, parse_tables(html))
    if state != "done":
        res.update(state=state,
                   notes=f"http={code}; result page not ready; lookup={LOOKUP_URL}/{job_id}")
        return res, []

    ions = ion_map(html)
    # MIB2 runs ions sequentially: one job can be finished for Ca/Cu/Fe3+ while
    # the remaining ions still answer "This job is still running...".  Mirror
    # every requested ion and mark the case partial until all are resolved.
    order = [i for i in ion_ids if i in ions]
    order += [i for i in ions if i not in order]
    site_rows: list[dict[str, str]] = []
    per_metal: dict[str, list[dict[str, str]]] = {}
    pending_ions: list[str] = []
    all_tables: dict[str, Any] = {"accession": acc, "job_id": job_id,
                                  "fetched_at": res["checked_at"], "ions": {}}
    for ion_id in order:
        page = LIT_DIR / f"{acc}_results_m{ion_id}.html"
        code_i, err_i = fetch(s, f"{url}?m={ion_id}", page)
        if not code_i:
            per_metal[ion_id] = []
            pending_ions.append(ions.get(ion_id, ion_id))
            continue
        info = parse_ion_page(page.read_text(encoding="utf-8", errors="replace"))
        if info["state"] == "running":
            pending_ions.append(ions.get(ion_id, ion_id))
            per_metal[ion_id] = []
            continue
        ion = info["label"] or ions.get(ion_id, "")
        per_metal[ion_id] = info["sites"]
        all_tables["ions"][ion_id] = {"ion": ion, "state": info["state"],
                                      "tables": info["tables"]}
        for st in info["sites"]:
            site_rows.append({"accession": acc, "role": row.get("role", ""),
                              "job_id": job_id, "ion_id": ion_id, "ion": ion,
                              "site_rank": st["site_rank"],
                              "n_residues": st["n_residues"],
                              "residues": st["residues"],
                              "template": st["template"],
                              "score": st["score"],
                              "source_page": f"{url}?m={ion_id}"})
        time.sleep(1)

    with_metals = [(i, ions.get(i, "")) for i, v in per_metal.items() if v]
    n_sites = len(site_rows)
    metals_txt = ",".join(m for _i, m in with_metals)
    state_final = "partial" if pending_ions else "done"
    res.update(
        state=state_final,
        n_metals=str(len(with_metals)),
        metals=metals_txt,
        n_sites=str(n_sites),
        sites=f"{len(with_metals)} ions; see mib2_sites.tsv",
        notes=(f"http={code}; ions_queried={len(order)}; "
               f"pending_ions={','.join(pending_ions)}; "
               f"lookup={LOOKUP_URL}/{job_id}"),
    )
    (LIT_DIR / f"{acc}_results_tables.json").write_text(
        json.dumps(all_tables, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    return res, site_rows


def cmd_review(args: argparse.Namespace) -> int:
    LIT_DIR.mkdir(parents=True, exist_ok=True)
    s = session()
    jobs = read_jobs()
    if args.only:
        jobs = [j for j in jobs if j["accession"] in set(args.only)]
    if not jobs:
        log("review: no jobs registered yet")
        return 0

    if args.min_age_hours > 0:
        stamps = [parse_ts(r["submitted_at"]) for r in jobs]
        stamps = [t for t in stamps if t]
        if stamps:
            due = max(stamps) + timedelta(hours=args.min_age_hours)
            wait = (due - datetime.now().astimezone()).total_seconds()
            if wait > 0:
                log(f"review: sleeping {wait / 3600:.2f} h until {due.isoformat()}")
                write_state(phase="review", status="waiting",
                            review_due=due.isoformat())
                time.sleep(wait)

    results: list[dict[str, str]] = []
    sites: list[dict[str, str]] = []
    for rnd in range(1, args.review_rounds + 1):
        results, sites = [], []
        settled = 0
        for row in jobs:
            log(f"review r{rnd}: {row['accession']} {row.get('job_id', '')}")
            r, srows = review_one(s, row, METALS)
            results.append(r)
            sites.extend(srows)
            if r["state"] in ("done", "error", "fetch_error", "no_job"):
                settled += 1
            write_tsv(RESULTS_TSV, RESULTS_COLS, results, sort_key=["accession"])
            write_tsv(SITES_TSV, SITES_COLS, sites, sort_key=["accession"])
            time.sleep(5)
        log(f"review r{rnd}: {settled}/{len(jobs)} settled, "
            f"{len(sites)} site rows")
        write_state(phase="review", status="round", round=rnd,
                    settled=settled, total=len(jobs))
        if settled >= len(jobs) or rnd == args.review_rounds:
            break
        time.sleep(args.review_retry_delay)

    write_state(phase="review", status="done", rounds=rnd)
    return 0


def cmd_all(args: argparse.Namespace) -> int:
    rc = cmd_submit(args)
    if rc != 0:
        log(f"submit phase returned {rc}; still attempting review")
    # +5 h after the last submission before looking at the results
    log(f"waiting {args.review_delay}s (~{args.review_delay / 3600:.1f} h) "
        "before reviewing results")
    write_state(phase="review", status="sleeping", review_delay=args.review_delay)
    time.sleep(args.review_delay)
    return cmd_review(args)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    ps = sub.add_parser("submit", help="submit pending cases with spacing")
    ps.add_argument("--interval", type=int, default=750,
                    help="seconds between submissions (default 750 = 12.5 min)")
    ps.add_argument("--max-consecutive-errors", type=int, default=3)
    ps.set_defaults(func=cmd_submit)

    pr = sub.add_parser("register", help="record an external submission")
    pr.add_argument("accession")
    pr.add_argument("--job-id", required=True)
    pr.add_argument("--submitted-at", default=None)
    pr.add_argument("--http-status", default="200")
    pr.add_argument("--status", default="submitted")
    pr.add_argument("--notes", default="manual/smoke-test submission")
    pr.set_defaults(func=cmd_register)

    pv = sub.add_parser("review", help="fetch and parse result pages")
    pv.add_argument("--min-age-hours", type=float, default=0.0)
    pv.add_argument("--review-rounds", type=int, default=1)
    pv.add_argument("--review-retry-delay", type=int, default=900)
    pv.add_argument("--only", nargs="*", default=None,
                    help="restrict to these accessions (testing)")
    pv.set_defaults(func=cmd_review)

    pa = sub.add_parser("all", help="submit, wait, review (one process)")
    pa.add_argument("--interval", type=int, default=750)
    pa.add_argument("--max-consecutive-errors", type=int, default=3)
    pa.add_argument("--review-delay", type=int, default=18000,
                    help="seconds to wait after the last submit (default 18000 = 5 h)")
    pa.add_argument("--min-age-hours", type=float, default=0.0)
    pa.add_argument("--review-rounds", type=int, default=16)
    pa.add_argument("--review-retry-delay", type=int, default=900)
    pa.set_defaults(func=cmd_all)

    args = p.parse_args(argv)
    if args.cmd == "register" and not args.submitted_at:
        args.submitted_at = now_local()
    LIT_DIR.mkdir(parents=True, exist_ok=True)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
