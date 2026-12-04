"""Persistent, single-worker survey of recently observed SPOC products."""
import hashlib
import json
import logging
import re
import shutil
import time
from datetime import datetime, timezone, timedelta
from pathlib import Path
from . import archive, store

MODE = "Automatic survey"
INDEX = "https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html"
SECTORS = 6
LOOKBACK = timedelta(days=365)
BATCH = 12


class SurveyWait(ValueError):
    """There is currently no eligible work or insufficient storage."""


def install(c):
    c.executescript("""
      CREATE TABLE IF NOT EXISTS survey(id INTEGER PRIMARY KEY, enabled INTEGER, next_run REAL,
        message TEXT, sectors TEXT DEFAULT '[]', checked TEXT, budget_mb INTEGER DEFAULT 4096);
      INSERT OR IGNORE INTO survey(id,enabled,next_run,message) VALUES (1,1,0,'Ready to check recent releases');
      CREATE TABLE IF NOT EXISTS survey_products(name TEXT PRIMARY KEY, failures INTEGER, next_try REAL, saved INTEGER);
      CREATE TABLE IF NOT EXISTS findings(result INTEGER PRIMARY KEY, priority INTEGER, category TEXT, explanation TEXT);
      CREATE INDEX IF NOT EXISTS findings_priority ON findings(priority DESC,result DESC);
    """)


def set_enabled(enabled):
    with store.db() as c:
        c.execute("BEGIN IMMEDIATE")
        c.execute("UPDATE survey SET enabled=?,next_run=0,message=? WHERE id=1",
                  (enabled,"Checking for work" if enabled else "Paused by you"))
        if enabled:
            c.execute("UPDATE jobs SET state='queued',stage='Resuming automatic survey' WHERE mode=? AND state='paused'",(MODE,))
        else:
            c.execute("UPDATE jobs SET state='paused',stage='Paused by you' WHERE mode=? AND state IN ('running','queued')",(MODE,))


def enqueue_if_due():
    with store.db() as c:
        c.execute("BEGIN IMMEDIATE")
        row=c.execute("SELECT enabled,next_run FROM survey WHERE id=1").fetchone()
        if not row["enabled"] or time.time()<row["next_run"]: return
        if c.execute("SELECT 1 FROM jobs WHERE state IN ('queued','running') OR (mode=? AND state='paused') LIMIT 1",(MODE,)).fetchone(): return
        opt=dict(mode=MODE,lower=.6,upper=12.,mag=None)
        c.execute("INSERT INTO jobs(created,mode,state,options,stage) VALUES(?,?,'queued',?,'Checking archive releases')",
                  (archive.utc(),MODE,json.dumps(opt)))
        c.execute("UPDATE survey SET next_run=? WHERE id=1",(time.time()+300,))


def wait_until(message,seconds):
    with store.db() as c:
        c.execute("UPDATE survey SET message=?,next_run=? WHERE id=1 AND enabled=1",(str(message)[:750],time.time()+seconds))


def check_space():
    with store.db() as c: budget=c.execute("SELECT budget_mb FROM survey WHERE id=1").fetchone()[0]
    used=sum(p.stat().st_size for p in store.HOME.glob("astra.sqlite*"))
    if used+16*2**20>budget*2**20 or shutil.disk_usage(store.HOME).free<512*2**20:
        raise SurveyWait("Research storage limit reached. Increase the survey budget or free disk space. Saved results are retained.")


def recent_sectors(cache,cfg,checkpoint):
    index_path=cache/"recent-release-index.json"
    now=time.time()
    if index_path.is_file() and now-index_path.stat().st_mtime<6*3600:
        try:
            record=json.loads(index_path.read_text(encoding="utf8"))
            return record["sectors"],record["checked"]
        except (KeyError,ValueError): pass
    page=archive.fetch(INDEX,checkpoint=checkpoint).decode("utf8")
    # Standard two-minute products only. The special sector 1751 is an engineering product.
    ids={int(s) for s in re.findall(r"tesscurl_sector_(\d+)_lc\.sh",page)}
    ids=sorted(ids-{1751},reverse=True)
    if not ids: raise ValueError("MAST did not list any two-minute light-curve manifests.")
    record=dict(sectors=ids[:SECTORS+4],checked=archive.utc())
    archive.save_cache(index_path,json.dumps(record).encode(),cfg)
    return record["sectors"],record["checked"]


def recent_product(filename,now):
    try:
        stamp=datetime.strptime(filename[4:17],"%Y%j%H%M%S").replace(tzinfo=timezone.utc)
    except ValueError: return False
    return now-LOOKBACK<=stamp<=now


def plan(cache,cfg,checkpoint):
    check_space()
    sectors,checked=recent_sectors(cache,cfg,checkpoint)
    now=datetime.now(timezone.utc)
    with store.db() as c:
        skip={r[0] for r in c.execute("SELECT name FROM survey_products WHERE saved=1 OR next_try>?",(time.time(),))}
    pools=[]
    usable=[]
    problems=[]
    for sector in sectors:
        checkpoint()
        try: entries=archive.products(cache,sector,cfg,checkpoint)
        except (RuntimeError,ValueError,OSError) as exc:
            problems.append(f"Sector {sector}: {exc}")
            continue
        if not entries: continue
        eligible=[(tic,sector,name) for tic,name in entries.items() if recent_product(name,now)]
        if not eligible: continue
        usable.append(sector)
        # Distribute the sample across TIC identifiers; revisit a product only after a failed attempt.
        pool=sorted((row for row in eligible if row[2] not in skip),key=lambda row:hashlib.blake2b(row[2].encode(),digest_size=8).digest())
        pools.append(iter(pool))
        if len(usable)>=SECTORS: break
    with store.db() as c:
        c.execute("UPDATE survey SET checked=?,sectors=?,message=? WHERE id=1",
                  (checked,json.dumps(usable),"Sampling recent observing sectors"+(" · "+problems[0] if problems else "")))
    tasks=[]
    while len(tasks)<BATCH:
        added=False
        for pool in pools:
            item=next(pool,None)
            if item:
                tasks.append(item)
                added=True
            if len(tasks)==BATCH: break
        if not added: break
    if not tasks:
        if not usable and problems: raise ValueError(problems[0])
        raise SurveyWait("No unprocessed products available in the recent sectors. ASTRA will check again automatically.")
    return tasks


def record(c,name,success):
    if success:
        c.execute("INSERT OR REPLACE INTO survey_products VALUES (?,0,0,1)",(name,))
    else:
        c.execute("""INSERT INTO survey_products VALUES (?,1,?,0) ON CONFLICT(name) DO UPDATE SET
            failures=failures+1, next_try=? + MIN(86400,600*(1 << MIN(failures,7))) WHERE saved=0""",
            (name,time.time()+600,time.time()))
