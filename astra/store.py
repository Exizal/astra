import json
import os
import sqlite3
import zlib
from contextlib import contextmanager
from pathlib import Path

HOME=Path(os.environ.get("ASTRA_DATA",Path(__file__).resolve().parents[1]/"research"))
STATUSES=["Unreviewed signal","Known signal match","Requires investigation","Suspected false positive","Promising unconfirmed candidate","Insufficient evidence"]
CHECKS=["Compare original and processed flux","Inspect each covered transit","Check alternating depths and secondary dip","Check crowding and neighboring sources","Compare independent sectors","Check known catalog entries"]
DEFAULTS=dict(cache_mb=1024,cache_dir=str(HOME/"cache"),batch=8,cpu="Balanced")


@contextmanager
def db():
    con=sqlite3.connect(HOME/"astra.sqlite",timeout=15)
    con.row_factory=sqlite3.Row
    try:
        with con: yield con
    finally: con.close()


def init():
    HOME.mkdir(parents=True,exist_ok=True)
    with db() as c:
        c.executescript("""
          PRAGMA journal_mode=WAL;
          CREATE TABLE IF NOT EXISTS settings(id INTEGER PRIMARY KEY, payload TEXT NOT NULL);
          CREATE TABLE IF NOT EXISTS jobs(id INTEGER PRIMARY KEY, created TEXT, mode TEXT, state TEXT, options TEXT, tasks TEXT,
            done INTEGER DEFAULT 0, total INTEGER DEFAULT 0, stage TEXT, errors TEXT DEFAULT '[]');
          CREATE TABLE IF NOT EXISTS results(id INTEGER PRIMARY KEY, job INTEGER, tic INTEGER, sector INTEGER, created TEXT,
            selected INTEGER, period REAL, strength REAL, depth REAL, events INTEGER, status TEXT,
            notes TEXT DEFAULT '', checks TEXT DEFAULT '[]', matched INTEGER, payload BLOB, UNIQUE(job,tic,sector));
        """)
        if "catalog_state" not in {r[1] for r in c.execute("PRAGMA table_info(results)")}:
            c.execute("ALTER TABLE results ADD COLUMN catalog_state TEXT DEFAULT 'unknown'")
        from . import survey, experiment
        survey.install(c)
        experiment.install(c)
        c.execute("UPDATE jobs SET state='paused',stage='Interrupted. Resume from the last saved observation.' WHERE state IN ('running','queued')")
        c.execute("UPDATE jobs SET state='queued',stage='Resuming automatic survey' WHERE mode=? AND state='paused' AND (SELECT enabled FROM survey WHERE id=1)=1",(survey.MODE,))
        c.execute("INSERT OR IGNORE INTO settings VALUES (1,?)",(json.dumps(DEFAULTS),))


def settings():
    with db() as c: return json.loads(c.execute("SELECT payload FROM settings").fetchone()[0])


def encode(obj):
    return zlib.compress(json.dumps(obj,allow_nan=False,separators=(",",":")).encode(),4)


def result(rid):
    with db() as c: row=c.execute("SELECT * FROM results WHERE id=?",(rid,)).fetchone()
    if not row: raise ValueError("Observation not found.")
    r=dict(row)
    r["data"]=json.loads(zlib.decompress(r.pop("payload")))
    r["checks"]=json.loads(r["checks"])
    return r


def update_analysis(rid,key,value,catalog_status=None):
    with db() as c:
        c.execute("BEGIN IMMEDIATE")
        row=c.execute("SELECT payload FROM results WHERE id=?",(rid,)).fetchone()
        if not row: raise ValueError("Observation not found.")
        data=json.loads(zlib.decompress(row[0]))
        data[key]=value
        c.execute("UPDATE results SET payload=? WHERE id=?",(encode(data),rid))
        if catalog_status is not None:
            c.execute("UPDATE results SET matched=?,catalog_state=? WHERE id=?",(catalog_status=="known",catalog_status,rid))


def overview():
    with db() as c:
        rows=[dict(r) for r in c.execute("SELECT r.id,r.job,r.tic,r.sector,r.created,r.selected,r.period,r.strength,r.depth,r.events,r.status,r.matched,r.catalog_state,j.mode AS scan_mode FROM results r JOIN jobs j ON j.id=r.job ORDER BY r.id DESC")]
        jobs=[dict(r) for r in c.execute("SELECT id,created,mode,state,done,total,stage,errors FROM jobs ORDER BY id DESC LIMIT 200")]
        counts=dict(c.execute("SELECT state,count(*) FROM jobs GROUP BY state").fetchall())
        survey=dict(c.execute("SELECT * FROM survey WHERE id=1").fetchone())
        survey["sectors"]=json.loads(survey["sectors"])
        survey["analyzed"]=c.execute("SELECT count(*) FROM survey_products WHERE saved=1").fetchone()[0]
        survey["findings"]=[dict(r) for r in c.execute("""SELECT f.*,r.tic,r.sector,r.created
            FROM findings f JOIN results r ON r.id=f.result JOIN jobs j ON j.id=r.job WHERE j.mode='Automatic survey'
            ORDER BY priority DESC,r.id DESC LIMIT 50""")]
    for j in jobs: j["errors"]=json.loads(j["errors"])
    return dict(results=rows,jobs=jobs,counts=counts,survey=survey,settings=settings(),statuses=STATUSES,checklist=CHECKS,
                database_mb=round(sum(p.stat().st_size for p in HOME.glob("astra.sqlite*"))/2**20,2))
