import json
import logging
import platform
import threading
import time
from pathlib import Path
import numpy as np
from . import VERSION,archive as ar,store
from .science import clean,search,METHOD,DURATIONS
from .detectors import EXPLORATORY_DETECTORS,triage
from . import survey

class Interrupted(Exception): pass

def finite_values(array):
    return [float(x) if np.isfinite(x) else None for x in array]


def analyze(cols,meta,opt,check):
    t,y,trend=clean(cols["TIME"],cols["PDCSAP_FLUX"],cols["QUALITY"])
    deep=opt["mode"] in ("Deep",survey.MODE)
    detection=search(t,y,opt["lower"],opt["upper"],deep,check)
    alternative=None
    if deep:
        t2,y2,_=clean(cols["TIME"],cols["PDCSAP_FLUX"],cols["QUALITY"],1.5)
        d2=search(t2,y2,opt["lower"],opt["upper"],False,check)
        alternative=dict(period=d2["period"],depth_ppm=d2["depth_ppm"],window_days=1.5)
        if abs(d2["period"]/detection["period"]-1)>.02:
            detection["flags"].append("The strongest period changes when the trend window changes.")
    catalog=[] if opt["mode"]=="Archived training" else ar.catalog(meta["tic"],detection["period"],meta.get("ra"),meta.get("dec"))
    exploratory={name:detector(t,y) for name,detector in EXPLORATORY_DETECTORS.items()} if deep else {}
    return dict(meta=meta,method=METHOD,settings=opt,version=VERSION,python=platform.python_version(),exploratory=exploratory,
                numpy=np.__version__,time=t.tolist(),flux=y.tolist(),trend=trend.tolist(),
                original_time=finite_values(cols["TIME"]),original=finite_values(cols["PDCSAP_FLUX"]),
                sap=finite_values(cols["SAP_FLUX"]) if "SAP_FLUX" in cols else [],
                quality=cols["QUALITY"].astype(int).tolist() if meta["quality_available"] else [],
                flux_error=finite_values(cols["PDCSAP_FLUX_ERR"]) if "PDCSAP_FLUX_ERR" in cols else [],
                detection=detection,catalog=catalog,alternative=alternative,
                processing=dict(input_rows=len(cols["TIME"]),usable_rows=len(t),trend_days=.8,
                                trial_durations_hours=[d*24 for d in DURATIONS],gap_min_days=.15))


def options(body):
    mode=body.get("mode","Quick")
    if mode not in ("Quick","Standard","Deep","Custom","Specific star","Archived training","Live training"): raise ValueError("Unknown scan mode.")
    cfg=store.settings()
    sectors=list(dict.fromkeys(int(s) for s in str(body.get("sectors","1")).split(",")))
    if not 1<=len(sectors)<=8 or not all(1<=s<=9999 for s in sectors): raise ValueError("Select one to eight valid sectors.")
    lower,upper=float(body.get("lower",.6)),float(body.get("upper",12))
    if not .3<=lower<upper<=30: raise ValueError("Use a period range between 0.3 and 30 days.")
    limit={"Quick":2,"Standard":cfg["batch"],"Deep":cfg["batch"]}.get(mode,int(body.get("limit",1)))
    if not 1<=limit<=100: raise ValueError("Choose 1 to 100 stars per sector.")
    mag=body.get("mag")
    mag=None if mag in ("",None) else float(mag)
    if mag is not None and not -4<=mag<=22: raise ValueError("Brightness limit must be between -4 and 22 magnitudes.")
    target=str(body.get("target","")).strip()
    if mode in ("Specific star","Live training") and not target: raise ValueError("Enter a star name or TIC ID.")
    return dict(mode=mode,sectors=sectors,lower=lower,upper=upper,limit=limit,target=target,mag=mag,offset=max(0,min(100000,int(body.get("offset",0)))))


def enqueue(body):
    o=options(body)
    with store.db() as c:
        return c.execute("INSERT INTO jobs(created,mode,state,options,stage) VALUES(?,?,'queued',?,'Waiting for worker')",
                         (ar.utc(),o["mode"],json.dumps(o))).lastrowid


def control(jid,action):
    rules={"pause":(("queued","running"),"paused"),"resume":(("paused","failed"),"queued"),"cancel":(("queued","running","paused"),"cancelled")}
    if action not in rules: raise ValueError("Unknown action.")
    allowed,state=rules[action]
    with store.db() as c:
        row=c.execute("SELECT state,mode FROM jobs WHERE id=?",(jid,)).fetchone()
        if not row or row[0] not in allowed: raise ValueError("Session state changed. Refresh and try again.")
        if row["mode"]==survey.MODE:
            c.execute("UPDATE survey SET enabled=?,next_run=0,message=? WHERE id=1",(int(action=="resume"),state.capitalize()))
        if row[0]=="failed" and action=="resume":
            c.execute("UPDATE jobs SET tasks=NULL,done=0,total=0,errors='[]' WHERE id=?",(jid,))
        c.execute("UPDATE jobs SET state=?,stage=? WHERE id=?",(state,state.capitalize(),jid))


def run_job(jid):
    cfg=store.settings()
    cache=Path(cfg["cache_dir"])
    def check():
        with store.db() as c: state=c.execute("SELECT state FROM jobs WHERE id=?",(jid,)).fetchone()[0]
        if state!="running": raise Interrupted()
        if cfg["cpu"]=="Low": time.sleep(.012)
    def stage(msg):
        check()
        with store.db() as c: c.execute("UPDATE jobs SET stage=? WHERE id=? AND state='running'",(msg,jid))
    with store.db() as c: job=dict(c.execute("SELECT * FROM jobs WHERE id=?",(jid,)).fetchone())
    opt=json.loads(job["options"])
    errors=json.loads(job["errors"])
    if job["tasks"] is None:
        stage("Selecting observations from the sector manifest")
        tasks=[]
        if opt["mode"]=="Archived training": tasks=[(261136679,1,"sample")]
        elif opt["mode"]==survey.MODE: tasks=survey.plan(cache,cfg,check)
        else:
            tid=ar.target_id(opt["target"])
            for sector in opt["sectors"]:
                names=ar.products(cache,sector,cfg,check)
                ids=[tid] if tid else sorted(names)[opt["offset"]:opt["offset"]+opt["limit"]]
                for key in ids:
                    if key not in names:
                        errors.append(f"TIC {key} has no two-minute SPOC product in sector {sector}.")
                    else: tasks.append((key,sector,names[key]))
        if not tasks: raise ValueError(" ".join(errors) or "No observations match this selection.")
        with store.db() as c: c.execute("UPDATE jobs SET tasks=?,total=?,errors=? WHERE id=?",(json.dumps(tasks),len(tasks),json.dumps(errors),jid))
    else: tasks=json.loads(job["tasks"])
    for index in range(job["done"],len(tasks)):
        tid,sector,name=tasks[index]
        check()
        data=None
        automatic=opt["mode"]==survey.MODE
        if automatic: survey.check_space()
        try:
            stage(f"Reading TIC {tid} · sector {sector} · "+("archived observation" if name=="sample" else "download or cache"))
            cols,meta=ar.training() if name=="sample" else ar.observation(cache,name,tid,sector,cfg,check,retain=not automatic)
            if opt["mag"] is not None and (meta["tmag"] is None or meta["tmag"]>opt["mag"]): raise ValueError("Skipped by brightness filter.")
            stage(f"TIC {tid} · searching for recurring dips and checking catalog records")
            data=analyze(cols,meta,opt,check)
            data["finding"]=triage(data)
        except Interrupted: raise
        except Exception as exc:
            errors.append(f"TIC {tid} · sector {sector} · {exc}")
            logging.exception("Observation failed")
        check()
        with store.db() as c:
            c.execute("BEGIN IMMEDIATE")
            if c.execute("SELECT state FROM jobs WHERE id=?",(jid,)).fetchone()[0]!="running": raise Interrupted()
            if data:
                d=data["detection"]
                matched=any(r["match"] for s in data["catalog"] for r in s["rows"])
                status="Known signal match" if matched and d["selected"] else ("Unreviewed signal" if d["selected"] else "Insufficient evidence")
                finding=data["finding"]
                if finding and not d["selected"]: status="Requires investigation"
                rid=c.execute("INSERT INTO results(job,tic,sector,created,selected,period,strength,depth,events,status,matched,payload) VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
                          (jid,tid,sector,ar.utc(),int(d["selected"]),d["period"],d["strength"],d["depth_ppm"],len(d["events"]),status,int(matched),store.encode(data))).lastrowid
                if finding:
                    c.execute("INSERT INTO findings VALUES(?,?,?,?)",(rid,finding["priority"],finding["category"],finding["explanation"]))
                lookup="known" if matched else ("unmatched" if data["catalog"] and all(s["success"] for s in data["catalog"]) else "unknown")
                c.execute("UPDATE results SET catalog_state=? WHERE job=? AND tic=? AND sector=?",(lookup,jid,tid,sector))
            if automatic: survey.record(c,name,data is not None)
            c.execute("UPDATE jobs SET done=?,errors=? WHERE id=?",(index+1,json.dumps(errors),jid))
    with store.db() as c:
        count=c.execute("SELECT count(*) FROM results WHERE job=?",(jid,)).fetchone()[0]
        c.execute("UPDATE jobs SET state=?,stage=? WHERE id=? AND state='running'",
                  ("completed" if count else "failed",f"{count} observations saved. {len(errors)} skipped or failed.",jid))
    if opt["mode"]==survey.MODE: survey.wait_until(f"{count} observations saved in the last survey batch.",3 if count else 600)


def experiment_step(stop):
    """Run one star of the frozen experiment. Returns seconds to wait before the next attempt."""
    from . import experiment
    if not experiment.frozen(): return None
    with store.db() as c: enabled=c.execute("SELECT enabled FROM survey WHERE id=1").fetchone()[0]
    if not enabled:
        experiment.status(stage="Paused by you")
        return 2
    cfg=store.settings()
    cache=Path(cfg["cache_dir"])
    def check():
        if stop.is_set(): raise Interrupted()
        with store.db() as c:
            if not c.execute("SELECT enabled FROM survey WHERE id=1").fetchone()[0]: raise Interrupted()
            if c.execute("SELECT 1 FROM jobs WHERE state='queued' LIMIT 1").fetchone(): raise Interrupted()
        if cfg["cpu"]=="Low": time.sleep(.5)
    try:
        experiment.tick(check,cache,cfg)
        return 0
    except Interrupted:
        return 0
    except experiment.Wait as w:
        experiment.status(stage=str(w))
        return 300
    except Exception as exc:
        logging.exception("Experiment step failed")
        experiment.status(stage="A problem occurred; ASTRA will try again in two minutes.",last_error=str(exc)[:500])
        return 120


def worker(stop,automate=False):
    last_tick=0
    resume_at=0
    while not stop.is_set():
        with store.db() as c:
            row=c.execute("SELECT id FROM jobs WHERE state='queued' ORDER BY id LIMIT 1").fetchone()
            if row and not c.execute("UPDATE jobs SET state='running' WHERE id=? AND state='queued'",(row[0],)).rowcount: row=None
        if not row:
            if automate and time.monotonic()>=resume_at:
                wait=experiment_step(stop)
                if wait is None:  # no frozen experiment: legacy v0.2 survey
                    if time.monotonic()-last_tick>=3:
                        survey.enqueue_if_due()
                        last_tick=time.monotonic()
                else:
                    resume_at=time.monotonic()+wait
            stop.wait(.4)
            continue
        try: run_job(row[0])
        except Interrupted: pass
        except Exception as exc:
            logging.exception("Scan failed")
            with store.db() as c: c.execute("UPDATE jobs SET state='failed',stage=? WHERE id=? AND state='running'",(str(exc),row[0]))
            with store.db() as c: mode=c.execute("SELECT mode FROM jobs WHERE id=?",(row[0],)).fetchone()[0]
            if mode==survey.MODE: survey.wait_until(str(exc),3600 if isinstance(exc,survey.SurveyWait) else 600)
