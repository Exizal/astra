"""Command-line driver for experiment ASD-1. Every stage is resumable and safe to re-run.

  python run_experiment.py select --split calibration --n 120
  python run_experiment.py acquire
  python run_experiment.py calibrate        (calibration split only; writes experiments/ASD-1.json)
  python run_experiment.py select --split inference --n 600
  python run_experiment.py analyze          (inference split; evaluation + injection-recovery)
  python run_experiment.py report           (writes reports/<experiment>-report.json and .html)
  python run_experiment.py newversion --name ASD-1.1   (draft a new version from the active one; then calibrate)
  python run_experiment.py adopt --source research-asd1   (merge a finished run into this data folder)
"""
import argparse
import json
import logging
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from astra import archive, asd, experiment, store


def say(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def cfg_cache():
    cfg = store.settings()
    cfg["cache_mb"] = max(cfg["cache_mb"], 4096)
    return cfg, Path(cfg["cache_dir"])


def acquire(workers):
    cfg, cache = cfg_cache()
    with store.db() as c:
        rows = c.execute("SELECT tic,sector,product FROM asd_sample WHERE state IN ('selected','fetch-failed')").fetchall()
    say(f"Acquiring {len(rows)} observations")
    done = 0
    with ThreadPoolExecutor(workers) as pool:
        futs = {pool.submit(experiment.acquire_one, r[0], r[1], r[2], cache, cfg): r for r in rows}
        for f in as_completed(futs):
            tic = futs[f][0]
            with store.db() as c:
                try:
                    meta, cached = f.result()
                    experiment.record_meta(c, tic, meta)
                except Exception as exc:
                    c.execute("UPDATE asd_sample SET state='fetch-failed',reason=? WHERE tic=?", (str(exc)[:500], tic))
            done += 1
            if done % 50 == 0:
                say(f"  {done}/{len(rows)}")


def calibrate(workers, n_sym):
    if experiment.frozen():
        sys.exit("Already frozen. Start a new version with: run_experiment.py newversion --name <name>")
    spec = experiment.load_spec()
    with store.db() as c:
        rows = c.execute("SELECT tic,product FROM asd_sample WHERE split='calibration' AND state='acquired'").fetchall()
    say(f"Calibrating on {len(rows)} calibration stars")
    out = []
    with ProcessPoolExecutor(workers) as pool:
        for r in pool.map(experiment.calibrate_star, [(t, p, spec, n_sym) for t, p in rows], chunksize=1):
            out.append(r)
    thresholds, summary = experiment.choose_thresholds([r for r in out if "error" not in r], spec)
    summary["errors"] = [r for r in out if "error" in r]
    summary["real_first_peak_sde"] = sorted(r["real_sde"] for r in out if r.get("real_sde") is not None)
    extra = {}
    if spec["version"] != "1.0.0":
        # Rule adopted in the ASD-1 revision and predeclared from ASD-1.1 on: the lowest SDE >= 8 (steps of 0.5) at
        # which no flux-inverted calibration light curve passes the full pipeline.
        summary["percentile_rule_sde"] = thresholds["sde"]
        for sde in [8.0 + .5 * i for i in range(13)]:
            trial = json.loads(json.dumps(spec))
            trial["thresholds"].update(sde=sde, dbic=thresholds["dbic"])
            with ProcessPoolExecutor(workers) as pool:
                res = list(pool.map(experiment.null_star, [(t, p, trial) for t, p in rows], chunksize=1))
            bad = sum(r["inverted"]["qualifies"] for r in res)
            say(f"  SDE {sde}: {bad} flux-inverted light curves qualify")
            if bad == 0:
                break
        thresholds["sde"] = sde
        spec = json.loads(json.dumps(spec))
        spec["thresholds_rule"] = ("Detection: lowest SDE >= 8 (steps of 0.5) at which no flux-inverted calibration light "
                                   "curve passes the full pipeline. Shape: 99th percentile of delta-BIC for symmetric "
                                   "injections, floor 10.")
        summary_nc = {lab: dict(stars=len(res), qualifying=sum(r[lab]["qualifies"] for r in res),
                                with_detections=sum(bool(r[lab].get("detections")) for r in res),
                                errors=sum(r[lab]["outcome"] == "error" for r in res)) for lab in ("real", "inverted")}
        trial = json.loads(json.dumps(spec))
        trial["thresholds"].update(thresholds)
        extra["nullcheck"] = dict(spec_hash=asd.spec_hash(trial), run=archive.utc(), summary=summary_nc, stars=res)
    doc = experiment.freeze(spec, thresholds, summary, extra)
    with store.db() as c:
        experiment.log(c, "freeze", dict(thresholds=thresholds, spec_hash=doc["spec_hash"]))
    say(f"Frozen thresholds {thresholds} spec {doc['spec_hash']}")
    return out


def analyze(workers, split, k):
    spec = experiment.load_spec()
    if not experiment.frozen():
        sys.exit("Calibrate first.")
    h = asd.spec_hash(spec)
    with store.db() as c:
        rows = c.execute("""SELECT s.tic,s.product FROM asd_sample s WHERE s.split=? AND s.state='acquired' AND
                             NOT EXISTS (SELECT 1 FROM asd_verdicts v WHERE v.tic=s.tic AND v.spec_hash=?) ORDER BY s.rowid""",
                         (split, h)).fetchall()
    say(f"Analysing {len(rows)} {split} stars with {k} injections each")
    done, t0 = 0, time.time()
    with ProcessPoolExecutor(workers) as pool:
        futs = [pool.submit(experiment.analyze_star, (t, p, spec, k)) for t, p in rows]
        for f in as_completed(futs):
            res = f.result()
            with store.db() as c:
                experiment.store_analysis(c, res, spec)
            done += 1
            if done % 20 == 0 or res.get("verdict", {}).get("qualifies"):
                extra = " QUALIFYING SIGNAL TIC %s" % res["tic"] if res.get("verdict", {}).get("qualifies") else ""
                say(f"  {done}/{len(rows)} ({(time.time()-t0)/done:.1f} s/star){extra}")


def nullcheck(workers):
    """False-alert workload of the frozen pipeline on calibration stars (real and flux-inverted); stored in ASD-1.json."""
    spec = experiment.load_spec()
    with store.db() as c:
        rows = c.execute("SELECT tic,product FROM asd_sample WHERE split='calibration' AND state IN ('acquired','analyzed')").fetchall()
    with ProcessPoolExecutor(workers) as pool:
        res = list(pool.map(experiment.null_star, [(t, p, spec) for t, p in rows], chunksize=1))
    doc = json.loads(experiment.FROZEN.read_text(encoding="utf8"))
    summary = {}
    for label in ("real", "inverted"):
        summary[label] = dict(stars=len(res), qualifying=sum(r[label]["qualifies"] for r in res),
                              with_detections=sum(bool(r[label].get("detections")) for r in res),
                              errors=sum(r[label]["outcome"] == "error" for r in res))
    doc["nullcheck"] = dict(spec_hash=asd.spec_hash(spec), run=archive.utc(), summary=summary, stars=res)
    experiment.FROZEN.write_text(json.dumps(doc, indent=2), encoding="utf8")
    say(f"Null check under {asd.spec_hash(spec)}: {summary}")


def adopt(source):
    """Merge a finished experiment folder into this data folder (backs up the database first)."""
    import shutil, sqlite3
    src = Path(source)
    if not (src / "astra.sqlite").is_file():
        sys.exit(f"No ASTRA database in {src}")
    backups = store.HOME / "backups"
    backups.mkdir(exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    with store.db() as c:
        dest = sqlite3.connect(backups / f"astra-before-adopt-{stamp}.sqlite")
        c.backup(dest)
        dest.close()
    with store.db() as c:
        c.execute("ATTACH DATABASE ? AS src", (str(src / "astra.sqlite"),))
        before = c.execute("SELECT count(*) FROM asd_sample").fetchone()[0]
        cols = ",".join(r[1] for r in c.execute("PRAGMA src.table_info(asd_sample)"))
        c.execute(f"INSERT OR IGNORE INTO asd_sample({cols}) SELECT {cols} FROM src.asd_sample")
        c.execute("INSERT OR IGNORE INTO asd_injections SELECT * FROM src.asd_injections")
        if c.execute("SELECT 1 FROM src.sqlite_master WHERE name='asd_verdicts'").fetchone():
            c.execute("INSERT OR IGNORE INTO asd_verdicts SELECT * FROM src.asd_verdicts")
        else:  # a v0.3.0 folder keeps verdicts in asd_sample
            c.execute("""INSERT OR IGNORE INTO asd_verdicts(tic,spec_hash,analyzed,excluded,qualifies,outcome,efficiency,trials,verdict)
                         SELECT tic,spec_hash,analyzed,0,qualifies,outcome,efficiency,trials,verdict FROM src.asd_sample
                         WHERE state='analyzed' AND spec_hash IS NOT NULL""")
            c.execute("UPDATE asd_sample SET state='acquired' WHERE state='analyzed'")
        c.execute("INSERT INTO asd_log(created,event,detail) SELECT created,event,detail FROM src.asd_log")
        after = c.execute("SELECT count(*) FROM asd_sample").fetchone()[0]
        experiment.log(c, "adopt", dict(source=str(src), added=after - before))
    dst = experiment.arrays_dir()
    copied = 0
    for f in (src / "arrays").glob("*.npz"):
        if not (dst / f.name).exists():
            shutil.copy2(f, dst / f.name)
            copied += 1
    say(f"Adopted {after - before} stars and {copied} light-curve files; backup in {backups}")


def report():
    from astra import survey_report
    path = survey_report.write()
    say(f"Report written: {path}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["select", "acquire", "calibrate", "analyze", "report", "status", "adopt", "nullcheck", "newversion"])
    ap.add_argument("--name", help="new experiment version name, e.g. ASD-1.1")
    ap.add_argument("--source", help="folder to adopt results from")
    ap.add_argument("--split", default="inference", choices=["calibration", "inference"])
    ap.add_argument("--n", type=int, default=100)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--injections", type=int, default=experiment.INJECTIONS_PER_STAR)
    ap.add_argument("--symmetric", type=int, default=4)
    a = ap.parse_args()
    store.init()
    logging.basicConfig(filename=store.HOME / "astra.log", level=logging.INFO)
    if a.stage == "select":
        cfg, cache = cfg_cache()
        say(experiment.select(a.n, a.split, cache, cfg))
    elif a.stage == "acquire":
        acquire(8)
    elif a.stage == "calibrate":
        calibrate(a.workers, a.symmetric)
    elif a.stage == "analyze":
        analyze(a.workers, a.split, a.injections)
    elif a.stage == "newversion":
        doc = experiment.derive(a.name)
        say(f"Drafted {a.name} (version {doc['spec']['version']}) from {doc['supersedes']}; now run calibrate.")
    elif a.stage == "nullcheck":
        nullcheck(a.workers)
    elif a.stage == "adopt":
        adopt(a.source)
    elif a.stage == "report":
        report()
    with store.db() as c:
        say(dict(c.execute("SELECT split||':'||state, count(*) FROM asd_sample GROUP BY 1").fetchall()))
