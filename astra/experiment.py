"""Frozen-sample bookkeeping, calibration, efficiency and occurrence bound for experiment ASD-1.

Pipeline: select (deterministic, by TIC hash) -> acquire (download once, keep compact raw arrays) ->
calibrate (calibration split only; freezes thresholds) -> analyze (evaluate + injections) -> bound / report.
Workers compute; only the calling process writes to SQLite.
"""
import hashlib
import io
import json
import time
from pathlib import Path
import numpy as np
from . import archive, asd, store

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENTS = ROOT / "experiments"


def active_name():
    """The experiment version the survey runs. experiments/ACTIVE.txt names it; ASD-1 if absent."""
    f = EXPERIMENTS / "ACTIVE.txt"
    return f.read_text(encoding="utf8").strip() if f.is_file() else "ASD-1"


FROZEN = EXPERIMENTS / f"{active_name()}.json"
DRAFT = EXPERIMENTS / f"{active_name()}.draft.json"


def report_path(ext, name=None):
    return ROOT / "reports" / f"{name or active_name()}-report.{ext}"


# Rule changes from one version to the next. Thresholds sde and dbic are recalibrated for every version.
VERSION_CHANGES = {
    "ASD-1.1": dict(
        version="1.1.0",
        thresholds=dict(odd_even_scatter="within-parity", odd_even_min_fraction=0.1, secondary_min_fraction=0.1),
        why=("ASD-1 injection diagnostics: the odd/even check rejected identical injected dips at 3-5 sigma because "
             "per-event errors ignore correlated dip-to-dip scatter, and the secondary check rejected half-phase "
             "wobbles only 2-5% as deep as the primary. 57 of 6,000 ASD-1 injections were lost this way. No inference "
             "star's real signal motivated the change: the ASD-1 second-look list was empty."),
    ),
}
SECTORS = [108, 107, 106, 105, 104, 103]
INJECTIONS_PER_STAR = 10
DEPTH_BINS = [(300, 1000), (1000, 3000), (3000, 30000)]
POISSON95 = {0: 2.996, 1: 4.744, 2: 6.296}


def install(c):
    c.executescript("""
      CREATE TABLE IF NOT EXISTS asd_sample(tic INTEGER PRIMARY KEY, sector INTEGER, product TEXT, split TEXT,
        state TEXT DEFAULT 'selected', reason TEXT, sha256 TEXT, observed_from TEXT, observed_to TEXT,
        fetched TEXT, analyzed TEXT, tmag REAL, teff REAL, radius REAL, camera INTEGER, ccd INTEGER,
        cdpp_ppm REAL, spec_hash TEXT, qualifies INTEGER, outcome TEXT, efficiency REAL, trials INTEGER,
        verdict BLOB);
      CREATE TABLE IF NOT EXISTS asd_injections(tic INTEGER, seed INTEGER, spec_hash TEXT, depth_ppm REAL,
        recovered INTEGER, lost_at TEXT, payload TEXT, PRIMARY KEY(tic, seed, spec_hash));
      CREATE TABLE IF NOT EXISTS asd_log(id INTEGER PRIMARY KEY, created TEXT, event TEXT, detail TEXT);
      CREATE TABLE IF NOT EXISTS asd_verdicts(tic INTEGER, spec_hash TEXT, analyzed TEXT, excluded INTEGER DEFAULT 0,
        reason TEXT, qualifies INTEGER, outcome TEXT, efficiency REAL, trials INTEGER, verdict BLOB,
        PRIMARY KEY(tic, spec_hash));
      CREATE VIEW IF NOT EXISTS asd_results AS SELECT s.tic, s.sector, s.product, s.split, 'analyzed' AS state,
        s.observed_from, s.observed_to, s.tmag, s.teff, s.radius, s.camera, s.ccd, s.cdpp_ppm, v.spec_hash, v.analyzed,
        v.qualifies, v.outcome, v.efficiency, v.trials, v.verdict
        FROM asd_sample s JOIN asd_verdicts v ON v.tic = s.tic WHERE v.excluded = 0;
      CREATE TABLE IF NOT EXISTS asd_status(id INTEGER PRIMARY KEY, stage TEXT, tic INTEGER, sector INTEGER,
        observed_from TEXT, observed_to TEXT, updated TEXT, last_error TEXT, last_report TEXT, last_catalog TEXT);
      INSERT OR IGNORE INTO asd_status(id,stage) VALUES(1,'Waiting to start');
    """)
    cols = {r[1] for r in c.execute("PRAGMA table_info(asd_sample)")}
    for name, kind in (("failures", "INTEGER DEFAULT 0"), ("next_try", "REAL DEFAULT 0"), ("catalog", "TEXT")):
        if name not in cols:
            c.execute(f"ALTER TABLE asd_sample ADD COLUMN {name} {kind}")
    # v0.3.0 kept one verdict per star in asd_sample; move it to the per-version table (asd_sample keeps acquisition).
    c.execute("""INSERT OR IGNORE INTO asd_verdicts(tic,spec_hash,analyzed,excluded,qualifies,outcome,efficiency,trials,verdict)
                 SELECT tic,spec_hash,analyzed,0,qualifies,outcome,efficiency,trials,verdict FROM asd_sample
                 WHERE state='analyzed' AND spec_hash IS NOT NULL""")
    c.execute("UPDATE asd_sample SET state='acquired' WHERE state IN ('analyzed','excluded')")


def log(c, event, detail):
    c.execute("INSERT INTO asd_log(created,event,detail) VALUES(?,?,?)", (archive.utc(), event, json.dumps(detail)[:20000]))


# ---------------------------------------------------------------- frozen specification
def load_spec():
    if FROZEN.is_file():
        return json.loads(FROZEN.read_text(encoding="utf8"))["spec"]
    if DRAFT.is_file():
        return json.loads(DRAFT.read_text(encoding="utf8"))["spec"]
    return json.loads(json.dumps(asd.SPEC))


def derive(name):
    """Create the draft specification of a new version from the frozen one it supersedes (uncalibrated)."""
    change = VERSION_CHANGES[name]
    base_name = active_name()
    base = json.loads((EXPERIMENTS / f"{base_name}.json").read_text(encoding="utf8"))
    spec = json.loads(json.dumps(base["spec"]))
    spec["version"] = change["version"]
    spec["thresholds"].update(change["thresholds"])
    spec["thresholds"].update(sde=None, dbic=None)
    spec.pop("thresholds_rule", None)
    doc = dict(spec=spec, supersedes=dict(name=base_name, spec_hash=base["spec_hash"]), why=change["why"],
               created=archive.utc())
    (EXPERIMENTS / f"{name}.draft.json").write_text(json.dumps(doc, indent=2), encoding="utf8")
    (EXPERIMENTS / "ACTIVE.txt").write_text(name, encoding="utf8")
    return doc


def frozen():
    return FROZEN.is_file()


# ---------------------------------------------------------------- sample selection
def order_key(tic):
    return hashlib.blake2b(f"ASD-1:{tic}".encode(), digest_size=8).digest()


def sample_frame(cache, cfg, sectors=SECTORS, checkpoint=lambda: None):
    """Unique stars across the recent sectors, most recent sector per star, in a fixed pseudo-random order."""
    seen = {}
    manifests = {}
    for s in sectors:
        names = archive.products(cache, s, cfg, checkpoint)
        listing = cache / f"sector-{s}.txt"
        manifests[s] = dict(count=len(names), digest=hashlib.sha256(listing.read_bytes()).hexdigest() if listing.is_file() else None)
        for tic, name in names.items():
            if tic not in seen:  # sectors are iterated newest first
                seen[tic] = (s, name)
    frame = sorted(seen.items(), key=lambda kv: order_key(kv[0]))
    return frame, manifests


def select(n, split, cache, cfg):
    frame, manifests = sample_frame(cache, cfg)
    with store.db() as c:
        have = {r[0] for r in c.execute("SELECT tic FROM asd_sample")}
        added = 0
        for tic, (sector, name) in frame:
            if added >= n:
                break
            is_cal = asd.calibration_split(tic)
            if (split == "calibration") != is_cal or tic in have:
                continue
            c.execute("INSERT INTO asd_sample(tic,sector,product,split) VALUES(?,?,?,?)", (tic, sector, name, split))
            added += 1
        log(c, "select", dict(split=split, requested=n, added=added, manifests=manifests, frame_size=len(frame)))
    return added, manifests


# ---------------------------------------------------------------- acquisition
def arrays_dir():
    d = store.HOME / "arrays"
    d.mkdir(parents=True, exist_ok=True)
    return d


def acquire_one(tic, sector, name, cache, cfg):
    """Download (or reuse) one product; return metadata. Raw arrays are saved compressed for re-analysis."""
    path = arrays_dir() / (name.replace(".fits", ".npz"))
    if path.is_file():
        with np.load(path) as z:
            return json.loads(str(z["meta"])), True
    cols, meta = archive.observation(cache, name, tic, sector, cfg, lambda: None, retain=False)
    raw = asd.compact(cols)
    meta["fetched"] = archive.utc()
    buf = io.BytesIO()
    np.savez_compressed(buf, meta=json.dumps(meta), **raw)
    tmp = path.with_suffix(".partial")
    tmp.write_bytes(buf.getvalue())
    tmp.replace(path)
    return meta, False


def load(name):
    with np.load(arrays_dir() / name.replace(".fits", ".npz")) as z:
        meta = json.loads(str(z["meta"]))
        raw = {k: z[k] for k in z.files if k != "meta"}
    return raw, meta


def record_meta(c, tic, meta):
    c.execute("""UPDATE asd_sample SET state='acquired',sha256=?,observed_from=?,observed_to=?,fetched=?,tmag=?,teff=?,
                 radius=?,camera=?,ccd=?,cdpp_ppm=?,reason=NULL WHERE tic=?""",
              (meta.get("sha256"), meta.get("observed_from"), meta.get("observed_to"), meta.get("fetched"),
               meta.get("tmag"), meta.get("teff"), meta.get("radius"), meta.get("camera"), meta.get("ccd"),
               meta.get("cdpp1h_ppm"), tic))


# ---------------------------------------------------------------- per-star analysis (runs in worker processes)
def seeds_for(tic, spec, k):
    h = asd.spec_hash(spec)
    return [int.from_bytes(hashlib.blake2b(f"{h}:{tic}:{i}".encode(), digest_size=4).digest(), "little") for i in range(k)]


def analyze_star(args, checkpoint=None):
    tic, name, spec, k = args
    t0 = time.time()
    try:
        raw, meta = load(name)
        verdict = asd.evaluate(raw, meta, spec)
    except Exception as exc:  # recorded as an exclusion with its reason
        return dict(tic=tic, error=f"{type(exc).__name__}: {exc}")
    trials = []
    for s in seeds_for(tic, spec, k):
        if checkpoint:
            checkpoint()
        trials.append(asd.injection_trial(raw, meta, s, spec))
    verdict["seconds"] = time.time() - t0
    return dict(tic=tic, verdict=verdict, trials=trials)


def store_analysis(c, out, spec):
    h = asd.spec_hash(spec)
    if "error" in out:
        c.execute("INSERT OR REPLACE INTO asd_verdicts(tic,spec_hash,analyzed,excluded,reason) VALUES(?,?,?,1,?)",
                  (out["tic"], h, archive.utc(), out["error"][:500]))
        return
    v, trials = out["verdict"], out["trials"]
    rec = sum(t["recovered"] for t in trials)
    c.execute("""INSERT OR REPLACE INTO asd_verdicts(tic,spec_hash,analyzed,excluded,qualifies,outcome,efficiency,trials,verdict)
                 VALUES(?,?,?,0,?,?,?,?,?)""",
              (out["tic"], h, archive.utc(), int(v["qualifies"]), v["outcome"], rec / max(1, len(trials)), len(trials),
               store.encode(v)))
    for t in trials:
        c.execute("INSERT OR REPLACE INTO asd_injections VALUES(?,?,?,?,?,?,?)",
                  (out["tic"], t["seed"], h, t["depth_ppm"], int(t["recovered"]), t["lost_at"], json.dumps(t)))


# ---------------------------------------------------------------- calibration (calibration split only)
def inverted(raw):
    out = dict(raw)
    for k in ("PDCSAP_FLUX", "SAP_FLUX"):
        if k in raw:
            m = np.nanmedian(raw[k])
            out[k] = (2 * m - raw[k]).astype(np.float32)
    return out


def calibrate_star(args):
    """Null detection statistic (flux-inverted) and the shape statistic of symmetric injections."""
    tic, name, spec, n_sym = args
    try:
        raw, meta = load(name)
        p = asd.prepare(raw, spec)
        real = asd.find_signal(p, spec)
        null = asd.find_signal(asd.prepare(inverted(raw), spec), spec)
    except Exception as exc:
        return dict(tic=tic, error=str(exc))
    exposure = float(meta.get("cadence_days") or 2 / 1440)
    sym = []
    for s in seeds_for(tic, dict(spec, version="symmetric-calibration"), n_sym):
        rng = np.random.default_rng(s)
        sig = asd.draw_signal(rng, spec)
        half = sig["sloped_fraction"] * sig["duration"] / 2
        sig.update(asymmetry=0., ingress=half, egress=half)
        fake, E = asd.inject(raw, sig, exposure)
        pf = asd.prepare(fake, spec)
        f = asd.find_signal(pf, spec)
        row = dict(depth_ppm=sig["depth_ppm"], detected=bool(f and asd.matches(f, sig["period"], E, sig["duration"], spec)),
                   sde=None if f is None else f["sde"])
        if row["detected"]:
            centres = asd.covered_events(pf["t"], f["period"], f["epoch"], f["duration"], spec["family"]["event_coverage"])
            if len(centres) >= spec["family"]["min_covered_events"]:
                sh = asd.fit_shape(pf["t"], pf["raw_norm"], centres, f["period"], f["duration"], exposure)
                if sh:
                    row.update(delta_bic=sh["delta_bic"], asymmetry=sh["asymmetry"], jackknife=sh["jackknife_asymmetry"])
        sym.append(row)
    return dict(tic=tic, real_sde=None if real is None else real["sde"], real_period=None if real is None else real["period"],
                null_sde=None if null is None else null["sde"], symmetric=sym)


def null_star(args):
    """Full decision function on a calibration star and on its flux-inverted copy (false-alert workload)."""
    tic, name, spec = args
    raw, meta = load(name)
    out = dict(tic=tic)
    for label, r in (("real", raw), ("inverted", inverted(raw))):
        try:
            v = asd.evaluate(r, meta, spec)
            out[label] = dict(qualifies=v["qualifies"], outcome=v["outcome"],
                              detections=[dict(period=x["period"], sde=x["sde"], outcome=x["outcome"], reason=x.get("reason"))
                                          for x in v["rounds"] if x["outcome"] != "Below detection threshold"])
        except Exception as exc:
            out[label] = dict(qualifies=False, outcome="error", error=str(exc))
    return out


def choose_thresholds(results, spec):
    """Detection: 99th percentile of the flux-inverted null (floor 7). Shape: 99th percentile of delta-BIC among
    symmetric injections that would otherwise pass the asymmetry and jackknife criteria (floor 10)."""
    th = spec["thresholds"]
    null = np.array([r["null_sde"] for r in results if r.get("null_sde") is not None])
    sde = float(max(7.0, np.quantile(null, .99)))
    shape = []
    for r in results:
        for s in r.get("symmetric", []):
            if "delta_bic" in s:
                jk_ok = s["jackknife"] and all(np.sign(x) == np.sign(s["asymmetry"]) and abs(x) >= th["jackknife_abs"] for x in s["jackknife"])
                shape.append(s["delta_bic"] if (abs(s["asymmetry"]) >= th["asymmetry_abs"] and jk_ok) else -np.inf)
    shape = np.array(shape)
    finite = shape[np.isfinite(shape)]
    dbic = float(max(10.0, np.quantile(shape, .99) if len(shape) else 10.0))
    false_shape = float(np.mean(shape >= dbic)) if len(shape) else None
    return dict(sde=round(sde, 2), dbic=round(dbic, 1)), dict(
        null_stars=len(null), null_sde_quantiles={q: float(np.quantile(null, q)) for q in (.5, .9, .99)} if len(null) else {},
        null_above_threshold=int(np.sum(null >= sde)),
        symmetric_injections=sum(len(r.get("symmetric", [])) for r in results),
        symmetric_with_shape_fit=int(len(shape)), symmetric_passing_shape_pre_threshold=int(len(finite)),
        symmetric_false_asymmetry_rate=false_shape)


def freeze(spec, thresholds, summary, extra=None):
    spec = json.loads(json.dumps(spec))
    spec["thresholds"].update(thresholds)
    FROZEN.parent.mkdir(exist_ok=True)
    doc = dict(spec=spec, spec_hash=asd.spec_hash(spec), frozen=archive.utc(), calibration=summary,
               note="Thresholds were set on the calibration split only, before any inference star was analysed.")
    if DRAFT.is_file():
        draft = json.loads(DRAFT.read_text(encoding="utf8"))
        doc.update(supersedes=draft.get("supersedes"), why=draft.get("why"))
    doc.update(extra or {})
    FROZEN.write_text(json.dumps(doc, indent=2), encoding="utf8")
    return doc


# ---------------------------------------------------------------- occurrence bound
def solve_bound(q, k=0, level=.05):
    """Smallest f with P(observed <= k | f) = level. Exact product form for k = 0; Poisson otherwise."""
    q = np.asarray(q, float)
    if k == 0:
        if np.prod(1 - q) > level:
            return None
        lo, hi = 0., 1.
        for _ in range(80):
            mid = (lo + hi) / 2
            if np.prod(1 - mid * q) > level:
                lo = mid
            else:
                hi = mid
        return hi
    if k not in POISSON95:
        return None
    f = POISSON95[k] / q.sum()
    return f if f <= 1 else None


def bound(c, spec, split="inference", bootstrap=400, where="", label="All stars", spec_hash=None):  # noqa: C901
    h = spec_hash or asd.spec_hash(spec)
    rows = [dict(r) for r in c.execute(f"""SELECT tic,qualifies,outcome,efficiency,trials,teff,tmag FROM asd_results
                 WHERE split=? AND spec_hash=? {where}""", (split, h))]
    if not rows:
        return dict(label=label, stars=0)
    tics = [r["tic"] for r in rows]
    inj = {}
    for tic, depth, rec in c.execute("SELECT tic,depth_ppm,recovered FROM asd_injections WHERE spec_hash=?", (h,)):
        inj.setdefault(tic, []).append((depth, rec))
    detections = [r for r in rows if r["qualifies"]]
    known = []
    k = len(detections) - len(known)
    q = np.array([np.mean([x[1] for x in inj.get(t, [])]) if inj.get(t) else 0. for t in tics])
    f = solve_bound(q, k)
    rng = np.random.default_rng(1)
    boots = []
    for _ in range(bootstrap):
        pick = rng.integers(0, len(tics), len(tics))
        qb = []
        for i in pick:
            trials = inj.get(tics[i], [])
            qb.append(rng.binomial(len(trials), q[i]) / len(trials) if trials else 0.)
        b = solve_bound(np.array(qb), k)
        boots.append(np.inf if b is None else b)
    boots = np.array(boots) if boots else np.array([np.inf])
    by_depth = []
    for lo, hi in DEPTH_BINS:
        sel = [x[1] for t in tics for x in inj.get(t, []) if lo <= x[0] < hi]
        r = float(np.mean(sel)) if sel else 0.
        eff_n = r * len(tics)
        fb = POISSON95[k] / eff_n if k in POISSON95 and eff_n > 0 else None
        by_depth.append(dict(depth_ppm=[lo, hi], trials=len(sel), recovery=r, effective_stars=eff_n,
                             bound=fb if fb is not None and fb <= 1 else None))
    all_trials = [x[1] for t in tics for x in inj.get(t, [])]
    return dict(label=label, stars=len(tics), detections=k, mean_efficiency=float(q.mean()),
                effective_stars=float(q.sum()), trials=len(all_trials), recovered=int(sum(all_trials)),
                bound=f, bound_interval_68=[float(np.quantile(boots, .16)), float(np.quantile(boots, .84))]
                if bootstrap and np.isfinite(boots).mean() > .84 else None,
                by_depth=by_depth, outcomes=_count([r["outcome"] for r in rows]))


def _count(items):
    out = {}
    for i in items:
        out[i] = out.get(i, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def transit_probability(period_days, radius_sun=1.0, mass_sun=1.0):
    a_au = (mass_sun * (period_days / 365.25) ** 2) ** (1 / 3)
    return radius_sun * 0.00465047 / a_au


# ---------------------------------------------------------------- unattended operation inside the app
BATCH = 12
REPORT_EVERY = 25


class Wait(Exception):
    """Nothing to do right now (offline, storage full, nothing new); the message explains why."""


def status(**kw):
    kw["updated"] = archive.utc()
    with store.db() as c:
        c.execute("UPDATE asd_status SET " + ",".join(f"{k}=?" for k in kw) + " WHERE id=1", list(kw.values()))


def space_ok():
    import shutil
    with store.db() as c:
        budget = c.execute("SELECT budget_mb FROM survey WHERE id=1").fetchone()[0]
    used = sum(p.stat().st_size for p in store.HOME.glob("astra.sqlite*"))
    used += sum(p.stat().st_size for p in arrays_dir().glob("*.npz"))
    if used + 32 * 2 ** 20 > budget * 2 ** 20:
        raise Wait(f"Storage budget reached ({budget} MB). Raise it in Settings; every saved result is kept.")
    if shutil.disk_usage(store.HOME).free < 512 * 2 ** 20:
        raise Wait("The computer's disk is almost full. Free some space; ASTRA will continue on its own.")


def next_star(spec_hash=None):
    h = spec_hash or asd.spec_hash(load_spec())
    with store.db() as c:
        return c.execute("""SELECT tic,sector,product,state FROM asd_sample s WHERE split='inference' AND
            NOT EXISTS (SELECT 1 FROM asd_verdicts v WHERE v.tic=s.tic AND v.spec_hash=?) AND
            (state='acquired' OR (state IN ('selected','fetch-failed') AND coalesce(next_try,0)<=?))
            ORDER BY CASE state WHEN 'acquired' THEN 0 ELSE 1 END, rowid LIMIT 1""", (h, time.time())).fetchone()


def tick(checkpoint, cache, cfg):
    """Process exactly one star. Each step commits atomically, so an interruption repeats at most one star."""
    if not frozen():
        raise Wait("The experiment has not been calibrated yet.")
    spec = load_spec()
    space_ok()
    row = next_star()
    if row is None:
        status(stage="Looking for more recently observed stars")
        try:
            added, _ = select(BATCH, "inference", cache, cfg)
        except (RuntimeError, ValueError, OSError) as exc:
            raise Wait(f"Cannot reach the NASA archive right now ({exc}). ASTRA will retry automatically.")
        if not added:
            raise Wait("Every star in the recent sectors has been checked. ASTRA will look for new releases later.")
        row = next_star()
        if row is None:
            raise Wait("Waiting to retry downloads that failed.")
    tic, sector, name, state = row
    checkpoint()
    if state != "acquired":
        status(stage="Downloading the star's brightness measurements from NASA", tic=tic, sector=sector,
               observed_from=None, observed_to=None)
        try:
            meta, _ = acquire_one(tic, sector, name, cache, cfg)
        except (RuntimeError, ValueError, OSError, KeyError) as exc:
            with store.db() as c:
                c.execute("""UPDATE asd_sample SET state='fetch-failed',reason=?,failures=coalesce(failures,0)+1,
                             next_try=? + MIN(86400, 600*(1 << MIN(coalesce(failures,0),7))) WHERE tic=?""",
                          (str(exc)[:500], time.time(), tic))
            status(last_error=f"Download of star {tic} failed and will be retried: {exc}")
            return "download failed"
        with store.db() as c:
            record_meta(c, tic, meta)
    with store.db() as c:
        r = c.execute("SELECT observed_from,observed_to FROM asd_sample WHERE tic=?", (tic,)).fetchone()
    status(stage="Checking this star for lopsided repeating dips, then testing how well ASTRA can see them",
           tic=tic, sector=sector, observed_from=r[0], observed_to=r[1])
    out = analyze_star((tic, name, spec, INJECTIONS_PER_STAR), checkpoint)
    checkpoint()
    if out.get("verdict", {}).get("qualifies"):
        out["verdict"]["catalog"] = catalog_check(tic, out["verdict"]["signal"])
    with store.db() as c:
        c.execute("BEGIN IMMEDIATE")
        h = asd.spec_hash(spec)
        if not c.execute("SELECT 1 FROM asd_verdicts WHERE tic=? AND spec_hash=?", (tic, h)).fetchone():
            store_analysis(c, out, spec)  # never commit the same star twice for one version
        done = c.execute("SELECT count(*) FROM asd_results WHERE split='inference' AND spec_hash=?", (h,)).fetchone()[0]
    status(stage="Finished a star; moving to the next one", last_error=None)
    if done % REPORT_EVERY == 0:
        refresh_report()
    return "analyzed"


def catalog_check(tic, signal):
    """Look the star up in NASA's planet and TOI catalogues. An outage is recorded, never treated as 'no match'."""
    try:
        sources = archive.catalog(tic, signal["period"])
    except Exception as exc:
        sources = [dict(table="all", success=False, error=str(exc), rows=[])]
    if all(s.get("success") for s in sources):
        status(last_catalog=archive.utc())
    return sources


def refresh_report():
    try:
        from . import survey_report
        survey_report.write()
        status(last_report=archive.utc())
    except Exception as exc:  # a report failure must not stop the survey
        status(last_error=f"Report update failed: {exc}")


def overview():
    import shutil
    spec = load_spec()
    h = asd.spec_hash(spec)
    with store.db() as c:
        st = dict(c.execute("SELECT * FROM asd_status WHERE id=1").fetchone())
        n = c.execute("SELECT count(*),sum(qualifies),avg(efficiency),min(observed_from),max(observed_to) FROM asd_results "
                      "WHERE split='inference' AND spec_hash=?", (h,)).fetchone()
        waiting = c.execute("""SELECT count(*) FROM asd_sample s WHERE split='inference' AND
            NOT EXISTS (SELECT 1 FROM asd_verdicts v WHERE v.tic=s.tic AND v.spec_hash=?)""", (h,)).fetchone()[0]
        failed = c.execute("SELECT count(*) FROM asd_sample WHERE split='inference' AND state='fetch-failed'").fetchone()[0]
        enabled = c.execute("SELECT enabled,message FROM survey WHERE id=1").fetchone()
        sectors = [r[0] for r in c.execute("SELECT DISTINCT sector FROM asd_results WHERE spec_hash=? ORDER BY sector DESC", (h,))]
        b = bound(c, spec, bootstrap=0) if n[0] else dict(stars=0)
        candidates = [dict(tic=r[0], sector=r[1]) for r in c.execute(
            "SELECT tic,sector FROM asd_results WHERE split='inference' AND qualifies=1 AND spec_hash=?", (h,))]
    headline = None
    report = report_path("json")
    if report.is_file():
        try:
            from .survey_report import headline as hl
            headline = hl(json.loads(report.read_text(encoding="utf8")))
        except Exception:
            headline = None
    return dict(frozen=frozen(), spec_hash=h, enabled=bool(enabled[0]), message=enabled[1], status=st, stars=n[0],
                unexplained=n[1] or 0, candidates=candidates, efficiency=n[2], first=n[3], last=n[4], waiting=waiting,
                retrying=failed, sectors=sectors, bound=b.get("bound"), headline=headline,
                free_disk_gb=round(shutil.disk_usage(store.HOME).free / 2 ** 30, 1),
                report_ready=report_path("html").is_file(), experiment=active_name(), version=spec["version"])
