"""Reproducible ASD-1 survey report: JSON record plus a plain-language HTML page anyone can read."""
import html
import json
import platform
from pathlib import Path
import numpy as np
from . import VERSION, archive, asd, experiment, store
from .fits import extract

ROOT = Path(__file__).resolve().parents[1]
PI_MEN = ROOT / "research" / "cache" / "tess2018206045859-s0001-0000000261136679-0120-s_lc.fits"


def controls(spec, c):
    """Positive control (known planet), a predeclared unusual injection into a held-out star, and an ordinary
    signal that a naive dip search would flag."""
    out = {}
    if PI_MEN.is_file():
        cols, meta = extract(PI_MEN.read_bytes())
        v = asd.evaluate(asd.compact(cols), meta, spec)
        r = next((x for x in v["rounds"] if abs(x.get("period", 0) / 6.2679 - 1) < .01), None)
        out["reference_planet"] = dict(name="Pi Mensae c (TOI-144.01), TESS Sector 1", period_found=r and r["period"],
                                       sde=r and r["sde"], outcome=r and r["outcome"],
                                       asymmetry=r and r.get("shape", {}).get("asymmetry"),
                                       events=r and r.get("covered_events"),
                                       depth_ppm=r and r.get("shape", {}).get("asymmetric", {}).get("depth_ppm"),
                                       recovered=bool(r), sha256=meta.get("sha256") or "local cache")
    row = c.execute("SELECT tic,product FROM asd_results WHERE split='inference' AND spec_hash=? AND qualifies=0 "
                    "AND outcome='No qualifying signal' ORDER BY tic LIMIT 1", (asd.spec_hash(spec),)).fetchone()
    if row:
        raw, meta = experiment.load(row[1])
        sig = dict(period=3.3, duration=3 / 24, depth_ppm=2500., asymmetry=.7, sloped_fraction=.9, phase=.37)
        sig.update(ingress=sig["sloped_fraction"] * sig["duration"] * .15, egress=sig["sloped_fraction"] * sig["duration"] * .85)
        fake, E = asd.inject(raw, sig, float(meta.get("cadence_days") or 2 / 1440))
        v = asd.evaluate(fake, meta, spec)
        hit = next((x for x in v["rounds"] if "period" in x and asd.matches(x, sig["period"], E, sig["duration"], spec)), None)
        out["unusual_injection"] = dict(tic=row[0], injected=sig, recovered=bool(hit and hit.get("qualifies")),
                                        outcome=hit and hit["outcome"], asymmetry=hit and hit.get("shape", {}).get("asymmetry"),
                                        delta_bic=hit and hit.get("shape", {}).get("delta_bic"))
    ordinary = []
    for tic, outcome, blob in c.execute("SELECT tic,outcome,verdict FROM asd_results WHERE split='inference' AND spec_hash=? "
                                        "AND outcome LIKE 'Signals found%' ORDER BY tic", (asd.spec_hash(spec),)):
        v = json.loads(__import__("zlib").decompress(blob))
        for r in v["rounds"]:
            if r.get("outcome") in ("Likely instrumental", "Consistent with a known kind of source", "Outside the frozen family"):
                why = [x for x in r.get("competing", []) if not x.startswith(("Slow egress", "Hot star", "Event depths"))]
                ordinary.append(dict(tic=tic, period=r["period"], sde=r["sde"], outcome=r["outcome"],
                                     reason="; ".join(why) or r.get("reason"), asymmetry=r.get("shape", {}).get("asymmetry")))
                break
    out["ordinary_examples"] = sorted(ordinary, key=lambda x: -x["sde"])[:6]
    return out


SOFT_CHECKS = ("Odd and even events have equal depth", "No secondary dip at half phase")


def second_look(c, spec_hash):
    """Real signals that were lopsided by the shape test but rejected only by the odd/even or secondary check.
    Injections show those two checks also reject some genuine on-target dips, so these deserve a human look.
    They do not count as detections under the frozen rules."""
    import zlib
    out = []
    for tic, sector, blob in c.execute("SELECT tic,sector,verdict FROM asd_results WHERE split='inference' "
                                       "AND qualifies=0 AND spec_hash=?", (spec_hash,)):
        v = json.loads(zlib.decompress(blob))
        for r in v["rounds"]:
            checks = {x["check"]: x["passed"] for x in r.get("checks", [])}
            if not checks.get("Shape: asymmetric model preferred") or not checks.get("Shape: every event subset agrees"):
                continue
            if checks.get("Within the frozen family (duty cycle)") is False:
                continue
            failed = [k for k, ok in checks.items() if ok is False]
            if failed and all(k in SOFT_CHECKS for k in failed):
                out.append(dict(tic=tic, sector=sector, period=r["period"], depth_ppm=r["shape"]["asymmetric"]["depth_ppm"],
                                asymmetry=r["shape"]["asymmetry"], delta_bic=r["shape"]["delta_bic"],
                                events=r.get("covered_events"), failed=failed,
                                measurements={x["check"]: x["measurement"] for x in r["checks"] if x["check"] in failed}))
    return out


def vetoed_lopsided(c, spec_hash):
    """Every real signal that passed both shape tests but was rejected by any other check: the dispositions the
    zero-detection statement rests on."""
    import zlib
    out = []
    for tic, sector, blob in c.execute("SELECT tic,sector,verdict FROM asd_results WHERE split='inference' "
                                       "AND spec_hash=?", (spec_hash,)):
        v = json.loads(zlib.decompress(blob))
        for r in v["rounds"]:
            ch = {x["check"]: x for x in r.get("checks", [])}
            if (ch.get("Shape: asymmetric model preferred", {}).get("passed") and
                    ch.get("Shape: every event subset agrees", {}).get("passed") and not r.get("qualifies")):
                out.append(dict(tic=tic, sector=sector, period=r["period"], depth_ppm=r["shape"]["asymmetric"]["depth_ppm"],
                                asymmetry=r["shape"]["asymmetry"], delta_bic=r["shape"]["delta_bic"], outcome=r["outcome"],
                                duty_cycle=r.get("duration_fit", 0) / r["period"],
                                failed={k: x["measurement"] for k, x in ch.items() if x["passed"] is False}))
    return out


def crowding_sensitivity(c, spec_hash, threshold=.8):
    """Injections do not move the light centroid, so a real dip on a crowded star could be lost to the blend check
    without that loss appearing in q_i. Recompute the bound with crowded stars contributing nothing."""
    rows = c.execute("SELECT product,efficiency FROM asd_results WHERE split='inference' AND spec_hash=?",
                     (spec_hash,)).fetchall()
    q, crowd = [], []
    for prod, eff in rows:
        try:
            with np.load(experiment.arrays_dir() / prod.replace(".fits", ".npz")) as z:
                crowd.append(json.loads(str(z["meta"])).get("crowding"))
        except OSError:
            crowd.append(None)
        q.append(eff or 0.)
    q = np.array(q)
    low = np.array([x is None or x < threshold for x in crowd])
    return dict(threshold=threshold, crowded_stars=int(low.sum()), share_of_detection_power=float(q[low].sum() / max(q.sum(), 1e-9)),
                bound_if_crowded_stars_count_for_nothing=experiment.solve_bound(np.where(low, 0., q)))


def soft_check_losses(c, spec_hash):
    rows = [json.loads(p) for (p,) in c.execute("SELECT payload FROM asd_injections WHERE spec_hash=? AND lost_at IN "
                                                "('Consistent with a known kind of source')", (spec_hash,))]
    total = c.execute("SELECT count(*) FROM asd_injections WHERE spec_hash=?", (spec_hash,)).fetchone()[0]
    return dict(rejected_as_known_kind=len(rows), trials=total)


def compare_versions(c, old_hash, new_hash, old_name):
    """The superseded and the current version judged on exactly the same stars."""
    tics = [r[0] for r in c.execute("""SELECT tic FROM asd_results WHERE split='inference' AND spec_hash=?
                                        INTERSECT SELECT tic FROM asd_results WHERE split='inference' AND spec_hash=?""",
                                    (old_hash, new_hash))]
    if not tics:
        return None
    marks = ",".join("?" * len(tics))
    out = dict(stars=len(tics), previous=old_name)
    for label, h in (("before", old_hash), ("after", new_hash)):
        q = np.array([r[0] or 0. for r in c.execute(f"SELECT efficiency FROM asd_results WHERE spec_hash=? AND tic IN ({marks})",
                                                    (h, *tics))])
        k = c.execute(f"SELECT coalesce(sum(qualifies),0) FROM asd_results WHERE spec_hash=? AND tic IN ({marks})", (h, *tics)).fetchone()[0]
        soft = c.execute(f"""SELECT count(*) FROM asd_injections WHERE spec_hash=? AND tic IN ({marks})
                             AND lost_at='Consistent with a known kind of source'""", (h, *tics)).fetchone()[0]
        out[label] = dict(spec_hash=h, detections=int(k), mean_efficiency=float(q.mean()), effective_stars=float(q.sum()),
                          bound=experiment.solve_bound(q, int(k)), lost_to_known_kind_checks=int(soft))
    return out


def collect():
    spec = experiment.load_spec()
    doc = json.loads(experiment.FROZEN.read_text(encoding="utf8"))
    h = asd.spec_hash(spec)
    with store.db() as c:
        states = dict(c.execute("SELECT split||':'||state,count(*) FROM asd_sample GROUP BY 1").fetchall())
        excluded = [dict(r) for r in c.execute("""SELECT s.tic,s.sector,coalesce(v.reason,'not analysed yet: '||s.state) AS reason
            FROM asd_sample s LEFT JOIN asd_verdicts v ON v.tic=s.tic AND v.spec_hash=?
            WHERE s.split='inference' AND (v.tic IS NULL OR v.excluded=1)""", (h,))]
        sample = c.execute("""SELECT count(*),min(observed_from),max(observed_to),group_concat(DISTINCT sector) FROM asd_results
                              WHERE split='inference' AND spec_hash=?""", (h,)).fetchone()
        selection = [json.loads(r[0]) for r in c.execute("SELECT detail FROM asd_log WHERE event='select'")]
        bounds = [experiment.bound(c, spec),
                  experiment.bound(c, spec, where="AND teff < 4000", label="Cool red-dwarf stars (below 4000 K)"),
                  experiment.bound(c, spec, where="AND teff >= 4000 AND teff < 6500", label="Sun-like stars (4000-6500 K)")]
        losses = dict(c.execute("SELECT coalesce(lost_at,'recovered'),count(*) FROM asd_injections WHERE spec_hash=? GROUP BY 1 ORDER BY 2 DESC", (h,)).fetchall())
        by_mag = []
        for lo, hi in ((0, 9), (9, 11), (11, 13), (13, 20)):
            r = c.execute("""SELECT count(*),avg(efficiency) FROM asd_results WHERE split='inference' AND spec_hash=?
                             AND tmag>=? AND tmag<?""", (h, lo, hi)).fetchone()
            by_mag.append(dict(tmag=[lo, hi], stars=r[0], mean_efficiency=r[1]))
        candidates = []
        for tic, sector, blob in c.execute("SELECT tic,sector,verdict FROM asd_results WHERE split='inference' AND qualifies=1 AND spec_hash=?", (h,)):
            v = json.loads(__import__("zlib").decompress(blob))
            candidates.append(dict(tic=tic, sector=sector, signal=v["signal"]))
        ctl = controls(spec, c)
        look = second_look(c, h)
        soft = soft_check_losses(c, h)
        vetoed = vetoed_lopsided(c, h)
        crowd = crowding_sensitivity(c, h)
        sup = doc.get("supersedes") or {}
        comparison = compare_versions(c, sup["spec_hash"], h, sup["name"]) if sup.get("spec_hash") else None
    return dict(experiment=spec["experiment"], version=spec["version"], spec_hash=h, frozen=doc["frozen"],
                revisions=doc.get("revisions", []), calibration={k: v for k, v in doc["calibration"].items() if k != "real_first_peak_sde"},
                spec=spec, generated=archive.utc(), nullcheck=doc.get("nullcheck", {}).get("summary"),
                legacy_workload=doc.get("legacy_workload"),
                nullcheck_hash=doc.get("nullcheck", {}).get("spec_hash"),
                software=dict(astra=VERSION, python=platform.python_version(), numpy=np.__version__,
                              code_sha256={f: __import__("hashlib").sha256((ROOT / "astra" / f).read_bytes()).hexdigest()
                                           for f in ("asd.py", "experiment.py")}),
                sample=dict(analyzed=sample[0], first_observation=sample[1], last_observation=sample[2],
                            sectors=sorted(int(s) for s in (sample[3] or "").split(",") if s),
                            states=states, excluded=excluded, selection=selection),
                bounds=bounds, injection_outcomes=losses, efficiency_by_magnitude=by_mag, candidates=candidates, controls=ctl, second_look=look, soft_check_losses=soft, vetoed_lopsided=vetoed, crowding=crowd,
                comparison=comparison, supersedes=doc.get("supersedes"), why=doc.get("why"),
                code_note="Only the asd.py hash identifies the code that produced the verdicts; experiment.py was extended after the run (app integration) without changing the analysis functions.",
                transit_probability_examples={f"{p} d": experiment.transit_probability(p) for p in (0.7, 3.0, 8.0)})


def nc_text(r):
    n = r.get("nullcheck")
    if not n:
        return "the saved false-alarm check is missing; run run_experiment.py nullcheck."
    inv, real = n["inverted"], n["real"]
    return (f"on {inv['stars']} tuning stars whose light curves were turned upside down (this keeps their real noise and "
            f"wobbles but turns every real dip into a bump) the full search flagged {inv['qualifying']} as unexplained; "
            f"on the same {real['stars']} stars the right way up it flagged {real['qualifying']}. "
            f"({inv['with_detections']} and {real['with_detections']} of them had repeating signals that the checks explained.)"
            + legacy_text(r))


def legacy_text(r):
    lw = r.get("legacy_workload")
    if not lw:
        return ""
    s = lw["summary"]
    return (f" For comparison, ASTRA's previous screen (v0.2) would have sent {s['real']['flagged']} of the {s['real']['stars']} "
            f"real stars and {s['inverted']['flagged']} of the upside-down ones to a human for review.")


def vetoed_rows(r):
    e = html.escape
    rows = r.get("vetoed_lopsided") or []
    if not rows:
        return "<tr><td colspan=6>None.</td></tr>"
    return "".join(f"<tr><td>TIC {x['tic']}</td><td>{x['period']:.3f} d</td><td>{x['depth_ppm']/1e4:.1f}%</td><td>{x['asymmetry']:+.2f}</td>"
                   f"<td>{x['duty_cycle']:.0%}</td><td>{e(', '.join(x['failed']))}</td></tr>" for x in rows)


def version_section(r):
    e = html.escape
    cmp_ = r.get("comparison")
    if not r.get("supersedes"):
        return """<h2>Known weaknesses found while testing</h2><ul>
<li>The alternate-dip and halfway-dip checks are too strict: they treat ordinary dip-to-dip variation and tiny stellar wobbles
as signs of a double star. This lowers ASTRA's catch rate, which makes the limit above weaker but still correct. The next
version of the experiment (ASD-1.1) should measure dip-to-dip scatter from the data and ignore halfway dips under 10% of the main dip.</li>
<li>Faint stars (TESS magnitude above 13) are almost never sensitive enough; the limit is driven by brighter stars.</li></ul>"""
    text = f"""<h2>What changed from {e(r['supersedes']['name'])}</h2>
<p>This is version {e(r['version'])}. The previous version's tests showed that two checks (alternate dips of equal depth, and no
dip halfway round the cycle) wrongly rejected some genuine lopsided dips. They now allow for normal dip-to-dip variation and
ignore halfway dips smaller than a tenth of the main dip. A fake double star with alternating dips, or with a real halfway
eclipse, is still rejected (automated test). The new rules were tuned only on the separate group of tuning stars, then frozen.</p>"""
    if cmp_:
        b, a = cmp_["before"], cmp_["after"]
        text += f"""<table><tr><th>Same {cmp_['stars']} stars</th><th>{e(cmp_['previous'])}</th><th>This version</th></tr>
<tr><td>Unexplained signals</td><td>{b['detections']}</td><td>{a['detections']}</td></tr>
<tr><td>Chance we'd spot one</td><td>{pct(b['mean_efficiency'],1)}</td><td>{pct(a['mean_efficiency'],1)}</td></tr>
<tr><td>Fake dips wrongly blamed on a known kind of source</td><td>{b['lost_to_known_kind_checks']}</td><td>{a['lost_to_known_kind_checks']}</td></tr>
<tr><td>Most systems that could have it</td><td>{one_in(b['bound'])}</td><td>{one_in(a['bound'])}</td></tr></table>"""
    return text + """<h2>Known weaknesses</h2><ul>
<li>Faint stars (TESS magnitude above 13) are almost never sensitive enough; the limit is driven by brighter stars.</li></ul>"""


def look_items(r):
    e = html.escape
    items = r.get("second_look") or []
    if not items:
        return "<li>None.</li>"
    return "".join(
        f"<li>Star TIC {x['tic']} (sector {x['sector']}): {x['events']} dips every {x['period']:.3f} days, about "
        f"{x['depth_ppm']:.0f} ppm deep, lopsidedness {x['asymmetry']:+.2f}. Rejected by: {e(', '.join(x['failed']))}.</li>"
        for x in items)


def pct(x, digits=1):
    return "n/a" if x is None else f"{100 * x:.{digits}f}%"


def one_in(x):
    return "n/a" if not x else f"1 in {1 / x:,.0f}"


def headline(r):
    b = r["bounds"][0]
    n = r["sample"]["analyzed"]
    if r["candidates"]:
        return (f"We examined {n:,} stars that NASA's TESS telescope watched in 2026. {len(r['candidates'])} showed repeating, "
                "lopsided dimming that our automatic checks could not explain. That is a reason for experts to look closer, "
                "not evidence of aliens: dust, comets and instrument quirks can all do this.")
    if b.get("bound") is None:
        return (f"We examined {n:,} stars that NASA's TESS telescope watched in 2026 and found no unexplained repeating, "
                "lopsided dimming. The sample is still too small to set a firm limit; ASTRA keeps adding stars.")
    return (f"We examined {n:,} stars that NASA's TESS telescope watched in 2026 and found no unexplained repeating, "
            f"lopsided dimming. Planting fake ones in the same data showed we would have caught such a pattern {pct(b['mean_efficiency'], 0)} "
            "of the time on average (dips from 0.03% to 3% deep; deep ones far more often), "
            f"so at most about {one_in(b['bound'])} of these star systems, seen edge-on from Earth, can be producing it "
            "(95% confidence).")


CSS = """
:root{--bg:#fbfaf7;--fg:#1d1d1b;--muted:#5d5b55;--card:#ffffff;--line:#e3e0d8;--accent:#2f5d8a;--good:#2e7d4f;--warn:#a6611a}
@media (prefers-color-scheme:dark){:root{--bg:#141413;--fg:#ecebe6;--muted:#a9a69c;--card:#1e1e1c;--line:#34332f;--accent:#8fb6dd;--good:#7cc79a;--warn:#e0a25c}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.6 system-ui,-apple-system,Segoe UI,sans-serif}
main{max-width:860px;margin:0 auto;padding:32px 16px 80px}h1{font-size:1.7rem;line-height:1.25;margin:.2em 0 .4em}
h2{font-size:1.2rem;margin:2.2em 0 .6em}.lead{font-size:1.2rem;background:var(--card);border:1px solid var(--line);border-left:4px solid var(--accent);padding:18px 20px;border-radius:8px}
.muted{color:var(--muted)}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px}
.stat{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:14px}.stat b{display:block;font-size:1.5rem}
table{width:100%;border-collapse:collapse;font-size:.95rem}td,th{text-align:left;padding:7px 8px;border-bottom:1px solid var(--line);vertical-align:top}
.bar{height:10px;background:var(--accent);border-radius:4px}.ok{color:var(--good)}.warn{color:var(--warn)}
details{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 14px;margin:10px 0}summary{cursor:pointer;font-weight:600}
code{font-size:.85em;word-break:break-all}svg{max-width:100%;height:auto}
"""


def dip_svg():
    def path(tin, tout, x0, w, y0, h):
        T = w * .6
        a = x0 + (w - T) / 2
        pts = [(x0, y0), (a, y0), (a + T * tin, y0 + h), (a + T - T * tout, y0 + h), (a + T, y0), (x0 + w, y0)]
        return " ".join(f"{x:.0f},{y:.0f}" for x, y in pts)
    return f"""<svg viewBox="0 0 640 150" role="img" aria-label="A planet's dip is symmetric; the pattern we search for is lopsided">
<g fill="none" stroke-width="3"><polyline stroke="var(--muted)" points="{path(.18, .18, 20, 280, 40, 60)}"/>
<polyline stroke="var(--accent)" points="{path(.08, .7, 340, 280, 40, 60)}"/></g>
<g fill="var(--fg)" font-size="14"><text x="160" y="130" text-anchor="middle">Planet: fades and recovers evenly</text>
<text x="480" y="130" text-anchor="middle">What we hunt: fast fade, slow recovery (or reverse)</text>
<text x="20" y="25" fill="var(--muted)">brightness →</text></g></svg>"""


def render(r):
    e = html.escape
    b = r["bounds"][0]
    cal = r["calibration"]
    ctl = r["controls"]
    rows_depth = "".join(
        f"<tr><td>{d['depth_ppm'][0]/1e4:.2g}%–{d['depth_ppm'][1]/1e4:.2g}% dimming</td><td>{d['trials']}</td>"
        f"<td><div class='bar' style='width:{100*d['recovery']:.0f}%'></div>{pct(d['recovery'],0)}</td><td>{one_in(d['bound'])}</td></tr>"
        for d in b.get("by_depth", []))
    rows_sub = "".join(f"<tr><td>{e(x['label'])}</td><td>{x['stars']}</td><td>{pct(x.get('mean_efficiency'),0)}</td>"
                       f"<td>{one_in(x.get('bound'))}</td></tr>" for x in r["bounds"] if x.get("stars"))
    rows_loss = "".join(f"<tr><td>{e(str(k))}</td><td>{v}</td></tr>" for k, v in r["injection_outcomes"].items())
    rows_out = "".join(f"<tr><td>{e(k)}</td><td>{v}</td></tr>" for k, v in b.get("outcomes", {}).items())
    ex = "".join(f"<tr><td>TIC {o['tic']}</td><td>{o['period']:.3f} d</td><td>{e(o['outcome'])}</td><td>{e(o['reason'] or '')}</td></tr>"
                 for o in ctl.get("ordinary_examples", []))
    cands = "".join(f"<li>TIC {c['tic']} (sector {c['sector']}): {c['signal']['covered_events']} dips every "
                    f"{c['signal']['period']:.3f} days, {c['signal']['shape']['asymmetric']['depth_ppm']:.0f} ppm deep, asymmetry "
                    f"{c['signal']['shape']['asymmetry']:+.2f}. Remaining ordinary explanations: {e('; '.join(c['signal'].get('competing') or ['none identified automatically']))}</li>"
                    for c in r["candidates"]) or "<li>None. No star passed every check.</li>"
    pm = ctl.get("reference_planet", {})
    ui = ctl.get("unusual_injection", {})
    tp = r["transit_probability_examples"]
    all_sys8 = (b["bound"] / tp["8.0 d"]) if b.get("bound") else None
    fam = r["spec"]["family"]
    th = r["spec"]["thresholds"]
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ASTRA Survey Report</title><style>{CSS}</style></head><body><main>
<p class="muted">ASTRA · experiment {e(r['experiment'])} v{e(r['version'])} · generated {e(r['generated'])}</p>
<h1>Are there stars with strange, repeating, lopsided dimming?</h1>
<p class="lead">{e(headline(r))}</p>

<h2>What we looked for, in one picture</h2>
<p>When a planet passes in front of its star, the star dims and recovers evenly. Scientists have suggested that a very large
artificial structure, or anything that is not a round ball, could make a <b>lopsided</b> dip: fast to fade and slow to recover,
or the reverse (Wright et al. 2016; Arnold 2005). We searched for that pattern repeating at least three times.</p>
{dip_svg()}

<div class="grid">
<div class="stat"><b>{r['sample']['analyzed']:,}</b>different stars checked</div>
<div class="stat"><b>{len(r['candidates'])}</b>unexplained lopsided signals</div>
<div class="stat"><b>{pct(b.get('mean_efficiency'),0)}</b>chance we'd catch one if it were there</div>
<div class="stat"><b>{one_in(b.get('bound'))}</b>most systems that could have it</div>
</div>

<h2>What this means for the question "where is everybody?"</h2>
<p>The Fermi paradox asks why we see no sign of other civilizations. This survey is one small, carefully measured piece of
that search. A structure big enough to block a measurable share of its star's light would show up in measurements like these if it
crossed our line of sight, whatever its builders intended, provided the dimming is deep enough for ASTRA to catch (see the table below).
Finding nothing among these stars means such structures, <b>if they make this exact pattern</b>, are not common around them.
It says nothing about civilizations that build differently, live around other stars, or whose structures don't cross our line of sight.</p>
<p>Only systems that happen to be lined up edge-on with Earth can show a dip. For a star like the Sun, that is about
{pct(tp['0.7 d'],0)} of systems if the object circles every 0.7 days, falling to {pct(tp['8.0 d'],0)} at 8 days. Spread over
<i>all</i> such systems, our limit is therefore much weaker: at the cautious end (8 days) it allows up to about {pct(all_sys8,0)}
of them. Treat that as an illustration, not a precise limit.</p>

<h2>Signals that passed every check</h2><ul>{cands}</ul>

<h2>How well does the detector work?</h2>
<p>We planted {b.get('trials',0):,} fake lopsided dips (10 per star) in NASA's measurements before ASTRA's own processing, then ran the
exact same automatic search and checks. This tells us how often a real one would slip through.</p>
<table><tr><th>Size of the dip</th><th>Fake signals</th><th>Caught</th><th>Limit for this size</th></tr>{rows_depth}</table>
<table><tr><th>Group of stars</th><th>Stars</th><th>Caught</th><th>Limit (95%)</th></tr>{rows_sub}</table>

<h2>Proof that the checks work</h2>
<ul>
<li><b>Known planet found:</b> {e(pm.get('name','Pi Mensae'))}: found every {pm.get('period_found') or 0:.3f} days
({pm.get('events') or '?'} dips, about {pm.get('depth_ppm') or 0:.0f} ppm) and correctly labelled
<i>{e(str(pm.get('outcome')))}</i>, because a planet's dip is even, not lopsided.</li>
<li><b>Planted unusual signal found:</b> a fake 0.25%, strongly lopsided dip every 3.3 days hidden in star TIC {ui.get('tic')}
(a star kept out of the tuning) was {'<span class="ok">caught and passed every check</span>' if ui.get('recovered') else '<span class="warn">missed</span>'}
(measured lopsidedness {ui.get('asymmetry') if ui.get('asymmetry') is None else f"{ui['asymmetry']:+.2f}"}).</li>
<li><b>False alarms:</b> {nc_text(r)}</li>
</ul>
<details><summary>Ordinary signals the checks explained away (examples)</summary>
<table><tr><th>Star</th><th>Repeats every</th><th>Verdict</th><th>Why</th></tr>{ex}</table></details>
<details><summary>What happened to every star</summary><table>{rows_out}</table>
<p class="muted">{len(r['sample']['excluded'])} selected stars could not be analysed (reasons recorded in the JSON report).</p></details>
<details><summary>Why fake signals were missed</summary><table>{rows_loss}</table></details>

<h2>Every lopsided signal that was rejected, and why</h2>
<p>These real signals passed the lopsidedness test but failed another check. Zero detections means every one of them has an
ordinary explanation under the frozen rules.</p>
<table><tr><th>Star</th><th>Repeats every</th><th>Depth</th><th>Lopsided</th><th>Share of cycle dimmed</th><th>Failed checks</th></tr>{vetoed_rows(r)}</table>
<p class="muted">Crowded fields: the fake dips did not move the star's light centre, but a real dip in a crowded field could.
{r['crowding']['crowded_stars']} stars share their light with neighbours (more than 20%); together they supply
{pct(r['crowding']['share_of_detection_power'],0)} of the search's power. Counting them as blind changes the limit to
{one_in(r['crowding']['bound_if_crowded_stars_count_for_nothing'])}.</p>

<h2>Worth a second look</h2>
<p>These stars showed a lopsided repeating dip that the shape test accepted, but one of two checks rejected it: the
"alternate dips have equal depth" check or the "no second dip halfway round" check. Our planted-signal tests showed that
these two checks sometimes wrongly reject real lopsided dips ({r['soft_check_losses']['rejected_as_known_kind']} of
{r['soft_check_losses']['trials']:,} planted dips were lost this way). So these stars are listed for a human to look at.
They are <b>not</b> counted as detections: the rules were fixed before the search, and changing them now would bias the result.</p>
<ul>{look_items(r)}</ul>

{version_section(r)}

<h2>Honest limits</h2>
<ul>
<li>Only the TESS two-minute targets, which astronomers chose for their own projects, not random stars.</li>
<li>One 27-day observing period per star; slower patterns (repeating less than every 8 days) are outside this experiment.</li>
<li>Single, one-off dips (like comets) are a separate question this limit does not cover.</li>
<li>Fake signals were added to NASA's already-cleaned light curves, so losses inside NASA's own processing are not measured.</li>
<li>Stars closer than about 5 arcseconds to a neighbour cannot be separated with the data used here.</li>
<li>Thresholds were set on a separate group of {cal.get('null_stars')} stars before the main group was analysed{'; in version 1.0 one rule was revised on that tuning group (see JSON)' if not r.get('supersedes') else ''}.</li>
</ul>

<details><summary>Technical definition (frozen before analysis)</summary>
<p>Period {fam['period_days'][0]}–{fam['period_days'][1]} d; duration {fam['duration_hours'][0]}–{fam['duration_hours'][1]} h;
depth {fam['depth_ppm'][0]:.0f}–{fam['depth_ppm'][1]:.0f} ppm; |A| {fam['asymmetry_abs'][0]}–{fam['asymmetry_abs'][1]} where
A=(τ_out−τ_in)/(τ_out+τ_in); ≥{fam['min_covered_events']} covered events; duty cycle ≤{fam['max_duty_cycle']}.
Detection SDE ≥ {th['sde']}; asymmetric-vs-symmetric trapezoid ΔBIC ≥ {th['dbic']} with |A| ≥ {th['asymmetry_abs']} and
leave-one-event-out agreement. Checks: odd/even depth, secondary eclipse, stellar variability alias, momentum dumps, gap edges,
background, centroid, simple-aperture flux, alternate detrending, strict quality flags. Bound: solve ∏(1−f·qᵢ)=0.05
(Poisson limits if 1–2 detections). Specification hash <code>{e(r['spec_hash'])}</code>.</p>
<p>{e(r.get('code_note',''))} asd.py SHA-256 <code>{e(r['software']['code_sha256']['asd.py'])}</code>.</p>
<p>Software ASTRA {e(r['software']['astra'])}, Python {e(r['software']['python'])}, NumPy {e(r['software']['numpy'])}.
Observations {e(str(r['sample']['first_observation']))} to {e(str(r['sample']['last_observation']))}, sectors {r['sample']['sectors']}.</p></details>
</main></body></html>"""


def write():
    r = collect()
    out = ROOT / "reports"
    out.mkdir(exist_ok=True)
    experiment.report_path("json").write_text(json.dumps(r, indent=2, default=float), encoding="utf8")
    experiment.report_path("html").write_text(render(r), encoding="utf8")
    return experiment.report_path("html")
