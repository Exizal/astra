"""Experiment ASD-1: repeated asymmetric dips in TESS SPOC two-minute light curves.

One function, evaluate(), decides whether a light curve contains a qualifying signal. The survey, the
injection-recovery harness and the calibration all call it unchanged, so measured efficiencies apply to the
exact procedure that produced the survey verdicts. Times are BTJD days; fluxes are in the archive's units.
"""
import hashlib
import json
import numpy as np

# ---------------------------------------------------------------- frozen specification
SPEC = dict(
    experiment="ASD-1",
    version="1.0.0",
    question=("Among the TESS two-minute targets examined, what fraction of systems oriented so that objects cross "
              "the star show repeated dips whose ingress and egress durations differ strongly?"),
    family=dict(period_days=[0.7, 8.0], duration_hours=[1.0, 6.0], max_duty_cycle=0.08,
                depth_ppm=[300.0, 30000.0], asymmetry_abs=[0.5, 0.95], sloped_fraction=[0.6, 1.0],
                min_covered_events=3, event_coverage=0.5,
                description=("Trapezoid dips repeating on a fixed period with identical shape; ingress and egress "
                             "durations tau_in, tau_out; asymmetry A=(tau_out-tau_in)/(tau_out+tau_in); sloped "
                             "fraction (tau_in+tau_out)/duration.")),
    # Bits excluded from the analysis (SPOC QUALITY): attitude tweak, safe mode, coarse/earth point,
    # Argabrightening, desaturation, manual exclude, impulsive outlier, scattered light, planet-search exclude,
    # bad calibration. The strict variant keeps QUALITY == 0 only.
    quality_mask=1 | 2 | 4 | 8 | 16 | 32 | 128 | 512 | 4096 | 8192 | 16384,
    detrend_days=1.0, alternate_detrend_days=[0.6, 1.6], gap_split_days=0.5, bin_minutes=10.0,
    search_durations_hours=[1.0, 1.5, 2.2, 3.2, 4.5, 6.0], search_period_days=[0.7, 8.0], max_rounds=3,
    # Thresholds below are set by calibrate.py on the calibration split and then frozen.
    thresholds=dict(sde=None, dbic=None, asymmetry_abs=0.3, jackknife_abs=0.15,
                    odd_even_sigma=3.0, secondary_snr=4.0, centroid_sigma=4.0, background_sigma=4.0,
                    variability_amp_ratio=0.3, alias_tolerance=0.03, instrumental_event_fraction=0.5,
                    sap_ratio=[0.4, 2.5], sap_snr=3.0),
    recovery=dict(period_tolerance=0.01, aliases=[1.0, 0.5, 2.0], epoch_tolerance="max(duration/2, 0.05 d)"),
    split=dict(rule="blake2b(TIC) first byte < 52 is calibration (about 20%); the rest is the frozen inference sample"),
    unresolved_rule=("Qualifying signals not matched to a catalogued planet or TOI ephemeris count as detections k. "
                     "The 95% bound is reported with k detections (Poisson limits 3.00, 4.74, 6.30 for k=0,1,2). "
                     "If k > 2 the bound is withheld."),
)
DEFAULT_SPEC = json.loads(json.dumps(SPEC))


def spec_hash(spec=None):
    return hashlib.sha256(json.dumps(spec or SPEC, sort_keys=True).encode()).hexdigest()[:16]


def calibration_split(tic):
    return hashlib.blake2b(str(int(tic)).encode(), digest_size=8).digest()[0] < 52


# ---------------------------------------------------------------- data handling
FIELDS = ("TIME", "PDCSAP_FLUX", "SAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2", "QUALITY")


def compact(cols):
    """Keep the raw columns needed for evaluation and injection (float64 time, float32 others)."""
    out = {"TIME": np.asarray(cols["TIME"], float)}
    for k in FIELDS[1:]:
        if k in cols:
            out[k] = np.asarray(cols[k], np.int32 if k == "QUALITY" else np.float32)
    return out


def usable(raw, strict=False, spec=SPEC):
    q = np.nan_to_num(raw["QUALITY"]).astype(np.int64)
    bad = (q != 0) if strict else (q & spec["quality_mask"]) != 0
    f = raw["PDCSAP_FLUX"]
    keep = np.isfinite(raw["TIME"]) & np.isfinite(f) & (f > 0) & ~bad
    t = raw["TIME"][keep]
    order = np.argsort(t, kind="stable")
    idx = np.flatnonzero(keep)[order]
    t = raw["TIME"][idx]
    first = np.r_[True, np.diff(t) > 0]
    return idx[first]


def segments(t, gap):
    return np.split(np.arange(len(t)), np.flatnonzero(np.diff(t) > gap) + 1)


def detrend(t, y, window, gap=.5, iterations=3):
    """Iterative running median; points >3 sigma from the trend are excluded so dips are not absorbed."""
    trend = np.empty_like(y)
    for seg in segments(t, gap):
        ts, ys = t[seg], y[seg]
        good = np.ones(len(ts), bool)
        for _ in range(iterations):
            step = window / 3
            anchors = np.arange(ts[0], ts[-1] + step, step)
            lo = np.searchsorted(ts, anchors - window / 2)
            hi = np.searchsorted(ts, anchors + window / 2)
            levels, used = [], []
            for a, (i, j) in enumerate(zip(lo, hi)):
                sel = ys[i:j][good[i:j]]
                if len(sel) >= 10:
                    levels.append(np.median(sel))
                    used.append(anchors[a])
            if len(used) < 1:
                tr = np.full(len(ts), np.median(ys))
            else:
                tr = np.interp(ts, used, levels)
            resid = ys / tr - 1
            s = 1.4826 * np.median(np.abs(resid[good] - np.median(resid[good]))) + 1e-12
            new = np.abs(resid) < 3 * s
            if np.array_equal(new, good):
                break
            good = new
        trend[seg] = tr
    return y / trend, trend


def binned(t, y, minutes):
    w = minutes / 1440
    k = np.floor((t - t[0]) / w).astype(np.int64)
    edges = np.r_[0, np.flatnonzero(np.diff(k)) + 1, len(t)]
    n = np.diff(edges)
    tb = np.add.reduceat(t, edges[:-1]) / n
    yb = np.add.reduceat(y, edges[:-1]) / n
    return tb, yb, n


def robust_std(x):
    x = x[np.isfinite(x)]
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) else np.nan


# ---------------------------------------------------------------- periodic box search
def box_search(t, y, w, spec=SPEC, exclude=None):
    """Weighted phase-binned box search. Returns periods, power (S/N), best trial per period.

    t, y: binned detrended flux. w: points per bin (weights). Power is the box depth S/N using the robust
    scatter of the binned series, which already includes correlated noise on the bin timescale.
    """
    lo, hi = spec["search_period_days"]
    span = float(np.ptp(t))
    hi = min(hi, span / 2)
    durs = np.array(spec["search_durations_hours"]) / 24
    if hi <= lo:
        raise ValueError("Observation too short for the period range.")
    dlnp = durs[0] / (3 * span)
    periods = np.exp(np.arange(np.log(lo), np.log(hi), dlnp))
    sigma = robust_std(y - 1) or 1e-6
    ww = w / w.mean()
    yc = (y - 1)
    W = ww.sum()
    power = np.zeros(len(periods))
    best = np.zeros((len(periods), 3))
    t0 = t[0]
    for i, p in enumerate(periods):
        nb = int(np.ceil(p / (durs[0] / 3)))
        ph = ((t - t0) / p % 1 * nb).astype(np.int64)
        cw = np.bincount(ph, ww, nb)
        cy = np.bincount(ph, ww * yc, nb)
        widths = np.maximum(1, np.rint(durs / p * nb).astype(int))
        m = widths.max()
        cw2 = np.r_[0, np.cumsum(np.r_[cw, cw[:m]])]
        cy2 = np.r_[0, np.cumsum(np.r_[cy, cy[:m]])]
        s = np.arange(nb)
        e = s + widths[:, None]
        win = cw2[e] - cw2[s]
        sin = cy2[e] - cy2[s]
        ok = (win >= 3) & (W - win >= 10)
        depth = np.where(ok, -(sin / np.maximum(win, 1e-9)) * W / np.maximum(W - win, 1e-9), 0)
        snr = np.where(ok, depth * np.sqrt(np.maximum(win * (W - win) / W, 0)) / sigma, -np.inf)
        r, c = np.unravel_index(np.argmax(snr), snr.shape)
        power[i] = snr[r, c]
        best[i] = (durs[r], t0 + (c + widths[r] / 2) / nb * p, depth[r, c])
    power[~np.isfinite(power)] = 0
    # Signal detection efficiency against the local periodogram level (removes the rise with period).
    k = 201 if len(power) > 600 else max(11, len(power) // 3 | 1)
    pad = np.pad(power, k // 2, mode="edge")
    windows = np.lib.stride_tricks.sliding_window_view(pad, k)
    level = np.median(windows, axis=1)
    resid = power - level
    scale = 1.4826 * np.median(np.abs(resid - np.median(resid))) + 1e-9
    sde = resid / scale
    return dict(periods=periods, power=power, sde=sde, best=best, sigma=sigma)


def covered_events(t, period, epoch, duration, need=.5, cadence=None):
    cadence = cadence or float(np.median(np.diff(t)))
    expect = max(duration / cadence, 1)
    n0 = int(np.floor((t[0] - epoch) / period)) - 1
    n1 = int(np.ceil((t[-1] - epoch) / period)) + 1
    out = []
    for n in range(n0, n1 + 1):
        c = epoch + n * period
        k = np.searchsorted(t, [c - duration / 2, c + duration / 2])
        if (k[1] - k[0]) >= need * expect:
            out.append(c)
    return out


# ---------------------------------------------------------------- trapezoid shape model
def trapezoid(dt, T, tin, tout):
    """dt relative to event centre; unit depth. Linear ramps of length tin and tout."""
    a = -T / 2
    b = a + tin
    d = T / 2
    c = d - tout
    s = np.zeros_like(dt)
    flat = (dt >= b) & (dt <= c)
    s[flat] = 1
    if tin > 0:
        r = (dt > a) & (dt < b)
        s[r] = (dt[r] - a) / tin
    if tout > 0:
        r = (dt > c) & (dt < d)
        s[r] = (d - dt[r]) / tout
    return s


def integrated(dt, T, tin, tout, exposure):
    """Average over the exposure with three sub-samples."""
    off = np.array([-1, 0, 1]) * exposure / 3
    return np.mean([trapezoid(dt + o, T, tin, tout) for o in off], axis=0)


def event_windows(t, y, centres, duration):
    half = duration / 2 + max(duration, .15)
    rows = []
    for e, c in enumerate(centres):
        k0, k1 = np.searchsorted(t, [c - half, c + half])
        if k1 - k0 < 10:
            continue
        rows.append((e, c, np.arange(k0, k1)))
    return rows


def _project(values, seg_index, nseg, dt):
    """Remove a per-event linear baseline (least squares) from each row of values (shapes x points)."""
    out = values.copy()
    for e in range(nseg):
        m = seg_index == e
        x = dt[m]
        X = np.c_[np.ones(m.sum()), x - x.mean()]
        P = X @ np.linalg.pinv(X)
        out[..., m] = values[..., m] - values[..., m] @ P.T
    return out


def fit_shape(t, y, centres, period, duration, exposure, jackknife=True):
    """Compare symmetric and asymmetric trapezoids with the same events, baselines and integration time.

    y is flux normalised by its median but NOT detrended; each event gets its own linear baseline.
    """
    rows = event_windows(t, y, centres, duration)
    if len(rows) < 3:
        return None
    idx = np.concatenate([r[2] for r in rows])
    seg = np.concatenate([np.full(len(r[2]), i) for i, r in enumerate(rows)])
    dt = np.concatenate([t[r[2]] - r[1] for r in rows])
    yy = y[idx] - 1
    nseg = len(rows)
    yp = _project(yy[None, :], seg, nseg, dt)[0]
    # Noise from points outside every trial shape.
    out = np.abs(dt) > duration * .95
    sigma = robust_std(yp[out]) if out.sum() > 20 else robust_std(yp)
    beta = red_noise(yp[out], max(3, int(duration / 4 / exposure)) if exposure else 3) if out.sum() > 60 else 1.
    s_eff = sigma * beta

    def grid(shifts, Ts, fracs, symmetric):
        shapes, params = [], []
        for sh in shifts:
            for T in Ts:
                for fi, fo in fracs:
                    if symmetric and abs(fi - fo) > 1e-9:
                        continue
                    shapes.append(integrated(dt - sh, T, fi * T, fo * T, exposure))
                    params.append((sh, T, fi, fo))
        S = _project(np.array(shapes), seg, nseg, dt)
        num = S @ yp
        den = np.einsum("ij,ij->i", S, S) + 1e-30
        depth = -num / den
        chi = (yp @ yp - num ** 2 / den) / s_eff ** 2
        chi = np.where(depth > 0, chi, np.inf)
        return chi, depth, params, S

    fr = np.round(np.arange(0, 1.0001, .1), 3)
    fracs = [(a, b) for a in fr for b in fr if a + b <= 1.0001]
    shifts = np.linspace(-duration / 4, duration / 4, 7)
    Ts = duration * np.array([.6, .8, 1., 1.25, 1.55, 1.9])
    results = {}
    for name, sym in (("symmetric", True), ("asymmetric", False)):
        chi, depth, params, _ = grid(shifts, Ts, fracs, sym)
        i = int(np.argmin(chi))
        sh, T, fi, fo = params[i]
        # Finer local pass.
        fine_f = [(a, b) for a in np.clip(fi + np.array([-.05, 0, .05]), 0, 1)
                  for b in np.clip(fo + np.array([-.05, 0, .05]), 0, 1) if a + b <= 1.0001]
        chi2, depth2, params2, S2 = grid(sh + np.array([-1, 0, 1]) * duration / 24,
                                         T * np.array([.93, 1, 1.07]), fine_f, sym)
        j = int(np.argmin(chi2))
        if chi2[j] <= chi[i]:
            chi_best, d_best, p_best, S_best = chi2[j], depth2[j], params2[j], S2[j]
        else:
            chi_best, d_best, p_best = chi[i], depth[i], params[i]
            S_best = _project(integrated(dt - sh, T, fi * T, fo * T, exposure)[None], seg, nseg, dt)[0]
        results[name] = dict(chi2=float(chi_best), depth_ppm=float(d_best * 1e6), shift_days=float(p_best[0]),
                             duration_hours=float(p_best[1] * 24), ingress_hours=float(p_best[2] * p_best[1] * 24),
                             egress_hours=float(p_best[3] * p_best[1] * 24), template=S_best)
    a, s = results["asymmetric"], results["symmetric"]
    N = len(yp)
    dchi = s["chi2"] - a["chi2"]
    dbic = dchi - np.log(N)
    tin, tout = a["ingress_hours"], a["egress_hours"]
    A = 0. if tin + tout <= 0 else (tout - tin) / (tout + tin)
    # Per-event support and depth.
    resid_a = yp + a["depth_ppm"] / 1e6 * a["template"]
    resid_s = yp + s["depth_ppm"] / 1e6 * s["template"]
    events = []
    for e, r in enumerate(rows):
        m = seg == e
        Se = a["template"][m]
        de = -float(Se @ yp[m] / (Se @ Se + 1e-30))
        ee = s_eff / np.sqrt(Se @ Se + 1e-30)
        events.append(dict(time=float(r[1]), points=int(m.sum()), depth_ppm=de * 1e6, depth_err_ppm=float(ee * 1e6),
                           support=float((resid_s[m] @ resid_s[m] - resid_a[m] @ resid_a[m]) / s_eff ** 2)))
    jk = []
    if jackknife and nseg >= 3:
        for e in range(nseg):
            keep = seg != e
            sub_c = [r[1] for k, r in enumerate(rows) if k != e]
            sub = fit_shape_fixed(t, y, sub_c, duration, exposure, a)
            if sub is not None:
                jk.append(sub)
    depths = np.array([ev["depth_ppm"] for ev in events])
    errs = np.array([ev["depth_err_ppm"] for ev in events])
    mean = np.average(depths, weights=1 / errs ** 2)
    depth_chi2 = float(np.sum(((depths - mean) / errs) ** 2) / max(1, len(depths) - 1))
    return dict(asymmetric={k: v for k, v in a.items() if k != "template"},
                symmetric={k: v for k, v in s.items() if k != "template"},
                delta_chi2=float(dchi), delta_bic=float(dbic), asymmetry=float(A), jackknife_asymmetry=jk,
                noise_ppm=float(sigma * 1e6), red_noise_factor=float(beta), points=int(N), events=events,
                depth_consistency_chi2=depth_chi2)


def fit_shape_fixed(t, y, centres, duration, exposure, best):
    """Refit only ingress/egress fractions with the asymmetric solution's centre offset and duration."""
    rows = event_windows(t, y, centres, duration)
    if len(rows) < 2:
        return None
    idx = np.concatenate([r[2] for r in rows])
    seg = np.concatenate([np.full(len(r[2]), i) for i, r in enumerate(rows)])
    dt = np.concatenate([t[r[2]] - r[1] for r in rows])
    yp = _project((y[idx] - 1)[None], seg, len(rows), dt)[0]
    T = best["duration_hours"] / 24
    fr = np.round(np.arange(0, 1.0001, .1), 3)
    fracs = [(a, b) for a in fr for b in fr if a + b <= 1.0001]
    S = _project(np.array([integrated(dt - best["shift_days"], T, a * T, b * T, exposure) for a, b in fracs]),
                 seg, len(rows), dt)
    num = S @ yp
    den = np.einsum("ij,ij->i", S, S) + 1e-30
    chi = np.where(-num / den > 0, -num ** 2 / den, np.inf)
    a, b = fracs[int(np.argmin(chi))]
    return 0. if a + b == 0 else float((b - a) / (a + b))


def red_noise(r, n):
    """Ratio of the scatter of n-point means to the white-noise expectation (Pont et al. 2006 beta)."""
    m = len(r) // n
    if m < 4:
        return 1.
    means = r[:m * n].reshape(m, n).mean(axis=1)
    expected = robust_std(r) / np.sqrt(n)
    return float(np.clip(robust_std(means) / max(expected, 1e-12), 1, 5))


# ---------------------------------------------------------------- ordinary-explanation checks
def local_contrast(t, v, centres, duration, valid=None):
    """In-event mean minus a straight line fitted to the adjacent out-of-event data, combined over events.

    The uncertainty is the larger of the formal error and the event-to-event scatter, so slow drifts and
    structured systematics do not masquerade as significant changes.
    """
    if v is None:
        return None
    v = np.asarray(v, float)
    ok = np.isfinite(v) if valid is None else valid & np.isfinite(v)
    diffs, errs = [], []
    for c in centres:
        inn = ok & (np.abs(t - c) <= duration / 2)
        outn = ok & (np.abs(t - c) > duration) & (np.abs(t - c) <= duration + max(duration, .15))
        if inn.sum() < 3 or outn.sum() < 6 or (t[outn] < c).sum() < 3 or (t[outn] > c).sum() < 3:
            continue
        x = t[outn] - c
        coef = np.polyfit(x, v[outn], 1)
        s = robust_std(v[outn] - np.polyval(coef, x))
        if not np.isfinite(s) or s == 0:
            continue
        diffs.append(v[inn].mean() - np.polyval(coef, (t[inn] - c)).mean())
        errs.append(s * np.sqrt(1 / inn.sum() + 2 / outn.sum()))
    if not diffs:
        return None
    d, e = np.array(diffs), np.array(errs)
    w = 1 / e ** 2
    mean = float(np.sum(w * d) / w.sum())
    err = float(1 / np.sqrt(w.sum()))
    if len(d) >= 4:
        err = max(err, float(np.std(d, ddof=1) / np.sqrt(len(d))))
    return dict(value=mean, error=err, sigma=mean / err if err > 0 else 0., events=len(d))


def lomb_scargle(t, y, pmin=.2, pmax=14., n=3000):
    y = y - y.mean()
    freqs = np.linspace(1 / pmax, 1 / pmin, n)
    best = (0., None, 0.)
    for chunk in np.array_split(freqs, 15):
        w = 2 * np.pi * chunk[:, None]
        tau = np.arctan2(np.sin(2 * w * t).sum(1), np.cos(2 * w * t).sum(1)) / (2 * w[:, 0])
        arg = w * (t - tau[:, None])
        c, s = np.cos(arg), np.sin(arg)
        p = ((c @ y) ** 2 / (c * c).sum(1) + (s @ y) ** 2 / (s * s).sum(1)) / 2
        k = int(np.argmax(p))
        if p[k] > best[0]:
            best = (float(p[k]), float(1 / chunk[k]), 0.)
    if best[1] is None:
        return None
    # Semi-amplitude of the best sinusoid.
    w = 2 * np.pi / best[1]
    X = np.c_[np.sin(w * t), np.cos(w * t), np.ones(len(t))]
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    return dict(period=best[1], semi_amplitude_ppm=float(np.hypot(coef[0], coef[1]) * 1e6))


def binomial_tail(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p)."""
    from math import comb
    return float(sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1)))


def alias_of(p, q, tol):
    return any(abs(p / (q * r) - 1) < tol for r in (.5, 1, 2, 1 / 3, 3))


# ---------------------------------------------------------------- evaluation
class Context:
    """Prepared arrays for one observation; built once per star and reused across injections."""

    def __init__(self, raw, meta, spec=SPEC):
        self.raw, self.meta, self.spec = raw, meta, spec
        self.exposure = float(meta.get("cadence_days") or np.median(np.diff(raw["TIME"][np.isfinite(raw["TIME"])])))


def prepare(raw, spec=SPEC, strict=False, window=None):
    idx = usable(raw, strict, spec)
    t = raw["TIME"][idx]
    f = raw["PDCSAP_FLUX"][idx].astype(float)
    if len(t) < 500 or np.ptp(t) < 5:
        raise ValueError("Too few usable measurements (need 500 cadences spanning 5 days).")
    med = np.median(f)
    y, trend = detrend(t, f / med, window or spec["detrend_days"], spec["gap_split_days"])
    tb, yb, nb = binned(t, y, spec["bin_minutes"])
    return dict(idx=idx, t=t, raw_norm=f / med, y=y, tb=tb, yb=yb, nb=nb)


def find_signal(p, spec, masks=()):
    """Run the box search, masking events of previously examined signals."""
    tb, yb, nb = p["tb"], p["yb"], p["nb"]
    keep = np.ones(len(tb), bool)
    for (P, E, D) in masks:
        ph = (tb - E + P / 2) % P - P / 2
        keep &= np.abs(ph) > D * .75
    if keep.sum() < 200:
        return None
    r = box_search(tb[keep], yb[keep], nb[keep], spec)
    k = int(np.argmax(r["sde"]))
    D, E, depth = r["best"][k]
    return dict(period=float(r["periods"][k]), epoch=float(E), duration=float(D), depth_ppm=float(depth * 1e6),
                sde=float(r["sde"][k]), snr=float(r["power"][k]), sigma_ppm=float(r["sigma"] * 1e6),
                periods=r["periods"], power=r["sde"])


def matches(found, P, E, D, spec=SPEC):
    tol = spec["recovery"]["period_tolerance"]
    for r in spec["recovery"]["aliases"]:
        if abs(found["period"] / (P * r) - 1) < tol:
            ref = min(found["period"], P)
            d = (found["epoch"] - E + ref / 2) % ref - ref / 2
            return abs(d) <= max(D / 2, .05)
    return False


def evaluate(raw, meta, spec=SPEC, keep_periodogram=False, skip_checks=()):
    """Return the ASD-1 verdict for one observation. Pure function of the inputs and the frozen spec."""
    th = spec["thresholds"]
    if th["sde"] is None or th["dbic"] is None:
        raise ValueError("Thresholds are not calibrated. Run calibrate.py first.")
    exposure = float(meta.get("cadence_days") or 2 / 1440)
    p = prepare(raw, spec)
    rounds, masks = [], []
    verdict = dict(experiment=spec["experiment"], version=spec["version"], spec_hash=spec_hash(spec),
                   usable_cadences=int(len(p["t"])), baseline_days=float(np.ptp(p["t"])),
                   noise_ppm_10min=float(robust_std(p["yb"] - 1) * 1e6))
    variability = lomb_scargle(*_binned_raw(p, 30)) if "variability" not in skip_checks else None
    verdict["variability"] = variability
    for round_ in range(spec["max_rounds"]):
        found = find_signal(p, spec, masks)
        if found is None or found["sde"] < th["sde"]:
            if found is not None:
                rounds.append(dict(round=round_ + 1, period=found["period"], epoch=found["epoch"], duration=found["duration"], sde=found["sde"], outcome="Below detection threshold"))
            break
        cand = examine(p, raw, meta, found, spec, exposure, variability, skip_checks)
        if keep_periodogram and round_ == 0:
            verdict["periodogram"] = dict(periods=found["periods"][::4].tolist(), sde=found["power"][::4].tolist())
        cand.pop("periods", None)
        cand.pop("power", None)
        rounds.append(cand)
        masks.append((found["period"], found["epoch"], max(found["duration"], cand.get("duration_fit", 0))))
        if cand["qualifies"]:
            break
    verdict["rounds"] = rounds
    q = [r for r in rounds if r.get("qualifies")]
    verdict["qualifies"] = bool(q)
    verdict["signal"] = q[0] if q else None
    verdict["outcome"] = q[0]["outcome"] if q else (
        "No qualifying signal" if not rounds or all(r["outcome"] == "Below detection threshold" for r in rounds)
        else "Signals found, all explained or outside the family")
    return verdict


def _binned_raw(p, minutes):
    tb, yb, _ = binned(p["t"], p["raw_norm"], minutes)
    return tb, yb


def examine(p, raw, meta, found, spec, exposure, variability, skip_checks=()):
    th = spec["thresholds"]
    fam = spec["family"]
    P, E, D = found["period"], found["epoch"], found["duration"]
    cand = {k: found[k] for k in ("period", "epoch", "duration", "depth_ppm", "sde", "snr")}
    cand["duration_hours"] = D * 24
    checks = []

    def check(name, passed, measurement, explanation=None):
        checks.append(dict(check=name, passed=bool(passed) if passed is not None else None,
                           measurement=measurement, explanation=explanation))
        return passed

    centres = covered_events(p["t"], P, E, D, fam["event_coverage"])
    cand["covered_events"] = len(centres)
    if len(centres) < fam["min_covered_events"]:
        cand.update(checks=checks, qualifies=False, outcome="Insufficient observations",
                    reason=f"Only {len(centres)} covered events; the family requires {fam['min_covered_events']}.")
        return cand
    shape = fit_shape(p["t"], p["raw_norm"], centres, P, D, exposure)
    if shape is None:
        cand.update(checks=checks, qualifies=False, outcome="Insufficient observations", reason="Too few event windows.")
        return cand
    cand["shape"] = shape
    a = shape["asymmetric"]
    T = a["duration_hours"] / 24
    cand["duration_fit"] = T
    centres = [c + a["shift_days"] for c in centres]
    cand["event_times"] = centres
    A = shape["asymmetry"]
    jk = shape["jackknife_asymmetry"]
    jk_ok = bool(jk) and all(np.sign(x) == np.sign(A) and abs(x) >= th["jackknife_abs"] for x in jk)
    check("Shape: asymmetric model preferred", shape["delta_bic"] >= th["dbic"] and abs(A) >= th["asymmetry_abs"],
          dict(delta_bic=shape["delta_bic"], asymmetry=A, threshold_dbic=th["dbic"]))
    check("Shape: every event subset agrees", jk_ok, dict(jackknife=jk))
    shape_ok = shape["delta_bic"] >= th["dbic"] and abs(A) >= th["asymmetry_abs"] and jk_ok
    duty = T / P
    check("Within the frozen family (duty cycle)", duty <= fam["max_duty_cycle"], dict(duty_cycle=duty))
    ordinary, instrumental, notes = [], [], []
    ev = shape["events"]
    odd = [e for i, e in enumerate(ev) if round((e["time"] - centres[0]) / P) % 2]
    even = [e for i, e in enumerate(ev) if not round((e["time"] - centres[0]) / P) % 2]
    if odd and even:
        def wmean(es):
            w = np.array([1 / e["depth_err_ppm"] ** 2 for e in es])
            return float(np.sum(w * [e["depth_ppm"] for e in es]) / w.sum()), float(1 / np.sqrt(w.sum()))
        (do, eo), (de, ee) = wmean(odd), wmean(even)
        if th.get("odd_even_scatter") == "within-parity":
            # ASD-1.1: per-event errors understate real dip-to-dip scatter (correlated stellar noise). Inflate both
            # errors by the scatter of events about their own parity mean; an eclipsing binary's alternation is
            # between the groups, so it does not inflate this. Also require a physically meaningful difference.
            chi = sum(((e["depth_ppm"] - do) / e["depth_err_ppm"]) ** 2 for e in odd) + \
                sum(((e["depth_ppm"] - de) / e["depth_err_ppm"]) ** 2 for e in even)
            dof = len(odd) + len(even) - 2
            scale = float(np.sqrt(max(1., chi / dof))) if dof >= 1 else 1.
            s = abs(do - de) / (np.hypot(eo, ee) * scale)
            rel = abs(do - de) / max(abs(do + de) / 2, 1.)
            ok = not (s >= th["odd_even_sigma"] and rel >= th["odd_even_min_fraction"])
            measured = dict(sigma=float(s), relative_difference=float(rel), scatter_scale=scale)
        else:
            s = abs(do - de) / np.hypot(eo, ee)
            ok = s < th["odd_even_sigma"]
            measured = dict(sigma=s)
        if not check("Odd and even events have equal depth", ok, measured):
            ordinary.append("eclipsing binary at twice the period (odd/even depths differ)")
    # Secondary eclipse at half phase in detrended flux.
    sec = [E + P / 2 + n * P for n in range(-60, 60)]
    sec = [c for c in sec if p["t"][0] <= c <= p["t"][-1]]
    sc = local_contrast(p["t"], p["y"], sec, T)
    if sc:
        snr = -sc["sigma"]
        sdepth = -sc["value"] * 1e6
        if "secondary_min_fraction" in th:
            # ASD-1.1: tiny half-phase wobbles from stellar variability are not eclipses; require a secondary that
            # is a meaningful fraction of the primary as well as significant.
            ok = not (snr >= th["secondary_snr"] and sdepth >= th["secondary_min_fraction"] * abs(a["depth_ppm"]))
        else:
            ok = snr < th["secondary_snr"]
        if not check("No secondary dip at half phase", ok, dict(snr=snr, depth_ppm=sdepth)):
            ordinary.append("eclipsing binary (secondary eclipse at half phase)")
    if variability and "variability" not in skip_checks:
        ratio = variability["semi_amplitude_ppm"] / max(abs(a["depth_ppm"]), 1)
        al = alias_of(P, variability["period"], th["alias_tolerance"])
        if not check("Not a harmonic of stellar variability", not (al and ratio >= th["variability_amp_ratio"]),
                     dict(variability_period=variability["period"], amplitude_ratio=ratio)):
            ordinary.append("stellar rotation or pulsation (period matches the dominant variability)")
    # Instrumental: momentum dumps and gap edges.
    q = np.nan_to_num(raw["QUALITY"]).astype(np.int64)
    dumps = raw["TIME"][(q & 32) != 0]
    dumps = dumps[np.isfinite(dumps)]
    reach = T / 2 + 1 / 24
    near = sum(bool(len(dumps)) and np.min(np.abs(dumps - c)) < reach for c in centres)
    # Chance that an event lands near a dump, from the dump rate; flag only alignments unlikely by chance.
    chance = min(1., len(dumps) * 2 * reach / max(np.ptp(p["t"]), 1e-9))
    tail = binomial_tail(near, len(centres), chance)
    if not check("Events avoid momentum dumps",
                 not (near / len(centres) >= th["instrumental_event_fraction"] and tail < .01),
                 dict(events_near_dump=int(near), chance_per_event=chance, chance_probability=tail)):
        instrumental.append(f"{near} of {len(centres)} events coincide with reaction-wheel momentum dumps")
    gaps = np.flatnonzero(np.diff(p["t"]) > .25)
    edges = np.r_[p["t"][gaps], p["t"][gaps + 1], p["t"][0], p["t"][-1]]
    neare = sum(np.min(np.abs(edges - c)) < T / 2 + .1 for c in centres)
    if not check("Events avoid data-gap edges", neare / len(centres) < th["instrumental_event_fraction"], dict(events_near_gap=int(neare))):
        instrumental.append(f"{neare} of {len(centres)} events sit at the edge of a data gap")
    ti = raw["TIME"]
    valid = np.zeros(len(ti), bool)
    valid[p["idx"]] = True
    bk = local_contrast(ti, raw.get("SAP_BKG"), centres, T, valid)
    sap_flux = raw.get("SAP_FLUX")
    if bk is not None and sap_flux is not None:
        level = np.nanmedian(sap_flux[p["idx"]])
        z = bk["sigma"]
        # Only a background change large enough to produce a sizeable part of the dip counts against it.
        share = abs(bk["value"] / level) / max(abs(a["depth_ppm"]) / 1e6, 1e-9)
        bad = abs(z) >= th["background_sigma"] and share >= .25
        if not check("Background does not change during events", not bad,
                     dict(sigma=float(z), change_fraction=float(bk["value"] / level), share_of_dip=float(share))):
            instrumental.append("sky background changes during the events (scattered light or background error)")
    else:
        check("Background does not change during events", None, "Background column unavailable")
    cen = [local_contrast(ti, raw.get(k), centres, T, valid) for k in ("MOM_CENTR1", "MOM_CENTR2")]
    if all(cen):
        z = float(np.hypot(cen[0]["sigma"], cen[1]["sigma"]))
        shift = float(np.hypot(cen[0]["value"], cen[1]["value"]))
        # A neighbour at least 0.25 pixel (about 5 arcsec) away that causes the dip moves the centroid by roughly
        # depth x separation; smaller significant shifts are consistent with the target itself.
        blend = z >= th["centroid_sigma"] and shift >= .25 * abs(a["depth_ppm"]) / 1e6
        if not check("Light centroid stays on the target", not blend,
                     dict(sigma=z, shift_pixels=[cen[0]["value"], cen[1]["value"]])):
            ordinary.append("light from a nearby star (centroid moves during the events)")
    else:
        check("Light centroid stays on the target", None, "Centroid columns unavailable")
    if sap_flux is not None:
        s = sap_flux[p["idx"]].astype(float)
        s_norm = s / np.nanmedian(s)
        sd = local_contrast(p["t"], s_norm, centres, T)
        pd = local_contrast(p["t"], p["raw_norm"], centres, T)
        if sd and pd and pd["value"] < 0:
            ratio = sd["value"] / pd["value"]
            ok = (th["sap_ratio"][0] <= ratio <= th["sap_ratio"][1]) and -sd["sigma"] >= th["sap_snr"]
            if not check("Signal also present in simple-aperture flux", ok, dict(ratio=ratio, sap_snr=-sd["sigma"])):
                instrumental.append("signal absent or different in simple-aperture flux (processing artifact)")
    else:
        check("Signal also present in simple-aperture flux", None, "SAP flux unavailable")
    if (meta.get("teff") or 0) > 7000:
        notes.append("Hot star: gravity darkening on a rapidly rotating star can make a planet transit asymmetric.")
    if shape["depth_consistency_chi2"] > 4:
        notes.append("Event depths vary more than the noise; disintegrating-planet dust tails behave this way.")
    if A > 0:
        notes.append("Slow egress after a sharper ingress resembles a trailing dust tail (disintegrating planet or comet).")
    # Robustness checks only for otherwise qualifying candidates (they are expensive).
    pre = shape_ok and duty <= fam["max_duty_cycle"] and not ordinary and not instrumental
    if pre and "robustness" not in skip_checks:
        stable = []
        for w in spec["alternate_detrend_days"]:
            try:
                f2 = find_signal(prepare(raw, spec, window=w), spec)
                stable.append(bool(f2 and f2["sde"] >= th["sde"] * .8 and alias_of(f2["period"], P, .01)))
            except ValueError:
                stable.append(False)
        if not check("Survives a different detrending window", any(stable), dict(windows=spec["alternate_detrend_days"], recovered=stable)):
            instrumental.append("signal disappears when the detrending window changes")
        try:
            f3 = find_signal(prepare(raw, spec, strict=True), spec)
            ok = bool(f3 and f3["sde"] >= th["sde"] * .8 and alias_of(f3["period"], P, .01))
        except ValueError:
            ok = False
        if not check("Survives strict quality filtering", ok, dict(recovered=ok)):
            instrumental.append("signal depends on cadences flagged by the spacecraft")
    cand["checks"] = checks
    cand["notes"] = notes
    if not shape_ok:
        cand.update(qualifies=False, outcome="Ordinary dip shape" if not (ordinary or instrumental) else (
            "Likely instrumental" if instrumental else "Consistent with a known kind of source"),
            reason=f"Ingress/egress asymmetry {A:+.2f}, preference over a symmetric dip {shape['delta_bic']:.1f} (BIC).")
    elif duty > fam["max_duty_cycle"]:
        cand.update(qualifies=False, outcome="Outside the frozen family",
                    reason=f"Dip lasts {duty:.0%} of the cycle; the family allows {fam['max_duty_cycle']:.0%}. Usually stellar variability.")
    elif instrumental:
        cand.update(qualifies=False, outcome="Likely instrumental", reason="; ".join(instrumental) + ".")
    elif ordinary:
        cand.update(qualifies=False, outcome="Consistent with a known kind of source", reason="; ".join(ordinary) + ".")
    else:
        cand.update(qualifies=True, outcome="Unusual: passes every automated check",
                    reason="Repeated asymmetric dips survive every automated ordinary-explanation test. Human follow-up required.")
    cand["competing"] = ordinary + instrumental + notes
    return cand


# ---------------------------------------------------------------- injection
def draw_signal(rng, spec=SPEC):
    fam = spec["family"]
    for _ in range(1000):
        P = float(np.exp(rng.uniform(*np.log(fam["period_days"]))))
        T = float(rng.uniform(*fam["duration_hours"]) / 24)
        if T / P <= fam["max_duty_cycle"]:
            break
    depth = float(np.exp(rng.uniform(*np.log(fam["depth_ppm"]))))
    A = float(rng.uniform(*fam["asymmetry_abs"]) * rng.choice([-1, 1]))
    s = float(rng.uniform(*fam["sloped_fraction"]))
    tin, tout = s * T * (1 - A) / 2, s * T * (1 + A) / 2
    return dict(period=P, duration=T, depth_ppm=depth, asymmetry=A, sloped_fraction=s, ingress=tin, egress=tout,
                phase=float(rng.uniform()))


def inject(raw, sig, exposure):
    t = raw["TIME"]
    E = np.nanmin(t) + sig["phase"] * sig["period"]
    dt = (t - E + sig["period"] / 2) % sig["period"] - sig["period"] / 2
    model = 1 - sig["depth_ppm"] / 1e6 * integrated(np.nan_to_num(dt), sig["duration"], sig["ingress"], sig["egress"], exposure)
    out = dict(raw)
    out["PDCSAP_FLUX"] = (raw["PDCSAP_FLUX"] * model).astype(np.float32)
    if "SAP_FLUX" in raw:
        # Dilution: the SAP aperture also collects light from other stars; the target's dip is diluted by CROWDSAP.
        out["SAP_FLUX"] = raw["SAP_FLUX"] * (1 - (1 - model))
    return out, E


def injection_trial(raw, meta, seed, spec=SPEC):
    rng = np.random.default_rng(seed)
    sig = draw_signal(rng, spec)
    exposure = float(meta.get("cadence_days") or 2 / 1440)
    fake, E = inject(raw, sig, exposure)
    rec = dict(seed=int(seed), **{k: v for k, v in sig.items()}, epoch=E)
    try:
        v = evaluate(fake, meta, spec)
    except ValueError as exc:
        rec.update(recovered=False, lost_at="unusable: " + str(exc))
        return rec
    hit = None
    for r in v["rounds"]:
        if "period" in r and matches(r, sig["period"], E, sig["duration"], spec):
            hit = r
            break
    rec["recovered"] = bool(hit and hit.get("qualifies"))
    if rec["recovered"]:
        rec["lost_at"] = None
    elif hit is None:
        rec["lost_at"] = "not detected"
    else:
        rec["lost_at"] = hit["outcome"]
    rec["found"] = None if hit is None else dict(period=hit["period"], sde=hit["sde"],
                                                 asymmetry=hit.get("shape", {}).get("asymmetry"))
    return rec
