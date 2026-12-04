"""Sector-local, equal-weight phase-binned box least squares. All times in days."""
import numpy as np

DURATIONS = (1/24, 2/24, 3/24, 4/24)
METHOD = "Equal-weight phase-binned box least squares v1"


def clean(time, flux, quality, window=0.8):
    t, y, q = map(np.asarray, (time, flux, quality))
    keep = np.isfinite(t) & np.isfinite(y) & (y > 0) & (q == 0)
    t, y = t[keep], y[keep]
    order = np.argsort(t, kind="stable")
    t, y = t[order], y[order]
    unique = np.r_[True, np.diff(t) > 0] if len(t) else []
    t, y = t[unique], y[unique]
    if len(t) < 100 or np.ptp(t) < 2:
        raise ValueError("Too few usable measurements or too short an observing interval.")
    # Independent local median anchors on each side of observing gaps.
    baseline = np.empty_like(y, dtype=float)
    for idx in np.split(np.arange(len(t)), np.where(np.diff(t) > max(.15, 8*np.median(np.diff(t))))[0]+1):
        times, values = t[idx], y[idx]
        group = ((times - times[0]) / window).astype(int)
        edges = np.r_[0, np.flatnonzero(np.diff(group))+1, len(times)]
        anchors = [np.median(times[a:b]) for a,b in zip(edges,edges[1:])]
        levels = [np.median(values[a:b]) for a,b in zip(edges,edges[1:])]
        baseline[idx] = np.interp(times, anchors, levels)
    return t, y/baseline, baseline


def search(t, y, lower=.6, upper=12., deep=False, checkpoint=lambda: None):
    span = float(np.ptp(t))
    upper = min(upper, span/2)
    if not .3 <= lower < upper or upper > 30:
        raise ValueError("Period range must fit at least two cycles within the observation.")
    ngrid = int(np.ceil(np.log(upper/lower)*span/(min(DURATIONS)/(4 if deep else 2))))
    if ngrid > 35000:
        raise ValueError("Search grid is too large for one sector. Narrow the period range.")
    periods = np.geomspace(lower, upper, max(128, ngrid))
    shifted = t - t[0]
    centered = y - np.mean(y)
    n = len(t)
    # Difference-based scatter resists slow variability. This is a white-noise diagnostic.
    scatter = max(float(np.median(np.abs(np.diff(y) - np.median(np.diff(y)))) / .9538726), 1e-10)
    powers = np.zeros(len(periods))
    best, peak = -1., None
    for i,p in enumerate(periods):
        if i % 100 == 0:
            checkpoint()
        bins = max(64, int(np.ceil(p/min(DURATIONS)*(4 if deep else 2))))
        phase = np.floor((shifted/p % 1)*bins).astype(int).clip(0,bins-1)
        counts = np.bincount(phase, minlength=bins)
        sums = np.bincount(phase, weights=centered, minlength=bins)
        widths = np.maximum(1, np.rint(np.array(DURATIONS)*bins/p).astype(int))
        cs = np.r_[0., np.cumsum(np.r_[sums, sums[:max(widths)]])]
        cn = np.r_[0, np.cumsum(np.r_[counts, counts[:max(widths)]])]
        starts = np.arange(bins)
        ends = starts + widths[:,None]
        inside = cn[ends]-cn[starts]
        denom = inside*(n-inside)/n
        valid = (inside >= 5) & (n-inside >= 20)
        strength = np.where(valid, -(cs[ends]-cs[starts]) / (scatter*np.sqrt(np.maximum(denom,1e-20))), -np.inf)
        row,col = np.unravel_index(np.argmax(strength), strength.shape)
        powers[i] = max(0., strength[row,col])
        if strength[row,col] > best:
            best = float(strength[row,col])
            peak = (float(p), float(widths[row]*p/bins), float(t[0]+((col+widths[row]/2)%bins)*p/bins))
    if peak is None:
        raise ValueError("No trial had sufficient coverage.")
    period, duration, epoch = peak
    cycle = np.rint((t-epoch)/period).astype(int)
    phase = t-epoch-cycle*period
    mask = np.abs(phase) <= duration/2
    ref = float(np.mean(y[~mask]))
    depth = ref-float(np.mean(y[mask]))
    events = []
    for k in np.unique(cycle[mask]):
        m = mask & (cycle==k)
        if m.sum() >= 3:
            events.append(dict(cycle=int(k), time=float(epoch+k*period), points=int(m.sum()), depth_ppm=float((ref-np.mean(y[m]))*1e6)))
    def subset(m):
        return None if m.sum()<3 else float((ref-np.mean(y[m]))*1e6)
    odd, even = mask & (cycle%2==1), mask & (cycle%2==0)
    odd_depth, even_depth = subset(odd), subset(even)
    odd_even = None
    if odd_depth is not None and even_depth is not None:
        odd_even = abs(odd_depth-even_depth)/(1e6*scatter*np.sqrt(1/odd.sum()+1/even.sum()))
    secondary = (period/2-np.abs(phase)) <= duration/2
    secondary_depth = subset(secondary)
    flags = []
    if len(events)<3: flags.append("Fewer than three covered transit windows.")
    if odd_even is not None and odd_even>3: flags.append("Alternating dips differ by over three white-noise standard errors.")
    if secondary_depth is not None and secondary_depth>max(depth*1e6*.3, 3e6*scatter/np.sqrt(secondary.sum())): flags.append("A second dip may be present halfway through the cycle.")
    if sum(e["depth_ppm"]>0 for e in events)<3: flags.append("Fewer than three windows individually dim relative to baseline.")
    return dict(period=period,duration=duration,epoch=epoch,depth_ppm=depth*1e6,
                strength=best, events=events, odd_ppm=odd_depth,even_ppm=even_depth,
                odd_even_sigma=odd_even,secondary_ppm=secondary_depth,scatter_ppm=scatter*1e6,
                flags=flags, selected=bool(best>=7 and len(events)>=3 and depth>0),
                periods=periods.tolist(),power=powers.tolist(),baseline_flux=ref,
                period_trials=len(periods),range_days=[lower,upper])
