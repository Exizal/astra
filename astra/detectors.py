"""Exploratory detectors consume one preprocessed sector, in BTJD and relative flux."""
import numpy as np


def isolated_dips(t,y):
    """Non-overlapping one-hour bins relative to a local out-of-window median."""
    scatter=max(np.median(np.abs(np.diff(y)-np.median(np.diff(y))))/.9538726,1e-10)
    groups=np.floor((t-t[0])*24).astype(int)
    edges=np.r_[0,np.flatnonzero(np.diff(groups))+1,len(t)]
    candidates=[]
    for a,b in zip(edges,edges[1:]):
        if b-a<4 or t[b-1]-t[a]<.02: continue
        left=int(np.searchsorted(t,t[a]-.25))
        right=int(np.searchsorted(t,t[b-1]+.25))
        if a-left<5 or right-b<5: continue
        if t[a]-t[a-1]>.025 or t[b]-t[b-1]>.025: continue
        neighbors=np.r_[y[left:a],y[b:right]]
        # A single deviant cadence should not flag an entire hour.
        baseline=np.median(neighbors)
        depth=float(baseline-np.mean(y[a:b]))
        if np.median(baseline-y[a:b])<max(depth*.45,scatter): continue
        if np.max(np.diff(t[a:b]))>.025: continue
        strength=depth/(scatter*np.sqrt(1/(b-a)+1/len(neighbors)))
        if strength>=7:
            candidates.append(dict(center=float(np.mean(t[a:b])),depth_ppm=depth*1e6,samples=int(b-a),strength=float(strength)))
    candidates.sort(key=lambda x:-x["strength"])
    return dict(method="One-hour dimming windows v1",count=len(candidates),windows=candidates[:12],
                limitation="Adjacent windows can describe one event. Correlated noise, preprocessing, and ordinary transits also produce flags.")


def brightenings(t,y):
    result=isolated_dips(t,2-y)
    result["method"]="One-hour brightening windows v1"
    result["limitation"]="Flares, stellar variability and instrument artifacts can all produce bright windows."
    return result


EXPLORATORY_DETECTORS={"hourly_dimming":isolated_dips,"hourly_brightening":brightenings}


def triage(data):
    d=data["detection"]
    catalogs=data["catalog"]
    matches=[row["name"] for source in catalogs for row in source["rows"] if row["match"]]
    items=[]
    if d["selected"]:
        items.append(("Recurring dip",f"Brightness dips by {d['depth_ppm']:.0f} ppm on a {d['period']:.3f}-day cycle across {len(d['events'])} covered windows."))
    for key,label in (("hourly_dimming","Dimming"),("hourly_brightening","Brightening")):
        measurement=data["exploratory"].get(key)
        if measurement and measurement["windows"]:
            strongest=measurement["windows"][0]
            items.append((label,f"{measurement['count']} one-hour {label.lower()} windows flagged. Strongest change {strongest['depth_ppm']:.0f} ppm near BTJD {strongest['center']:.3f}."))
    if not items: return None
    issues=list(d["flags"]) if d["selected"] else []
    if matches and d["selected"]: issues.append("The periodic fit matches "+", ".join(matches)+".")
    if not catalogs or not all(s["success"] for s in catalogs): issues.append("Catalog cross-check incomplete.")
    # Priorities are workload ordering, never astrophysical probabilities.
    priority=1 if matches and len(items)==1 else (2 if d["flags"] and d["selected"] else 3)
    return dict(priority=priority,category=" / ".join(x[0] for x in items),
                explanation=" ".join([text for _,text in items]+issues))
