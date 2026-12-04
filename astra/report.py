import io
import textwrap
from matplotlib.figure import Figure
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np


def pdf(r):
    a=r["data"]
    d,m=a["detection"],a["meta"]
    out=io.BytesIO()
    with PdfPages(out) as pages:
        fig=Figure(figsize=(8.27,11.69))
        fig.subplots_adjust(top=.88,bottom=.08,hspace=.55,left=.12,right=.95)
        fig.suptitle(f"ASTRA observation report\nTIC {r['tic']}  |  Sector {r['sector']}",fontsize=18)
        ax=fig.add_subplot(311)
        ax.plot(a["original_time"],a["original"],".",ms=.7)
        ax.set(xlabel="Time (BTJD, days)",ylabel=m["unit"],title="Source brightness measurements")
        ax=fig.add_subplot(312)
        ax.plot(a["time"],a["flux"],".",ms=.7)
        ax.set(xlabel="Time (BTJD, days)",ylabel="Relative flux",title="Cleaned and normalized brightness")
        ax=fig.add_subplot(313)
        t=np.array(a["time"])
        p=d["period"]
        phase=(t-d["epoch"]+p/2)%p-p/2
        ax.plot(phase,a["flux"],".",ms=.8,alpha=.35)
        ref=d["baseline_flux"]
        w=d["duration"]/2
        ax.plot([-p/2,-w,-w,w,w,p/2],[ref,ref,ref-d["depth_ppm"]/1e6,ref-d["depth_ppm"]/1e6,ref,ref],color="darkred")
        ax.set(xlabel="Days from fitted dip center",ylabel="Relative flux",title="Repeated cycles aligned with the fitted box")
        pages.savefig(fig)
        lines=[
            "OBSERVATION AND PROVENANCE",f"Saved {r['created']} | {m['flux_product']} | {m['filename']}",
            m["source"],"SHA-256 "+m["sha256"],
            f"{a['processing']['usable_rows']} usable of {a['processing']['input_rows']} source measurements.",
            "Quality flags available: "+str(m["quality_available"]),
            "MEASURED SIGNAL",f"Period {d['period']:.6f} days | Duration {d['duration']*24:.2f} hours | Depth {d['depth_ppm']:.1f} ppm",
            f"Epoch {d['epoch']:.6f} BTJD | {len(d['events'])} covered events | White-noise S/N {d['strength']:.2f}",
            f"Odd/even depths (ppm): {d['odd_ppm']}, {d['even_ppm']}. Secondary depth (ppm): {d['secondary_ppm']}.",
            "CATALOG COMPARISON"]
        for cat in a["catalog"]:
            lines.append(f"{cat['table']} | "+(cat.get("refreshed","Lookup failed") if cat["success"] else cat.get("error","Lookup failed")))
            lines.append(cat["url"])
            lines.extend(f"{row['name']} | {row.get('identification','Exact TIC')} | {row['classification']} | {row['period']} days | period match {row['match']}" for row in cat["rows"])
        if not a["catalog"]: lines.append("Catalog lookup has not been run for this observation.")
        lines+=["INTERPRETATION AND LIMITATIONS",r["status"],*d["flags"],
                "An eclipsing binary, variable star, blended neighbor, or instrumental effect can mimic this signal. White-noise S/N does not account for correlated noise or repeated trials. Catalog matches use TIC plus 2% period agreement.",
                f"Aperture crowding fraction: {m.get('crowding')}. Centroid and pixel-level vetting require external data.",
                "Completed review checks: "+(", ".join(r["checks"]) or "None recorded"),"Review notes: "+(r["notes"] or "None recorded"),
                "REPRODUCTION",f"ASTRA {a['version']}, Python {a['python']}, NumPy {a['numpy']}. {a['method']}.",
                f"Use the cited file and verify its SHA-256. Mode {a['settings']['mode']}, range {d['range_days']} days, {d['period_trials']} log-spaced trials. Trend anchors every 0.8 days. Durations 1, 2, 3 and 4 hours. Full configuration and arrays are available in JSON."]
        if a.get("alternative"):
            alt=a["alternative"]
            lines.append(f"Alternative trend window {alt['window_days']} days: period {alt['period']:.6f} days, depth {alt['depth_ppm']:.1f} ppm.")
        if a.get("residual"):
            residual=a["residual"]
            lines.append(f"After masking {residual['removed']} samples: next peak {residual['period']:.6f} days, S/N {residual['strength']:.1f}, {residual['covered']} covered windows.")
        for x in a.get("exploratory",{}).values():
            lines.append(f"{x['method']}: {x['count']} flagged windows. {x['limitation']}")
        wrapped=[line for entry in lines for line in (textwrap.wrap(str(entry),95) or [""])]
        for start in range(0,len(wrapped),48):
            fig=Figure(figsize=(8.27,11.69))
            for i,line in enumerate(wrapped[start:start+48]):
                fig.text(.07,.95-i*.018,line,fontsize=9,weight="bold" if line.isupper() else "normal")
            pages.savefig(fig)
    return out.getvalue()
