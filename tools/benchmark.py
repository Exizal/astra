"""Small reproducible screen of the default detector; no survey completeness claim."""
import json
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from astra.science import clean, search


def run():
    rng=np.random.default_rng(2718)
    t=np.arange(0,20,1/144)
    t=t[(t<8.2)|(t>9.1)]
    rows=[]
    for depth in (0,0,0,0,.0003,.0005,.001,.002):
        period=rng.uniform(2.1,4.9)
        epoch=rng.uniform(0,period)
        base=1+.0002*np.sin(t/2)+rng.normal(0,.0005,len(t))
        occulted=np.abs((t-epoch+period/2)%period-period/2)<.055
        t1,y,_=clean(t,base-depth*occulted,np.zeros(len(t)))
        d=search(t1,y,.6,9)
        rows.append(dict(injected_period=period if depth else None,depth_ppm=depth*1e6,
                         fitted_period=d["period"],screened=d["selected"],strength=d["strength"],
                         recovered=bool(depth and d["selected"] and abs(d["period"]/period-1)<.02)))
    return dict(seed=2718,conditions="20 days, 10-minute cadence, one gap, 500 ppm white noise, 200 ppm sinusoidal trend, 2.64-hour boxes. Four injections from 300 to 2,000 ppm and four controls. Direct period agreement within 2%.",
                recovered=sum(r["recovered"] for r in rows),injected=4,controls=4,
                false_positives=sum(r["screened"] for r in rows if r["injected_period"] is None),trials=rows)


if __name__=="__main__":
    out=run()
    (ROOT/"samples"/"benchmark.json").write_text(json.dumps(out,indent=2),encoding="utf8")
    print({k:v for k,v in out.items() if k!="trials"})
