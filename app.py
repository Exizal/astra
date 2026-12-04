import argparse
import csv
import io
import json
import logging
import mimetypes
import os
import secrets
import sqlite3
import sys
import tempfile
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import Request,urlopen
from astra import archive as ar,jobs,store,VERSION

ROOT=Path(__file__).resolve().parent
WEB=ROOT/"web"


class Handler(BaseHTTPRequestHandler):
    def log_message(self,*args): pass

    def send(self,body,kind="application/json",status=200,filename=None):
        if kind=="application/json": body=json.dumps(body,allow_nan=False).encode()
        self.send_response(status)
        self.send_header("Content-Type",kind)
        self.send_header("Content-Length",str(len(body)))
        self.send_header("Cache-Control","no-store")
        self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Referrer-Policy","no-referrer")
        self.send_header("Content-Security-Policy","default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; frame-ancestors 'none'; object-src 'none'")
        if filename: self.send_header("Content-Disposition",f'attachment; filename="{filename}"')
        self.end_headers()
        self.wfile.write(body)

    def handle_api(self,post):
        addr=f"127.0.0.1:{self.server.server_port}"
        if self.headers.get("Host")!=addr:
            return self.send({"error":"Loopback host required."},status=403)
        path=urlsplit(self.path).path
        parts=path.strip("/").split("/")
        if post:
            if self.headers.get("X-Astra-Token")!=self.server.token or self.headers.get("Origin",f"http://{addr}")!=f"http://{addr}":
                return self.send({"error":"Reopen ASTRA in its local tab."},status=403)
            size=int(self.headers.get("Content-Length",0))
            if not 0<=size<=65536: raise ValueError("Request too large.")
            body=json.loads(self.rfile.read(size) or b"{}")
            if path=="/api/scan": return self.send({"id":jobs.enqueue(body)})
            if path=="/api/survey":
                from astra import survey
                if type(body.get("enabled")) is not bool: raise ValueError("Specify enabled or paused.")
                survey.set_enabled(body["enabled"])
                return self.send({"ok":True})
            if len(parts)==4 and parts[:2]==["api","job"]:
                jobs.control(int(parts[2]),parts[3])
                return self.send({"ok":True})
            if path=="/api/settings":
                path_value=Path(str(body["cache_dir"])).expanduser()
                cfg=dict(cache_dir=str(path_value),cache_mb=int(body["cache_mb"]),batch=int(body["batch"]),cpu=body["cpu"])
                if not path_value.is_absolute() or not 16<=cfg["cache_mb"]<=100000 or not 1<=cfg["batch"]<=100 or cfg["cpu"] not in ("Low","Balanced"): raise ValueError("Invalid settings. Use an absolute cache folder and valid limits.")
                path_value.mkdir(parents=True,exist_ok=True)
                with store.db() as c:
                    budget=int(body.get("budget_mb",c.execute("SELECT budget_mb FROM survey").fetchone()[0]))
                    if not 128<=budget<=100000: raise ValueError("Research budget must be between 128 and 100000 MB.")
                    c.execute("UPDATE settings SET payload=? WHERE id=1",(json.dumps(cfg),))
                    c.execute("UPDATE survey SET budget_mb=?,next_run=0 WHERE id=1",(budget,))
                return self.send({"ok":True})
            if len(parts)==4 and parts[:2]==["api","result"]:
                rid=int(parts[2])
                if parts[3]=="review":
                    checks=body.get("checks",[])
                    notes=str(body.get("notes",""))[:16000]
                    if body["status"] not in store.STATUSES or not isinstance(checks,list) or any(k not in store.CHECKS for k in checks): raise ValueError("Invalid review.")
                    if body["status"]=="Suspected false positive" and not notes.strip(): raise ValueError("Record the reason for rejecting this signal.")
                    with store.db() as c:
                        if not c.execute("UPDATE results SET notes=?,status=?,checks=? WHERE id=?",(notes,body["status"],json.dumps(checks),rid)).rowcount: raise ValueError("Observation not found.")
                    return self.send({"ok":True})
                if parts[3]=="catalog":
                    r=store.result(rid)
                    a=r["data"]
                    old={s["table"]:s for s in a["catalog"]}
                    a["catalog"]=ar.catalog(r["tic"],r["period"],a["meta"].get("ra"),a["meta"].get("dec"))
                    for s in a["catalog"]:
                        if not s["success"] and s["table"] in old:
                            prior=old[s["table"]]
                            s.update(rows=prior["rows"],refreshed=prior.get("refreshed"))
                    matched=any(row["match"] for s in a["catalog"] for row in s["rows"])
                    lookup="known" if matched else ("unmatched" if all(s["success"] for s in a["catalog"]) else "unknown")
                    store.update_analysis(rid,"catalog",a["catalog"],lookup)
                    return self.send({"ok":True})
                if parts[3]=="residual":
                    r=store.result(rid)
                    if "Inspect each covered transit" not in r["checks"]:
                        raise ValueError("Inspect the individual events and save the corresponding review check before masking them.")
                    import numpy as np
                    from astra.science import search
                    a=r["data"]
                    d=a["detection"]
                    t=np.array(a["time"])
                    phase=(t-d["epoch"]+d["period"]/2)%d["period"]-d["period"]/2
                    mask=np.abs(phase)>d["duration"]*.6
                    if int(mask.sum())<100: raise ValueError("Insufficient coverage after masking.")
                    found=search(t[mask],np.array(a["flux"])[mask],*d["range_days"])
                    residual=dict(period=found["period"],strength=found["strength"],covered=len(found["events"]),
                                  flags=found["flags"],depth_ppm=found["depth_ppm"],duration=found["duration"],
                                  epoch=found["epoch"],removed=int((~mask).sum()),mask_width_durations=1.2)
                    store.update_analysis(rid,"residual",residual)
                    return self.send({"ok":True})
            if path=="/api/stop":
                self.send({"ok":True})
                threading.Thread(target=self.server.shutdown,daemon=True).start()
                return
        else:
            if path=="/api/info": return self.send(dict(name="ASTRA",version=VERSION,token=self.server.token))
            if path=="/api/state":
                from astra import experiment
                data=store.overview()
                data["experiment"]=experiment.overview()
                return self.send(data)
            if path=="/report":
                from astra import experiment
                report=experiment.report_path("html")
                if not report.is_file(): raise ValueError("The first report appears after 25 stars.")
                return self.send(report.read_bytes(),"text/html; charset=utf-8")
            if path=="/report.json":
                from astra import experiment
                return self.send(experiment.report_path("json").read_bytes(),"application/json",filename=experiment.report_path("json").name)
            if path=="/api/preview":
                cols,_=ar.training()
                return self.send(dict(t=cols["TIME"][:430].tolist(),y=cols["PDCSAP_FLUX"][:430].tolist()))
            if path=="/api/benchmark":
                return self.send(json.loads((ROOT/"samples"/"benchmark.json").read_text(encoding="utf8")))
            if path=="/api/backup":
                with tempfile.TemporaryDirectory(dir=store.HOME) as folder:
                    p=Path(folder)/"backup.sqlite"
                    dest=sqlite3.connect(p)
                    try:
                        with store.db() as src: src.backup(dest)
                    finally: dest.close()
                    return self.send(p.read_bytes(),"application/octet-stream",filename="ASTRA-research.sqlite")
            if len(parts) in (3,4) and parts[:2]==["api","result"]:
                r=store.result(int(parts[2]))
                stem=f"ASTRA-TIC-{r['tic']}-S{r['sector']}-{r['id']}"
                if len(parts)==3: return self.send(r)
                if parts[3]=="json": return self.send(r,filename=stem+".json")
                if parts[3]=="brief":
                    a=r["data"]
                    brief=dict(instruction="Explain the measured evidence and competing hypotheses. Label machine-generated interpretation. No claim of confirmation or novelty.",
                               target=r["tic"],sector=r["sector"],review_status=r["status"],source=a["meta"],
                               detection={k:v for k,v in a["detection"].items() if k not in ("periods","power","events")},
                               covered_events=len(a["detection"]["events"]),catalog=a["catalog"],review_notes=r["notes"],
                               residual=a.get("residual"),exploratory=a.get("exploratory",{}))
                    return self.send(brief,filename=stem+"-brief.json")
                if parts[3]=="pdf":
                    from astra.report import pdf
                    return self.send(pdf(r),"application/pdf",filename=stem+".pdf")
                if parts[3]=="csv":
                    s=io.StringIO()
                    writer=csv.writer(s)
                    a=r["data"]
                    writer.writerow(["time_BTJD_days","normalized_flux","trend_source_units"])
                    writer.writerows(zip(a["time"],a["flux"],a["trend"]))
                    return self.send(s.getvalue().encode(),"text/csv",filename=stem+".csv")
            if path in ("/","/app.js","/charts.js","/style.css"):
                p=WEB/("index.html" if path=="/" else path[1:])
                return self.send(p.read_bytes(),mimetypes.guess_type(p)[0] or "application/octet-stream")
        return self.send({"error":"Page not found."},status=404)

    def dispatch(self,post):
        try: self.handle_api(post)
        except (BrokenPipeError,ConnectionResetError,ConnectionAbortedError): pass
        except (ValueError,TypeError,KeyError,RuntimeError,OSError) as exc: self.send({"error":str(exc)},status=400)
        except Exception:
            logging.exception("Request failed")
            self.send({"error":"The operation failed. See research/astra.log for details."},status=500)
    def do_GET(self): self.dispatch(False)
    def do_POST(self): self.dispatch(True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--no-browser",action="store_true")
    parser.add_argument("--stop",action="store_true")
    parser.add_argument("--port",type=int,default=8765)
    args=parser.parse_args()
    base=f"http://127.0.0.1:{args.port}"
    instance=store.HOME/f"instance-{args.port}.txt"
    shutdown_file=store.HOME/f"shutdown-{args.port}.txt"
    if args.stop:
        if instance.is_file():
            nonce=instance.read_text(encoding="ascii")
            shutdown_file.write_text(nonce,encoding="ascii")
            for _ in range(70):
                if not instance.exists(): return
                time.sleep(.1)
        with urlopen(base+"/api/info",timeout=2) as response: info=json.load(response)
        if info.get("name")!="ASTRA": raise SystemExit("No ASTRA server at this address.")
        urlopen(Request(base+"/api/stop",data=b"{}",headers={"X-Astra-Token":info["token"]}),timeout=3).close()
        return
    try: server=ThreadingHTTPServer(("127.0.0.1",args.port),Handler)
    except OSError:
        try:
            with urlopen(base+"/api/info",timeout=2) as response: info=json.load(response)
            if info.get("name")!="ASTRA": raise ValueError()
        except Exception: raise SystemExit("ASTRA could not start. Its local port is already in use.")
        if not args.no_browser: webbrowser.open(base)
        return
    server.token=secrets.token_urlsafe(32)
    store.init()
    instance.write_text(server.token,encoding="ascii")
    logging.basicConfig(filename=store.HOME/"astra.log",level=logging.INFO)
    stop=threading.Event()
    worker=threading.Thread(target=jobs.worker,args=(stop,True),daemon=True)
    worker.start()
    def watch_shutdown():
        while not stop.wait(.4):
            try:
                if shutdown_file.read_text(encoding="ascii")==server.token:
                    server.shutdown()
                    return
            except FileNotFoundError: pass
    threading.Thread(target=watch_shutdown,daemon=True).start()
    if not args.no_browser: webbrowser.open(base)
    try: server.serve_forever()
    except KeyboardInterrupt: pass
    finally:
        stop.set()
        with store.db() as c: c.execute("UPDATE jobs SET state='paused',stage='Paused at shutdown' WHERE state IN ('running','queued')")
        server.server_close()
        worker.join(timeout=2)
        shutdown_file.unlink(missing_ok=True)
        instance.unlink(missing_ok=True)


if __name__=="__main__": main()
