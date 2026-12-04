import hashlib
import csv
import io
from functools import lru_cache
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError
import numpy as np
from .fits import extract

ROOT = Path(__file__).resolve().parents[1]
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
MANIFEST = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh"
FILE = re.compile(r"tess\d{13}-s(\d{4})-(\d{16})-\d{4}-s_lc\.fits")
SAMPLE_SOURCE = "https://github.com/hisrealme/tess-transit-detector/blob/main/data/pi_men_s1.csv"
SAMPLE_HASH = "90d6086329a92d0f4a9dc77a2d0194a2646d9b658a8d141e9ce4941356ef5341"
ALIASES = {"pi mensae":261136679,"pi men":261136679,"π mensae":261136679,"wasp-18":100100827}


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def fetch(url, limit=24*1024*1024, checkpoint=lambda:None, timeout=18):
    try:
        with urlopen(Request(url,headers={"User-Agent":"ASTRA-TESS/0.3"}),timeout=timeout) as response:
            chunks, size = [],0
            while True:
                checkpoint()
                block = response.read(131072)
                if not block: break
                size += len(block)
                if size>limit: raise ValueError("Archive response exceeds the transfer limit.")
                chunks.append(block)
            return b"".join(chunks)
    except HTTPError as exc:
        try: body=exc.read(2000).decode("utf8","replace")
        except Exception: body=""
        body=" ".join(body.split())[:600]
        raise RuntimeError(f"Archive connection failed ({exc}). Server said: {body or 'nothing'}") from exc
    except (URLError, TimeoutError, OSError) as exc:
        raise RuntimeError(f"Archive connection failed ({exc}). Check the connection or use the archived training observation.") from exc


def tap(query):
    result = json.loads(fetch(TAP+"?"+urlencode({"query":query,"format":"json"})))
    if not isinstance(result,list): raise ValueError("Unexpected catalog response.")
    return result


def target_id(value):
    value = value.strip().lower()
    if not value: return None
    if value in ALIASES: return ALIASES[value]
    m = re.fullmatch(r"(?:tic\s*)?([1-9]\d{0,15})",value)
    if m: return int(m[1])
    if not re.fullmatch(r"[a-z0-9 .+_-]{1,80}",value): raise ValueError("Enter a TIC ID or a catalog host name.")
    rows=tap("select distinct tic_id from pscomppars where lower(hostname)='"+value+"'")
    ids={r["tic_id"] for r in rows if r.get("tic_id")}
    if len(ids)!=1: raise ValueError("No unique host found. Enter its numeric TIC identifier.")
    return target_id(ids.pop())


def products(cache,sector,settings,checkpoint):
    path=cache/f"sector-{sector}.txt"
    if not path.exists() or time.time()-path.stat().st_mtime>7*86400:
        data=fetch(MANIFEST.format(sector),checkpoint=checkpoint)
        if not FILE.search(data.decode()): raise ValueError("The sector has no supported SPOC light-curve manifest.")
        save_cache(path,data,settings)
    names={}
    for m in FILE.finditer(path.read_text(encoding="utf8")):
        if int(m[1])==sector: names[int(m[2])]=m[0]
    return names


def save_cache(path,data,settings):
    path.parent.mkdir(parents=True,exist_ok=True)
    size=sum(p.stat().st_size for p in path.parent.iterdir() if p.is_file() and p!=path)
    if size+len(data)>settings["cache_mb"]*1024**2:
        raise ValueError("Download cache is full. Increase its limit or select another cache folder in Settings.")
    temp=path.with_suffix(path.suffix+".partial")
    temp.write_bytes(data)
    temp.replace(path)


def observation(cache,name,tic,sector,settings,checkpoint,retain=True):
    if not FILE.fullmatch(name): raise ValueError("Unexpected archive filename.")
    url="https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/"+name
    path=cache/name
    cached=path.exists()
    data=path.read_bytes() if cached else fetch(url,checkpoint=checkpoint)
    try:
        cols,meta=extract(data,tic,sector)
    except (ValueError,KeyError,UnicodeError):
        if not cached: raise
        data=fetch(url,checkpoint=checkpoint)
        cols,meta=extract(data,tic,sector)
        cached=False
    if not cached and retain: save_cache(path,data,settings)
    meta.update(source=url,filename=name,sha256=hashlib.sha256(data).hexdigest(),cached=cached)
    return cols,meta


def training():
    p=ROOT/"samples"/"pi_men_s1.csv"
    checksum=hashlib.sha256(p.read_bytes()).hexdigest()
    if checksum!=SAMPLE_HASH: raise ValueError("Training observation checksum differs from the published copy.")
    a=np.loadtxt(p,delimiter=",")
    cols={"TIME":a[:,0]-2457000,"PDCSAP_FLUX":a[:,1],"QUALITY":np.zeros(len(a),int)}
    meta=dict(tic=261136679,sector=1,unit="relative flux",flux_product="Published normalized PDCSAP",
              source=SAMPLE_SOURCE,sha256=checksum,filename=p.name,cached=True,quality_available=False,
              crowding=None,tmag=None,ra=None,dec=None)
    return cols,meta


def catalog(tic,period,ra=None,dec=None):
    sources=[]
    for table,query in [
        ("pscomppars",f"select pl_name,pl_orbper from pscomppars where tic_id='TIC {int(tic)}'"),
        ("toi",f"select toi,tfopwg_disp,pl_orbper from toi where tid={int(tic)}")]:
        source=dict(table=table,url=TAP+"?"+urlencode({"query":query,"format":"json"}),rows=[],success=False)
        try:
            rows=tap(query)
            positional=False
            if not rows and ra is not None and dec is not None and 0<=ra<360 and -90<=dec<=90:
                if table=="toi":
                    # The TOI table has no HTM spatial index (server: ORA-00904 'HTM20'), so CONTAINS fails with
                    # HTTP 400. A coordinate box of the same 3-arcsecond half-width works on both tables.
                    r=0.0008333333
                    w=r/max(np.cos(np.radians(dec)),1e-3)
                    sky=query.split(" where ")[0]+f" where ra between {ra-w:.9f} and {ra+w:.9f} and dec between {dec-r:.9f} and {dec+r:.9f}"
                else:
                    sky=query.split(" where ")[0]+f" where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra:.9f},{dec:.9f},0.0008333333))"
                rows=tap(sky)
                source["position_url"]=TAP+"?"+urlencode({"query":sky,"format":"json"})
                positional=True
            for row in rows:
                p=row.get("pl_orbper")
                source["rows"].append(dict(name=row.get("pl_name") or f"TOI {row.get('toi')}",
                    period=p,classification=row.get("tfopwg_disp") or ("Confirmed planet" if table=="pscomppars" else "Unspecified"),
                    identification="Nearby source within 3 arcsec" if positional else "Exact TIC",
                    match=bool(not positional and p and abs(period/float(p)-1)<=.02)))
            source.update(success=True,refreshed=utc())
        except (RuntimeError,ValueError,KeyError,TypeError) as exc:
            source["error"]=str(exc)
            if table=="toi" and "HTTP Error" in str(exc):
                try:
                    rows, refreshed = exofop_snapshot(int(time.time()//21600))
                    source.update(url=EXOFOP,success=True,refreshed=refreshed,
                                  provider="ExoFOP public TOI list · TIC lookup",rows=[])
                    source["tap_error"]=source.pop("error")
                    for name,p,classification in rows.get(int(tic),[]):
                        source["rows"].append(dict(name=name,period=p,classification=classification,
                            identification="Exact TIC",match=bool(p and abs(period/p-1)<=.02)))
                except (RuntimeError,ValueError,KeyError,OSError) as fallback:
                    source["error"]+=f" ExoFOP lookup also failed: {fallback}"
        sources.append(source)
    return sources


EXOFOP="https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"


@lru_cache(maxsize=1)
def exofop_snapshot(refresh_interval):
    reader=csv.DictReader(io.StringIO(fetch(EXOFOP,limit=32*1024**2,timeout=90).decode("utf-8-sig")))
    required={"TIC ID","TOI","Period (days)","TFOPWG Disposition"}
    if not required.issubset(reader.fieldnames or []): raise ValueError("Unexpected ExoFOP TOI columns.")
    rows={}
    for row in reader:
        if not row["TIC ID"].strip().isdigit(): continue
        try: p=float(row["Period (days)"])
        except (ValueError,TypeError): p=None
        rows.setdefault(int(row["TIC ID"]),[]).append(("TOI "+row["TOI"],p if p and np.isfinite(p) and p>0 else None,row["TFOPWG Disposition"] or "Unspecified"))
    if not rows: raise ValueError("The candidate catalog was empty.")
    return rows,utc()
