"""Reader for fixed-width scalar columns of the TESS SPOC LIGHTCURVE extension only."""
import re
import numpy as np

COLUMNS = ("TIME","QUALITY","SAP_FLUX","PDCSAP_FLUX","PDCSAP_FLUX_ERR","SAP_BKG","MOM_CENTR1","MOM_CENTR2","POS_CORR1","POS_CORR2")
TYPES = {"L":"S1","A":"S1","B":"u1","I":">i2","J":">i4","K":">i8","E":">f4","D":">f8","C":">c8","M":">c16"}


def header(data, pos):
    result = {}
    start = pos
    while pos+80 <= len(data):
        card = data[pos:pos+80].decode("ascii")
        pos += 80
        key = card[:8].strip()
        if key == "END":
            return result, start + ((pos-start+2879)//2880)*2880
        if card[8:10] != "= ":
            continue
        raw = card[10:].lstrip()
        if raw.startswith("'"):
            result[key] = raw[1:].split("'")[0].strip()
        else:
            result[key] = raw.split("/")[0].strip()
    raise ValueError("Incomplete FITS header.")


def extract(data, expected_tic=None, expected_sector=None):
    primary,pos = header(data,0)
    if primary.get("SIMPLE")!="T" or primary.get("NAXIS")!="0" or primary.get("TELESCOP")!="TESS":
        raise ValueError("Expected a TESS SPOC light-curve FITS file.")
    h,pos = header(data,pos)
    if h.get("EXTNAME")!="LIGHTCURVE" or h.get("XTENSION")!="BINTABLE":
        raise ValueError("Missing SPOC LIGHTCURVE table.")
    tic,sector = int(primary["TICID"]),int(primary["SECTOR"])
    if expected_tic and tic!=expected_tic or expected_sector and sector!=expected_sector:
        raise ValueError("FITS identity differs from the archive observation requested.")
    if h.get("TIMESYS")!="TDB" or h.get("TIMEUNIT","d")!="d":
        raise ValueError("Unsupported observation time system.")
    rows,width = int(h["NAXIS2"]),int(h["NAXIS1"])
    if rows<1 or pos+rows*width>len(data):
        raise ValueError("Incomplete FITS measurement table.")
    cols,units,offset = {},{},0
    for i in range(1,int(h["TFIELDS"])+1):
        match = re.fullmatch(r"(\d*)([A-Z])",h[f"TFORM{i}"])
        if not match or match[2] not in TYPES:
            raise ValueError("Unsupported SPOC table column encoding.")
        count = int(match[1] or 1)
        dt = np.dtype(TYPES[match[2]])
        name = h[f"TTYPE{i}"]
        if name in COLUMNS:
            if count!=1 or offset+dt.itemsize>width:
                raise ValueError("Invalid FITS scalar column.")
            arr = np.ndarray((rows,),dtype=dt,buffer=data,offset=pos+offset,strides=(width,)).astype(float)
            arr *= float(h.get(f"TSCAL{i}",1))
            arr += float(h.get(f"TZERO{i}",0))
            cols[name] = arr
            units[name] = h.get(f"TUNIT{i}","")
        offset += dt.itemsize*count
    if offset!=width: raise ValueError("Unsupported FITS row layout.")
    cols["TIME"] += float(h["BJDREFI"])+float(h.get("BJDREFF",0))-2457000
    return cols,dict(tic=tic,sector=sector,unit=units["PDCSAP_FLUX"],sap_unit=units["SAP_FLUX"],
                     tmag=optional(primary.get("TESSMAG")),crowding=optional(h.get("CROWDSAP")),
                     ra=optional(primary.get("RA_OBJ")),dec=optional(primary.get("DEC_OBJ")),
                     observed_from=primary.get("DATE-OBS") or h.get("DATE-OBS"),
                     observed_to=primary.get("DATE-END") or h.get("DATE-END"),
                     flux_product="SPOC PDCSAP",quality_available=True,
                     camera=optional(primary.get("CAMERA")),ccd=optional(primary.get("CCD")),
                     teff=optional(primary.get("TEFF")),radius=optional(primary.get("RADIUS")),
                     flfrcsap=optional(h.get("FLFRCSAP")),cdpp1h_ppm=optional(h.get("CDPP1_0")),
                     cadence_days=optional(h.get("TIMEDEL")),int_time_s=optional(h.get("INT_TIME")))


def optional(value):
    try:
        f = float(value)
        return f if np.isfinite(f) else None
    except (ValueError,TypeError):
        return None
