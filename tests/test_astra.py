import base64
import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from astra import archive,store,jobs
from astra.fits import extract,header
from astra.detectors import isolated_dips
from astra.science import clean,search
from astra.report import pdf

FIX=Path(__file__).parent/"fixtures"
def fixture(name): return base64.b64decode((FIX/name).read_bytes())


class Research(unittest.TestCase):
    def test_known_period_and_repeatability(self):
        c,m=archive.training()
        self.assertFalse(m["quality_available"])
        t,y,_=clean(c["TIME"],c["PDCSAP_FLUX"],c["QUALITY"])
        a,b=search(t,y),search(t,y)
        self.assertEqual(a,b)
        self.assertLess(abs(a["period"]/6.2679-1),.02)
        self.assertEqual(len(a["events"]),5)
        self.assertTrue(180<a["depth_ppm"]<400)

    def test_quality_gaps_and_duplicate_times(self):
        t=np.r_[np.arange(200)*.01,np.arange(200)*.01+5,5]
        y=np.where(t<5,10.,50.)
        q=np.zeros(len(t))
        q[0]=1
        y[1]=np.nan
        times,flat,trend=clean(t,y,q)
        self.assertEqual(len(times),398)
        np.testing.assert_allclose(flat,1)
        self.assertEqual(trend[-1],50)

    def test_fits_reads_genuine_spoc_rows_and_refuses_truncation(self):
        raw=fixture("pi-men-truncated.b64")
        with self.assertRaisesRegex(ValueError,"Incomplete FITS"): extract(raw)
        # The upstream damaged fixture retains the first 23 authentic table rows.
        # Make a test-only table view of those complete records; never use for a search.
        _,ext=header(raw,0)
        h,pos=header(raw,ext)
        n=(len(raw)-pos)//int(h["NAXIS1"])
        data=bytearray(raw[:pos+n*int(h["NAXIS1"])])
        offset=data.index(b"NAXIS2  =",ext,pos)
        data[offset:offset+80]=f"{'NAXIS2':8}= {n:20}".ljust(80).encode()
        cols,meta=extract(bytes(data),261136679,1)
        self.assertEqual(len(cols["TIME"]),n)
        self.assertGreater(np.nanmedian(cols["PDCSAP_FLUX"]),1000)
        self.assertIn("e-",meta["unit"])
        with self.assertRaisesRegex(ValueError,"identity"): extract(bytes(data),10,1)
        with self.assertRaisesRegex(ValueError,"LIGHTCURVE"):
            extract(gzip.decompress(fixture("tess25155310-first-cadences.b64")))

    def test_catalog_failure_and_identifier(self):
        with patch.object(archive,"tap",side_effect=RuntimeError("offline")):
            records=archive.catalog(261136679,6.26)
            self.assertTrue(all(not s["success"] for s in records))
        with patch.object(archive,"tap",side_effect=[[dict(pl_name="Test c",pl_orbper=6.26)],[]]):
            records=archive.catalog(261136679,6.27)
            self.assertTrue(records[0]["rows"][0]["match"])
            self.assertTrue(records[1]["success"])
        with patch.object(archive,"tap",side_effect=[[],[dict(pl_name="Nearby",pl_orbper=6.27)],[],[]]):
            records=archive.catalog(10,6.27,11.,12.)
            self.assertFalse(records[0]["rows"][0]["match"])

    def test_alternating_eclipses(self):
        rng=np.random.default_rng(99)
        t=np.arange(0,18,.008)
        k=np.rint((t-.2)/2).astype(int)
        mask=np.abs(t-.2-2*k)<.06
        y=1+rng.normal(0,.0003,len(t))-mask*np.where(k%2==0,.002,.0013)
        d=search(t,y,1.8,2.2)
        self.assertGreater(d["odd_even_sigma"],3)
        self.assertTrue(any("Alternating" in s for s in d["flags"]))

    def test_single_dimming_and_noise_control(self):
        t=np.arange(0,8,1/720)
        rng=np.random.default_rng(319)
        y=1+rng.normal(0,.0006,len(t))
        self.assertEqual(isolated_dips(t,y)["count"],0)
        y[(t>3.49)&(t<3.57)]-=.004
        d=isolated_dips(t,y)
        self.assertGreater(d["count"],0)
        self.assertLess(abs(d["windows"][0]["center"]-3.53),.1)
        periodic=search(t,y,.6,4)
        self.assertFalse(sum(e["depth_ppm"]>2000 for e in periodic["events"])>=3)


class Persistence(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.location=patch.object(store,"HOME",Path(self.tmp.name))
        self.location.start()
        store.init()
    def tearDown(self):
        self.location.stop()
        self.tmp.cleanup()

    def test_restart_resume_save_report(self):
        jid=jobs.enqueue({"mode":"Archived training"})
        store.init()
        self.assertEqual(store.overview()["jobs"][0]["state"],"paused")
        jobs.control(jid,"resume")
        with store.db() as c: c.execute("UPDATE jobs SET state='running' WHERE id=?",(jid,))
        jobs.run_job(jid)
        store.init()
        state=store.overview()
        self.assertEqual(state["jobs"][0]["state"],"completed")
        r=store.result(state["results"][0]["id"])
        self.assertEqual(r["tic"],261136679)
        self.assertEqual(r["catalog_state"],"unknown")
        self.assertEqual(r["data"]["meta"]["sha256"],archive.SAMPLE_HASH)
        self.assertTrue(pdf(r).startswith(b"%PDF"))

    def test_cancel_and_safe_recovery(self):
        jid=jobs.enqueue({"mode":"Quick"})
        jobs.control(jid,"cancel")
        with self.assertRaises(ValueError): jobs.control(jid,"resume")
        self.assertEqual(store.overview()["results"],[])
        jid=jobs.enqueue({"mode":"Quick"})
        with store.db() as c: c.execute("UPDATE jobs SET state='failed',done=2,total=2,tasks='[]' WHERE id=?",(jid,))
        jobs.control(jid,"resume")
        with store.db() as c:
            row=c.execute("SELECT state,done,tasks FROM jobs WHERE id=?",(jid,)).fetchone()
        self.assertEqual(tuple(row),("queued",0,None))


if __name__=="__main__": unittest.main()
