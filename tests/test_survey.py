from datetime import datetime, timezone
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from astra import archive, jobs, store, survey
from astra.detectors import brightenings, triage


class SurveyTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.home=Path(self.tmp.name)
        home=patch.object(store,"HOME",self.home)
        home.start()
        self.addCleanup(home.stop)
        store.init()

    def test_two_batches_rotate_sectors_and_resume(self):
        stamp=datetime.now(timezone.utc).strftime("%Y%j%H%M%S")
        def files(cache,sec,cfg,check):
            return {n:f"tess{stamp}-s{sec:04d}-{n:016d}-0120-s_lc.fits" for n in range(10)}
        with patch.object(survey,"recent_sectors",return_value=([100,99,98],archive.utc())),patch.object(archive,"products",side_effect=files):
            first=survey.plan(self.home,{},lambda:None)
            self.assertEqual(len(first),12)
            self.assertEqual(len({r[1] for r in first}),3)
            with store.db() as c:
                for _,_,name in first: survey.record(c,name,True)
            second=survey.plan(self.home,{},lambda:None)
            self.assertEqual(len(second),12)
            self.assertFalse(set(first)&set(second))
        self.assertFalse(survey.recent_product("tess2018206045859-s0001-test",datetime.now(timezone.utc)))
        survey.enqueue_if_due()
        survey.set_enabled(False)
        store.init()
        self.assertFalse(store.overview()["survey"]["enabled"])
        survey.set_enabled(True)
        state=store.overview()
        self.assertEqual(len(state["jobs"]),1)
        self.assertEqual(state["jobs"][0]["state"],"queued")

    def test_brightening_ranked_without_periodic_detection(self):
        t=np.arange(0,5,1/720)
        y=1+np.random.default_rng(12).normal(0,.00045,len(t))
        self.assertEqual(brightenings(t,y)["count"],0)
        y[(t>2.0)&(t<2.07)]+=.004
        measurement=brightenings(t,y)
        finding=triage(dict(detection=dict(selected=False,flags=[]),catalog=[],
                            exploratory=dict(hourly_brightening=measurement)))
        self.assertEqual(finding["category"],"Brightening")
        self.assertIn("incomplete",finding["explanation"])

    def test_toi_fallback_and_nonmatches(self):
        csv=b"TIC ID,TOI,Period (days),TFOPWG Disposition\n12,1.01,3.0,PC\n"
        archive.exofop_snapshot.cache_clear()
        self.addCleanup(archive.exofop_snapshot.cache_clear)
        with patch.object(archive,"fetch",return_value=csv),patch.object(archive,"tap",side_effect=[[],RuntimeError("HTTP Error 400"),[],RuntimeError("HTTP Error 400")]):
            record=archive.catalog(12,3.)[1]
            self.assertTrue(record["success"] and record["rows"][0]["match"])
            absent=archive.catalog(32,3.)[1]
            self.assertTrue(absent["success"])
            self.assertFalse(absent["rows"])

    def test_scheduler_commits_measurement_and_anomaly_together(self):
        survey.enqueue_if_due()
        with store.db() as c:
            jid=c.execute("SELECT id FROM jobs").fetchone()[0]
            c.execute("UPDATE jobs SET state='running' WHERE id=?",(jid,))
        t=np.arange(0,8,1/144)
        y=1+np.random.default_rng(31).normal(0,.0002,len(t))
        y[(t>2.0)&(t<2.075)]+=.004
        cols={"TIME":t,"PDCSAP_FLUX":y,"QUALITY":np.zeros(len(t))}
        meta=dict(tic=123,sector=105,quality_available=True,source="test fixture",unit="relative")
        with patch.object(survey,"plan",return_value=[(123,105,"fixture")]),patch.object(archive,"observation",return_value=(cols,meta)),patch.object(archive,"catalog",return_value=[]):
            jobs.run_job(jid)
        state=store.overview()
        self.assertEqual(state["survey"]["analyzed"],1)
        self.assertIn("Brightening",state["survey"]["findings"][0]["category"])
        self.assertEqual(state["jobs"][0]["state"],"completed")
