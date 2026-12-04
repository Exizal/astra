"""Experiment ASD-1: detector, checks, limit statistics and unattended operation (offline, synthetic or cached data)."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from astra import archive, asd, experiment, jobs, store, survey

SPEC = experiment.load_spec()
PI_MEN = Path(__file__).resolve().parents[1] / "research" / "cache" / "tess2018206045859-s0001-0000000261136679-0120-s_lc.fits"


def synthetic(seed=0, days=26., noise=4e-4):
    rng = np.random.default_rng(seed)
    t = 3000 + np.arange(0, days, 2 / 1440)
    t = t[(t < 3012.5) | (t > 3013.6)]
    flux = 1e4 * (1 + rng.normal(0, noise, len(t)) + 3e-4 * np.sin(t / 1.7))
    q = np.zeros(len(t), np.int32)
    q[np.isin(np.round((t - 3000) % 3.1, 3), [1.5])] = 32
    raw = dict(TIME=t, PDCSAP_FLUX=flux.astype(np.float32), SAP_FLUX=(flux * 1.02).astype(np.float32),
               SAP_BKG=(50 + rng.normal(0, 1, len(t))).astype(np.float32),
               MOM_CENTR1=(500 + rng.normal(0, 1e-3, len(t))).astype(np.float32),
               MOM_CENTR2=(300 + rng.normal(0, 1e-3, len(t))).astype(np.float32), QUALITY=q)
    return raw, dict(tic=1000 + seed, cadence_days=2 / 1440, teff=5600)


def planted(raw, asymmetry, depth=4000., period=3.7, duration=3 / 24):
    sig = dict(period=period, duration=duration, depth_ppm=depth, asymmetry=asymmetry, sloped_fraction=.9, phase=.3)
    sig.update(ingress=.9 * duration * (1 - asymmetry) / 2, egress=.9 * duration * (1 + asymmetry) / 2)
    return asd.inject(raw, sig, 2 / 1440)


class Detector(unittest.TestCase):
    def test_frozen_specification_is_complete(self):
        self.assertIsNotNone(SPEC["thresholds"]["sde"])
        self.assertIsNotNone(SPEC["thresholds"]["dbic"])
        self.assertEqual(json.loads(experiment.FROZEN.read_text())["spec_hash"], asd.spec_hash(SPEC))

    @unittest.skipUnless(PI_MEN.is_file(), "cached Pi Mensae FITS not present")
    def test_reference_planet_found_and_judged_ordinary(self):
        from astra.fits import extract
        cols, meta = extract(PI_MEN.read_bytes())
        v = asd.evaluate(asd.compact(cols), meta, SPEC)
        hit = [r for r in v["rounds"] if abs(r["period"] / 6.2679 - 1) < .01]
        self.assertTrue(hit, v["rounds"])
        self.assertFalse(v["qualifies"])
        self.assertEqual(hit[0]["outcome"], "Ordinary dip shape")

    def test_lopsided_dip_qualifies_and_symmetric_does_not(self):
        raw, meta = synthetic(1)
        fake, E = planted(raw, .75)
        v = asd.evaluate(fake, meta, SPEC)
        self.assertTrue(v["qualifies"], v["rounds"])
        self.assertTrue(asd.matches(v["signal"], 3.7, E, 3 / 24))
        self.assertGreater(v["signal"]["shape"]["asymmetry"], .3)
        sym, _ = planted(raw, 0.)
        v2 = asd.evaluate(sym, meta, SPEC)
        self.assertFalse(v2["qualifies"])
        self.assertEqual(v2["rounds"][0]["outcome"], "Ordinary dip shape")

    def test_off_target_dip_is_explained_by_centroid_shift(self):
        raw, meta = synthetic(2)
        fake, E = planted(raw, .75, depth=6000)
        sig_mask = fake["PDCSAP_FLUX"] < raw["PDCSAP_FLUX"] * (1 - 1e-4)
        fake["MOM_CENTR1"] = raw["MOM_CENTR1"] + np.where(sig_mask, .02, 0).astype(np.float32)
        v = asd.evaluate(fake, meta, SPEC)
        self.assertFalse(v["qualifies"])
        self.assertIn("nearby star", v["rounds"][0]["reason"])

    def test_events_on_momentum_dumps_are_instrumental(self):
        raw, meta = synthetic(3)
        fake, E = planted(raw, .75, period=3.1)
        # Put a momentum dump inside every planted event.
        t = fake["TIME"]
        ph = (t - E + 3.1 / 2) % 3.1 - 3.1 / 2
        q = fake["QUALITY"].copy()
        q[:] = 0
        q[np.abs(ph) < 1 / 1440] = 32
        fake["QUALITY"] = q
        v = asd.evaluate(fake, meta, SPEC)
        self.assertFalse(v["qualifies"])
        self.assertIn("momentum", json.dumps(v["rounds"][0]))

    def test_binaries_still_rejected_after_relaxed_checks(self):
        """ASD-1.1 relaxes odd/even and secondary checks; genuine binary signatures must still be caught."""
        raw, meta = synthetic(5)
        # Alternating lopsided dips (6000 / 3000 ppm): an eclipsing binary at twice the period.
        a = dict(period=7.4, duration=3 / 24, depth_ppm=6000., asymmetry=.75, sloped_fraction=.9, phase=.3)
        for sig in (a, dict(a, depth_ppm=3000., phase=.8)):
            sig.update(ingress=.9 * sig["duration"] * .125, egress=.9 * sig["duration"] * .875)
        alt, _ = asd.inject(raw, a, 2 / 1440)
        alt, _ = asd.inject(alt, dict(a, depth_ppm=3000., phase=.8), 2 / 1440)
        v = asd.evaluate(alt, meta, SPEC)
        self.assertFalse(v["qualifies"])
        self.assertIn("odd/even", json.dumps(v["rounds"]))
        # Lopsided primary with a 30%-deep secondary eclipse exactly half a cycle later.
        prim, E = planted(raw, .75, depth=5000.)
        sec = dict(period=3.7, duration=3 / 24, depth_ppm=1500., asymmetry=0., sloped_fraction=.9, phase=.8)
        sec.update(ingress=.9 * sec["duration"] / 2, egress=.9 * sec["duration"] / 2)
        both, _ = asd.inject(prim, sec, 2 / 1440)
        v = asd.evaluate(both, meta, SPEC)
        self.assertFalse(v["qualifies"])
        self.assertIn("secondary eclipse", json.dumps(v["rounds"]))

    def test_injection_records_every_loss_stage(self):
        raw, meta = synthetic(4)
        rec = asd.injection_trial(raw, meta, 123, SPEC)
        for key in ("period", "depth_ppm", "asymmetry", "recovered", "lost_at", "seed"):
            self.assertIn(key, rec)
        self.assertEqual(rec, asd.injection_trial(raw, meta, 123, SPEC))


class Bound(unittest.TestCase):
    def test_zero_detection_bound(self):
        f = experiment.solve_bound(np.full(100, .5))
        self.assertAlmostEqual(np.prod(1 - f * np.full(100, .5)), .05, places=3)
        self.assertLess(abs(f - 3 / 50) / f, .05)  # rule of three with effective sample 50
        self.assertIsNone(experiment.solve_bound(np.full(3, .3)))  # too few stars: no informative bound
        self.assertAlmostEqual(experiment.solve_bound(np.full(100, .5), k=1), 4.744 / 50)
        self.assertIsNone(experiment.solve_bound(np.full(100, .5), k=3))

    def test_transit_probability(self):
        self.assertAlmostEqual(experiment.transit_probability(365.25), .00465, places=4)


class Unattended(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.home = Path(self.tmp.name)
        for target, value in ((store, "HOME"),):
            p = patch.object(target, value, self.home)
            p.start()
            self.addCleanup(p.stop)
        store.init()
        self.cfg = dict(store.settings(), cache_dir=str(self.home / "cache"), cache_mb=4096)
        with store.db() as c:
            c.execute("UPDATE settings SET payload=? WHERE id=1", (json.dumps(self.cfg),))
        self.downloads = []

        def products(cache, sector, cfg, check):
            if sector != 108:
                return {}
            return {tic: f"tess2026250081459-s0108-{tic:016d}-0310-s_lc.fits" for tic in range(5000, 5040)}

        def observation(cache, name, tic, sector, cfg, check, retain=True):
            self.downloads.append(tic)
            raw, meta = synthetic(tic % 7)
            cols = dict(raw)
            meta.update(tic=tic, sector=sector, sha256="x" * 64, observed_from="2026-09-07T00:00:00",
                        observed_to="2026-10-03T00:00:00")
            return cols, meta

        (self.home / "cache").mkdir()
        for s in experiment.SECTORS:
            (self.home / "cache" / f"sector-{s}.txt").write_text("")
        p1 = patch.object(archive, "products", side_effect=products)
        p2 = patch.object(archive, "observation", side_effect=observation)
        p3 = patch.object(experiment, "INJECTIONS_PER_STAR", 2)
        p4 = patch.object(experiment, "refresh_report", lambda: None)
        for p in (p1, p2, p3, p4):
            p.start()
            self.addCleanup(p.stop)

    def count(self, where=None):
        with store.db() as c:
            if where is None:
                return c.execute("SELECT count(*) FROM asd_results WHERE spec_hash=?", (asd.spec_hash(SPEC),)).fetchone()[0]
            return c.execute(f"SELECT count(*) FROM asd_sample WHERE {where}").fetchone()[0]

    def test_ticks_advance_to_unseen_stars_without_duplicates(self):
        for _ in range(3):
            experiment.tick(lambda: None, self.home / "cache", self.cfg)
        self.assertEqual(self.count(), 3)
        with store.db() as c:
            tics = [r[0] for r in c.execute("SELECT tic FROM asd_results")]
            self.assertEqual(len(set(tics)), 3)
            self.assertEqual(c.execute("SELECT count(*) FROM asd_injections").fetchone()[0], 6)
        self.assertEqual(len(self.downloads), 3)

    def test_interrupt_mid_star_then_resume_commits_once(self):
        calls = dict(n=0)

        def stop_during_injections():
            calls["n"] += 1
            if calls["n"] == 3:
                raise jobs.Interrupted()
        with self.assertRaises(jobs.Interrupted):
            experiment.tick(stop_during_injections, self.home / "cache", self.cfg)
        self.assertEqual(self.count(), 0)
        store.init()  # simulated restart
        experiment.tick(lambda: None, self.home / "cache", self.cfg)
        self.assertEqual(self.count(), 1)
        self.assertEqual(len(self.downloads), 1)  # the downloaded data were reused after the restart

    def test_pause_persists_across_restart(self):
        survey.set_enabled(False)
        store.init()
        stop = __import__("threading").Event()
        self.assertEqual(jobs.experiment_step(stop), 2)
        self.assertEqual(self.count(), 0)
        self.assertFalse(experiment.overview()["enabled"])
        survey.set_enabled(True)
        self.assertEqual(jobs.experiment_step(stop), 0)
        self.assertEqual(self.count(), 1)

    def test_archive_outage_waits_and_full_disk_pauses(self):
        with patch.object(archive, "products", side_effect=RuntimeError("Archive connection failed")):
            with self.assertRaises(experiment.Wait) as w:
                experiment.tick(lambda: None, self.home / "cache", self.cfg)
            self.assertIn("NASA archive", str(w.exception))
        with store.db() as c:
            c.execute("UPDATE survey SET budget_mb=1")
        with self.assertRaises(experiment.Wait) as w:
            experiment.tick(lambda: None, self.home / "cache", self.cfg)
        self.assertIn("Storage budget", str(w.exception))
        self.assertEqual(self.count(), 0)

    def test_failed_download_is_retried_later(self):
        with patch.object(archive, "observation", side_effect=RuntimeError("timeout")):
            self.assertEqual(experiment.tick(lambda: None, self.home / "cache", self.cfg), "download failed")
        self.assertEqual(self.count("state='fetch-failed'"), 1)
        experiment.tick(lambda: None, self.home / "cache", self.cfg)  # moves on to another star meanwhile
        self.assertEqual(self.count(), 1)

    def test_catalog_outage_is_recorded_not_treated_as_no_match(self):
        with patch.object(archive, "catalog", side_effect=RuntimeError("HTTP Error 503")):
            out = experiment.catalog_check(5000, dict(period=3.7))
        self.assertFalse(out[0]["success"])
        self.assertIn("503", out[0]["error"])


if __name__ == "__main__":
    unittest.main()
