"""Optional live checks against MAST and the NASA Exoplanet Archive (about 2 MB of traffic).

Skipped unless ASTRA_LIVE=1, so CI and offline runs never touch the network.
"""
import os
import tempfile
import unittest
from pathlib import Path
from astra import archive
from astra.science import clean, search

LIVE = os.environ.get("ASTRA_LIVE") == "1"
PI_MEN = "tess2018206045859-s0001-0000000261136679-0120-s_lc.fits"


@unittest.skipUnless(LIVE, "set ASTRA_LIVE=1 to run network tests")
class Live(unittest.TestCase):
    def test_download_and_recover_known_planet(self):
        with tempfile.TemporaryDirectory() as tmp:
            cols, meta = archive.observation(Path(tmp), PI_MEN, 261136679, 1, {"cache_mb": 50}, lambda: None)
            self.assertFalse(meta["cached"])
            t, y, _ = clean(cols["TIME"], cols["PDCSAP_FLUX"], cols["QUALITY"])
            self.assertAlmostEqual(search(t, y)["period"], 6.268, delta=0.02)

    def test_catalog_cross_match(self):
        rows = [r for s in archive.catalog(261136679, 6.2678) for r in s["rows"]]
        self.assertTrue(any(r["match"] for r in rows))


if __name__ == "__main__":
    unittest.main()
