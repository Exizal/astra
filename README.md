# ASTRA

> **Not evidence of aliens.** ASTRA is a hobby-grade research tool. A flagged star means "an astronomer should look closer", nothing more. Dust, comets, binaries, starspots and instrument glitches all produce odd dips. No result from this project is a discovery, and none should be presented as one.


![ASTRA's home page after its first 1,000 stars](docs/screenshot-home.png)

*The home page after ASTRA's first 1,000 TESS stars: no unexplained lopsided dimming, and injection tests put an upper limit of about 1 in 80 systems (95% confidence). Full write-up: [docs/example-report](docs/example-report/).*

**ASTRA looks for strange shadows around other stars.** It downloads brightness measurements that NASA's TESS space telescope recently took of thousands of stars. It searches them for one specific, unusual pattern: a star that dims again and again in a **lopsided** way, fading fast and recovering slowly, or the reverse. A round planet makes an even dip. Scientists have suggested that a very large artificial structure might not.

ASTRA checks every candidate against ordinary explanations by itself. It also measures how often it would miss the pattern, so that "we found nothing" becomes a real, quotable result.

## How to use it (no expertise needed)
1. Double-click **setup.bat** once. It installs what ASTRA needs (an internet connection is required).
2. Double-click **launch.bat**. ASTRA opens in your web browser and starts searching on its own.
3. That's it. The home page, **The search**, has one button: *Pause the search* or *Start the search*. It also shows, in plain English, which star is being checked, what has been found, and how strong the result is so far.
4. You can close the browser tab; ASTRA keeps working. To stop it completely, double-click **stop.bat**.

**Things you don't need to worry about**
- **Sleep, restart or crash:** nothing is lost. ASTRA repeats at most the one star it was working on.
- **Internet drops:** ASTRA waits and retries by itself.
- **Disk or storage budget full:** ASTRA pauses with a message and keeps all results.
- **Your pause:** stays paused, even after a restart, until you press Start again.

**Reading the result.** Click *Read the full report* on the home page. Its first sentence is the answer in everyday language. Below it are the evidence, the tests that prove the detector works, and the honest limits.

**If ASTRA flags a star**, it is a reason for an astronomer to look closer, not evidence of aliens. Dust, comets and telescope glitches can all make odd dips. Do not post or submit a flagged star anywhere without an expert check.

## Repository layout
| Path | What it is |
|---|---|
| `app.py`, `launch.bat`, `setup.bat`, `stop.bat`, `install.py` | Start, stop and install the app (Windows). `app.py` serves the local web UI. |
| `run_experiment.py` | Command-line driver for the ASD experiments. |
| `astra/` | Python package: archive access, FITS reading, detectors, the frozen ASD rules, survey worker, storage, reports. |
| `web/` | The browser interface (plain HTML, CSS and JavaScript). |
| `experiments/` | Frozen experiment specifications (ASD-1, ASD-1.1). Do not edit. |
| `tests/` | Unit tests and small test fixtures. |
| `samples/` | The Pi Mensae Sector 1 training light curve (about 0.5 MB) and the small benchmark result. See `samples/DATA-LICENSE.txt`. |
| `tools/` | Helper scripts: `benchmark.py`, `build_package.py` (Windows zip). |
| `docs/` | `METHODS.md`, `RESEARCH-NOTES.md`, `ROADMAP.md`, and `example-report/` (one finished report). |
| `research/` (created at run time, git-ignored) | Your database, light-curve arrays, downloaded FITS, logs and backups. |

## Install from source
Requires Python 3.13 (64-bit).
```
git clone <this repository>
cd ASTRA
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt     (Linux/macOS: .venv/bin/python)
.venv\Scripts\python app.py
```
`app.py` opens the interface in your browser. Data is stored in `research/` next to the code, or in the folder named by the `ASTRA_DATA` environment variable. `setup.bat` does the same with the exact versions in `requirements-lock.txt` and is Windows-only. The unattended survey needs an internet connection; the Linux/macOS path is untested by the author.

## For researchers
- The experiment is **ASD-1**, defined in `experiments/ASD-1.json`. Its rules and thresholds were frozen before the main sample was analysed; the specification hash identifies them. Full method: docs/METHODS.md (section "Experiment ASD-1"). Literature notes: docs/RESEARCH-NOTES.md.
- Command-line driver: `run_experiment.py` (stages: select, acquire, calibrate, nullcheck, analyze, report, adopt). Use the interpreter in `.venv`.
- Tests: `.venv\Scripts\python.exe -m unittest discover -s tests`. Set `ASTRA_DATA` to a temporary folder first (otherwise tests use `research/`). Optional live tests: set `ASTRA_LIVE=1`.
- The older tools (Mission control, Discovery scanner, Star analyzer, Candidate explorer, Known planets, Research history) are still in the menu for expert use.

## Implementation plan and layout
1. Acquisition and provenance in astra/archive.py and astra/fits.py. Preserve the original FITS files in the selected cache.
2. Preprocessing, binned box least squares and diagnostics in astra/science.py. Validate on the included real star before interpreting a new target.
3. Transactional queue and review records in astra/store.py and astra/jobs.py. Serve web/ over loopback with app.py.
4. Verify detection, persistence, archive errors, exports and the Windows launch path. Research extensions must be benchmarked before promotion.

## Automatic survey
Mission Control displays the current automatic survey, archive sectors, and automatically flagged observations. The worker starts by default on launch, remembers a user pause, and processes up to 12 previously unseen products per batch from up to six recently observed sectors. The release index refreshes every six hours. The database budget defaults to 4096 MB. Temporary survey downloads are analyzed in memory; source identifiers, hashes and measurements are saved. Network failures are retried. Pi Mensae remains available in Training. See docs/ROADMAP.md for status and the next research milestones.

## Verification
**Automated tests (offline, mocked network).** 27 tests pass on Windows with Python 3.13 (`unittest`, about 2 minutes, `ASTRA_DATA` set to a temporary folder). A fresh copy without the git-ignored `research/` folder also passes (29 collected: 26 run, 3 skipped). They cover the detector, the frozen ASD rules, persistence, interrupted-run recovery, catalogue outages, download retries and a full-disk budget. One test needs the cached reference FITS and skips itself on a fresh clone; two optional live tests (`tests/test_live.py`) skip unless `ASTRA_LIVE=1`, and both passed against the live archives on 2026-12-04. The Ubuntu CI job has not been exercised locally; the code uses only `pathlib`, `sqlite3`, numpy and matplotlib.

**Interface.** Chromium exercised the web interface against the real Python HTTP handler through an in-memory test transport (`tests/transport.py`, `tests/browser.cjs`), because the original sandbox blocked loopback sockets. Direct browsing over local TCP was verified in the earlier live launch acceptance run (14 stars), not by the automated tests.

**Reference planet.** The real archived Pi Mensae Sector 1 search returns 6.2675 days, five covered windows and a depth of about 268 ppm. A four-injection simulation recovered the 1,000 and 2,000 ppm cases and missed the 300 and 500 ppm cases; zero of four white-noise controls passed. That sample is too small to establish a false-positive rate.

**Live archive check (2026-12-04, networked machine, one star, about 5 MB, through the project's own code).**
- MAST release index (`survey.recent_sectors`): worked, listed sectors 109 down to 105 in 1.7 s.
- Sector 1 manifest (`archive.products`): worked, 15,889 products.
- Fresh download of one SPOC light curve (`archive.observation`, TIC 261136679, Pi Mensae, 20,076 cadences): worked in 1.8 s, SHA-256 recorded, not a cache hit.
- Blind search of that live file: 6.2686 d, depth about 251 ppm, strength 46 (catalogue period 6.2678 d).
- NASA Exoplanet Archive TAP cross-match by exact TIC (`archive.catalog`): worked for both `pscomppars` (pi Men c, 6.2678 d, matched) and `toi` (TOI 144.01, matched). Host-name lookup (`target_id("WASP-18")`) also worked.
- Not verified: the positional (3 arcsecond) fallback returned no rows for a high proper-motion star, because archive coordinates and TESS header coordinates differ by about 5 to 16 arcsec for Pi Mensae. Exact-TIC matching, the primary path, is unaffected. The ExoFOP fallback and the full automatic worker were not re-run in this check, and no bulk download was attempted. A catalogue outage and a full disk have only been simulated.

## Data credit
Light curves come from NASA's TESS mission, retrieved from the Mikulski Archive for Space Telescopes (MAST) at STScI. Known-planet and candidate cross-matching uses the NASA Exoplanet Archive and the ExoFOP-TESS TOI list. TESS data are public. Please acknowledge TESS, MAST and the NASA Exoplanet Archive if you use results derived from them. ASTRA is not affiliated with or endorsed by NASA.

## License
MIT, see `LICENSE`. Sample data terms: `samples/DATA-LICENSE.txt`.

## References
MAST sector manifests: https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html  
Astropy BLS reference: https://docs.astropy.org/en/stable/timeseries/bls.html  
Lightkurve SPOC search reference: https://lightkurve.github.io/lightkurve/reference/api/lightkurve.search_lightcurve.html  
NASA TAP: https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html  
Training data provenance and scientific limitations are documented in docs/METHODS.md.
