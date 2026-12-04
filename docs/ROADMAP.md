# ASTRA roadmap and status (v0.3.1, 2026-11-21)

## Project principles
- **Anyone must be able to use ASTRA**, with no astronomy or statistics background. Every UI line and report sentence is plain English. Technical detail goes in folded "details" sections.
- **Ask first** (maintainers) before any external submission, posting, or contact with researchers. See CONTRIBUTING.md.

## Where things stand
**Active experiment:** `experiments/ACTIVE.txt` names **ASD-1.1** (repeated asymmetric dips, version 1.1.0), frozen in `experiments/ASD-1.1.json` with spec hash `b58bd58fb4d8fb15`. It supersedes ASD-1 (`experiments/ASD-1.json`, hash `2e3eef25f9b4d5f3`); both remain in the database.

**What a star must show to count:**
- detection strength SDE ≥ 8;
- an asymmetric trapezoid that beats a symmetric one by ΔBIC ≥ 10, with |A| ≥ 0.3;
- leave-one-event-out agreement on the asymmetry;
- a pass on every automated ordinary-explanation check.

Methods are in docs/METHODS.md (sections "Experiment ASD-1" and "ASD-1.1"). Literature notes from a shallow search are in docs/RESEARCH-NOTES.md and must be verified before citing.

**ASD-1.1 changed only two checks**, and both changes switch on only through new threshold keys, so ASD-1 verdicts reproduce exactly (verified on stored verdicts):
- **Odd/even depth:** errors are inflated by the within-parity scatter, and the check fails only when the difference is ≥ 3σ and ≥ 10% of the depth.
- **Secondary eclipse:** fails only when S/N ≥ 4 and the secondary is ≥ 10% of the primary depth.

Validation used calibration stars only. Wrong rejections fell from 9 to 1 of 360 deep injections. Synthetic binaries are still rejected (test `test_binaries_still_rejected_after_relaxed_checks`).

## Result (ASD-1.1, 1,000 inference stars, TESS sectors 103–108, observed 2026-04-21 to 2026-10-04)
- **Detections:** 0 qualifying signals and none excluded. 104 stars had real repeating signals; all were explained or outside the family.
  - Only 4 real signals passed the shape test and were then vetoed: TIC 231058925, 281498280, 380336272 and 464819147. All repeat every 0.74–0.94 d, are 2–12% deep, last too much of their cycle and match the star's own variability.
  - The second-look list is empty.
- **Sensitivity:** 10,000 injections, 2,375 recovered. Mean q = 23.7%, giving Σq = 237.5 effective stars. Bright stars (Tmag < 9) reach about 54%; Tmag > 13 is about 1%.
- **95% upper bounds** on the fraction of transiting-oriented systems:
  - all stars: **f < 1.26% (about 1 in 80)**, bootstrap 68% range 1.21–1.30%;
  - stars in crowded fields (CROWDSAP < 0.8) counted as blind: 1.34%;
  - by depth: 300–1,000 ppm < 9.5%; 1,000–3,000 ppm < 1.9%; ≥ 3,000 ppm < 0.78%;
  - Sun-like stars (4000–6500 K): < 2.0%; cool stars (< 4000 K): < 10.3%.
- **All systems** (illustrative only, since efficiency is averaged over 0.7–8 d): divide by R*/a, which is about 30% at 0.7 d and about 6% at 8 d. The conservative end is about 21%.
- **Same 600 stars, ASD-1 vs ASD-1.1:**
  - effective stars rose from 132.5 to 141.1;
  - injections lost to the "known kind of source" checks fell from 123 to 26;
  - the bound tightened from 2.25% to 2.11%.
- **Controls:**
  - Pi Men c is recovered and judged "Ordinary dip shape".
  - False alerts: 0/120 flux-inverted and 0/120 real calibration stars. The v0.2 screen flagged 38/120 and 40/120.
  - The predeclared planted signal (2,500 ppm, A = +0.7, P = 3.3 d) **passes in TIC 664269** but is **missed in TIC 589826**. The report puts it in the lowest-TIC signal-free star, which became 589826 once 400 stars were added. That star is bright (Tmag 6.0), and the shape fit cannot separate the planted dip from a symmetric one (ΔBIC −5); ASD-1 rules miss it too. This is a genuine per-star sensitivity limit, not a regression. Fix the control so it does not depend on sample order: use a fixed list of held-out stars.
- **Reports:** `reports/ASD-1.1-report.html` and `.json` are live and are overwritten by the app every 25 stars. Dated copies are in `reports/archive/`: `ASD-1.1-report-1000stars-2026-11-21.*` and the earlier `ASD-1-report-600stars-2026-11-21.*`.
- **Tests:** All 27 tests passed at v0.3.1. `asd.py` SHA-256 begins `456d51778e7558ed`.

## Code map
| Path | Role |
|---|---|
| `astra/asd.py` | Frozen-rule decision function `evaluate()`, used unchanged by the survey, injections and calibration. Also the trapezoid shape fit, the checks and injection. |
| `astra/experiment.py` | Active-experiment switch, `derive()` for new versions, deterministic TIC-hash sample and calibration split, acquisition into `research/arrays/*.npz`, per-version results (`asd_verdicts` table, `asd_results` view), bound ∏(1 − f q_i) = 0.05, unattended `tick()`, `overview()` for the home page. |
| `astra/survey_report.py` | Plain-language HTML plus a JSON record: version comparison, vetoed-signal table, crowding sensitivity, second-look list. |
| `run_experiment.py` | Stages: newversion, select, acquire, calibrate, nullcheck, analyze, report, adopt. |
| `app.py` + `web/` | Home page "The search": one start/pause button, plain status and four numbers. `/report` serves the active report. Expert pages are unchanged. |
| `tools/build_package.py` | Builds `ASTRA-Windows.zip` (local artifact, git-ignored). |

## Data
- `research/astra.sqlite` (local only, git-ignored): everything. 120 calibration + 1,000 inference stars, ASD-1 and ASD-1.1 verdicts, injections and logs.
  - Backups in `research/backups/`: before v0.3, before adopt, before v1.1.
  - `research/arrays/`: about 340 MB of compact light curves, reused for any re-analysis.
- `research-asd1/`: the original ASD-1 run folder, already merged into `research/` (local only, not in the repository).
- `research-livecheck/`: the live launch.bat acceptance run (14 stars, port 8799; local only).
- The app's next launch continues ASD-1.1 from star 1,001 (survey enabled).

## Verification record
**Live (MAST/NASA, this machine):**
- `launch.bat` start, then a second automatic batch of unseen products. Real FITS dates and SHA-256 were recorded in the local live-check run folder.
- Pause → stop → relaunch kept the pause; resume committed the interrupted star exactly once.
- NASA TOI TAP HTTP 400 root cause: `ORA-00904 'HTM20'`. The toi table has no spatial index, so the code now uses a coordinate box. ExoFOP fallback verified.
- Home page on the merged database: `/api/state` in about 30–45 ms.

**Offline / mocked:** catalogue outage, full disk / budget, download retry, interrupt and resume (tests/test_asd.py); synthetic detector tests.

**Not run live:** an actual catalogue outage or full disk.

## Next steps, in priority order
1. **Fix the planted-signal control** to use fixed held-out stars instead of the "lowest TIC" rule, and report its recovery rate over them.
2. **Evidence view and export packet** for a flagged ASD star. The home page currently shows only a generic sentence.
3. **Target-pixel-file vetting** for shortlisted stars (`_tp.fits` sits in the same MAST tid directory) and a **same-CCD coincidence** check. Neither is implemented.
4. **Baseline comparison.** Workload is done (v0.2 flags about 1/3 of stars; ASD flags 0). Baseline sensitivity at equal workload is not measured.
5. **Multi-sector stars:** combine sectors with shared injected events. v1 uses one sector per star.
6. **Scale:** the bound goes as about 3/Σq, so several thousand bright stars reach the sub-percent level. Prioritising Tmag < 11 would raise efficiency per star, but it is a new frozen sample rule and needs a new version.

Any rule change means a new version: `run_experiment.py newversion`, then calibrate (calibration split only), then analyze. Never retune on inference stars.

