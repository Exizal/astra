# Scientific use and reproducibility

ASTRA 0.1 uses Python, NumPy, SQLite and local browser charts. Its fixed-width FITS reader supports two-minute SPOC light curves. The Windows installation uses no Node build, AI service, paid account, or external chart CDN. NumPy implements the same two-level least-squares model as a box search using an explicitly phase-binned grid. Numerical results can differ from Astropy's implementation.

## Source observations
- MAST per-sector light-curve manifests are parsed as text and never executed. Batch order is ascending TIC ID. Custom offsets change which targets are visited. Re-running the same settings can deliberately repeat observations.
- A live result preserves the file URL, TIC, sector, SHA-256, quality flags, SAP and PDCSAP flux, formal uncertainties, available aperture crowding and coordinates. Each FITS file is verified against the requested target and sector before caching. Magnitude filters apply after reading the selected products. The cache limit stops new writes when full.
- The included Pi Mensae sector 1 CSV contains already normalized PDCSAP values. The source distributes placeholder errors and no cadence-quality column. ASTRA uses an empirical scatter estimate and marks formal errors and quality flags unavailable. The file's published Git blob is c0150bb635a48fd316d096081ab005b6804e801c. Source and upstream credits: https://github.com/hisrealme/tess-transit-detector/blob/main/data/README.md
- Lightkurve's short real TESS test files are redistributed here solely for parser regression tests. Upstream: https://github.com/lightkurve/lightkurve/tree/f762d52b09f0e928b691e4a5700dcb849fcbcb27/tests/data . One is intentionally truncated. Neither is presented as a complete research observation.
- NASA archive reference for the training planet: https://exoplanetarchive.ipac.caltech.edu/overview/HD%2039091 . Other live lesson: https://exoplanetarchive.ipac.caltech.edu/overview/WASP-18 .

## Measurement and screening
1. Express time as BTJD, barycentric Julian date in TDB minus 2457000. Preserve supplied source times and flux products in their documented units. For SPOC, retain finite, positive PDCSAP measurements with QUALITY equal to zero. Sort and remove duplicate times. Strict filtering can discard usable cadences.
2. Split gaps exceeding the larger of 0.15 days and eight median cadence intervals. Divide by a trend interpolated between medians in 0.8-day groups within each segment. Deep mode repeats with a 1.5-day window. No symmetric clipping removes deep dips.
3. For each sector, search log-spaced periods between the requested minimum and the smaller of the requested maximum and half the usable baseline. At each period test boxes of approximately 1, 2, 3 and 4 hours across phase, wrapping boxes through the end of the cycle. Refine period and phase sampling in Deep scans. The two-level model uses equal weights.
4. Rank trial fits by the in/out brightness difference divided by the estimated standard error of that difference. The one-point scatter estimate uses the median absolute deviation of consecutive flux differences. Phase bin widths quantize periods' available durations. The scatter calculation assumes locally uncorrelated samples. Stellar noise and the search over many trials inflate apparent significance.
5. List a periodic signal for review at S/N of at least 7 and at least three distinct windows with three retained cadences each. Covered windows can contain noise. The list is ranked by this screening metric. It supplies neither calibrated discovery confidence nor a planetary radius. Alternate-depth differences, phase-half secondary depth, individual event depths, and trend sensitivity help triage cases. No physical limb-darkened transit fit is inferred from a box.
6. Compare each sector independently. Wide gaps between sectors never count as continuously observed time. Independent fits can disagree or select period multiples. Blending, stellar activity, alias periods, preprocessing effects, and systematic errors remain possible even when all automatic checks pass.
7. Query NASA TAP pscomppars and toi independently. Require exact TIC identity and 2% direct period agreement for a catalog match. A positional fallback finds nearby objects within three arcseconds for manual review. A match to a TOI retains the archive disposition. If a refresh fails, prior rows retain their last successful timestamp. No lookup, failed lookup, and successful zero-match lookup are distinct states.

## Local verification
Run the isolated interpreter with "-m unittest discover -s tests" for science and persistence checks. Run tools/benchmark.py to regenerate samples/benchmark.json. The test seed, noise, gap, injections, trial results, and misses are recorded there. These small experiments do not calibrate sensitivity for a TESS survey. tests/browser.cjs exercises the interface using Playwright, which is a development-only dependency. Set ASTRA_TEST_STREAM=1 to run through the production HTTP handler in memory under restricted CI networking.

## Reports, backup and restore
The PDF summarizes measurements and interpretation on separate pages. JSON includes original and processed arrays, periodogram, software versions, settings, diagnostics, review history's current state, and source metadata. CSV contains the cleaned measurements and fitted baseline. Export a database backup in Settings. To restore, stop ASTRA, keep a copy of the existing research folder, then place the backup in a fresh research folder as astra.sqlite. Keep the original download cache separately. The ASTRA_DATA environment variable can designate another research directory before launch.

## Limits
ASTRA screens candidates for follow-up. Confirming a planet requires independent validation. The current search covers short-duration recurring dips in individual sectors. Ambiguous long-period systems, single events, flux from other stars, and sparse observations require additional work. Full pixel and centroid vetting require external observations or inspection. See the individual archive status in each report before interpreting catalog results.

# Experiment ASD-1: repeated asymmetric dips (ASTRA 0.3)

## Question and observable
Among the TESS two-minute targets examined, what fraction of systems oriented so that objects cross the star show **repeated dips whose ingress and egress durations differ strongly**? Wright et al. (2016) and Arnold (2005) identify non-spherical silhouettes as a transit-shape signature that could separate artificial occulters from planets. The inferred fraction refers to transiting-oriented systems in this sample. Converting it to all systems divides it by the geometric transit probability R*/a, which is about 11% for a Sun-like star at P = 3 d and 6% at P = 8 d.

## Frozen definition (experiments/ASD-1.json)
- Family: period 0.7–8 d; duration 1–6 h; duty cycle ≤ 0.08; depth 300–30,000 ppm; trapezoid with ingress τ_in and egress τ_out; asymmetry A = (τ_out − τ_in)/(τ_out + τ_in) with 0.5 ≤ |A| ≤ 0.95; sloped fraction 0.6–1.0; at least 3 events with ≥ 50% coverage in one sector.
- Sample: unique TICs in the SPOC two-minute manifests of sectors 103–108, which were observed between April and October 2026. Stars appear in a fixed pseudo-random order (BLAKE2b of the TIC). A star seen in several sectors is analysed once, in its most recent sector. Manifest SHA-256 digests are logged at selection.
- Split: TICs whose hash first byte is < 52 (about 20%) form the calibration set and are never used for inference.
- The specification hash changes if any rule or threshold changes. Results carry the hash they were produced with.

## Single decision function
`astra.asd.evaluate()` is used unchanged by the survey, by injection-recovery and by calibration:
1. **Measurements:** PDCSAP flux, excluding SPOC QUALITY bits 1, 2, 4, 8, 16, 32, 128, 512, 4096, 8192 and 16384.
2. **Detrending:** iterative running median over 1.0 d, split at gaps over 0.5 d. Points more than 3σ from the trend are excluded while the trend is computed, so dips are not absorbed into it.
3. **Search:** 10-minute bins, then a weighted box search over 0.7–8 d with durations of 1–6 h. The statistic is the signal detection efficiency (SDE) relative to the local periodogram level. Up to three rounds are run, masking each examined signal, so a known planet or binary does not hide a second signal.
4. **Shape:** symmetric and asymmetric trapezoids are fitted on **un-detrended** normalised flux, with a separate linear baseline per event and the 2-minute integration modelled by sub-sampling. The comparison uses ΔBIC with noise inflated by the red-noise factor β (Pont et al. 2006). Leave-one-event-out refits must keep the sign of A with |A| ≥ 0.15.
5. **Ordinary-explanation checks:**
   - odd/even depth (3σ) and secondary eclipse at half phase (S/N 4);
   - stellar variability, flagged when the period aliases the Lomb–Scargle peak and the amplitude is ≥ 0.3 × depth;
   - momentum dumps, flagged only when alignment with QUALITY bit 32 is unlikely by chance (binomial p < 0.01);
   - data-gap edges;
   - background (SAP_BKG) change that is significant and large enough to explain ≥ 25% of the dip;
   - centroid (MOM_CENTR) shift that is significant and ≥ 0.25 px × depth, i.e. a neighbour ≥ 0.25 px away;
   - presence in SAP flux, with a SAP/PDCSAP depth ratio of 0.4–2.5;
   - survival under alternate 0.6 d and 1.6 d detrending and under strict QUALITY = 0 filtering.
   A notes field records competing natural hypotheses that cannot be tested from one light curve: dust tails from disintegrating planets or comets, gravity darkening of hot stars, and variable depth.
6. **Outcomes:** No qualifying signal · Ordinary dip shape · Consistent with a known kind of source · Likely instrumental · Outside the frozen family · Insufficient observations · Unusual: passes every automated check.

## Calibration (calibration split only, before inference)
- **Detection threshold:** set on flux-inverted real light curves, which keep real correlated noise and remove real dips. The predeclared 99th-percentile rule gave SDE 13.5, set by the two highest of 120 inverted light curves (inverted periodic variables). With the full pipeline at SDE 8, 0 of 120 inverted and 0 of 120 real calibration light curves qualified. The rule was therefore revised to "lowest SDE ≥ 8 with no full-pipeline null qualification". The revision and its reason are logged in ASD-1.json. No inference star had been selected when it was made.
- **Shape threshold:** 600 symmetric injections into calibration stars gave 199 shape fits. Twenty-two of those passed |A| and the jackknife, and none exceeded ΔBIC 10, so the floor of 10 applies.

## Completeness
Each inference star receives 10 injections, with seeds derived from the specification hash and the TIC. They are placed in its raw PDCSAP and SAP flux **before** ASTRA's detrending and pass through the complete decision function. A trial counts as recovered when the final verdict qualifies and the period matches within 1% (aliases ×½ and ×2 allowed) with epoch within max(T/2, 0.05 d). The stage that lost each trial is stored. q_i is that star's recovered fraction. These injections measure sensitivity **conditional on the SPOC PDCSAP product**; losses inside SPOC processing are not measured.

## Occurrence bound
With k = 0 qualifying signals, solve ∏(1 − f q_i) = 0.05. With k = 1–2, use Poisson limits (4.74, 6.30)/Σq_i. With k > 2 the bound is withheld. Uncertainty comes from bootstrapping stars and binomially resampling each star's trials. Bounds are also reported by injected depth (pooled recovery × N) and for cool (Teff < 4000 K) and Sun-like (4000–6500 K) sub-samples.

## Known limitations
- Two-minute targets are proposal-selected, not a random sample of stars.
- Only one sector per star; periods longer than about 8 d and single events are excluded.
- No pixel-level (TPF) analysis yet. Neighbours closer than about 5″ are not separable with centroid columns.
- Same-CCD coincidence between stars is not yet tested automatically.
- 10 injections per star give a noisy q_i per star; the bound uses the sum over stars, which is much more precise.

## ASD-1.1 (supersedes ASD-1; spec hash b58bd58fb4d8fb15)
- **Why:** ASD-1's own injections showed two checks rejecting genuine on-target dips. The odd/even check gave 3–5σ differences for identical injected events, because per-event errors ignore correlated dip-to-dip scatter. The secondary check fired on half-phase wobbles only 2–5% as deep as the primary. The change was driven only by those injection diagnostics; ASD-1's second-look list of real signals was empty.
- **Changes (everything else is identical):**
  - **Odd/even:** errors are inflated by the scatter of events about their own parity mean, which an eclipsing binary's alternation does not inflate. The check fails only if the difference is ≥ 3σ **and** ≥ 10% of the mean depth.
  - **Secondary eclipse:** fails only if S/N ≥ 4 **and** the depth is ≥ 10% of the primary.
  - Both changes are gated by the new threshold keys, so ASD-1 verdicts reproduce exactly with the same code (verified on stored verdicts).
- **Validation (calibration stars only):** 360 deep injected lopsided dips. Rejections by the two checks fell from 9 to 1, and recoveries rose from 124 to 132. Synthetic binaries with alternating 6000/3000 ppm dips, or with a 30%-deep secondary, are still rejected (tests/test_asd.py).
- **Calibration:** the threshold rule adopted in the ASD-1 revision was predeclared from the start, giving SDE 8.0 (0/120 flux-inverted and 0/120 real calibration stars qualify) and ΔBIC 10 (1 of 199 symmetric shape fits exceeds it).
- **Sample:** the 600 ASD-1 inference stars (re-analysed under the new hash; ASD-1 verdicts are kept separately in `asd_verdicts`) plus 400 new stars in the same deterministic order.
