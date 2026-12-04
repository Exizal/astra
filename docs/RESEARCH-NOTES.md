# Research notes for experiment ASD-1 (repeated asymmetric dips)

Collected 2026-11-21 by four web-research assistants (Claude Haiku). Most items come from abstracts and search snippets,
not full-text reads. **Everything here must be checked against the primary paper before it is cited externally.**
Items marked (unverified) were flagged as such by the researchers.

## Prior work and where ASD-1 fits
| Work | What it did | Relevance |
|---|---|---|
| Wright et al. 2016, ApJ 816, 17 (arXiv 1510.04606) | Theory: ten ways megastructure transits differ from planets; information statistic M | Defines our signal family (silhouette / shape anomalies). No survey, no limit. |
| Arnold 2005, ApJ 627, 534 (astro-ph/0503580) | Theory: transit shapes of triangles, screens, louvres | Shape asymmetry is a distinguishing observable; ringed planets are a lookalike. |
| Boyajian et al. 2016 (arXiv 1509.03622) | KIC 8462852 aperiodic dips up to ~20% | Later multi-wavelength data favour dust (Spitzer/NASA JPL). Cautionary case. |
| Norazman, Kennedy et al. 2025 (arXiv 2508.04673) | TESS S1–26 single-transit exocomet search with detection-efficiency correction | **Closest methodological analogue.** Single events, natural targets. ASD-1 differs: *repeated* events, explicit null bound. (star count, efficiencies unverified) |
| Zieba et al. 2019 (arXiv 1903.11071); Rappaport et al. 2018 (arXiv 1708.06069) | Exocomet dips: sharp ingress, slow egress, 0.05–0.2% | Natural asymmetric lookalike; usually non-periodic. |
| Suazo et al. 2022/2024 Project Hephaistos (arXiv 2201.11123, 2405.02927) | Infrared waste-heat Dyson-sphere limits, ~10⁻⁵–10⁻³ of stars | Example of a published fraction-of-stars technosignature limit (different observable). |
| Wright, Kanodia & Lubar 2018 (arXiv 1809.07252) | "How much SETI has been done?" haystack framing | Frame our result as one small, quantified cell of the haystack. |
| Price et al. 2020 (arXiv 1906.07750) | Radio null result, 1327 stars | Template for reporting null technosignature searches. |

The researchers found no published injection-calibrated occurrence limit for *repeated asymmetric* transit dips. This gap is suggestive only; it is based on a shallow search.

## Ordinary explanations to rule out automatically
| Lookalike | Signature | Automated test in ASD-1 |
|---|---|---|
| Disintegrating rocky planets (KIC 12557548b, K2-22b, KOI-2700b) | P < 1 d, long egress tail, depth varies event to event | Event-to-event depth variation reported; disposition keeps this hypothesis open |
| Exocomets | Sharp ingress, slow egress, usually non-periodic | Outside the repeated family unless periodic; noted as competing explanation |
| Starspot rotation | Quasi-sinusoidal, long duty cycle, P = rotation period | Duty-cycle limit + rotation-period match veto |
| Eclipsing binaries / blends | Odd/even depth difference, secondary eclipse, centroid shift | Odd/even, secondary, in-dip centroid shift |
| Gravity-darkened / oblate hosts (KELT-9b, Ahlers et al. 2020 arXiv 2004.14812) | Asymmetric shape within one transit, hot rapid rotators | Reported as competing explanation when Teff > 7000 K |
| Momentum dumps (QUALITY bit 32) | Transit-like events at desaturation times | Veto if most events lie within 1 h of a flagged dump |
| Scattered light (bits 2048, 4096), gap edges | Periodic false alarms, background rise | Background (SAP_BKG) correlation and gap-edge veto |

## Statistics
- Detection threshold: Hippke & Heller 2019 (arXiv 1901.02015) report SDE ≈ 7 ≈ 1% false alarms in their tests. ASD-1 does not adopt that number. It sets its own threshold from flux-inverted real light curves on a separate calibration set.
- Zero detections with per-star efficiencies q_i: P(0|f) = ∏(1 − f q_i). For small f this gives f₉₅ ≈ 3/Σq_i (rule of three with an effective sample size Σq_i). Gehrels 1986, ApJ 303, 336.
- Transiting vs all systems: geometric probability ≈ R*/a. A bound on all systems = bound / (R*/a). It is much weaker, and ASD-1 reports it separately.

## Data-product facts (from MAST/STScI documentation pages)
- SPOC QUALITY bits: 1 attitude tweak, 2 safe mode, 4 coarse point, 8 earth point, 16 Argabrightening, 32 reaction-wheel desaturation, 64/1024 cosmic ray, 128 manual exclude, 256 discontinuity, 512 impulsive outlier, 2048 stray light, 4096 scattered light, 8192 planet-search exclude, 16384 bad calibration.
- Files for one target and sector share a directory: `https://archive.stsci.edu/missions/tess/tid/s{SSSS}/{4}/{4}/{4}/{4}/` (TIC zero-padded to 16 digits). It holds `_lc.fits`, `_tp.fits`, `.dvt.fits` and the DV PDFs.
- Prša et al. 2022 TESS eclipsing-binary catalog (sectors 1–26): VizieR J/ApJS/258/16.
- NASA TOI table columns include tid, toi, tfopwg_disp, pl_orbper, ra, dec. The cause of the earlier HTTP 400 is not established. ASTRA now records the server's error body.
