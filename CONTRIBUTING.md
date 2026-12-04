# Contributing to ASTRA

Thanks for helping. You do not need to be an astronomer. Fixes to docs, wording and tests are just as welcome as code.

## Ground rules
- **A flagged star is not a discovery.** Never post a flagged star as a discovery or as evidence of aliens. Use the "Candidate review" issue template to discuss *how the method behaved*.
- **Frozen experiments stay frozen.** `experiments/ASD-1.json` and `ASD-1.1.json` must not be edited. A rule change means a new version (see `docs/ROADMAP.md`, last paragraph), calibrated on calibration stars only, never retuned on the inference sample.
- Plain English first: every user-facing sentence should make sense without astronomy or statistics training; put technical detail in "details" sections.
- Don't loosen a test to make it pass. If a test is wrong, explain why in the pull request.

## Set up from source
1. Install Python 3.13 and Git.
2. Clone the repo and create an environment:
   ```
   git clone <your fork url>
   cd ASTRA
   python -m venv .venv
   .venv\Scripts\python -m pip install -r requirements.txt      (Windows)
   .venv/bin/python -m pip install -r requirements.txt          (Linux/macOS)
   ```
3. Run the tests with a throwaway data folder (so your own research data is never touched):
   ```
   set ASTRA_DATA=%TEMP%\astra-test            (Windows cmd)
   $env:ASTRA_DATA="$env:TEMP\astra-test"      (PowerShell)
   export ASTRA_DATA=$(mktemp -d)              (Linux/macOS)
   .venv\Scripts\python -m unittest discover -s tests
   ```
   The suite takes about two minutes and needs no network.
4. Optional live check against NASA (about 2 MB): set `ASTRA_LIVE=1` and run `python -m unittest tests.test_live`.

## Making a change
- Keep changes small and focused; one idea per pull request.
- Add or update a test when behaviour changes.
- Don't commit data: the `research*/` folders, FITS files, databases, logs and zips are git-ignored on purpose.
- Open a pull request and describe what you changed and how you checked it.

## Folder map
See the README, section "Repository layout".
