# Squeezed light in gravitational-wave detection

EECE 580B final project. How do optical loss η and squeeze-angle phase jitter θ_rms
limit the strain-sensitivity gain from squeezed-vacuum injection in a Michelson
interferometer, and is there an optimal squeeze factor r?

The software computes the jitter-averaged quadrature variance in closed form, propagates
it through the Kimble et al. (PRD 65, 022002, 2001) interferometer model, checks it
against limiting cases and an independent Monte Carlo, and produces every figure and
number in the report (`report/main.tex`).

**Specification:** [`docs/derivations.md`](docs/derivations.md) holds the derivations,
parameter values (Sec. 10), limiting cases (Sec. 11), the Monte Carlo method (Sec. 12)
and an equation-to-code map (Sec. 14).

## Requirements

| Needed for | Software | Version used |
|---|---|---|
| Code, figures, tests | Python | 3.14 (tested with 3.14.4) |
| | numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, pytest 9.2.0 | pinned in [`requirements.txt`](requirements.txt) |
| Report PDF only | MiKTeX (provides `latexmk`, `pdflatex`, `bibtex`, REVTeX 4.2) | 25.12 |
| | Perl (needed by `latexmk`; on Windows, e.g. Strawberry Perl) | 5.x |

`requirements.txt` pins the direct dependencies and every transitive one, so a fresh
install reproduces the tested environment exactly. This matters for byte-identical
figures, because fonttools controls font embedding in the PDFs.

**No input data is needed.** Every result is computed from the parameters in
`src/config.py`.

## Setup

Run from the folder that contains this README.

Windows PowerShell:

```powershell
py -3.14 -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

If PowerShell refuses to run `Activate.ps1`, first run
`Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass` (affects this window only).

macOS / Linux:

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

All commands below assume the virtual environment is active and the current folder is
the repository root.

## Reproduce the results

**Everything (figures, `results/summary.json`, `report/numbers.tex`), one command:**

```
python scripts/make_figures.py
```

Runtime: about 1.5 minutes on the test machine (Windows 11, Python 3.14.4); allow a few
minutes on a slower one. Nearly all of it is the Monte Carlo grid
(61 × 4 × 5 = 1220 points, 10⁶ samples each). The script exits with an error if the
Monte Carlo disagrees with the analytic variance. Output is deterministic: rerunning
gives byte-identical files.

To confirm that a run reproduced the submitted results, compare it with the committed
files:

```
git status --short
```

It prints nothing when every regenerated file matches. `.gitattributes` makes Git check
out text files with LF line endings, as the scripts write them, so this check also works
on Windows.

**Report numbers only (about a second):**

```
python scripts/make_numbers.py
```

This reads the existing `results/summary.json` and rewrites `report/numbers.tex`. Use it
after editing `scripts/make_numbers.py` without rerunning the Monte Carlo.

| Report item | Content | Command | Output file |
|---|---|---|---|
| Fig. 1 | ⟨V⟩ vs. r for several θ_rms (η = 1) and several η (θ_rms = 30 mrad) | `python scripts/make_figures.py` | `figures/fig1_variance.pdf` |
| Fig. 2 | Strain noise √S_h and improvement, frequency-independent vs. frequency-dependent squeezing | `python scripts/make_figures.py` | `figures/fig2_strain.pdf` |
| Fig. 3 | Monte Carlo vs. analytic ⟨V⟩, residuals, z histogram | `python scripts/make_figures.py` | `figures/fig3_montecarlo.pdf` |
| All quoted numbers | Optima, strain table, LIGO O4 comparison, Monte Carlo statistics | `python scripts/make_figures.py` | `results/summary.json` |
| LaTeX macros for those numbers | Every number in the report text | `python scripts/make_figures.py` (calls it) or `python scripts/make_numbers.py` | `report/numbers.tex` |

No number in the report is typed by hand: `report/main.tex` uses only the macros in
`report/numbers.tex`.

### Random seed

The seed, `SEED = 12345`, is set in exactly one place: `src/config.py`. The Monte Carlo
(`src/montecarlo.py`, `run_grid`) spawns one independent stream per grid point with
`numpy.random.SeedSequence(SEED).spawn(...)`, so each point's samples are fixed by the
seed and its position in the grid. The seed is also recorded in
`results/summary.json` (`monte_carlo.seed`) and in the report.

## Tests

Fast tests (limiting cases, worked examples from the spec, a small Monte Carlo grid):

```
python -m pytest -m "not slow"
```

Runtime: about 5 seconds.

All tests, including the full Monte Carlo grid:

```
python -m pytest
```

Runtime: about 1.5 minutes. The `slow` marker is defined in `pytest.ini`.

What they check (each limiting case in `docs/derivations.md` Sec. 11 is one test):

- `tests/test_variance.py`: single-mode variance. No squeezing and total loss give
  shot noise; ideal squeezing gives e^{-2r}; loss alone; the optimal r_opt(θ_rms) and its
  independence of η; the small-jitter limit; dB conversion; minimum uncertainty;
  agreement of the alternative closed forms; static squeeze-angle offset δ₀; the worked
  examples of Sec. 8, 8.1 and 8.2 (LIGO O4).
- `tests/test_interferometer.py`: strain noise. Parameter values; the unsqueezed
  spectrum; the SQL bound; frequency-dependent squeezing as a broadband gain equal to the
  single-mode variance; frequency-independent squeezing limits and its penalty where
  radiation pressure dominates; the effective efficiency for split injection/readout loss;
  rejection of invalid inputs; worked examples of Sec. 9; covariance propagation.
- `tests/test_montecarlo.py`: Monte Carlo vs. the analytic variance. Normalized residuals
  z must satisfy max|z| < 5, |mean z| < 4/√n and |std z − 1| < 4/√(2n); the error estimate
  must match the observed scatter; the same seed must give identical results. The full
  grid (`test_monte_carlo_agreement`) is marked `slow`; a reduced grid runs in the fast
  suite.

## Build the report

Requires MiKTeX and Perl (see Requirements). After installing either one, open a new
PowerShell window so that `latexmk` and `perl` are on `PATH`. Run the figure script first if `figures/`
or `report/numbers.tex` is missing (both are committed, so a fresh clone has them).

```
cd report
latexmk main.tex
```

`report/latexmkrc` selects `pdflatex`; `latexmk` runs `bibtex` and repeats passes as
needed. The output is `report/main.pdf` (4 pages). The build takes a few seconds once the
packages are installed. On the first build MiKTeX may ask to install
missing packages (REVTeX 4.2 and its dependencies); allow it, or enable automatic package
installation in the MiKTeX Console. Remove build files with `latexmk -c`.

## Repository layout

```
docs/
  derivations.md        Specification: derivations, parameters, limiting cases (authoritative)
  final_project.pdf     Assignment
  report_template.pdf   Report template
src/
  config.py             Constants, interferometer parameters, study grids, SEED
  theory.py             Every analytic formula, each with a docstring citing its source
  montecarlo.py         Monte Carlo variance estimator (independent of theory.py)
scripts/
  make_figures.py       Regenerates all figures, results/summary.json and report/numbers.tex
  make_numbers.py       results/summary.json -> report/numbers.tex
tests/                  pytest suite (limiting cases and Monte Carlo agreement)
figures/                Generated figures (PDF)
results/summary.json    Generated numbers quoted in the report
report/
  main.pdf              The report (4 pages, built from main.tex)
  main.tex              REVTeX 4.2 report source
  numbers.tex           Generated LaTeX macros (do not edit)
  refs.bib              Bibliography
  latexmkrc             latexmk configuration
requirements.txt        Pinned Python dependencies (direct and transitive)
.gitattributes          LF line endings for text files
pytest.ini              pytest configuration (test path, slow marker)
```

## Contributions

- **Cameron Kranz:** Derivations for equation functions used in code and finalized report.
- **Amr Bekhit:** Developed code and drafted report.

## AI assistance

Claude Opus 5.5 was used to assist with math verification, code development and verification, and report drafting.
