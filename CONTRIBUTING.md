# Contributing to `marks-between-scans`

Thank you for your interest in contributing! This repository provides standalone and `vesuvius_core`-compatible tools for transferring traced `tifxyz` papyrus surface meshes and benchmark coordinates from pre-rebuild Vesuvius Challenge CT scans to the 23 December 2026 `vctomo-pag1000` rebuilt volumes.

## Local Setup & Offline Tests

Requires **Python 3.12+**:

```bash
pip install -r requirements.txt pytest pytest-cov
python3 -m pytest -q
```

All unit tests in [`tests/`](tests/) must run completely offline without downloading external CT volumes or making live network requests.

## Coverage Standard (`>= 95%`)

Pull requests are verified in GitHub Actions CI with a **95% minimum statement coverage gate** across all seven repository Python modules (`move_sheet.py`, `scans.py`, `shift.py`, `check_scrolls.py`, `compare_warp.py`, `show_sheet.py`, and `results/charts.py`), configured in [`.coveragerc`](.coveragerc):

```bash
python3 -m pytest --cov=. --cov-config=.coveragerc --cov-report=term-missing --cov-fail-under=95
```

- Do not add `# pragma: no cover` exclusions to bypass uncovered branches.
- When redirecting chart rendering in tests, write PNG outputs into `tmp_path` so tracked figures in `results/*.png` remain untouched.
- If total coverage changes significantly, ensure [`assets/coverage.svg`](assets/coverage.svg) stays synchronized (within 1.0 percentage point of measured CI coverage).

## Docker Verification

You can build and run the full offline test suite inside a reproducible container (`python:3.12-slim` + `fonts-dejavu-core`):

```bash
docker build -t marks-between-scans:ci .
docker run --rm marks-between-scans:ci
```

To check coverage inside the container:

```bash
docker run --rm marks-between-scans:ci pytest --cov=. --cov-config=.coveragerc --cov-fail-under=95
```

## Documentation & Figure Hygiene

- Keep line 1 (`# Traced sheets and marks, carried from old scans to the rebuilt ones`) and line 3 (`*Part of my [Vesuvius Challenge work log](https://github.com/mh0pe/vesuvius-worklog).*`) of [`README.md`](README.md) intact.
- Tag every fenced Markdown code block with a language identifier (`bash`, `json`, `text`, etc.).
- Ensure all relative Markdown links and `## Table of Contents` `#anchor` slugs resolve cleanly.
- Verify deterministic chart generation before opening a PR:

```bash
python3 results/charts.py && git checkout -- results/*.png
```

## Synthetic Fixtures & Data Hygiene

- **Synthetic fixtures only:** Construct all test volumes, Zarr chunks, and `tifxyz` meshes from small synthetic NumPy arrays in temporary directories.
- **Strict data boundaries:** Never include unpublished papyrus readings, coordinates or imagery from restricted or sealed scrolls (including embargoed scroll specimens and `PHerc. 1447`), credentials, or raw `CC BY-NC 4.0` CT scan chunks in issues, test fixtures, or pull requests.
