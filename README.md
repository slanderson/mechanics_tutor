# mechanics_tutor

First-principles study notes, reference sheets, visuals, animations, and verification scripts for **finite-strain solid mechanics** and **nonlinear finite element analysis (FEA)** (covering both Total Lagrangian and Updated Lagrangian formulations).

The repository is structured around a **single source of truth**: every page is plain Markdown in `docs/` with standard embedded figures and `.gif` animations in `docs/assets/`, so it reads cleanly standalone on GitHub, in VS Code, or in Obsidian—and builds directly into a web site via **MkDocs Material** and **KaTeX**.

## Key Documents

- [`docs/reference.md`](docs/reference.md) — Compact single-page formula and property reference sheet.
- [`docs/notation.md`](docs/notation.md) — Symbols, tensor configuration domains ($\Omega_0$ vs. $\Omega$), index conventions, and operators.
- [`docs/chapters/01_kinematics.md`](docs/chapters/01_kinematics.md) — Chapter 1: Kinematics *(in progress)*.
- [`scripts/`](scripts/README.md) — Reproducible Python scripts for generating figures/animations and numerically verifying derivations.

## Local Setup & Preview

Requires [uv](https://docs.astral.sh/uv/) and Python 3.12+.

```bash
# Install scientific + documentation dependencies
uv sync --all-groups

# Serve the web site locally with live reload
uv run mkdocs serve

# Run a strict production build (same check as CI)
uv run mkdocs build --strict

# Run a visualization / verification script
uv run python scripts/<script_name>.py
```

## Web Deployment

A GitHub Actions workflow (`.github/workflows/docs.yml`) builds `docs/` with `mkdocs build --strict` on pushes to `main` and publishes the output to GitHub Pages (`https://slanderson.github.io/mechanics_tutor/` once GitHub Pages is enabled for the repository).
