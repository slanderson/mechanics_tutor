# Verification & Visualization Scripts

This directory stores reproducible Python scripts (NumPy, SciPy, Matplotlib, Pillow) that:

- Generate static figures (`.svg`/`.png`) and animations (`.gif`) into `../docs/assets/` so they embed directly in the Markdown chapters and the MkDocs site.
- Numerically verify analytical identities, derivatives, and constitutive algorithms from the chapters.

Run scripts with `uv`:

```bash
uv run python scripts/<script_name>.py
```
