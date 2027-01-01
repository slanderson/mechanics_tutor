# Finite-Strain Solid Mechanics

A self-contained, first-principles guide to finite-strain solid mechanics and nonlinear finite element analysis (FEA)—combining concise reference sheets, detailed chapter notes, and geometric visuals.

Every document is authored in plain Markdown under `docs/` so it reads cleanly standalone (on GitHub, in VS Code, or in Obsidian) and builds directly into a searchable web site with **MkDocs Material** and **KaTeX**—with a single source of truth.

## Syllabus

1. **Kinematics** — Motion map, deformation gradient, Cauchy–Green tensors, finite strain measures, area/volume maps (Nanson's formula), pull-back/push-forward, rate kinematics, and frame indifference.
2. **Stress & Balance Laws** — Cauchy, Kirchhoff, and First/Second Piola–Kirchhoff stresses, Piola transforms, work conjugacy, and strong/weak forms of momentum balance.
3. **Hyperelasticity & Linearization** — Strain energy density, objectivity and isotropy, standard constitutive models, elasticity tensors, and consistent linearization.
4. **Small-Strain Plasticity** — Yield surfaces ($J_2$ / von Mises), associative flow, hardening, KKT loading/unloading conditions, radial return mapping, and the algorithmic tangent. *(In progress)*
5. **Finite-Strain Plasticity** — Multiplicative ($\mathbf{F} = \mathbf{F}^e \mathbf{F}^p$) and hypoelastic/corotational formulations, return mapping in principal logarithmic strain space, and consistent tangents.
6. **Nonlinear FEA** — Total Lagrangian and Updated Lagrangian discretizations, material and geometric stiffness matrices, locking/incompressibility remedies, Newton–Raphson solution strategies, and explicit vs. implicit dynamic time integration.

## How to Use These Notes

- **[Reference Sheet](reference.md):** Compact single-page collection of definitions, identities, and key formulas for quick lookup.
- **[Notation & Conventions](notation.md):** Symbols, tensor configuration domains ($\Omega_0$ vs. $\Omega$), index conventions, and differential operators used throughout all chapters.
- **[Chapters](chapters/01_kinematics.md):** Step-by-step derivations, geometric intuition, static plots, and animated GIFs.
