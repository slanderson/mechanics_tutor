# Notation & Conventions

This page defines the symbols, index conventions, and tensor operators used across the chapters and reference sheet.

## Tensor Typography & Index Conventions

| Object | Direct Notation | Index Notation | Convention |
| --- | --- | --- | --- |
| Scalar | $J, \psi, \lambda_i$ | — | Italic |
| Vector | $\mathbf{X}, \mathbf{x}, \mathbf{u}$ | $X_I, x_i, u_i$ | Bold lowercase/uppercase |
| Second-order tensor | $\mathbf{F}, \mathbf{C}, \boldsymbol{\sigma}$ | $F_{iI}, C_{IJ}, \sigma_{ij}$ | Bold roman or Greek |
| Fourth-order tensor | $\mathbb{C}, \mathbb{A}$ | $\mathcal{C}_{IJKL}, \mathcal{A}_{iJkL}$ | Blackboard bold |
| Reference indices | — | $I, J, K, L \in \{1, 2, 3\}$ | Uppercase, tied to $\Omega_0$ |
| Spatial indices | — | $i, j, k, l \in \{1, 2, 3\}$ | Lowercase, tied to $\Omega$ |

Repeated indices follow the Einstein summation convention unless stated otherwise.

## Configuration Domains (Tensor "Type System")

Tracking which configuration each leg of a tensor lives in prevents most algebraic errors in finite-strain mechanics:

| Domain | Type | Examples |
| --- | --- | --- |
| Material (reference) | $\Omega_0 \to \Omega_0$ | $\mathbf{C}, \mathbf{U}, \mathbf{E}, \mathbf{E}^{(0)}, \mathbf{S}$ |
| Spatial (current) | $\Omega \to \Omega$ | $\mathbf{b}, \mathbf{V}, \mathbf{e}, \boldsymbol{\varepsilon}, \boldsymbol{\sigma}, \boldsymbol{\tau}, \mathbf{L}, \mathbf{D}, \mathbf{W}$ |
| Two-point | $\Omega_0 \to \Omega$ | $\mathbf{F}, \mathbf{R}, \mathbf{P}$ |

## Core Operators

| Operator | Direct Form | Index Form | Notes |
| --- | --- | --- | --- |
| Dot / single contraction | $\mathbf{a} \cdot \mathbf{b}$, $\mathbf{A}\mathbf{b}$ | $a_i b_i$, $A_{ij} b_j$ | Inner product / matrix-vector product |
| Double contraction | $\mathbf{A} : \mathbf{B}$ | $A_{ij} B_{ij}$ | Frobenius inner product ($\operatorname{tr}(\mathbf{A}^T \mathbf{B})$) |
| Outer (dyadic) product | $\mathbf{a} \otimes \mathbf{b}$ | $a_i b_j$ | Rank-one second-order tensor |
| Trace | $\operatorname{tr}(\mathbf{A})$ | $A_{ii}$ | $\operatorname{tr}(\mathbf{A}) = \mathbf{A} : \mathbf{I}$ |
| Deviatoric part | $\operatorname{dev}(\mathbf{A})$ | $A_{ij} - \frac{1}{3} A_{kk} \delta_{ij}$ | Trace-free part ($\operatorname{tr}(\operatorname{dev}\mathbf{A}) = 0$) |
| Determinant | $\det \mathbf{A}$ | $\varepsilon_{ijk} A_{1i} A_{2j} A_{3k}$ | $J = \det \mathbf{F} > 0$ |
| Transpose & inverse transpose | $\mathbf{A}^T$, $\mathbf{A}^{-T}$ | $A_{ji}$, $(A^{-1})_{ji}$ | $\mathbf{A}^{-T} \equiv (\mathbf{A}^{-1})^T = (\mathbf{A}^T)^{-1}$ |

## Derivatives

* **Material gradient:** $\nabla_0 (\cdot) = \frac{\partial (\cdot)}{\partial \mathbf{X}}$ (with respect to reference coordinates $\mathbf{X} \in \Omega_0$).
* **Spatial gradient:** $\nabla (\cdot) = \frac{\partial (\cdot)}{\partial \mathbf{x}}$ (with respect to current coordinates $\mathbf{x} \in \Omega$).
* **Material time derivative:** $\dot{(\cdot)} = \frac{D(\cdot)}{Dt} = \left.\frac{\partial (\cdot)}{\partial t}\right|_{\mathbf{X}}$ (holding particle $\mathbf{X}$ fixed).
* **Spatial time derivative:** $\left.\frac{\partial (\cdot)}{\partial t}\right|_{\mathbf{x}}$ (holding spatial point $\mathbf{x}$ fixed).
* **Tensor derivative:** For a scalar function $f(\mathbf{F})$, $\left(\frac{\partial f}{\partial \mathbf{F}}\right)_{iI} = \frac{\partial f}{\partial F_{iI}}$.

## Key Kinematic & Stress Symbols

| Symbol | Name | Configuration |
| --- | --- | --- |
| $\Omega_0, \Omega$ | Reference and current configurations | — |
| $\boldsymbol{\chi}$ | Motion (deformation) map | $\Omega_0 \to \Omega$ |
| $\mathbf{X}, \mathbf{x}, \mathbf{u}$ | Reference position, current position, displacement | $\Omega_0$, $\Omega$, vector |
| $\mathbf{F}$ | Deformation gradient ($\partial \mathbf{x} / \partial \mathbf{X}$) | Two-point ($\Omega_0 \to \Omega$) |
| $J$ | Volume ratio ($\det \mathbf{F} = dv / dV$) | Scalar ($J > 0$) |
| $dV, dv$ | Reference and current infinitesimal volume elements | Scalar |
| $dA, da$ | Reference and current infinitesimal surface area elements | Scalar |
| $\mathbf{N}, \mathbf{n}$ | Reference and current outward unit surface normals | $\Omega_0$, $\Omega$ |
| $\mathbf{R}, \mathbf{U}, \mathbf{V}$ | Rotation, right stretch, left stretch ($\mathbf{F} = \mathbf{R}\mathbf{U} = \mathbf{V}\mathbf{R}$) | Two-point, $\Omega_0$, $\Omega$ |
| $\mathbf{C}, \mathbf{b}$ | Right and left Cauchy–Green tensors | $\Omega_0$, $\Omega$ |
| $\mathbf{E}, \mathbf{e}$ | Green–Lagrange and Euler–Almansi strain tensors | $\Omega_0$, $\Omega$ |
| $\mathbf{E}^{(0)}, \boldsymbol{\varepsilon}$ | Material and spatial logarithmic (Hencky) strain | $\Omega_0$, $\Omega$ |
| $\mathbf{L}, \mathbf{D}, \mathbf{W}$ | Velocity gradient, rate of deformation, spin tensor | $\Omega$ |
| $\boldsymbol{\sigma}, \boldsymbol{\tau}$ | Cauchy stress, Kirchhoff stress ($\boldsymbol{\tau} = J\boldsymbol{\sigma}$) | $\Omega$ |
| $\mathbf{P}, \mathbf{S}$ | First and Second Piola–Kirchhoff stress tensors | Two-point, $\Omega_0$ |
