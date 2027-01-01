# Chapter 3: Hyperelasticity & Linearization

Chapter 2 established the momentum balance weak forms in both $\Omega_0$ and $\Omega$, leaving the stress tensors unspecified. This chapter closes the system with finite-strain **hyperelastic constitutive laws** $\mathbf{F} \mapsto (\mathbf{S}, \mathbf{P}, \boldsymbol{\sigma})$, compares standard material models, and derives the elasticity tensors and consistent linearization needed by implicit nonlinear solvers.

---

## 3.1 Strain Energy Density ($\psi$), Objectivity, & Stress Derivation

![Hyperelasticity: objectivity, isotropy, and stress derivation pipeline](../assets/ch03_hyperelasticity.svg)

### Hyperelastic Potential & Thermodynamic Generality

A solid is **hyperelastic** (Green-elastic) if there exists a scalar **strain energy density** $\psi(\mathbf{F})$—stored elastic energy per unit reference volume $dV$—that depends only on the current deformation gradient $\mathbf{F}$ (and $\mathbf{X}$ if inhomogeneous).

This is not an obscure special case: any rate-independent, history-independent elastic material that conserves energy on closed deformation loops ($\oint \mathbf{P}:d\mathbf{F} = 0$, avoiding perpetual motion) **must** derive from a scalar potential $\psi(\mathbf{F})$. Physically, $\psi$ is the Helmholtz free energy—predominantly interatomic lattice bond energy in crystalline solids and polymer-chain conformational entropy in elastomers.

Equating the time rate of stored energy $\dot{\psi} = \frac{\partial\psi}{\partial F_{iI}}\dot{F}_{iI} = \frac{\partial\psi}{\partial\mathbf{F}}:\dot{\mathbf{F}}$ to the zero-dissipation internal stress power per unit $dV$ (Section 2.2), $\mathbf{P}:\dot{\mathbf{F}} = \mathbf{S}:\dot{\mathbf{E}} = \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}$, gives:

$$
\left(\mathbf{P} - \frac{\partial\psi}{\partial\mathbf{F}}\right) : \dot{\mathbf{F}} = 0 \quad\Longrightarrow\quad \mathbf{P} = \frac{\partial\psi}{\partial\mathbf{F}} \qquad \left(P_{iI} = \frac{\partial\psi}{\partial F_{iI}}\right)
$$

because $\dot{\mathbf{F}}$ can be chosen arbitrarily at any deformation state $\mathbf{F}$ (the Coleman–Noll argument).

*(Generalizing aside: dissipative, path-dependent materials—plasticity, viscoelasticity, viscoplasticity, and damage—satisfy the isothermal dissipation inequality $\mathcal{D} = \mathbf{P}:\dot{\mathbf{F}} - \dot{\psi} \ge 0$ while retaining a scalar potential $\psi$ for their stored elastic energy. Rate-form **hypoelastic** laws $\overset{\circ}{\boldsymbol{\sigma}} = \mathbb{c}:\mathbf{D}$ are not generally integrable into a scalar $\psi$, as examined in Chapter 5.)*

### Objectivity (Frame Indifference) Forces $\psi = \hat{\psi}(\mathbf{C})$

Rigidly rotating the deformed body or observer ($\mathbf{x}^* = \mathbf{Q}\mathbf{x} + \mathbf{c}$ with $\mathbf{Q} \in SO(3)$, so $\mathbf{F}^* = \mathbf{Q}\mathbf{F}$) stretches no material bonds and therefore cannot alter stored elastic energy:

$$
\psi(\mathbf{Q}\mathbf{F}) = \psi(\mathbf{F}) \qquad \text{for all } \mathbf{Q} \in SO(3)
$$

This universal law holds for **all** materials, including strongly anisotropic ones. Substituting the right polar decomposition $\mathbf{F} = \mathbf{R}\mathbf{U}$ (Section 1.3) and choosing $\mathbf{Q} = \mathbf{R}^T$ strips out the rotation $\mathbf{R}$:

$$
\psi(\mathbf{F}) = \psi(\mathbf{R}\mathbf{U}) = \psi(\mathbf{R}^T\mathbf{R}\mathbf{U}) = \psi(\mathbf{U}) = \hat{\psi}(\mathbf{C}) = \tilde{\psi}(\mathbf{E})
$$

Here $\mathbf{C} = \mathbf{F}^T\mathbf{F} = \mathbf{U}^2$ uniquely determines the symmetric positive-definite stretch $\mathbf{U} = \mathbf{C}^{1/2}$ (avoiding matrix square roots), and $\mathbf{E} = \frac{1}{2}(\mathbf{C} - \mathbf{I})$ is the Green–Lagrange strain. Writing $\psi$ as a smooth function $\hat{\psi}(\mathbf{C})$ automatically guarantees **both** objectivity ($\mathbf{C}^* = (\mathbf{Q}\mathbf{F})^T(\mathbf{Q}\mathbf{F}) = \mathbf{C}$) and angular momentum balance ($\mathbf{S} = \mathbf{S}^T \implies \mathbf{P}\mathbf{F}^T = \mathbf{F}\mathbf{P}^T$).

### Stress Derivation for All Four Stress Tensors

Comparing the chain rule $\dot{\psi} = \frac{\partial\hat{\psi}}{\partial\mathbf{C}}:\dot{\mathbf{C}}$ with $\dot{\psi} = \mathbf{S}:\dot{\mathbf{E}} = \frac{1}{2}\mathbf{S}:\dot{\mathbf{C}}$ yields $\mathbf{S} = 2\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}} = \frac{\partial\tilde{\psi}}{\partial\mathbf{E}}$. Independently, applying the chain rule directly to $C_{KL} = F_{mK}F_{mL}$ confirms the factor of $2$:

$$
P_{iI} = \frac{\partial\hat{\psi}}{\partial C_{KL}}\,\frac{\partial C_{KL}}{\partial F_{iI}} = \frac{\partial\hat{\psi}}{\partial C_{KL}}\bigl(\delta_{KI}F_{iL} + F_{iK}\delta_{LI}\bigr) = 2\,F_{iJ}\,\frac{\partial\hat{\psi}}{\partial C_{IJ}} \quad\Longrightarrow\quad \mathbf{P} = \mathbf{F}\mathbf{S}
$$

(assuming $\hat{\psi}$ is written symmetrically in $C_{IJ}$ and $C_{JI}$ so $\frac{\partial\hat{\psi}}{\partial\mathbf{C}}$ is symmetric). Combining with the spatial conversions $\boldsymbol{\tau} = J\boldsymbol{\sigma} = \mathbf{F}\mathbf{S}\mathbf{F}^T$ ($J = \det\mathbf{F}$, Section 2.1) yields all four stresses:

$$
\mathbf{S} = 2\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}} = \frac{\partial\tilde{\psi}}{\partial\mathbf{E}}, \qquad \mathbf{P} = \frac{\partial\psi}{\partial\mathbf{F}} = \mathbf{F}\mathbf{S}
$$

$$
\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = 2\,\mathbf{F}\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}}\,\mathbf{F}^T, \qquad \boldsymbol{\sigma} = \frac{1}{J}\boldsymbol{\tau} = \frac{2}{J}\,\mathbf{F}\,\frac{\partial\hat{\psi}}{\partial\mathbf{C}}\,\mathbf{F}^T
$$

### Material Isotropy & Principal Invariants ($I_1, I_2, I_3$)

**Objectivity** and **isotropy** both involve orthogonal rotations, but they act on opposite sides of $\mathbf{F}$ (**Panel A**):

| Property | Transformation | Physical Operation | Applies To | Consequence |
| --- | --- | --- | --- | --- |
| **Objectivity** | $\mathbf{F} \to \mathbf{Q}\mathbf{F}$ (**left**) | Rotate deformed body / observer | **All** materials | $\psi = \hat{\psi}(\mathbf{C})$ |
| **Material isotropy** | $\mathbf{F} \to \mathbf{F}\mathbf{Q}_0$ (**right**) | Rotate undeformed sample before loading | Direction-independent materials only | $\psi = \psi(I_1, I_2, I_3)$ |

Under $\mathbf{F} \to \mathbf{F}\mathbf{Q}_0$ ($\mathbf{Q}_0 \in SO(3)$), $\mathbf{C} = \mathbf{F}^T\mathbf{F}$ transforms as $(\mathbf{F}\mathbf{Q}_0)^T(\mathbf{F}\mathbf{Q}_0) = \mathbf{Q}_0^T\mathbf{C}\mathbf{Q}_0$. Isotropy therefore demands $\hat{\psi}(\mathbf{Q}_0^T\mathbf{C}\mathbf{Q}_0) = \hat{\psi}(\mathbf{C})$ for all $\mathbf{Q}_0 \in SO(3)$, restricting $\psi$ to depend only on the eigenvalues $\lambda_1^2, \lambda_2^2, \lambda_3^2$ of $\mathbf{C}$—equivalently on its three **principal invariants** (identical to those of $\mathbf{b} = \mathbf{F}\mathbf{F}^T$):

$$
I_1 = \operatorname{tr}(\mathbf{C}) = \lambda_1^2 + \lambda_2^2 + \lambda_3^2, \qquad I_2 = \frac{1}{2}\!\left[(\operatorname{tr}\mathbf{C})^2 - \operatorname{tr}(\mathbf{C}^2)\right], \qquad I_3 = \det(\mathbf{C}) = J^2
$$

*(Generalizing aside: anisotropic solids—such as fiber-reinforced composites with unit reference fiber direction $\mathbf{a}_0$—remain objective via $\hat{\psi}(\mathbf{C})$ and augment $(I_1, I_2, I_3)$ with directional pseudo-invariants such as $I_4 = \mathbf{a}_0\cdot\mathbf{C}\mathbf{a}_0$.)*

### Key Invariant Derivatives & General Isotropic Stress

Using $\frac{\partial I_1}{\partial C_{IJ}} = \delta_{IJ}$, $\frac{\partial\operatorname{tr}(\mathbf{C}^2)}{\partial\mathbf{C}} = 2\mathbf{C}$, the determinant identity $\frac{\partial(\det\mathbf{C})}{\partial\mathbf{C}} = (\det\mathbf{C})\mathbf{C}^{-1}$ (Section 1.5, for symmetric $\mathbf{C}$), and $J = I_3^{1/2}$:

$$
\frac{\partial I_1}{\partial\mathbf{C}} = \mathbf{I}, \qquad \frac{\partial I_2}{\partial\mathbf{C}} = I_1\mathbf{I} - \mathbf{C}, \qquad \frac{\partial I_3}{\partial\mathbf{C}} = I_3\,\mathbf{C}^{-1}, \qquad \frac{\partial J}{\partial\mathbf{C}} = \frac{1}{2}J\,\mathbf{C}^{-1}, \qquad \frac{\partial(\ln J)}{\partial\mathbf{C}} = \frac{1}{2}\mathbf{C}^{-1}
$$

Applying the chain rule to $\psi(I_1, I_2, I_3)$ yields the general isotropic Second Piola–Kirchhoff stress:

$$
\mathbf{S} = 2\,\frac{\partial\psi}{\partial\mathbf{C}} = 2\!\left[\left(\frac{\partial\psi}{\partial I_1} + I_1\frac{\partial\psi}{\partial I_2}\right)\mathbf{I} - \frac{\partial\psi}{\partial I_2}\,\mathbf{C} + I_3\frac{\partial\psi}{\partial I_3}\,\mathbf{C}^{-1}\right]
$$

### Worked Example: Compressible Neo-Hookean

A standard compressible Neo-Hookean potential (with Lamé parameters $\mu, \lambda > 0$) is:

$$
\psi(\mathbf{C}) = \frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2
$$

Here $\frac{\mu}{2}(I_1 - 3)$ is both the entropic free energy of an ideal Gaussian polymer network and the lowest-order invariant vanishing at $\mathbf{C} = \mathbf{I}$; $-\mu\ln J$ cancels the rest-state stress so $\mathbf{S}(\mathbf{I}) = \mathbf{0}$; and $\frac{\lambda}{2}(\ln J)^2$ recovers small-strain Hooke's law ($\boldsymbol{\sigma} \approx 2\mu\,\boldsymbol{\varepsilon}_{\text{small}} + \lambda\operatorname{tr}(\boldsymbol{\varepsilon}_{\text{small}})\mathbf{I}$) while creating an infinite energy barrier as $J \to 0^+$.

Differentiating with $\frac{\partial I_1}{\partial\mathbf{C}} = \mathbf{I}$ and $\frac{\partial(\ln J)}{\partial\mathbf{C}} = \frac{1}{2}\mathbf{C}^{-1}$ gives:

$$
\mathbf{S} = 2\,\frac{\partial\psi}{\partial\mathbf{C}} = \mu(\mathbf{I} - \mathbf{C}^{-1}) + \lambda(\ln J)\,\mathbf{C}^{-1}
$$

Pushing forward via $\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T$ (using $\mathbf{F}\mathbf{I}\mathbf{F}^T = \mathbf{b}$ and $\mathbf{F}\mathbf{C}^{-1}\mathbf{F}^T = \mathbf{F}(\mathbf{F}^{-1}\mathbf{F}^{-T})\mathbf{F}^T = \mathbf{I}$) yields:

$$
\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = \mu(\mathbf{b} - \mathbf{I}) + \lambda(\ln J)\,\mathbf{I}, \qquad \boldsymbol{\sigma} = \frac{1}{J}\boldsymbol{\tau} = \frac{\mu}{J}(\mathbf{b} - \mathbf{I}) + \frac{\lambda\ln J}{J}\,\mathbf{I}
$$

---

## 3.2 Isochoric–Volumetric Split & Standard Hyperelastic Models

Finite-strain constitutive models commonly separate shape distortion from volume change so that shear and bulk stiffness can be controlled independently—essential for nearly incompressible materials and finite-element locking remedies (Chapter 6). Although standard isotropic models match identically at small strains, they diverge sharply under large compression and tension; logarithmic-strain (Hencky) elasticity also sets up the elastic backbone for finite-strain $J_2$ plasticity (Chapter 5).

![Isochoric-volumetric split and standard hyperelastic models](../assets/ch03_models.svg)

### Small-Strain Linear Elasticity Baseline & Constants

In classical small-strain linear elasticity, the infinitesimal strain tensor $\boldsymbol{\varepsilon}_{\text{lin}} = \frac{1}{2}(\nabla\mathbf{u} + \nabla\mathbf{u}^T)$ splits additively into volumetric and deviatoric parts, $\boldsymbol{\varepsilon}_{\text{lin}} = \frac{1}{3}(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})\mathbf{I} + \operatorname{dev}(\boldsymbol{\varepsilon}_{\text{lin}})$. Isotropic Hooke's law can be written identically in either Lamé ($\lambda, \mu$) or volumetric–deviatoric ($\kappa, \mu$) form:

$$
\psi_{\text{lin}}(\boldsymbol{\varepsilon}_{\text{lin}}) = \frac{\lambda}{2}(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})^2 + \mu\,\boldsymbol{\varepsilon}_{\text{lin}}:\boldsymbol{\varepsilon}_{\text{lin}} = \frac{\kappa}{2}(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})^2 + \mu\,\|\operatorname{dev}\boldsymbol{\varepsilon}_{\text{lin}}\|^2
$$

$$
\boldsymbol{\sigma}_{\text{lin}} = \frac{\partial\psi_{\text{lin}}}{\partial\boldsymbol{\varepsilon}_{\text{lin}}} = \lambda(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})\,\mathbf{I} + 2\mu\,\boldsymbol{\varepsilon}_{\text{lin}} = \kappa(\operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}})\,\mathbf{I} + 2\mu\,\operatorname{dev}(\boldsymbol{\varepsilon}_{\text{lin}})
$$

Under uniaxial tension ($\sigma_{22} = \sigma_{33} = 0$), Young's modulus $E$ and Poisson's ratio $\nu$ are defined by $\sigma_{11} = E\,\varepsilon_{11}$ and $\varepsilon_{22} = \varepsilon_{33} = -\nu\,\varepsilon_{11}$, and relate to $\mu$, $\lambda$, and $\kappa$ via:

$$
\mu = G = \frac{E}{2(1 + \nu)}, \qquad \lambda = \frac{E\nu}{(1 + \nu)(1 - 2\nu)}, \qquad \kappa = \lambda + \frac{2}{3}\mu = \frac{E}{3(1 - 2\nu)}
$$

* **Shear modulus ($\mu$):** Resistance to constant-volume shape distortion; stays finite even in incompressible solids ($\nu \to 0.5$).
* **Bulk modulus ($\kappa$):** Resistance to volume change; diverges ($\kappa \to \infty$) as $\nu \to 0.5$.
* **Lamé's first parameter ($\lambda = \kappa - \frac{2}{3}\mu$):** Transverse stress per unit uniaxial strain when lateral Poisson contraction is prevented ($\sigma_{22} = \sigma_{33} = \lambda\varepsilon_{11}$); equals $0$ when $\nu = 0$ and diverges as $\nu \to 0.5$.

Every finite-strain model below is calibrated to reduce to $\boldsymbol{\sigma}_{\text{lin}}$ at $\mathbf{F} \approx \mathbf{I}$ (where $\mathbf{E} \approx \boldsymbol{\varepsilon}_{\text{lin}}$, $\mathbf{b} - \mathbf{I} \approx 2\boldsymbol{\varepsilon}_{\text{lin}}$, and $\ln J \approx \operatorname{tr}\boldsymbol{\varepsilon}_{\text{lin}}$).

### Isochoric–Volumetric (Flory) Split & Spherical–Deviatoric Stress

Because volume scales multiplicatively ($J = \det\mathbf{F} = \lambda_1\lambda_2\lambda_3$), $\mathbf{F}$ factors **multiplicatively** into uniform scaling ($\mathbf{F}_{\text{vol}}$) and volume-preserving shape change ($\bar{\mathbf{F}}$) (**Panel A**):

$$
\mathbf{F}_{\text{vol}} \equiv J^{1/3}\mathbf{I}, \qquad \bar{\mathbf{F}} \equiv J^{-1/3}\mathbf{F} \quad\Longrightarrow\quad \mathbf{F} = \mathbf{F}_{\text{vol}}\,\bar{\mathbf{F}} = \bar{\mathbf{F}}\,\mathbf{F}_{\text{vol}} = J^{1/3}\bar{\mathbf{F}}
$$

with $\det\mathbf{F}_{\text{vol}} = J$ and $\det\bar{\mathbf{F}} = 1$. The resulting **isochoric (modified) tensors and invariants** are:

$$
\bar{\mathbf{C}} = \bar{\mathbf{F}}^T\bar{\mathbf{F}} = J^{-2/3}\mathbf{C}, \qquad \bar{\mathbf{b}} = \bar{\mathbf{F}}\bar{\mathbf{F}}^T = J^{-2/3}\mathbf{b}
$$

$$
\bar{I}_1 = \operatorname{tr}(\bar{\mathbf{C}}) = J^{-2/3}I_1, \qquad \bar{I}_2 = J^{-4/3}I_2, \qquad \bar{I}_3 = \det(\bar{\mathbf{C}}) = 1
$$

(where $I_1 = \operatorname{tr}\mathbf{C}$, $I_2 = \frac{1}{2}[(\operatorname{tr}\mathbf{C})^2 - \operatorname{tr}(\mathbf{C}^2)]$, and $I_3 = \det\mathbf{C} = J^2$). Assuming an **additive energy split**:

$$
\psi(\mathbf{C}) = \psi_{\text{iso}}(\bar{\mathbf{C}}) + U(J)
$$

separates distortion ($\mu$) from volume change ($\kappa$). This split is exact in small-strain isotropic elasticity and physically accurate for nearly incompressible rubbers and metals ($\kappa \gg \mu$, where it also enables $\bar{\mathbf{F}}$ and mixed $u$–$p$ elements in Chapter 6). However, it is a modeling assumption—not a universal law—and can produce unphysical responses in highly compressible foams ($\nu \approx 0$) or when applied naively to anisotropic fiber invariants such as $I_4 = \mathbf{a}_0\cdot\mathbf{C}\mathbf{a}_0$.

To interpret the resulting stress, decompose any symmetric Cauchy stress orthogonally into **spherical** and **deviatoric** parts:

$$
\boldsymbol{\sigma} = \underbrace{\sigma_m\,\mathbf{I}}_{\text{spherical (hydrostatic)}} + \underbrace{\operatorname{dev}(\boldsymbol{\sigma})}_{\text{deviatoric (trace-free)}}, \qquad \sigma_m \equiv \frac{1}{3}\operatorname{tr}(\boldsymbol{\sigma})
$$

* **Spherical stress ($\sigma_m\mathbf{I}$):** Produces uniform normal traction $\sigma_m\mathbf{n}$ with zero shear on every plane, acting purely to expand or compress volume.
* **Deviatoric stress ($\operatorname{dev}\boldsymbol{\sigma}$, trace $= 0$):** Purely shape-distorting shear stress—the primary driver of plastic yielding in dense metals (Chapters 4–5).

Because pure volume scaling ($\mathbf{D} = \dot{\alpha}\mathbf{I}$) leaves $\bar{\mathbf{F}} = J^{-1/3}\mathbf{F}$ unchanged, $\dot{\psi}_{\text{iso}} = 0 = \dot{\alpha}\operatorname{tr}(\boldsymbol{\tau}_{\text{iso}})$, forcing $\operatorname{tr}(\boldsymbol{\tau}_{\text{iso}}) = 0$. Consequently, $\psi = \psi_{\text{iso}}(\bar{\mathbf{C}}) + U(J)$ guarantees that pure hydrostatic compression ($\bar{\mathbf{F}} = \mathbf{I}$) produces **zero shear stress** and pure isochoric shear ($J = 1$, $U'(1) = 0$) produces **zero mean stress**.

### Decoupled Neo-Hookean Derivation & Volumetric Potentials

Consider the decoupled compressible Neo-Hookean energy $\psi(\mathbf{C}) = \frac{\mu}{2}(\bar{I}_1 - 3) + U(J)$, where $\bar{I}_1 = J^{-2/3}I_1$. For pure volume change of a unit reference cube ($V_0 = 1$, current volume $v = J$), expanding by $dJ$ does work $dU = \sigma_m\,dJ$, motivating the **tension-positive** hydrostatic (mean normal) stress:

$$
p \equiv U'(J) = \frac{dU}{dJ}
$$

*(Sign convention: solid mechanics uses tension-positive mean stress $p = \sigma_m = +U'(J)$, which is negative in compression $J < 1$; fluid mechanics uses compression-positive pressure $p_{\text{comp}} = -U'(J)$.)*

Differentiating $\bar{I}_1 = J^{-2/3}I_1$ and $U(J)$ with $\frac{\partial I_1}{\partial\mathbf{C}} = \mathbf{I}$ and $\frac{\partial J}{\partial\mathbf{C}} = \frac{1}{2}J\,\mathbf{C}^{-1}$ (Section 3.1) gives:

$$
\frac{\partial \bar{I}_1}{\partial\mathbf{C}} = J^{-2/3}\mathbf{I} - \frac{2}{3}I_1 J^{-5/3}\left(\frac{1}{2}J\,\mathbf{C}^{-1}\right) = J^{-2/3}\!\left(\mathbf{I} - \frac{1}{3}I_1\,\mathbf{C}^{-1}\right)
$$

$$
\mathbf{S} = 2\,\frac{\partial\psi}{\partial\mathbf{C}} = \mu J^{-2/3}\!\left(\mathbf{I} - \frac{1}{3}I_1\,\mathbf{C}^{-1}\right) + Jp\,\mathbf{C}^{-1}
$$

Pushing forward via $\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T$ (using $\mathbf{F}\mathbf{I}\mathbf{F}^T = \mathbf{b}$, $\mathbf{F}\mathbf{C}^{-1}\mathbf{F}^T = \mathbf{I}$, $J^{-2/3}\mathbf{b} = \bar{\mathbf{b}}$, and $J^{-2/3}I_1 = \operatorname{tr}\bar{\mathbf{b}}$) maps the bracket $\mathbf{I} - \frac{1}{3}I_1\mathbf{C}^{-1}$ directly into $\operatorname{dev}(\bar{\mathbf{b}}) = \bar{\mathbf{b}} - \frac{1}{3}(\operatorname{tr}\bar{\mathbf{b}})\mathbf{I}$:

$$
\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = \mu\,\operatorname{dev}(\bar{\mathbf{b}}) + Jp\,\mathbf{I}, \qquad \boldsymbol{\sigma} = \frac{1}{J}\boldsymbol{\tau} = \frac{\mu}{J}\,\operatorname{dev}(\bar{\mathbf{b}}) + p\,\mathbf{I}
$$

Taking $\frac{1}{3}\operatorname{tr}(\boldsymbol{\sigma})$ confirms $\sigma_m = p = U'(J)$, and the undeformed state $\mathbf{F} = \mathbf{I}$ is automatically stress-free whenever $U'(1) = 0$.

Common volumetric potentials $U(J)$ all satisfy $U(1) = U'(1) = 0$ and $U''(1) = \kappa$:

| Volumetric Potential $U(J)$ | Stress $p = U'(J)$ | Limit as $J \to 0^+$ | Notes |
| --- | --- | --- | --- |
| **Simo–Miehe:** $\frac{\kappa}{2}\!\left(\frac{J^2 - 1}{2} - \ln J\right)$ | $\frac{\kappa}{2}(J - J^{-1})$ | $p \to -\infty,\; U \to +\infty$ | Strictly monotonic for all $J > 0$ |
| **Quadratic log:** $\frac{\kappa}{2}(\ln J)^2$ | $\frac{\kappa\ln J}{J}$ | $p \to -\infty,\; U \to +\infty$ | Natural for log-strain (Hencky) models |
| **Quadratic penalty:** $\frac{\kappa}{2}(J - 1)^2$ | $\kappa(J - 1)$ | $p \to -\kappa$ (finite) | Simplest; no infinite barrier at $J = 0$ |

### Standard Hyperelastic Models Compared

**Panel B** compares the exact 1D uniaxial stress response ($P_{11}/\mu$ vs. axial stretch $\lambda$, with $\sigma_{22} = \sigma_{33} = 0$ and $\nu = 0.30$). All four share the exact same small-strain tangent slope $E/\mu$ at $\lambda = 1$, yet behave very differently at finite strain:

* **Saint Venant–Kirchhoff (SVK):** Quadratic energy in Green–Lagrange strain $\mathbf{E} = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$, giving $\psi = \frac{\lambda}{2}(\operatorname{tr}\mathbf{E})^2 + \mu\,\mathbf{E}:\mathbf{E}$ and $\mathbf{S} = \lambda(\operatorname{tr}\mathbf{E})\mathbf{I} + 2\mu\,\mathbf{E}$. Objective and accurate for large rotations with small strains, but uniaxial $P_{11} = \frac{E}{2}\lambda(\lambda^2 - 1)$ peaks at $\lambda = 1/\sqrt{3} \approx 0.58$ and softens back toward $0$ under heavy compression.
* **Neo-Hookean (Coupled vs. Decoupled):** Both Section 3.1's coupled form ($\boldsymbol{\tau} = \mu(\mathbf{b} - \mathbf{I}) + \lambda(\ln J)\mathbf{I}$, simplest tangent, mild shear–volume coupling) and the decoupled form above ($\boldsymbol{\tau} = \mu\,\operatorname{dev}(\bar{\mathbf{b}}) + Jp\,\mathbf{I}$) remain strictly monotonic in compression and tension with infinite resistance as $J \to 0^+$.

*(Generalizing aside: for elastomers stretched beyond $\sim 100\%$, higher-order isotropic models extend Neo-Hookean—**Mooney–Rivlin** adds $c_2(\bar{I}_2 - 3)$, **Ogden** sums power laws in principal stretches $\bar{\lambda}_i$, and **Arruda–Boyce / Gent** enforce finite polymer-chain extensibility.)*

* **Hencky (Quadratic Logarithmic-Strain):** Using spatial logarithmic strain $\boldsymbol{\varepsilon} = \ln\mathbf{V} = \frac{1}{2}\ln\mathbf{b} = \frac{1}{3}(\ln J)\mathbf{I} + \operatorname{dev}(\boldsymbol{\varepsilon})$ (Section 1.4) and isotropic principal work conjugacy $\boldsymbol{\tau}:\mathbf{D} = \sum_i \tau_i\dot{\varepsilon}_i$ (Section 2.2):

    $$
    \psi_{\text{Hencky}}(\boldsymbol{\varepsilon}) = \frac{\kappa}{2}(\ln J)^2 + \mu\,\|\operatorname{dev}\boldsymbol{\varepsilon}\|^2 = \frac{\lambda}{2}(\operatorname{tr}\boldsymbol{\varepsilon})^2 + \mu\,\boldsymbol{\varepsilon}:\boldsymbol{\varepsilon} \quad\Longrightarrow\quad \boldsymbol{\tau} = \kappa(\ln J)\,\mathbf{I} + 2\mu\,\operatorname{dev}(\boldsymbol{\varepsilon})
    $$

    Because $\boldsymbol{\varepsilon} = \mathbf{R}\mathbf{E}^{(0)}\mathbf{R}^T$ with $\mathbf{E}^{(0)} = \frac{1}{2}\ln\mathbf{C}$, the traces in $\psi_{\text{Hencky}}(\boldsymbol{\varepsilon})$ eliminate $\mathbf{R}$ and depend solely on the eigenvalues of $\mathbf{C}$—so $\psi_{\text{Hencky}}(\boldsymbol{\varepsilon}) \equiv \hat{\psi}_{\text{Hencky}}(\mathbf{C})$ is strictly objective and isotropic. Its exact linearity between $\boldsymbol{\tau}$ and $\boldsymbol{\varepsilon}$ makes it the standard elastic law for finite-strain $J_2$ plasticity (Chapter 5), though its uniaxial nominal stress $P_{11} = \frac{E\ln\lambda}{\lambda}$ peaks at $\lambda = e \approx 2.72$, limiting use at extreme elastic tension.

| Model | Energy $\psi$ | Stress Formula | Best For | Main Limitation |
| --- | --- | --- | --- | --- |
| **SVK** | $\frac{\lambda}{2}(\operatorname{tr}\mathbf{E})^2 + \mu\,\mathbf{E}:\mathbf{E}$ | $\mathbf{S} = \lambda(\operatorname{tr}\mathbf{E})\mathbf{I} + 2\mu\,\mathbf{E}$ | Large rotations, small strains | Collapses in compression ($\lambda \approx 0.58$) |
| **Coupled Neo-Hookean** | $\frac{\mu}{2}(I_1 - 3) - \mu\ln J + \frac{\lambda}{2}(\ln J)^2$ | $\boldsymbol{\tau} = \mu(\mathbf{b} - \mathbf{I}) + \lambda(\ln J)\mathbf{I}$ | General compressible elasticity | Shear/volumetric coupling at large $\Delta V$ |
| **Decoupled Neo-Hookean** | $\frac{\mu}{2}(\bar{I}_1 - 3) + U(J)$ | $\boldsymbol{\tau} = \mu\,\operatorname{dev}(\bar{\mathbf{b}}) + Jp\,\mathbf{I}$ | Nearly incompressible rubbers & $\bar{\mathbf{F}}$ FEA | Under-predicts stiffening $>100\%$ |
| **Hencky (Log-Strain)** | $\frac{\kappa}{2}(\ln J)^2 + \mu\,\|\operatorname{dev}\boldsymbol{\varepsilon}\|^2$ | $\boldsymbol{\tau} = \kappa(\ln J)\mathbf{I} + 2\mu\,\operatorname{dev}(\boldsymbol{\varepsilon})$ | Finite-strain $J_2$ metal plasticity (Ch. 5) | Instability past $\lambda = e \approx 2.72$ |

---

## 3.3 Elasticity Tensors & Consistent Linearization

Implicit nonlinear FEA solves the discrete weak-form residual using Newton–Raphson, which requires the exact tangent stiffness matrix $\mathbf{K}_T = \mathbf{K}_{\text{mat}} + \mathbf{K}_{\text{geo}}$ for quadratic convergence (whereas explicit dynamics skips assembling $\mathbf{K}_T$ entirely). Linearizing the weak form splits $\mathbf{K}_T$ cleanly into a material contribution (from the 4th-order elasticity tensor) and a geometric contribution (from existing stress acting on deforming geometry).

![Consistent linearization: material and geometric stiffness](../assets/ch03_linearization.svg)

### Weak-Form Residual & Directional Derivative Notation

Write the full Total Lagrangian weak form from Section 2.3 as a residual functional equal to zero for every admissible virtual displacement $\delta\mathbf{u}$ ($\delta\mathbf{u} = \mathbf{0}$ on $\Gamma_{0u}$):

$$
G(\mathbf{u}, \ddot{\mathbf{u}}; \delta\mathbf{u}) = \underbrace{\int_{\Omega_0}\rho_0\ddot{\mathbf{u}}\cdot\delta\mathbf{u}\,dV}_{G_{\text{inert}}} + \underbrace{\int_{\Omega_0}\mathbf{S}:\delta\mathbf{E}\,dV}_{G_{\text{int}}} - \underbrace{\left(\int_{\Omega_0}\rho_0\mathbf{b}_0\cdot\delta\mathbf{u}\,dV + \int_{\Gamma_{0t}}\bar{\mathbf{t}}_0\cdot\delta\mathbf{u}\,dA\right)}_{G_{\text{ext}}} = 0
$$

Here $G_{\text{int}}$ (internal virtual work) discretizes to $\delta\mathbf{u}_h^T\,\mathbf{f}_{\text{int}}(\mathbf{u}_h)$, and $G_{\text{ext}}$ (external virtual work) discretizes to $\delta\mathbf{u}_h^T\,\mathbf{f}_{\text{ext}}$. We focus on linearizing $G_{\text{int}}$ because $G_{\text{inert}}$ is already linear in $\ddot{\mathbf{u}}$ (producing the constant mass matrix $\mathbf{M}$, which adds $\frac{1}{\beta\Delta t^2}\mathbf{M}$ to the effective tangent in implicit dynamics; Chapter 6), and dead loads $G_{\text{ext}}$ do not depend on $\mathbf{u}$.

The **directional (Gateaux) derivative** of a functional $f$ evaluated at base state $(\mathbf{u})$ along step direction $[\Delta\mathbf{u}]$ is defined as an ordinary 1D derivative with respect to scalar $\epsilon$:

$$
D f(\mathbf{u})[\Delta\mathbf{u}] \equiv \left.\frac{d}{d\epsilon}\,f(\mathbf{u} + \epsilon\,\Delta\mathbf{u})\right|_{\epsilon=0}
$$

It obeys the standard single-variable product rule, chain rule, and differentiation under the integral sign on fixed $\Omega_0$. Imposing the first-order Taylor approximation $G(\mathbf{u} + \Delta\mathbf{u}; \delta\mathbf{u}) \approx 0$ yields the **Newton–Raphson linearization equation** to solve for the unknown step $\Delta\mathbf{u}$:

$$
G(\mathbf{u}; \delta\mathbf{u}) + D G(\mathbf{u}; \delta\mathbf{u})[\Delta\mathbf{u}] = 0 \quad\Longrightarrow\quad D G(\mathbf{u}; \delta\mathbf{u})[\Delta\mathbf{u}] = -G(\mathbf{u}; \delta\mathbf{u})
$$

which discretizes directly to the linear system $\mathbf{K}_T\,\Delta\mathbf{u}_h = -\mathbf{R}(\mathbf{u}_h)$ (with $\delta\mathbf{u}$ indexing rows and $\Delta\mathbf{u}$ indexing columns).

| Field | Role | Depends on $\mathbf{u}$? | Action of $D(\cdot)[\Delta\mathbf{u}]$ |
| --- | --- | --- | --- |
| $\mathbf{u}$ | Current displacement guess | Base state being perturbed | $D\mathbf{u}[\Delta\mathbf{u}] = \Delta\mathbf{u}$ |
| $\delta\mathbf{u}$ | Virtual displacement (test function) | **No** (fixed weight, row of $\mathbf{K}_T$) | $D(\delta\mathbf{u})[\Delta\mathbf{u}] = \mathbf{0}$ |
| $\Delta\mathbf{u}$ | Unknown Newton increment | Step direction solved for (column of $\mathbf{K}_T$) | Input direction inside $[\Delta\mathbf{u}]$ |

From $\mathbf{F} = \mathbf{I} + \frac{\partial\mathbf{u}}{\partial\mathbf{X}}$ and $\mathbf{E} = \frac{1}{2}(\mathbf{F}^T\mathbf{F} - \mathbf{I})$, the kinematic increments are $\Delta\mathbf{F} = \frac{\partial(\Delta\mathbf{u})}{\partial\mathbf{X}}$, $D(\delta\mathbf{F})[\Delta\mathbf{u}] = \mathbf{0}$, and $\Delta\mathbf{E} = \frac{1}{2}(\Delta\mathbf{F}^T\mathbf{F} + \mathbf{F}^T\Delta\mathbf{F})$. Crucially, because $\mathbf{F}(\mathbf{u})$ appears inside $\delta\mathbf{E} = \frac{1}{2}(\delta\mathbf{F}^T\mathbf{F} + \mathbf{F}^T\delta\mathbf{F})$, its directional derivative is **nonzero**: $D(\delta\mathbf{E})[\Delta\mathbf{u}] = \frac{1}{2}(\delta\mathbf{F}^T\Delta\mathbf{F} + \Delta\mathbf{F}^T\delta\mathbf{F}) = \operatorname{sym}(\Delta\mathbf{F}^T\delta\mathbf{F})$.

### Material Stiffness ($\mathbf{K}_{\text{mat}}$) & Geometric Stiffness ($\mathbf{K}_{\text{geo}}$)

Applying the product rule to $G_{\text{int}} = \int_{\Omega_0}\mathbf{S}:\delta\mathbf{E}\,dV$ (with $D\mathbf{S}[\Delta\mathbf{u}] = \mathbb{C}:\Delta\mathbf{E}$ and $\mathbf{S}:D(\delta\mathbf{E})[\Delta\mathbf{u}] = (\Delta\mathbf{F}\,\mathbf{S}):\delta\mathbf{F}$ using $\mathbf{S} = \mathbf{S}^T$) yields the **linearized Total Lagrangian internal virtual work**:

$$
D G_{\text{int}}[\Delta\mathbf{u}] = \underbrace{\int_{\Omega_0} \delta\mathbf{E} : \mathbb{C} : \Delta\mathbf{E}\,dV}_{\text{Material stiffness } (\mathbf{K}_{\text{mat}})} \;+\; \underbrace{\int_{\Omega_0} (\Delta\mathbf{F}\,\mathbf{S}) : \delta\mathbf{F}\,dV}_{\text{Geometric stiffness } (\mathbf{K}_{\text{geo}})}
$$

where the 4th-order **material elasticity tensor** is:

$$
\mathbb{C} \equiv \frac{\partial\mathbf{S}}{\partial\mathbf{E}} = 2\,\frac{\partial\mathbf{S}}{\partial\mathbf{C}} = 4\,\frac{\partial^2\hat{\psi}}{\partial\mathbf{C}\partial\mathbf{C}} \qquad \left(\mathcal{C}_{IJKL} = 2\,\frac{\partial S_{IJ}}{\partial C_{KL}} = 4\,\frac{\partial^2\hat{\psi}}{\partial C_{IJ}\partial C_{KL}}\right)
$$

Equivalently, linearizing the $\mathbf{P}:\delta\mathbf{F}$ form (where $D(\delta\mathbf{F})[\Delta\mathbf{u}] = \mathbf{0}$) packages both terms into the **first elasticity tensor** $\mathbb{A} \equiv \frac{\partial\mathbf{P}}{\partial\mathbf{F}} = \frac{\partial^2\psi}{\partial\mathbf{F}\partial\mathbf{F}}$:

$$
D G_{\text{int}}[\Delta\mathbf{u}] = \int_{\Omega_0} \delta\mathbf{F} : \mathbb{A} : \Delta\mathbf{F}\,dV, \qquad \mathcal{A}_{iIjJ} = \underbrace{\delta_{ij} S_{IJ}}_{\text{geometric}} + \underbrace{F_{iK} F_{jL}\,\mathcal{C}_{KILJ}}_{\text{material}}
$$

**Physical meaning of $\mathbf{K}_{\text{geo}}$ (Panel B):** Unlike $\mathbf{K}_{\text{mat}}$, geometric stiffness depends only on the **currently existing stress** $\mathbf{S}$ (it vanishes at $\mathbf{S} = \mathbf{0}$):

* **Tension ($\mathbf{S} > 0 \implies \mathbf{K}_{\text{geo}} > 0$):** Existing tension pulls a deflected structure back straight, increasing stiffness (like tightening a guitar string).
* **Compression ($\mathbf{S} < 0 \implies \mathbf{K}_{\text{geo}} < 0$):** Existing compression pushes a bowed member further out, reducing stiffness until $\mathbf{K}_{\text{mat}} + \mathbf{K}_{\text{geo}}$ becomes singular (**Euler buckling**).

### Updated Lagrangian Equivalence & Spatial Elasticity Tensor ($\mathbb{c}$)

Pushing both terms forward from $\Omega_0$ to $\Omega$ via $dV = dv/J$, $\Delta\mathbf{F} = (\nabla\Delta\mathbf{u})\mathbf{F}$, $\delta\mathbf{F} = (\nabla\delta\mathbf{u})\mathbf{F}$, and $\boldsymbol{\tau} = \mathbf{F}\mathbf{S}\mathbf{F}^T = J\boldsymbol{\sigma}$ gives the **linearized Updated Lagrangian internal virtual work**:

$$
D G_{\text{int}}[\Delta\mathbf{u}] = \underbrace{\int_{\Omega} \delta\mathbf{D} : \mathbb{c} : \Delta\mathbf{D}\,dv}_{\mathbf{K}_{\text{mat}}} \;+\; \underbrace{\int_{\Omega} \bigl((\nabla\Delta\mathbf{u})\,\boldsymbol{\sigma}\bigr) : (\nabla\delta\mathbf{u})\,dv}_{\mathbf{K}_{\text{geo}}}
$$

where $\Delta\mathbf{D} = \operatorname{sym}(\nabla\Delta\mathbf{u})$, $\delta\mathbf{D} = \operatorname{sym}(\nabla\delta\mathbf{u})$, and the **spatial elasticity tensor** $\mathbb{c}$ is the push-forward of $\mathbb{C}$ scaled by $1/J$:

$$
c_{ijkl} \equiv \frac{1}{J}\,F_{iI} F_{jJ} F_{kK} F_{lL}\,\mathcal{C}_{IJKL}
$$

Total Lagrangian and Updated Lagrangian are exact change-of-variable equivalents—factors of $\mathbf{F}$ simply move out of the reference strain derivatives ($\nabla_0 \to \nabla$) and into the pushed-forward stress ($\mathbf{S} \to \boldsymbol{\sigma}$) and modulus ($\mathbb{C} \to \mathbb{c}$)—so **both produce the exact same global tangent stiffness matrix $\mathbf{K}_T$**.

### Tensor Symmetries ($6\times 6$ Voigt) & Coupled Neo-Hookean Tangent

* **Minor symmetries** ($\mathcal{C}_{IJKL} = \mathcal{C}_{JIKL} = \mathcal{C}_{IJLK}$, from symmetric $\mathbf{S}, \mathbf{C}$): Reduce $3^4 = 81$ components to a **$6 \times 6$ matrix** in Voigt/Mandel notation.
* **Major symmetry** ($\mathcal{C}_{IJKL} = \mathcal{C}_{KLIJ}$, from commuting mixed second derivatives of $\hat{\psi}$): Makes the $6\times 6$ matrix **symmetric** (at most 21 independent constants) and guarantees **$\mathbf{K}_T = \mathbf{K}_T^T$** under dead loads. *(Generalizing aside: follower pressure loads, friction, or non-associative plasticity can break symmetry of $\mathbf{K}_T$.)*

In practical solvers, 4th-order tangents are usually taken from closed-form references, generated by symbolic/automatic differentiation, or verified against finite differences of the stress routine. For reference, the **coupled Neo-Hookean** model ($\mathbf{S} = \mu(\mathbf{I} - \mathbf{C}^{-1}) + \lambda(\ln J)\mathbf{C}^{-1}$, Section 3.1) yields (using $\frac{\partial C^{-1}_{IJ}}{\partial C_{KL}} = -\frac{1}{2}(C^{-1}_{IK}C^{-1}_{JL} + C^{-1}_{IL}C^{-1}_{JK})$):

$$
\mathcal{C}_{IJKL} = \lambda\,C^{-1}_{IJ} C^{-1}_{KL} + (\mu - \lambda\ln J)\!\left(C^{-1}_{IK} C^{-1}_{JL} + C^{-1}_{IL} C^{-1}_{JK}\right)
$$

$$
c_{ijkl} = \frac{\lambda}{J}\,\delta_{ij}\delta_{kl} + \frac{\mu - \lambda\ln J}{J}\!\left(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}\right)
$$

At the undeformed state ($\mathbf{F} = \mathbf{I}$, $J = 1$, $\ln J = 0$), $c_{ijkl}$ collapses directly to the classical isotropic Hooke elasticity tensor $\lambda\delta_{ij}\delta_{kl} + \mu(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk})$.
