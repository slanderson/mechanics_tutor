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

*Planned — material and spatial elasticity tensors ($\mathbb{C}, \mathbb{A}, \mathbb{c}$) and directional linearization of the weak form (material + geometric stiffness).*
