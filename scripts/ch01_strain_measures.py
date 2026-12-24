"""Verify identities and plot 1D finite strain measures versus stretch ratio."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def verify_identities() -> None:
    # Isochoric (J = 1) uniaxial stretch: lambda_1 = 2, lambda_2 = lambda_3 = 1/sqrt(2)
    lam = np.array([2.0, 1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0)])
    F = np.diag(lam)
    C = F.T @ F
    b_inv = np.linalg.inv(F @ F.T)
    I = np.eye(3)

    J = np.linalg.det(F)
    E = 0.5 * (C - I)
    e = 0.5 * (I - b_inv)
    eps = np.diag(np.log(lam))

    assert np.isclose(J, 1.0)
    assert np.isclose(np.trace(E), 1.0)
    assert np.isclose(np.trace(e), -0.625)
    assert np.isclose(np.trace(eps), 0.0)

    # Tension-compression symmetry for logarithmic strain
    assert np.isclose(np.log(2.0), -np.log(0.5))

    # Seth-Hill limit: (lambda^m - 1) / m -> ln(lambda) as m -> 0
    m = 1e-8
    seth_hill = (lam**m - 1.0) / m
    assert np.allclose(seth_hill, np.log(lam), atol=1e-7)

    # Coaxial additivity of logarithmic strain
    assert np.isclose(np.log(2.0 * 2.0), np.log(2.0) + np.log(2.0))
    assert not np.isclose(0.5 * (4.0**2 - 1.0), 2.0 * 0.5 * (2.0**2 - 1.0))

    print("All 1D/principal strain identity checks passed.")


def make_plot(output_path: Path) -> None:
    lam = np.linspace(0.25, 3.0, 600)
    E = 0.5 * (lam**2 - 1.0)       # Green-Lagrange (m = 2)
    biot = lam - 1.0               # Biot / engineering (m = 1)
    hencky = np.log(lam)           # Logarithmic / Hencky (m = 0)
    e = 0.5 * (1.0 - lam**-2)      # Euler-Almansi

    fig, ax = plt.subplots(figsize=(8.0, 4.9), dpi=150)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("#fafbfd")

    # Asymptotes (physical saturation flaws of E and e)
    ax.axhline(-0.5, color="#1f77b4", linestyle=":", linewidth=1.2, alpha=0.7)
    ax.axhline(0.5, color="#d62728", linestyle=":", linewidth=1.2, alpha=0.7)
    ax.text(2.97, -0.56, r"$E \to -0.5$ as $\lambda \to 0^+$", color="#1f77b4",
            fontsize=8.5, ha="right", va="top")
    ax.text(2.97, 0.56, r"$e \to +0.5$ as $\lambda \to \infty$", color="#d62728",
            fontsize=8.5, ha="right", va="bottom")

    # Reference axes & unstrained point
    ax.axhline(0.0, color="#8892a0", linewidth=0.9)
    ax.axvline(1.0, color="#8892a0", linewidth=0.9, linestyle="--", alpha=0.6)

    # Curves
    ax.plot(lam, E, color="#1f77b4", linewidth=2.3,
            label=r"Green–Lagrange: $E = \frac{1}{2}(\lambda^2 - 1)$")
    ax.plot(lam, biot, color="#7f7f7f", linewidth=2.0, linestyle="--",
            label=r"Engineering / Biot: $\lambda - 1$  (unit-slope tangent at $\lambda=1$)")
    ax.plot(lam, hencky, color="#0f766e", linewidth=2.6,
            label=r"Logarithmic (Hencky): $\varepsilon = \ln\lambda$")
    ax.plot(lam, e, color="#d62728", linewidth=2.3,
            label=r"Euler–Almansi: $e = \frac{1}{2}(1 - \lambda^{-2})$")

    # Symmetry markers for logarithmic strain at lambda = 0.5 and 2.0
    sym_lams = np.array([0.5, 2.0])
    sym_vals = np.log(sym_lams)
    ax.scatter(sym_lams, sym_vals, color="#0f766e", s=55, zorder=5, edgecolor="white", linewidth=1.0)
    ax.annotate(
        r"$(0.5,\,-\ln 2)$" + "\n" + r"$\approx -0.693$",
        xy=(0.5, sym_vals[0]), xytext=(0.62, -1.55),
        fontsize=8.5, color="#0f766e",
        arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.0),
    )
    ax.annotate(
        r"$(2.0,\,+\ln 2)$" + "\n" + r"$\approx +0.693$",
        xy=(2.0, sym_vals[1]), xytext=(2.08, 0.92),
        fontsize=8.5, color="#0f766e",
        arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.0),
    )

    # Mark unstrained state
    ax.scatter([1.0], [0.0], color="#1e293b", s=40, zorder=6)

    ax.set_xlim(0.25, 3.0)
    ax.set_ylim(-2.5, 3.5)
    ax.set_xlabel(r"Principal stretch ratio $\lambda = L / L_0$", fontsize=11)
    ax.set_ylabel("Strain measure", fontsize=11)
    ax.set_title("Comparison of 1D Finite Strain Measures", fontsize=12.5, fontweight="bold", pad=10)
    ax.grid(True, linestyle="-", linewidth=0.5, color="#dce3ec")
    ax.legend(loc="upper left", fontsize=9.0, framealpha=0.95, edgecolor="#cbd5e1")

    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, format="svg", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure to {output_path}")


if __name__ == "__main__":
    verify_identities()
    out = Path(__file__).resolve().parent.parent / "docs" / "assets" / "ch01_strain_measures.svg"
    make_plot(out)
