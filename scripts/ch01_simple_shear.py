"""Verify polar decomposition identities and render simple-shear visuals (SVG + GIF)."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
from PIL import Image


def polar_svd(F: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute F = R U = V R via SVD with proper rotation det(R) = +1."""
    Q1, s, Q2t = np.linalg.svd(F)
    Q2 = Q2t.T
    if np.linalg.det(Q1) < 0:
        Q1[:, -1] *= -1
    if np.linalg.det(Q2) < 0:
        Q2[:, -1] *= -1
    if np.linalg.det(Q1 @ Q2.T) < 0:
        Q1[:, -1] *= -1
    R = Q1 @ Q2.T
    U = Q2 @ np.diag(s) @ Q2.T
    V = Q1 @ np.diag(s) @ Q1.T
    return R, U, V, s, Q2, Q1


def simple_shear_F(gamma: float) -> np.ndarray:
    return np.array([[1.0, gamma], [0.0, 1.0]])


def verify_polar_decomposition() -> None:
    for gamma in [0.1, 0.5, 1.0, 1.5, 2.5]:
        F = simple_shear_F(gamma)
        R, U, V, s, Q2, Q1 = polar_svd(F)

        # Fundamental polar properties
        assert np.isclose(np.linalg.det(F), 1.0)
        assert np.allclose(F, R @ U)
        assert np.allclose(F, V @ R)
        assert np.allclose(R.T @ R, np.eye(2))
        assert np.isclose(np.linalg.det(R), 1.0)
        assert np.allclose(U, U.T)
        assert np.allclose(V, V.T)
        assert np.allclose(Q1, R @ Q2)

        # Analytical simple-shear values
        theta = np.arctan(gamma / 2.0)
        R_exact = np.array([[np.cos(theta), np.sin(theta)], [-np.sin(theta), np.cos(theta)]])
        lam1 = 0.5 * (np.sqrt(4.0 + gamma**2) + gamma)
        lam2 = 0.5 * (np.sqrt(4.0 + gamma**2) - gamma)
        assert np.allclose(R, R_exact)
        assert np.allclose(s, [lam1, lam2])
        assert np.isclose(lam1 * lam2, 1.0)

        # Check principal axis angles modulo pi (eigenvectors have sign ambiguity)
        phi0 = np.pi / 4.0 + theta / 2.0
        phi = np.pi / 4.0 - theta / 2.0
        n1_ref_exact = np.array([np.cos(phi0), np.sin(phi0)])
        n1_cur_exact = np.array([np.cos(phi), np.sin(phi)])
        assert np.isclose(abs(Q2[:, 0] @ n1_ref_exact), 1.0)
        assert np.isclose(abs(Q1[:, 0] @ n1_cur_exact), 1.0)

        # Green-Lagrange and Euler-Almansi normal strains
        E = 0.5 * (F.T @ F - np.eye(2))
        e = 0.5 * (np.eye(2) - np.linalg.inv(F @ F.T))
        assert np.allclose(E, [[0.0, gamma / 2.0], [gamma / 2.0, gamma**2 / 2.0]])
        assert np.allclose(e, [[0.0, gamma / 2.0], [gamma / 2.0, -gamma**2 / 2.0]])

    # Confirm non-coaxiality: U(0.5) and U(1.5) do not commute
    _, U1, *_ = polar_svd(simple_shear_F(0.5))
    _, U2, *_ = polar_svd(simple_shear_F(1.5))
    assert not np.allclose(U1 @ U2, U2 @ U1)
    print("All simple-shear polar decomposition checks passed.")


def unit_shapes() -> tuple[np.ndarray, np.ndarray, list[np.ndarray], np.ndarray]:
    """Return centered unit square, inscribed circle (r=0.5), grid lines, and vertical centerline."""
    sq = np.array([[-0.5, 0.5, 0.5, -0.5, -0.5], [-0.5, -0.5, 0.5, 0.5, -0.5]])
    t = np.linspace(0.0, 2.0 * np.pi, 240)
    circ = 0.5 * np.vstack([np.cos(t), np.sin(t)])
    grid = []
    for v in [-0.25, 0.0, 0.25]:
        grid.append(np.array([[-0.5, 0.5], [v, v]]))
        grid.append(np.array([[v, v], [-0.5, 0.5]]))
    v_fiber = np.array([[0.0, 0.0], [-0.5, 0.5]])
    return sq, circ, grid, v_fiber


def oriented_principal_axes(gamma: float) -> tuple[float, float, float, float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    theta = np.arctan(gamma / 2.0)
    lam1 = 0.5 * (np.sqrt(4.0 + gamma**2) + gamma)
    lam2 = 1.0 / lam1
    phi0 = np.pi / 4.0 + theta / 2.0
    phi = np.pi / 4.0 - theta / 2.0
    N1 = np.array([np.cos(phi0), np.sin(phi0)])
    N2 = np.array([-np.sin(phi0), np.cos(phi0)])
    n1 = np.array([np.cos(phi), np.sin(phi)])
    n2 = np.array([-np.sin(phi), np.cos(phi)])
    return theta, lam1, lam2, phi0, N1, N2, n1, n2


def draw_shape(
    ax: plt.Axes,
    A: np.ndarray,
    axis1: np.ndarray,
    axis2: np.ndarray,
    len1: float,
    len2: float,
    label1: str,
    label2: str,
    show_ghost: bool = False,
    ghost_45: bool = False,
    highlight_vfiber: bool = False,
    xlim: tuple[float, float] = (-1.45, 1.45),
    ylim: tuple[float, float] = (-1.25, 1.25),
) -> None:
    sq, circ, grid, v_fiber = unit_shapes()
    ax.set_facecolor("#fafbfd")

    if show_ghost:
        ax.plot(sq[0], sq[1], color="#cbd5e1", linestyle=":", linewidth=1.2, zorder=1)
        ax.plot(circ[0], circ[1], color="#cbd5e1", linestyle=":", linewidth=1.0, zorder=1)

    if ghost_45:
        d = 0.85 * np.array([np.cos(np.pi / 4), np.sin(np.pi / 4)])
        ax.plot([-d[0], d[0]], [-d[1], d[1]], color="#94a3b8", linestyle="--", linewidth=0.9, alpha=0.8, zorder=1)
        ax.text(d[0] + 0.04, d[1] + 0.04, "45°", color="#64748b", fontsize=7.5, ha="left", va="bottom")

    sq_d = A @ sq
    circ_d = A @ circ
    vf_d = A @ v_fiber

    ax.fill(sq_d[0], sq_d[1], facecolor="#e6f4f1", edgecolor="#0f766e", linewidth=1.8, alpha=0.85, zorder=2)
    for g in grid:
        gd = A @ g
        ax.plot(gd[0], gd[1], color="#0f766e", linewidth=0.6, alpha=0.28, zorder=2)
    ax.plot(circ_d[0], circ_d[1], color="#0f766e", linewidth=1.8, linestyle="-", zorder=3)

    # Vertical reference fiber (shows tilt + lengthening)
    if highlight_vfiber:
        ax.plot(vf_d[0], vf_d[1], color="#475569", linewidth=2.1, linestyle="--", zorder=4)
        ax.scatter(vf_d[0], vf_d[1], color="#475569", s=16, zorder=5)

    # Principal axes (tension = crimson, compression = royal blue)
    c1, c2 = "#c81e3a", "#1d4ed8"
    ax.annotate("", xy=len1 * axis1, xytext=-len1 * axis1,
                arrowprops=dict(arrowstyle="<->", color=c1, lw=2.0, shrinkA=0, shrinkB=0), zorder=6)
    ax.annotate("", xy=len2 * axis2, xytext=-len2 * axis2,
                arrowprops=dict(arrowstyle="<->", color=c2, lw=2.0, shrinkA=0, shrinkB=0), zorder=6)

    # Offset labels cleanly past positive tip with subtle white pill halo
    off1 = (len1 + 0.18) * axis1
    off2 = (len2 + 0.27) * axis2
    halo = dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.86)
    ax.text(off1[0], off1[1], label1, color=c1, fontsize=8.8, fontweight="bold",
            ha="center", va="center", bbox=halo, zorder=7)
    ax.text(off2[0], off2[1], label2, color=c2, fontsize=8.8, fontweight="bold",
            ha="center", va="center", bbox=halo, zorder=7)

    ax.scatter([0.0], [0.0], color="#1e293b", s=18, zorder=8)
    ax.set_aspect("equal")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_edgecolor("#cbd5e1")
        spine.set_linewidth(0.9)


def make_polar_diagram(svg_path: Path, qa_png_path: Path, gamma: float = 1.5) -> None:
    F = simple_shear_F(gamma)
    R, U, V, _, _, _ = polar_svd(F)
    theta, lam1, lam2, phi0, N1, N2, n1, n2 = oriented_principal_axes(gamma)
    theta_deg = np.degrees(theta)
    phi0_deg = np.degrees(phi0)
    phi_deg = 90.0 - phi0_deg

    fig, axes = plt.subplots(2, 3, figsize=(11.8, 7.3), dpi=150)
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=0.06, right=0.98, top=0.83, bottom=0.08, wspace=0.22, hspace=0.30)

    # Row 1: F = R U (stretch first, then rotate)
    draw_shape(axes[0, 0], np.eye(2), N1, N2, 0.5, 0.5, r"$\mathbf{N}_1$", r"$\mathbf{N}_2$",
               show_ghost=False, highlight_vfiber=True)
    axes[0, 0].set_title(r"Reference $\Omega_0$" + "\n" + rf"($\phi_0 = {phi0_deg:.1f}^\circ$)", fontsize=10.5, pad=8)

    draw_shape(axes[0, 1], U, N1, N2, 0.5 * lam1, 0.5 * lam2, r"$\lambda_1\mathbf{N}_1$", r"$\lambda_2\mathbf{N}_2$",
               show_ghost=True, highlight_vfiber=True)
    axes[0, 1].set_title(r"After pure stretch $\mathbf{U}$" + "\n" + rf"($\lambda_1={lam1:.1f},\ \lambda_2={lam2:.1f}$, axes fixed)", fontsize=10.5, pad=8)

    draw_shape(axes[0, 2], F, n1, n2, 0.5 * lam1, 0.5 * lam2, r"$\lambda_1\mathbf{n}_1$", r"$\lambda_2\mathbf{n}_2$",
               show_ghost=True, highlight_vfiber=True)
    axes[0, 2].set_title(r"Current $\Omega$ ($\mathbf{F}=\mathbf{R}\mathbf{U}$)" + "\n" + rf"($\phi = {phi_deg:.1f}^\circ$, rotated CW by {theta_deg:.1f}°)", fontsize=10.5, pad=8)

    # Row 2: F = V R (rotate first, then stretch)
    draw_shape(axes[1, 0], np.eye(2), N1, N2, 0.5, 0.5, r"$\mathbf{N}_1$", r"$\mathbf{N}_2$",
               show_ghost=False, highlight_vfiber=True)
    axes[1, 0].set_title(r"Reference $\Omega_0$" + "\n" + r"(same starting state)", fontsize=10.5, pad=8)

    draw_shape(axes[1, 1], R, n1, n2, 0.5, 0.5, r"$\mathbf{n}_1$", r"$\mathbf{n}_2$",
               show_ghost=True, highlight_vfiber=True)
    axes[1, 1].set_title(r"After rigid rotation $\mathbf{R}$" + "\n" + rf"(CW by $\theta = {theta_deg:.1f}^\circ$, zero distortion)", fontsize=10.5, pad=8)

    draw_shape(axes[1, 2], F, n1, n2, 0.5 * lam1, 0.5 * lam2, r"$\lambda_1\mathbf{n}_1$", r"$\lambda_2\mathbf{n}_2$",
               show_ghost=True, highlight_vfiber=True)
    axes[1, 2].set_title(r"Current $\Omega$ ($\mathbf{F}=\mathbf{V}\mathbf{R}$)" + "\n" + r"(exact same final state)", fontsize=10.5, pad=8)

    # Step arrows between panels in figure coordinates
    arrow_specs = [
        (0, 0, 1, r"$\mathbf{U}$" + "\nstretch"),
        (0, 1, 2, r"$\mathbf{R}$" + "\nrotate"),
        (1, 0, 1, r"$\mathbf{R}$" + "\nrotate"),
        (1, 1, 2, r"$\mathbf{V}$" + "\nstretch"),
    ]
    for r, c_left, c_right, lbl in arrow_specs:
        b1 = axes[r, c_left].get_position()
        b2 = axes[r, c_right].get_position()
        ym = 0.5 * (b1.y0 + b1.y1)
        arr = FancyArrowPatch(
            (b1.x1 + 0.008, ym), (b2.x0 - 0.008, ym),
            transform=fig.transFigure,
            arrowstyle="-|>,head_length=6,head_width=4",
            linewidth=1.8, color="#334155",
        )
        fig.patches.append(arr)
        fig.text(0.5 * (b1.x1 + b2.x0), ym + 0.028, lbl, ha="center", va="bottom",
                 fontsize=9.2, fontweight="bold", color="#334155")

    # Row side labels
    for r, label in [(0, "Right\nF = R U"), (1, "Left\nF = V R")]:
        b = axes[r, 0].get_position()
        fig.text(0.025, 0.5 * (b.y0 + b.y1), label, ha="center", va="center",
                 fontsize=10.5, fontweight="bold", color="#0f766e", rotation=90)

    fig.suptitle(
        rf"Polar Decomposition of Simple Shear ($\gamma = {gamma:.1f}$, $J = 1$)",
        fontsize=14, fontweight="bold", y=0.955, color="#0f172a",
    )
    fig.text(
        0.5, 0.905,
        "Dotted outline: undeformed square/circle   ·   Dashed gray: vertical material fiber (tilts & lengthens)   ·   "
        "Red: tension axis   ·   Blue: compression axis",
        ha="center", va="center", fontsize=9.2, color="#475569",
    )
    fig.text(
        0.5, 0.025,
        r"Both paths land on the identical deformed state: $\mathbf{R}$ carries $\mathbf{N}_i \mapsto \mathbf{n}_i$, and $\mathbf{V} = \mathbf{R}\mathbf{U}\mathbf{R}^T$ applies the same stretches along $\mathbf{n}_i$.",
        ha="center", va="center", fontsize=9.5, color="#334155",
    )

    svg_path.parent.mkdir(parents=True, exist_ok=True)
    qa_png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(svg_path, format="svg", bbox_inches="tight")
    fig.savefig(qa_png_path, format="png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved static polar decomposition diagram to {svg_path}")


def make_simple_shear_gif(gif_path: Path, qa_frame_path: Path) -> None:
    # Smooth ping-pong sweep 0 -> 2.0 -> 0 with brief holds at endpoints
    ramp_up = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 22))) * 2.0
    ramp_down = ramp_up[-2:0:-1]
    gammas = np.concatenate([
        np.zeros(4),
        ramp_up,
        np.full(6, 2.0),
        ramp_down,
        np.zeros(2),
    ])

    xlim, ylim = (-1.62, 1.62), (-1.28, 1.28)
    frames: list[Image.Image] = []
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.5), dpi=105)
    fig.patch.set_facecolor("white")
    fig.subplots_adjust(left=0.04, right=0.96, top=0.79, bottom=0.14, wspace=0.12)

    qa_saved = False
    for idx, gamma in enumerate(gammas):
        for ax in axes:
            ax.clear()

        F = simple_shear_F(gamma)
        theta, lam1, lam2, phi0, N1, N2, n1, n2 = oriented_principal_axes(gamma)
        theta_deg = np.degrees(theta)
        phi0_deg = np.degrees(phi0)
        phi_deg = 90.0 - phi0_deg
        vf_len = np.sqrt(1.0 + gamma**2)

        draw_shape(
            axes[0], np.eye(2), N1, N2, 0.5, 0.5, r"$\mathbf{N}_1$", r"$\mathbf{N}_2$",
            show_ghost=False, ghost_45=True, highlight_vfiber=True, xlim=xlim, ylim=ylim,
        )
        axes[0].set_title(
            r"Reference $\Omega_0$ — material fiber directions" + "\n" + rf"$\phi_0 = {phi0_deg:.1f}^\circ$ (rotates CCW from $45^\circ$)",
            fontsize=9.8, pad=7,
        )

        draw_shape(
            axes[1], F, n1, n2, 0.5 * lam1, 0.5 * lam2, r"$\lambda_1\mathbf{n}_1$", r"$\lambda_2\mathbf{n}_2$",
            show_ghost=True, ghost_45=True, highlight_vfiber=True, xlim=xlim, ylim=ylim,
        )
        axes[1].set_title(
            r"Current $\Omega$ — deformed shape & axes" + "\n" + rf"$\phi = {phi_deg:.1f}^\circ$ (rotates CW from $45^\circ$)",
            fontsize=9.8, pad=7,
        )

        # Clear previous dynamic text artists on figure
        for txt in list(fig.texts):
            txt.remove()
        fig.suptitle(
            rf"Simple Shear Evolution: $\gamma = {gamma:.2f}$   ($J = 1.00$ always)",
            fontsize=12.5, fontweight="bold", y=0.955, color="#0f172a",
        )
        fig.text(
            0.5, 0.055,
            rf"Rigid rotation $\theta = {theta_deg:4.1f}^\circ$ CW   ·   "
            rf"Stretches $\lambda_1 = {lam1:.2f},\ \lambda_2 = {lam2:.2f}$   ·   "
            rf"Vertical fiber length $= {vf_len:.2f}$",
            ha="center", va="center", fontsize=9.2, color="#334155",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#f1f5f9", edgecolor="#cbd5e1", lw=0.8),
        )

        fig.canvas.draw()
        rgba = np.asarray(fig.canvas.buffer_rgba())
        rgb_img = Image.fromarray(rgba[:, :, :3])
        if not qa_saved and gamma >= 1.45:
            rgb_img.save(qa_frame_path)
            qa_saved = True
        # Adaptive 64-color palette keeps GIF sharp and compact
        frames.append(rgb_img.convert("P", palette=Image.Palette.ADAPTIVE, colors=64))

    plt.close(fig)
    gif_path.parent.mkdir(parents=True, exist_ok=True)
    frames[0].save(
        gif_path,
        save_all=True,
        append_images=frames[1:],
        duration=75,
        loop=0,
        optimize=True,
    )
    size_kb = gif_path.stat().st_size / 1024.0
    print(f"Saved animation to {gif_path} ({len(frames)} frames, {size_kb:.1f} KB)")


if __name__ == "__main__":
    verify_polar_decomposition()
    root = Path(__file__).resolve().parent.parent
    make_polar_diagram(
        root / "docs" / "assets" / "ch01_polar_decomp.svg",
        root / "agent_workspace" / "qa_polar_decomp.png",
        gamma=1.5,
    )
    make_simple_shear_gif(
        root / "docs" / "assets" / "ch01_simple_shear.gif",
        root / "agent_workspace" / "qa_shear_frame.png",
    )
