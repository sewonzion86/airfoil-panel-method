import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path as Outline

from panel_method import laminar_layer, naca4, solve, upper_surface, velocity

ROOT = Path(__file__).resolve().parent
INK, BLUE, COPPER, GREY, SOFT = "#1B2530", "#1B5E9B", "#C4561B", "#8A949D", "#5B6670"
plt.rcParams.update({"font.family": ["Fira Sans", "DejaVu Sans"], "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GREY,
                     "xtick.color": INK, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8})


def streamlines(ax, section, alpha, window, levels):
    contour = naca4(section, 121)
    r = solve(contour, alpha)
    x, y = np.meshgrid(np.linspace(*window[:2], 420), np.linspace(*window[2:], 260))
    v = velocity(r, x + 1j * y, alpha)
    inside = Outline(contour).contains_points(np.c_[x.ravel(), y.ravel()], radius=0.002).reshape(x.shape)
    speed = np.ma.masked_where(inside, np.abs(v))
    c = ax.contourf(x, y, speed, levels=levels, cmap="viridis", extend="both")
    v = np.where(inside, np.nan, v)
    ax.streamplot(x, y, v.real, v.imag, color="white", linewidth=0.7, density=1.5, arrowsize=0.7)
    ax.fill(contour[:, 0], contour[:, 1], color="#E9EDF0", zorder=5)
    ax.plot(contour[:, 0], contour[:, 1], color=INK, lw=1.3, zorder=6)
    ax.set_aspect("equal")
    ax.set_xlim(*window[:2])
    ax.set_ylim(*window[2:])
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return c


def flow(out):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
    for ax, section, alpha, window, levels, title in ((axes[0], "2412", 8.0, (-0.4, 1.4, -0.55, 0.62), np.linspace(0.4, 1.9, 31), "NACA 2412 at 8°"),
                                                      (axes[1], "1098", 4.0, (-1.05, 2.15, -1.05, 1.03), np.linspace(0, 2.6, 27), "NACA 1098 at 4°")):
        c = streamlines(ax, section, alpha, window, levels)
        ax.set_title(title, loc="left", fontsize=12.5, fontweight="medium")
        fig.colorbar(c, ax=ax, shrink=0.8, pad=0.02, ticks=[t for t in np.arange(0, 2.7, 0.5) if levels[0] <= t <= levels[-1]], label="speed / free stream")
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def geometry(out):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    ax = axes[0]
    for section, color in (("1098", BLUE), ("0012", COPPER)):
        c = naca4(section)
        ax.fill(c[:, 0], c[:, 1], color=color, alpha=0.10, lw=0)
        ax.plot(c[:, 0], c[:, 1], color=color, lw=2)
    ax.text(0.30, 0.55, "NACA 1098", color=BLUE, ha="center")
    ax.text(0.40, 0.085, "NACA 0012", color=COPPER, ha="center")
    ax.set_aspect("equal")
    ax.set_ylim(-0.6, 0.65)
    ax.set_xlabel("x / c")
    ax.set_ylabel("y / c")
    x = np.linspace(0, 1, 300)
    ax = axes[1]
    for t, color, label, at in ((0.98, BLUE, "half thickness, NACA 1098", (0.42, 0.50)), (0.12, COPPER, "half thickness, NACA 0012", (0.22, 0.02))):
        ax.plot(x, 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4), color=color, lw=2)
        ax.text(*at, label, color=color)
    ax.plot(x, 10 * 0.01 * (1 - x ** 2), color=INK, lw=1.4, ls=(0, (5, 3)))
    ax.text(0.03, 0.125, "camber line, ten times enlarged", fontsize=10)
    ax.set_xlabel("x / c")
    ax.set_ylabel("y / c")
    ax.set_ylim(0, 0.56)
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def pressure(out):
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True, layout="constrained")
    contour = naca4("1098")
    half = len(contour) // 2
    for ax, alpha in zip(axes, (0, 4, 8)):
        r = solve(contour, alpha)
        ax.plot(r.middle.real[:half], r.cp[:half], color=GREY, lw=2)
        ax.plot(r.middle.real[half:], r.cp[half:], color=BLUE, lw=2)
        ax.set_title(f"{alpha}°", loc="left", fontweight="medium")
        ax.set_xlabel("x / c")
        ax.grid(axis="y", color="#E3E7EA", lw=0.8)
    axes[0].set_ylabel("Pressure coefficient")
    axes[0].invert_yaxis()
    axes[2].text(0.42, -5.6, "upper side", color=BLUE)
    axes[2].text(0.17, -0.7, "lower side", color=SOFT)
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def lift(out):
    angles = np.arange(-8, 13, 1.0)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True, layout="constrained")
    for ax, section, zero in ((axes[0], "2412", -2.077), (axes[1], "1098", -0.859)):
        contour = naca4(section)
        cl = [solve(contour, a).cl for a in angles]
        ax.plot(angles, 2 * math.pi * np.radians(angles - zero), color=GREY, lw=2, ls=(0, (5, 3)))
        ax.plot(angles, cl, color=BLUE, lw=2.4)
        ax.axhline(0, color=GREY, lw=0.8)
        ax.set_title(f"NACA {section}", loc="left", fontweight="medium")
        ax.set_xlabel("Angle of attack (degrees)")
        ax.set_xticks(range(-8, 13, 4))
        ax.grid(color="#E3E7EA", lw=0.8)
    axes[0].set_ylabel("Lift coefficient")
    axes[1].text(3.0, 1.75, "panel method", color=BLUE, ha="right")
    axes[1].text(6.3, 0.45, "thin-airfoil theory", color=SOFT)
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


def layer(out):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    contour = naca4("1098")
    for alpha, color in ((0, GREY), (2, SOFT), (4, BLUE)):
        s, u, x = upper_surface(solve(contour, alpha))
        lam, _, _ = laminar_layer(s, u, x)
        axes[0].plot(x, u, color=color, lw=2, label=f"{alpha}°")
        axes[1].plot(x, lam, color=color, lw=2, label=f"{alpha}°")
    axes[1].axhline(-0.09, color=COPPER, lw=1.3, ls=(0, (5, 3)))
    axes[1].text(0.98, -0.083, "separation", color=COPPER, ha="right")
    axes[1].set_ylim(-0.3, 0.12)
    axes[0].set_ylabel("Speed at the edge / free stream")
    axes[1].set_ylabel("Thwaites parameter")
    for ax in axes:
        ax.set_xlabel("x / c")
        ax.set_xlim(0, 1)
        ax.grid(axis="y", color="#E3E7EA", lw=0.8)
    axes[0].legend(frameon=False)
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "images"
    kind = sys.argv[2] if len(sys.argv) > 2 else "png"
    flow(folder / "flow.png")
    for name, draw in (("sections", geometry), ("pressure", pressure), ("lift", lift), ("boundary_layer", layer)):
        draw(folder / f"{name}.{kind}")
