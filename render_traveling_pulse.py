"""Render or check the local MATLAB mirror (requires NumPy, Matplotlib, FFmpeg).

Run: python render_traveling_pulse.py [--check-only] [--output-dir PATH]
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
import numpy as np


L, T, MU, X0, WIDTH, AMPLITUDE = 1.0, 1.0, 1.0, 0.25, 0.12, 0.095
V = np.sqrt(T / MU)
FPS, DURATION = 60, 8
ARRIVALS = np.arange((L - X0) / V, DURATION, L / V)


def periodic_bump(z):
    r = ((z + L) % (2 * L) - L) / WIDTH
    inside = np.abs(r) < 1
    q = 1 - r[inside] ** 2
    bump = np.zeros_like(r)
    slope = np.zeros_like(r)
    bump[inside] = AMPLITUDE * np.exp(1 - 1 / q)
    slope[inside] = (-2 / WIDTH) * r[inside] * bump[inside] / q**2
    return bump, slope


def wave(x, t):
    phase = (X0 + V * t) % (2 * L)
    right, dright = periodic_bump(x - phase)
    left, dleft = periodic_bump(x + phase)
    center = min(phase, 2 * L - phase)
    direction = 0 if phase in (0, L) else (1 if phase < L else -1)
    return right - left, -V * (dright + dleft), center, direction


def check():
    x = np.linspace(0, L, 4001)
    r = (x - X0) / WIDTH
    interior = np.abs(r) < 1
    f = np.zeros_like(x)
    g = np.zeros_like(x)
    f[interior] = AMPLITUDE * np.exp(-(r[interior] ** 2) / (1 - r[interior] ** 2))
    g[interior] = 2 / WIDTH * r[interior] * f[interior] / (1 - r[interior] ** 2) ** 2
    u, ut, center, direction = wave(x, 0)
    np.testing.assert_allclose(u, f, atol=1e-13, rtol=0)
    np.testing.assert_allclose(ut, g, atol=1e-12, rtol=0)
    assert (center, direction, V) == (0.25, 1, 1)
    h = 1e-5
    np.testing.assert_allclose(
        (wave(x, h)[0] - wave(x, -h)[0]) / (2 * h), g, atol=2e-6, rtol=0
    )
    endpoints = np.array([0.0, L])
    for t in np.linspace(0, DURATION, FPS * DURATION + 1):
        u, ut, *_ = wave(endpoints, t)
        assert np.max(np.abs(u)) < 1e-13 and np.max(np.abs(ut)) < 1e-12
    for j, t in enumerate(ARRIVALS):
        wall = (j + 1) % 2
        sign = (-1) ** j
        u, _, center, direction = wave(x, t)
        before, _, c1, d1 = wave(x, t - 0.2)
        after, _, c2, d2 = wave(x, t + 0.2)
        assert (center, direction, d1, d2) == (wall, 0, sign, -sign)
        assert abs(c1 - wall + 0.2 * sign) < 1e-13
        assert abs(c2 - wall + 0.2 * sign) < 1e-13
        assert np.max(np.abs(u)) < 1e-13
        assert np.max(np.abs(before + after)) < 1e-13
        assert abs(np.max(sign * before) - AMPLITUDE) < 1e-13
    for t in (0.15, 1.05, 2.05, 6.05, 7.05):
        a, _, c1, direction = wave(x, t)
        b, _, c2, d2 = wave(x, t + 0.25)
        assert direction == d2 and min(c1, L - c1, c2, L - c2) > WIDTH
        speed = (x[np.argmax(np.abs(b))] - x[np.argmax(np.abs(a))]) / 0.25
        assert abs(speed - direction) < 1e-12

    # Continuous eigenfunctions, initialized from f and g by quadrature.
    ts = np.array([0, 0.31, 0.69, 0.75, 0.8, 1.72, 4.2, 7.83, 8])
    k = np.arange(1, 1025) * np.pi / L
    basis = np.sin(k[:, None] * x)
    omega = V * k
    a = 2 / L * np.trapezoid(basis * f, x)
    b = 2 / L * np.trapezoid(basis * g, x) / omega
    reference = (np.cos(ts[:, None] * omega) * a + np.sin(ts[:, None] * omega) * b) @ basis
    exact = np.array([wave(x, t)[0] for t in ts])
    modal_error = np.max(np.abs(exact - reference))
    assert modal_error < 2e-9, modal_error
    errors = []
    for n in (100, 200, 400, 800):
        grid = np.linspace(0, L, n + 1)
        samples = [np.interp(x, grid, wave(grid, t)[0]) for t in ts]
        errors.append(np.max(np.abs(samples - reference)))
    assert all(a / b > 3.5 for a, b in zip(errors, errors[1:])) and errors[-1] < 8e-5, errors
    print(f"Wave checks passed. Modal error: {modal_error:.3g} m; "
          f"spatial errors: {', '.join(f'{e:.3g}' for e in errors)} m.", flush=True)


def render(output_dir):
    ink, blue, orange = "#1c2b3d", "#1f5285", "#ba5217"
    matplotlib.rcParams.update({
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "xtick.labelsize": 16,
        "ytick.labelsize": 16,
    })
    fig = plt.figure(figsize=(19.2, 10.8), dpi=100, facecolor="white")
    ax = fig.add_axes([0.16, 0.24, 0.70, 0.45])
    x = np.linspace(0, L, 1201)
    ax.axhline(0, color="#b9c4cf", lw=1, zorder=0)
    trajectory = ax.axvline(X0, color=orange, ls=(0, (5, 4)), lw=2.4, zorder=2)
    rope, = ax.plot(x, np.zeros_like(x), lw=3.8, color=blue, zorder=3)
    walls, = ax.plot([0, L], [0, 0], "s", color=ink, ms=10, zorder=4)
    ax.set(xlim=(-0.07, 1.07), ylim=(-0.18, 0.18), aspect="equal",
           xticks=np.linspace(0, L, 6), yticks=[-0.15, -0.075, 0, 0.075, 0.15])
    ax.set_axisbelow(True)
    ax.grid(color=ink, alpha=0.12)
    ax.set_xlabel(r"Position, $x$ (m)", fontsize=20, labelpad=8)
    ax.set_ylabel(r"Displacement, $u$ (m)", fontsize=20, labelpad=10)

    def label(y, text, size, **kwargs):
        return fig.text(0.5, y, text, ha="center", va="center", fontsize=size, **kwargs)

    label(0.94, "Traveling pulse on a fixed-end rope", 32, weight="bold")
    label(0.875, rf"$u_{{tt}}=v^2u_{{xx}}$     $L={L:g}$ m     "
          rf"$T={T:g}$ N     $\mu={MU:g}$ kg/m", 22)
    clock = label(0.809, "", 22)
    fig.legend([rope, walls, trajectory],
               ["Rope displacement", "Fixed endpoints", "Predicted pulse-center trajectory"],
               loc="center", bbox_to_anchor=(0.5, 0.721), ncol=3, frameon=False,
               fontsize=16, columnspacing=2.0)
    right = ", ".join(f"{t:.2f}" for t in ARRIVALS[::2])
    left = ", ".join(f"{t:.2f}" for t in ARRIVALS[1::2])
    label(0.142, f"Expected wall arrivals (s):  right {right}    |    left {left}", 17)
    label(0.093, "The pulse deforms and inverts at each fixed end.", 17)
    label(0.037, "Exact periodic-image solution  ·  Python-mirror render", 14, color="#526478")

    output_dir.mkdir(parents=True, exist_ok=True)
    writer = FFMpegWriter(fps=FPS, codec="libx264", extra_args=[
        "-crf", "13", "-preset", "medium", "-pix_fmt", "yuv420p", "-movflags", "+faststart",
    ])
    with writer.saving(fig, str(output_dir / "traveling_pulse.mp4"), 100):
        for i in range(DURATION * FPS):
            t = i / FPS
            u, _, center, direction = wave(x, t)
            rope.set_ydata(u)
            trajectory.set_xdata([center, center])
            movement = {-1: "left", 0: "at wall", 1: "right"}[direction]
            reflection = "    |    reflecting" if min(center, L - center) < WIDTH else ""
            clock.set_text(rf"$t={t:0.2f}$ s    |    $v={V:.2f}$ m/s    |    "
                           f"Direction: {movement}{reflection}")
            if i == round(0.35 * FPS):
                fig.savefig(output_dir / "traveling_pulse.png", dpi=100)
            writer.grab_frame()
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    check()
    if not args.check_only:
        render(args.output_dir)
