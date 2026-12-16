"""Generate the image of the README, `media/newton_vs_homotopy.png`.

Newton's method and `hompack` solve the same system of two equations from the same region of
starting points. The system satisfies the conditions under which the homotopy is guaranteed to
converge from almost any starting point: f(x) = x - g(x), with g smooth and bounded.

Usage (the Python bindings of hompack are on PyPI):

    pip install hompack matplotlib
    python scripts/readme_image.py
"""

from pathlib import Path

import hompack
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from mpl_toolkits.mplot3d.art3d import Line3DCollection

OUTPUT = Path(__file__).parents[1] / "media" / "newton_vs_homotopy.png"

L = 5.0  # The starting points are in the square [-L, L] x [-L, L]
MAX_ITER = 100  # Of Newton's method
TOL = 1e-9  # On the norm of f

# Small steps along the curve, so that it is never lost, and drawn smoothly. With the default
# step, the solver loses about 2% of the curves of this problem.
SETTINGS = {"options": hompack.QuasiNewtonOptions(hmax=0.05), "max_steps": 20000}

BACKGROUND = "#0d1117"
TEXT = "#f0f3f6"
TEXT_MUTED = "#9da7b3"
CURVE = ("#e76624", "#ffd27a")  # From lambda = 0 to lambda = 1
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "newton", ["#e3f0ff", "#84b9f3", "#338ced", "#1757ac", "#12305c"]
)


def f(x):
    """Evaluate the system, for one point or for an array of points."""
    return np.array(
        [
            x[0] - 2.0 * np.sin(x[0] + 2.0 * x[1]) - 0.5,
            x[1] - 1.5 * np.cos(2.0 * x[0] - x[1]),
        ]
    )


def jac(x):
    """Evaluate the Jacobian of the system."""
    c = 2.0 * np.cos(x[0] + 2.0 * x[1])
    s = 1.5 * np.sin(2.0 * x[0] - x[1])
    return np.array([[1.0 - c, -2.0 * c], [2.0 * s, 1.0 - s]])


def newton_iterations(x):
    """Count the iterations of Newton's method from each point; NaN if it fails."""
    count = np.full(x.shape[1:], np.nan)
    with np.errstate(all="ignore"):
        for k in range(MAX_ITER + 1):
            v = f(x)
            count[(np.hypot(*v) < TOL) & np.isnan(count)] = k
            (a, b), (c, d) = jac(x)
            x = x - np.array([d * v[0] - b * v[1], a * v[1] - c * v[0]]) / (a * d - b * c)
    return count


def homotopy_curve(x0):
    """Solve the system with hompack, and return the points (x, lambda) of the curve."""
    points = [(*x0, 0.0)]
    result = hompack.find_zero(
        f, x0, jac=jac, callback=lambda p: points.append((*p.x, p.lambda_)), **SETTINGS
    )
    # The last step crosses lambda = 1; the solution replaces it
    points = [p for p in points if p[2] < 1.0] + [(*result.x, 1.0)]
    return result.success, np.array(points)


def check_homotopy(n):
    """Count the starting points of an n x n grid from which hompack finds a solution."""
    grid = np.linspace(-L, L, n)
    return sum(homotopy_curve((a, b))[0] for a in grid for b in grid)


def main():
    n = 1200
    edge = (np.arange(n) + 0.5) / n * 2.0 * L - L
    count = newton_iterations(np.array(np.meshgrid(edge, edge)))
    failed = np.isnan(count)
    print(f"Newton's method fails from {failed.mean():.1%} of the starting points")
    print(f"hompack succeeds from {check_homotopy(40)} of {40**2} starting points")

    # Color of each starting point: the faster the convergence, the lighter
    rgb = SEQUENTIAL(np.clip((np.nan_to_num(count) - 3) / 17, 0, 1))
    rgb[failed] = to_rgba("#05070a")

    # Draw only curves from where Newton's method fails
    starts = []
    for a in np.linspace(-0.9 * L, 0.9 * L, 7):
        for b in np.linspace(-0.9 * L, 0.9 * L, 7):
            i, j = (int((z + L) / (2.0 * L) * n) for z in (b, a))
            if failed[i, j]:
                starts.append((a, b))
    solved = [homotopy_curve(x0) for x0 in starts]
    print(f"Curves drawn: {len(solved)}, successful: {sum(ok for ok, _ in solved)}")
    if not all(ok for ok, _ in solved):
        raise RuntimeError("hompack failed from a starting point of the image")
    curves = [curve for _, curve in solved]

    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": TEXT})
    fig = plt.figure(figsize=(14, 7.2), facecolor=BACKGROUND)

    ax = fig.add_axes((0.04, 0.06, 0.385, 0.385 * 14 / 7.2))
    ax.imshow(rgb, origin="lower", extent=(-L, L, -L, L), interpolation="antialiased")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax3 = fig.add_axes((0.44, -0.02, 0.55, 0.92), projection="3d", computed_zorder=False)
    ax3.set_facecolor(BACKGROUND)
    ax3.set_axis_off()
    ax3.view_init(elev=20, azim=-58)
    ax3.set_box_aspect((1, 1, 0.95), zoom=1.0)
    ax3.set(xlim=(-L, L), ylim=(-L, L), zlim=(0, 1))
    m = 300
    corner = np.linspace(-L, L, m + 1)
    floor = rgb.reshape(m, n // m, m, n // m, 4).mean(axis=(1, 3))
    ax3.plot_surface(
        *np.meshgrid(corner, corner), np.zeros((m + 1, m + 1)),
        facecolors=floor, rstride=1, cstride=1, shade=False, antialiased=False, zorder=0,
    )  # fmt: skip
    square = np.array([[-L, -L], [L, -L], [L, L], [-L, L], [-L, -L]])
    ax3.plot(*square.T, 1.0, color=TEXT_MUTED, lw=0.8, alpha=0.6, zorder=1)

    colors = LinearSegmentedColormap.from_list("curve", CURVE)
    for curve in curves:
        segments = np.stack([curve[:-1], curve[1:]], axis=1)
        for width, alpha in ((5.0, 0.07), (1.3, 0.95)):
            lines = Line3DCollection(
                segments, colors=colors(curve[:-1, 2]), lw=width, alpha=alpha, zorder=2
            )
            ax3.add_collection3d(lines)
    ax3.scatter(*np.array(starts).T, 0.0, s=14, color=CURVE[0], lw=0, zorder=3)
    ends = np.array([curve[-1] for curve in curves])
    ax3.scatter(*ends.T, s=260, color=CURVE[1], alpha=0.04, lw=0, zorder=3)
    ax3.scatter(
        *ends.T, s=60, color="white", edgecolor=BACKGROUND, lw=1, alpha=1, zorder=4
    )

    for level, label in ((0.0, "λ = 0\nstarting points"), (1.0, "λ = 1\nsolutions")):
        ax3.text(
            L, 1.12 * L, level, label, color=TEXT_MUTED, size=12, ha="center", va="bottom"
        )

    for left, title, subtitle in (
        (0.04, "Newton's method", f"fails from {failed.mean():.0%} of the starting points (black)"),
        (0.47, "hompack", "follows a curve from those failed points to a solution"),
    ):  # fmt: skip
        fig.text(left, 0.915, title, size=23, weight="bold")
        fig.text(left, 0.865, subtitle, size=14, color=TEXT_MUTED)

    OUTPUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUTPUT, dpi=130, facecolor=BACKGROUND)


if __name__ == "__main__":
    main()
