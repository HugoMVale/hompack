"""Generate the image of the README, `media/newton_vs_homotopy.svg`.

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
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.patches import Patch

OUTPUT = Path(__file__).parents[1] / "media" / "newton_vs_homotopy.svg"

L = 5.0  # The starting points are in the square [-L, L] x [-L, L]
MAX_ITER = 100  # Of Newton's method
TOL = 1e-9  # On the norm of f

# Small steps along the curve, so that it is never lost, and drawn smoothly. With the default
# step, the solver loses about 2% of the curves of this problem.
SETTINGS = {"options": hompack.QuasiNewtonOptions(hmax=0.05), "max_steps": 20000}

INK = "#222222"
GRID = "#d5d5d5"
CURVE = "#a63d2f"
FAILED = "#f4f3ef"
SEQUENTIAL = LinearSegmentedColormap.from_list("newton", ["#1f3f5f", "#5b82a6", "#bccddb"])
ITERATIONS = (3, 20)  # Range of the color scale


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

    # Color of each starting point: the faster the convergence, the darker
    norm = Normalize(*ITERATIONS, clip=True)
    rgb = SEQUENTIAL(norm(np.nan_to_num(count)))
    rgb[failed] = to_rgba(FAILED)

    # Draw only curves from where Newton's method fails
    starts = []
    for a in np.linspace(-0.9 * L, 0.9 * L, 5):
        for b in np.linspace(-0.9 * L, 0.9 * L, 5):
            i, j = (int((z + L) / (2.0 * L) * n) for z in (b, a))
            if failed[i, j]:
                starts.append((a, b))
    solved = [homotopy_curve(x0) for x0 in starts]
    print(f"Curves drawn: {len(solved)}, successful: {sum(ok for ok, _ in solved)}")
    if not all(ok for ok, _ in solved):
        raise RuntimeError("hompack failed from a starting point of the image")
    curves = [curve for _, curve in solved]

    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "mathtext.fontset": "stix",
            "font.size": 15,
            "axes.linewidth": 0.8,
            "axes.edgecolor": INK,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
        }
    )
    fig = plt.figure(figsize=(13, 6.3), facecolor="white")
    ticks = [-4, -2, 0, 2, 4]

    # Left: map of the convergence of Newton's method
    ax = fig.add_axes((0.055, 0.12, 0.365, 0.365 * 13 / 6.3))
    ax.imshow(rgb, origin="lower", extent=(-L, L, -L, L), interpolation="antialiased")
    ax.set(xticks=ticks, yticks=ticks, xlabel="$x_1$", ylabel="$x_2$")
    bar_axes = fig.add_axes((0.43, 0.12, 0.009, 0.28))
    bar = fig.colorbar(ScalarMappable(norm, SEQUENTIAL), cax=bar_axes, ticks=[5, 10, 15, 20])
    bar.ax.set_yticklabels(["5", "10", "15", "≥ 20"], size=12)
    bar.ax.set_title("iterations", size=12, loc="left")
    bar.outline.set_linewidth(0.5)
    ax.legend(
        handles=[Patch(facecolor=FAILED, edgecolor=INK, lw=0.5, label="fails")],
        loc="lower left", bbox_to_anchor=(1.005, 0.405), frameon=False, fontsize=12,
        handlelength=0.8, handletextpad=0.5,
    )  # fmt: skip

    # Right: curves followed by hompack, above the same map
    ax3 = fig.add_axes((0.5, 0.0, 0.48, 0.93), projection="3d", computed_zorder=False)
    ax3.view_init(elev=18, azim=-58)
    ax3.set_box_aspect((1, 1, 0.95), zoom=1.08)
    ax3.set(xlim=(-L, L), ylim=(-L, L), zlim=(0, 1), xticks=ticks, yticks=ticks)
    ax3.set(zticks=[0, 0.5, 1], xlabel="$x_1$", ylabel="$x_2$", zlabel=r"$\lambda$")
    ax3.zaxis.set_rotate_label(False)
    ax3.zaxis.label.set_rotation(0)
    ax3.set_zticklabels(["0", "0.5", "1"])
    ax3.tick_params(labelsize=12, pad=1)
    for axis in (ax3.xaxis, ax3.yaxis, ax3.zaxis):
        axis.set_pane_color("white")
        axis._axinfo["grid"].update(color=GRID, linewidth=0.6)
    m = 120  # Cells of the floor, one polygon each: moderate to keep the SVG small
    corner = np.linspace(-L, L, m + 1)
    floor = rgb.reshape(m, n // m, m, n // m, 4).mean(axis=(1, 3))
    ax3.plot_surface(
        *np.meshgrid(corner, corner), np.zeros((m + 1, m + 1)),
        facecolors=floor, rstride=1, cstride=1, shade=False, antialiased=False, zorder=0,
    )  # fmt: skip
    for curve in curves:
        ax3.plot(*curve.T, color=CURVE, lw=1.1, zorder=2)
    ax3.scatter(*np.array(starts).T, 0.0, s=12, color=CURVE, lw=0, depthshade=False, zorder=3)
    ends = np.array([curve[-1] for curve in curves])
    ax3.scatter(*ends.T, s=34, color=INK, lw=0, depthshade=False, zorder=4)

    for left, title in (
        (0.055, f"Newton's method fails from {failed.mean():.0%} of the starting points"),
        (0.535, "hompack reaches a solution where Newton's method fails"),
    ):
        fig.text(left, 0.925, title, size=17)

    OUTPUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUTPUT, facecolor="white")  # SVG: text and curves stay vector graphics at any size


if __name__ == "__main__":
    main()
