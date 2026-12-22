"""Recreate Figs. 1-5 and Table 1: python make_figures.py"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import shapefile
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Ellipse, FancyArrowPatch, PathPatch
from matplotlib.path import Path as MplPath
from shapely.geometry import shape

import model as md

HERE = Path(__file__).parent
DATA, OUT = HERE / "data", HERE / "figures"
SEED = 2025
GYR = LinearSegmentedColormap.from_list("gyr", ["green", "yellow", "red"])
plt.rcParams.update({"axes.linewidth": 2, "xtick.direction": "in", "ytick.direction": "in", "font.size": 13})
summary = []


def violin(ax, abd, vbd, ylim, title="", colors=("violet", "violet"), text_y=(1.2, 0.8)):
    df = pd.DataFrame({"ratio": np.r_[abd, vbd], "disease": ["ABD"] * len(abd) + ["VBD"] * len(vbd)})
    sns.violinplot(data=df, x="disease", y="ratio", hue="disease", palette=dict(zip(("ABD", "VBD"), colors)),
                   legend=False, density_norm="width", linewidth=2, ax=ax)
    ax.axhline(1, color="blue", ls="--", lw=2)
    ax.text(1.45, text_y[0], "Detrimental", color="red", alpha=0.7, fontsize=14)
    ax.text(1.45, text_y[1], "Beneficial", color="green", alpha=0.7, fontsize=14)
    ax.set(xlim=(-0.5, 2.3), ylim=ylim, xlabel="", ylabel=r"$\nu^{Mod.}/\nu$")
    ax.yaxis.label.set_size(18)
    ax.tick_params(axis="x", labelsize=17)
    ax.set_title(title, style="italic", weight="bold", fontsize=13)


def record(figure, abd, vbd):
    for name, v in (("ABD", abd), ("VBD", vbd)):
        summary.append([figure, name, *np.percentile(v, [0, 25, 50, 75, 100]), np.mean(v < 1)])


def tag(ax, letter):
    ax.text(-0.12, 1.04, f"({letter})", transform=ax.transAxes, fontsize=17, weight="bold", family="serif")


def cali_map(ax, R, H):
    comunas = {r.record["comuna"] - 1: shape(r.shape.__geo_interface__)
               for r in shapefile.Reader(str(DATA / "cali_comunas.shp")).shapeRecords()}
    for i, g in comunas.items():
        for poly in getattr(g, "geoms", [g]):
            path = MplPath.make_compound_path(*(MplPath(np.asarray(r.coords)[:, :2])
                                                for r in (poly.exterior, *poly.interiors)))
            ax.add_patch(PathPatch(path, fc="#6A67B4" if i in H else "#A3BFF7", ec="black", lw=1.2))
    xy = np.array([comunas[i].representative_point().coords[0] for i in range(len(R))])
    reds = matplotlib.colormaps["Reds"]
    for i, j in zip(*np.unravel_index(np.argsort(R, axis=None), R.shape)):  # heaviest links on top
        if R[i, j] == 0:
            continue
        color = reds(R[i, j] / R.max())
        if i == j:
            ax.add_patch(Ellipse(xy[i] + [0, 450], 700, 900, fill=False, ec=color, lw=0.8))
        else:
            ax.plot(*xy[[i, j]].T, color=color, lw=0.7, alpha=0.8)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.axis("off")


def schematic(ax):
    for x, fc, ec, label in ((2.6, "#CDD1E3", "#1F2A5C", r"$n_h,\ m_h,\ a_h$"),
                             (7.4, "#CBEFFB", "#00AEEF", r"$\alpha n_h,\ \beta m_h,\ \gamma a_h$")):
        ax.add_patch(Ellipse((x, 2), 2.6, 1.9, fc=fc, ec=ec, lw=2))
        ax.text(x, 2, label, ha="center", va="center", fontsize=16)
    arrow = dict(arrowstyle="-|>", mutation_scale=14, lw=1.6, color="black")
    ax.add_patch(FancyArrowPatch((3.95, 2.1), (6.05, 2.1), **arrow))
    ax.add_patch(FancyArrowPatch((6.05, 1.9), (3.95, 1.9), **arrow))
    ax.add_patch(FancyArrowPatch((1.32, 1.9), (2.2, 2.95), connectionstyle="arc3,rad=-1.5", **arrow))
    ax.add_patch(FancyArrowPatch((8.68, 1.9), (7.8, 2.95), connectionstyle="arc3,rad=1.5", **arrow))
    for x, y, s in ((5.5, 2.3, r"$1-\kappa$"), (4.5, 1.45, r"$1-\delta$"), (1.4, 3.5, r"$\kappa$"), (8.6, 3.5, r"$\delta$")):
        ax.text(x, y, s, fontsize=16, ha="center")
    ax.set(xlim=(0, 10), ylim=(0.8, 4))
    ax.axis("off")


def heatmaps(nu, lo, vmin, name):
    grid = np.linspace(lo, 1, 401)
    K, D = np.meshgrid(grid, grid)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    for ax, alpha, letter in zip(axes, (0.01, 0.8), "ab"):
        Z = nu(K, D, alpha)
        im = ax.pcolormesh(K, D, Z, cmap=GYR, norm=TwoSlopeNorm(1, vmin, 1.8), shading="gouraud", rasterized=True)
        # nu = 1 to four decimals; for alpha = beta (Fig. 3a) nu touches 1 without crossing it
        ax.contour(K, D, Z, levels=[1.00005], colors="blue", linestyles="--", linewidths=1.4)
        ticks = [0.2, 0.4, 0.6, 0.8, 1.0]
        ax.set(xlabel="κ", ylabel="δ", title=f"α={alpha}", xticks=[lo, *ticks], yticks=ticks)
        ax.set_xticklabels([f"{t:g}" if t == 0.05 else f"{t:.1f}" for t in (lo, *ticks)])
        tag(ax, letter)
    bar = fig.colorbar(im, ax=axes, ticks=np.arange(0.6, 1.81, 0.2), spacing="proportional")
    bar.ax.set_yscale("linear")
    fig.savefig(OUT / f"{name}.png", dpi=200)
    plt.close(fig)


def two_violins(name, results, titles, ylims, colors, text_y):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), layout="constrained")
    for ax, (abd, vbd), title, ylim, ty, letter in zip(axes, results, titles, ylims, text_y, "ab"):
        violin(ax, abd, vbd, ylim, title, colors, ty)
        tag(ax, letter)
        record(f"{name}{letter}", abd, vbd)
    fig.savefig(OUT / f"{name}.png", dpi=200)
    plt.close(fig)


def cali_figures():
    """Table 1 and Figs. 1 and 5."""
    R, n, m, a = md.load_cali(DATA)
    H, S = md.loubar(n / a)
    city = (R, n, m, a, H, S)
    table = md.coarse_grain(*city)
    pd.Series(table, name="value").round(3).to_csv(OUT / "table1.csv", index_label="parameter")
    print("hotspots:", sorted((H + 1).tolist()))
    print("Table 1:", {k: round(float(v), 2) for k, v in table.items()})

    # Fig. 1
    abd, vbd = md.intervene(md.kappa_zero, *city, np.random.default_rng([SEED, 1]))
    record("fig1b", abd, vbd)
    fig = plt.figure(figsize=(12, 8.2), layout="constrained")
    axes = fig.subplot_mosaic([["a", "b"], ["c", "c"]], height_ratios=[1.5, 1])
    cali_map(axes["a"], R, set(H.tolist()))
    violin(axes["b"], abd, vbd, (0.5, 1.6))
    schematic(axes["c"])
    for letter, ax in axes.items():
        tag(ax, letter)
    fig.savefig(OUT / "fig1.png", dpi=200)
    plt.close(fig)

    # Fig. 5
    rng = np.random.default_rng([SEED, 5])
    two_violins("fig5", [md.intervene(md.strategy_one, *city, rng),
                         md.intervene(md.strategy_two, *city, rng, gamma=table["gamma"])],
                ["Application of Strategy-I to Cali", "Application of Strategy-II to Cali"],
                [(0, 1.4), (0, 1.2)], ("violet", "violet"), [(1.06, 0.72), (1.06, 0.72)])


def synthetic_figures():
    """Figs. 2-4, which need no input data."""
    heatmaps(lambda k, d, al: md.nu_abd_hub_leaf(k, d, al, 1), 0.0, 0.5, "fig2")
    heatmaps(lambda k, d, al: md.nu_vbd_hub_leaf(k, d, al, 0.01), 0.05, 0.75, "fig3")
    rng = np.random.default_rng([SEED, 4])
    two_violins("fig4", [md.synthetic(1, rng), md.synthetic(2, rng)],
                ["Strategy-I: Beneficial only to VBD", "Strategy-II: Beneficial to both ABD and VBD"],
                [(-0.1, 2.5), (-0.1, 1.4)], ("violet", "orange"), [(1.2, 0.8), (1.2, 0.8)])


def main():
    OUT.mkdir(exist_ok=True)
    synthetic_figures()
    name = "summary.csv"
    if (DATA / "cali_trips.csv").exists():
        cali_figures()
    else:
        name = "summary_synthetic.csv"  # leaves the full summary in place
        print("Skipped Fig. 1, Fig. 5 and Table 1: data/cali_trips.csv not found.\n"
              "The mobility data are available from the authors upon request (see README).")

    cols = ["figure", "disease", "min", "q25", "median", "q75", "max", "share_below_1"]
    out = pd.DataFrame(sorted(summary, key=lambda r: r[0]), columns=cols).round(4)
    out.to_csv(OUT / name, index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
