"""Plot the two reconstruction figures from archived or regenerated results."""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

from verify_manuscript import HERE, CASES, center, inputs, results
from verify_row85 import CHANNELS

OUT = HERE / "single_image_smooth256" / "figures"


def plot_synthetic(rerun):
    fig = plt.figure(figsize=(7.25, 6.48))
    grid = fig.add_gridspec(4, 4, width_ratios=[1, 1, 1.29, 1.29],
                            left=.102, right=.995, top=.947, bottom=.116,
                            hspace=.069, wspace=.072)
    titles = ("Nominal", "Cubic fit", "True within-scan", "Fitted within-scan")
    for row, (case, name) in enumerate(CASES.items()):
        inp = inputs(case)
        fit = results(case, rerun)
        panels = (fit["nominalImage"], fit["cubicImage"], center(inp["driftGT"]), center(fit["drift"]))
        for col, data in enumerate(panels):
            ax = fig.add_subplot(grid[row, col])
            if col < 2:
                ax.imshow(data, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
            else:
                assert np.max(np.abs(data)) <= 2.5
                m = ax.imshow(data, cmap="RdBu_r", vmin=-2.5, vmax=2.5,
                              aspect="auto", interpolation="nearest")
            if row == 0:
                ax.set_title(titles[col], size=9, pad=5, weight="medium")
            if col == 0:
                ax.set_ylabel(name.replace(" ", "\nfield "), size=8,
                              rotation=0, ha="right", va="center", labelpad=5)
            ax.set_xticks([])
            ax.set_yticks([])
            for edge in ax.spines.values():
                edge.set_linewidth(.35)
                edge.set_color("#777777")
    for left, width, artist, ticks, label in [
            (.137, .319, plt.cm.ScalarMappable(cmap="gray", norm=plt.Normalize(0, 1)),
             [0, .5, 1], "Image intensity"),
            (.549, .406, m, [-2.5, -1.25, 0, 1.25, 2.5], "Centered offset (scan steps)")]:
        cb = fig.colorbar(artist, cax=fig.add_axes([left, .081, width, .014]),
                          orientation="horizontal", ticks=ticks)
        cb.outline.set_linewidth(.35)
        cb.ax.tick_params(labelsize=7.5, width=.45, length=2, pad=2)
        cb.set_label(label, size=8, labelpad=2)
    fig.savefig(OUT / "jmiv_cubic_smooth.png", dpi=360, bbox_inches="tight", pad_inches=.035)
    plt.close(fig)


def plot_paper(d):
    fig,axs=plt.subplots(2,3,figsize=(6.8,4.55))
    fig.subplots_adjust(left=.062,right=.999,top=.917,bottom=.012,hspace=.046,wspace=.016)
    for row,j in enumerate((2,3)):
        group=d["images"][:,:,j,:]
        for col,(a,label) in enumerate([(0,"Per-view"),(2,"Per-view at cubic weight"),
                                       (1,"Cubic fit")]):
            ax=axs[row,col]
            ax.imshow(group[:,:,a],cmap="gray",vmin=0,vmax=group.max(),interpolation="nearest")
            if row==0:
                ax.set_title(label,fontsize=9,pad=5)
            if col==0:
                ax.set_ylabel(CHANNELS[j],rotation=0,labelpad=14,va="center",fontsize=10)
            ax.set_xticks([])
            ax.set_yticks([])
            for edge in ax.spines.values():
                edge.set_visible(False)
    fig.savefig(OUT / "jmiv_paunesku_cubic.png",dpi=310,
                bbox_inches="tight",pad_inches=.035)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="use regenerated synthetic results")
    parser.add_argument("--row85", action="store_true", help="also plot the local all-data result")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True, parents=True)
    plot_synthetic(args.rerun)
    if args.row85:
        plot_paper(loadmat(OUT.parent / "row85" / "cubic_main" / "fold0.mat", simplify_cells=True))
