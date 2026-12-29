#!/usr/bin/env python3
"""Heat map: gyrA primer-component mismatches across taxa, and the share of
sequences predicted to support LAMP amplification.

Run:  python3 scripts/make_heatmap.py
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SUMMARY = ROOT / "output" / "specificity" / "summary.json"
TIFF = ROOT / "Figures" / "TIFF" / "specificity_heatmap_300dpi.tif"
JPG = ROOT / "Figures" / "JPG" / "specificity_heatmap.jpg"

COMPONENTS = ["F3", "F2", "F1c", "B1c", "B2", "B3"]

# K. pneumoniae first, then the rest of the K. pneumoniae complex, then the
# remaining Klebsiella, then the other Enterobacterales.
TAXON_ORDER = [
    "Klebsiella pneumoniae",
    "Klebsiella variicola",
    "Klebsiella quasipneumoniae",
    "Klebsiella quasivariicola",
    "Klebsiella africana",
    "Klebsiella oxytoca",
    "Klebsiella michiganensis",
    "Klebsiella grimontii",
    "Klebsiella aerogenes",
    "Raoultella ornithinolytica",
    "Escherichia coli",
    "Enterobacter cloacae",
    "Citrobacter freundii",
    "Salmonella enterica",
    "Serratia marcescens",
    "Proteus mirabilis",
]
# Separators drawn after K. pneumoniae, after the complex, after Klebsiella.
GROUP_BREAKS = [1, 5, 9]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
})


def abbreviate(taxon):
    genus, species = taxon.split(" ", 1)
    return f"{genus[0]}. {species}"


def main():
    data = json.loads(SUMMARY.read_text())["gyrA"]
    taxa = [t for t in TAXON_ORDER if t in data]

    grid = np.array([[data[t]["components"][c]["median_mismatches"]
                      for t in taxa] for c in COMPONENTS], dtype=float)
    amplifiable = np.array([data[t]["percent_amplifiable"] for t in taxa])
    counts = [data[t]["n_sequences"] for t in taxa]

    fig, (ax, bar) = plt.subplots(
        2, 1, figsize=(7.09, 3.9), height_ratios=[6, 2.1], sharex=True,
        gridspec_kw={"hspace": 0.12})

    vmax = 10
    im = ax.imshow(np.clip(grid, 0, vmax), cmap="Greys", vmin=0, vmax=vmax,
                   aspect="auto")

    for i in range(len(COMPONENTS)):
        for j in range(len(taxa)):
            value = grid[i, j]
            ax.text(j, i, f"{value:g}", ha="center", va="center", fontsize=6.5,
                    color="white" if min(value, vmax) > vmax * 0.55 else "black")

    # Sample size sits above the matrix, clear of the rotated taxon labels.
    for j, n in enumerate(counts):
        ax.text(j, -0.72, str(n), ha="center", va="bottom", fontsize=6)
    ax.text(-0.95, -0.72, "n =", ha="right", va="bottom", fontsize=6)

    ax.set_yticks(range(len(COMPONENTS)), COMPONENTS)
    ax.set_ylabel("Primer component", fontsize=7.5)
    ax.tick_params(axis="y", length=2)
    ax.tick_params(axis="x", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for brk in GROUP_BREAKS:
        ax.axvline(brk - 0.5, color="black", linewidth=0.9)
        bar.axvline(brk - 0.5, color="black", linewidth=0.6, alpha=0.4)

    cbar = fig.colorbar(im, ax=[ax, bar], fraction=0.022, pad=0.012,
                        shrink=0.68, anchor=(0.0, 1.0),
                        ticks=[0, 2, 4, 6, 8, 10])
    cbar.set_label("Median mismatches per component (nt)", fontsize=7.5)
    cbar.ax.set_yticklabels(["0", "2", "4", "6", "8", "\u226510"])
    cbar.outline.set_linewidth(0.6)
    cbar.ax.tick_params(length=2)

    bar.bar(range(len(taxa)), amplifiable, width=0.68, color="0.25",
            edgecolor="black", linewidth=0.4)
    for j, value in enumerate(amplifiable):
        bar.text(j, value + 4, f"{value:g}", ha="center", va="bottom",
                 fontsize=6.5)
    bar.set_ylim(0, 118)
    bar.set_yticks([0, 50, 100])
    bar.set_ylabel("Predicted\namplifiable (%)", fontsize=7.5)
    bar.spines[["top", "right"]].set_visible(False)
    bar.tick_params(length=2)

    labels = [abbreviate(t) for t in taxa]
    bar.set_xticks(range(len(taxa)), labels, rotation=45, ha="right")
    for tick in bar.get_xticklabels():
        tick.set_style("italic")
    TIFF.parent.mkdir(parents=True, exist_ok=True)
    JPG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(JPG, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(TIFF, dpi=300, format="tiff", bbox_inches="tight",
                facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

    # Matplotlib writes TIFF with an alpha channel; the other figures in the
    # set are RGB, so flatten it in place without going through a lossy format.
    from PIL import Image
    with Image.open(TIFF) as img:
        flat = img.convert("RGB")
    flat.save(TIFF, format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    print(f"wrote {TIFF}\nwrote {JPG}")


if __name__ == "__main__":
    main()
