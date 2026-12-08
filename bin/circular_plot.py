#!/usr/bin/env python3
"""
circular_plot.py
Generate circular methylation density + gene peak plot.
"""
import argparse
import os
import pandas as pd
from pycirclize import Circos
import numpy as np


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--peaks",        required=True, help="peaks_<mod>.csv file")
    p.add_argument("--density",      required=True, help="density_<mod>.csv file")
    p.add_argument("--modification", required=True, help="Modification label e.g. 6mA")
    p.add_argument("--species",      required=True, help="Sample/species label")
    p.add_argument("--top_n",        type=int, default=30)
    p.add_argument("--output",       required=True, help="Output PNG filename (an SVG with the same name is written next to it)")
    return p.parse_args()


def main():
    args = parse_args()

    df_peaks = pd.read_csv(args.peaks)
    df_density = pd.read_csv(args.density)
    if "Contig" not in df_density.columns:
        df_density.insert(0, "Contig", "1")
        df_peaks.insert(0, "Contig", "1")

    df_peaks = df_peaks[df_peaks["Gene"] != "intergenic"]
    df_peaks = df_peaks[pd.to_numeric(df_peaks["Gene_Start"], errors="coerce").notnull()]
    df_peaks = df_peaks[pd.to_numeric(df_peaks["Gene_End"],   errors="coerce").notnull()]
    df_peaks = df_peaks.drop_duplicates(subset=["Contig", "Gene"]).head(args.top_n)
    df_peaks["Start"] = df_peaks["Gene_Start"].astype(int)
    df_peaks["End"]   = df_peaks["Gene_End"].astype(int)

    contig_order = list(dict.fromkeys(df_density["Contig"].astype(str)))
    df_density["Contig"] = df_density["Contig"].astype(str)
    df_peaks["Contig"] = df_peaks["Contig"].astype(str)
    sectors = {c: df_density.loc[df_density["Contig"] == c, "Position"].max() for c in contig_order}

    density_all  = df_density["Density_smooth"].values
    d_min, d_max = density_all.min(), density_all.max()
    pad  = (d_max - d_min) * 0.15 or 1e-9  # headroom so peaks/troughs don't touch the track boundary
    vmin = d_min - pad
    vmax = d_max + pad

    circos = Circos(sectors=sectors, space=2 if len(sectors) > 1 else 0)
    for sector in circos.sectors:
        sub = df_density[df_density["Contig"] == sector.name]
        pos = sub["Position"].values
        density = sub["Density_smooth"].values
        avg_density = density.mean()

        track_density = sector.add_track((45, 90))
        track_density.axis()
        track_density.fill_between(pos, density, y2=avg_density, vmin=vmin, vmax=vmax, color="#6A9EE8", alpha=1)
        above = density > avg_density
        track_density.fill_between(pos[above], density[above], y2=avg_density, vmin=vmin, vmax=vmax, color="#C0392B", alpha=1)
        track_density.xticks_by_interval(
            interval=500_000,
            outer=False,
            label_formatter=lambda v: "" if v == 0 else f"{v/1e6:.1f} Mb",
            label_orientation="vertical",
            line_kws=dict(ec="grey"),
            label_size=4,
        )
        if len(sectors) > 1:
            sector.text(sector.name, r=105, size=5)

        track_genes = sector.add_track((92, 100))
        track_genes.axis(fc="#EEEEEE", ec="none")
        for _, row in df_peaks[df_peaks["Contig"] == sector.name].iterrows():
            mid = (row["Start"] + row["End"]) / 2
            track_genes.bar([mid], [1], width=5000, color="#C0392B", alpha=1, ec="none")
            track_genes.annotate(mid, row["Gene"], label_size=5)

    circos.text(f"{args.species}\n{args.modification} methylation", size=8, r=0, color="black")

    fig = circos.plotfig(figsize=(6, 6))
    fig.savefig(args.output, dpi=300, bbox_inches="tight")
    print(f"Saved: {args.output}")
    # SVG: keep text and lines as vectors, embed the dense density fills as a 300 dpi image (else ~90 MB)
    for ax in fig.axes:
        for coll in ax.collections:
            coll.set_rasterized(True)
    svg_out = os.path.splitext(args.output)[0] + ".svg"
    fig.savefig(svg_out, dpi=300, bbox_inches="tight")
    print(f"Saved: {svg_out}")


if __name__ == "__main__":
    main()