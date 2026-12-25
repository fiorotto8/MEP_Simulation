#!/usr/bin/env python3
"""Simple analysis of a background run: rates, spectrum, veto and example tracks.

    python3 analysis.py                                    # reads output/, writes output/analysis/
    python3 analysis.py output --band 2 8 --threshold 50   # other energy band and veto threshold [keV]

An event is vetoed if the GAGG wall or cap has more energy than the threshold.
Needs uproot, numpy and matplotlib.
"""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

NAMES = {
    "CXB": "Cosmic X-rays", "photonAlbedo": "Albedo photons", "neutronAlbedo": "Albedo neutrons",
    "primaryProtons": "Primary protons", "primaryElectrons": "Primary electrons",
    "primaryPositrons": "Primary positrons", "primaryAlpha": "Primary alphas",
    "secondaryProtonsEquator": "Secondary protons", "secondaryElectronsEquator": "Secondary electrons",
    "secondaryPositronsEquator": "Secondary positrons"}
BLUE, ORANGE, INK, GREY, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e7e7e7"
PARTICLES = {  # name: color, components
    "Protons": (BLUE, ["primaryProtons", "secondaryProtonsEquator"]),
    "Electrons": (ORANGE, ["primaryElectrons", "secondaryElectronsEquator"]),
    "Positrons": ("#00b894", ["primaryPositrons", "secondaryPositronsEquator"]),
    "Alphas": ("#f2a600", ["primaryAlpha"]),
    "Photons": ("#ee7fac", ["CXB", "photonAlbedo"]),
    "Neutrons": ("#6a4ce2", ["neutronAlbedo"])}
PIXEL_MM = 0.055

plt.rcParams.update({
    "figure.figsize": (9, 5.4), "figure.dpi": 200, "font.size": 14, 
    "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": GREY,
    "xtick.color": GREY, "ytick.color": GREY, "text.color": INK, "axes.axisbelow": True, "grid.color": GRID,
    "legend.frameon": False, "lines.linewidth": 2})


def load(folder):
    """Event totals, GAGG pulses, time in orbit and source settings of every component."""
    data = {}
    for path in sorted(folder.glob("*.root")):
        with uproot.open(path) as file:
            if "run" not in file:
                print(f"{path.name} is incomplete, skipped")
                continue
            events = file["events"].arrays(["event", "primary_MeV", "gas_keV", "gas_ns", "wall_keV", "cap_keV"],
                                           library="np")
            events["gagg_keV"] = np.maximum(events["wall_keV"], events["cap_keV"])
            data[path.stem] = {"events": events, "gagg": file["gagg"].arrays(library="np"),
                               "time": file["run"]["time_s"].array(library="np")[0],
                               "source": {k: file["run"][k].array(library="np")[0] for k in
                                          ("spectrum", "theta_min_deg", "theta_max_deg", "energy_min_MeV")}}
    if not data:
        raise SystemExit(f"No complete run in {folder}")
    return data


def rate_table(data, band, threshold):
    """Rows of (component, time, counts, rate, error, counts, rate, error), before and after the veto."""
    rows = []
    for name, d in data.items():
        e = d["events"]
        inside = (e["gas_keV"] >= band[0]) & (e["gas_keV"] < band[1])
        row = [name, d["time"]]
        for n in (inside.sum(), (inside & (e["gagg_keV"] <= threshold)).sum()):
            row += [int(n), n / d["time"], np.sqrt(n) / d["time"]]
        rows.append(row)
    rows.sort(key=lambda r: -r[6])
    total = ["Total", ""]
    for k in (2, 5):
        total += [sum(r[k] for r in rows), sum(r[k + 1] for r in rows), np.sqrt(sum(r[k + 2] ** 2 for r in rows))]
    return rows + [total]


def save(fig, folder, name):
    fig.tight_layout()
    fig.savefig(folder / f"{name}.png")
    plt.close(fig)


def plot_rates(rows, folder, band):
    fig, ax = plt.subplots()
    y = np.arange(len(rows))[::-1]
    low = min(r[k] for r in rows for k in (3, 6) if r[k] > 0) / 3
    ax.hlines(y, [max(r[6], low) for r in rows], [r[3] for r in rows], color="#c2c2c2", lw=1.5, zorder=1)
    for k, color, size, label in ((3, ORANGE, 13, "All events"), (6, BLUE, 8, "After GAGG veto")):
        x, error = np.array([r[k] for r in rows]), np.array([r[k + 1] for r in rows])
        seen = x > 0
        ax.errorbar(x[seen], y[seen], xerr=[np.minimum(error, 0.9 * x)[seen], error[seen]], fmt="o", ms=size,
                    color=color, mec="white", mew=1, elinewidth=1.5, label=label, zorder=3)
    ax.set_yticks(y, [NAMES.get(r[0], r[0]) for r in rows], color=INK)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set(xscale="log", xlim=(low, None), xlabel=f"Rate in {band[0]:g}–{band[1]:g} keV [s$^{{-1}}$]")
    ax.grid(axis="x")
    ax.tick_params(length=0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.4, 1), ncols=2)
    save(fig, folder, "rates")


def plot_spectrum(data, folder, band, threshold):
    edges = np.logspace(-1, 3, 33)
    fig, ax = plt.subplots()
    ax.axvspan(*band, color="#f0f0f0", lw=0)
    for color, label, kept in ((ORANGE, "All events", False), (BLUE, "After GAGG veto", True)):
        value, variance = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
        for d in data.values():
            e = d["events"]
            energy = e["gas_keV"][e["gagg_keV"] <= threshold] if kept else e["gas_keV"]
            counts = np.histogram(energy, edges)[0]
            value += counts / d["time"]
            variance += counts / d["time"] ** 2
        width, centre = np.diff(edges), np.sqrt(edges[1:] * edges[:-1])
        seen = value > 0
        shown = np.where(seen, value / width, np.nan)
        ax.stairs(shown, edges, color=color, lw=2, label=label, baseline=None)
        error = np.sqrt(variance) / width
        ax.errorbar(centre[seen], shown[seen], yerr=[np.minimum(error, 0.9 * value / width)[seen], error[seen]],
                    fmt="none", color=color, elinewidth=1.2)
    ax.set(xscale="log", yscale="log", xlim=(edges[0], edges[-1]), xlabel="Energy in the gas [keV]",
           ylabel="Rate [s$^{-1}$ keV$^{-1}$]")
    ax.xaxis.set_major_formatter("{x:g}")
    ax.text(np.sqrt(band[0] * band[1]), 0.97, f"{band[0]:g}–{band[1]:g} keV", ha="center", va="top", color=GREY,
            transform=ax.get_xaxis_transform())
    ax.grid(axis="y")
    ax.legend(loc="lower left")
    save(fig, folder, "spectrum")


def plot_source(data, folder, band):
    """Flux of every component at the detector; the thick part gives the middle 80% of the events in the band."""
    groups = {"Photons and neutrons": ["CXB", "photonAlbedo", "neutronAlbedo"],
              "Primary cosmic rays": ["primaryProtons", "primaryAlpha", "primaryElectrons", "primaryPositrons"],
              "Secondaries from the atmosphere": [n for n in NAMES if n.startswith("secondary")]}
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.7), sharey=True)
    for ax, (title, names) in zip(axes, groups.items()):
        for name in [n for n in names if n in data]:
            d, source = data[name], data[name]["source"]
            color = GREY if name == "photonAlbedo" else next(c for c, m in PARTICLES.values() if name in m)
            energy, intensity = np.loadtxt(source["spectrum"], delimiter=",", unpack=True)
            sky = 2 * np.pi * -np.diff(np.cos(np.radians([source["theta_min_deg"], source["theta_max_deg"]])))[0]
            seen = energy >= source["energy_min_MeV"]
            energy, flux = energy[seen], (energy * intensity * sky)[seen]
            ax.plot(energy, flux, color=color, lw=1.5, alpha=0.6)
            e = d["events"]
            inside = (e["gas_keV"] >= band[0]) & (e["gas_keV"] < band[1])
            if inside.any():
                low, high = np.percentile(e["primary_MeV"][inside], [10, 90])
                x = np.geomspace(low, high, 50)
                ax.plot(x, np.exp(np.interp(np.log(x), np.log(energy), np.log(flux))), color=color, lw=5,
                        solid_capstyle="round", label=NAMES[name])
        ax.set(xscale="log", yscale="log", ylim=(1e-6, 1e2), xlabel="Kinetic energy [MeV]")
        ax.set_title(title, fontsize=14, color=INK)
        ax.grid(axis="y")
        ax.legend(loc="upper right", fontsize=12, handlelength=1.2)
    axes[1].set_xlim(1e3, None)
    axes[0].set_ylabel("Energy × flux [cm$^{-2}$ s$^{-1}$]")
    save(fig, folder, "source")


def plot_particles(data, folder, band, threshold):
    """Energy spectrum in the gas by particle type, before and after the veto."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.4), sharey=True)
    for ax, title, kept, bins in ((axes[0], "Before the veto", False, 31), (axes[1], "After the veto", True, 13)):
        edges = np.logspace(0, 3, bins)
        ax.axvspan(*band, color="#f0f0f0", lw=0)
        total = np.zeros(bins - 1)
        for label, (color, names) in PARTICLES.items():
            value = np.zeros(bins - 1)
            for d in (data[n] for n in names if n in data):
                e = d["events"]
                energy = e["gas_keV"][e["gagg_keV"] <= threshold] if kept else e["gas_keV"]
                value += np.histogram(energy, edges)[0] / d["time"] / np.diff(edges)
            total += value
            ax.stairs(np.where(value > 0, value, np.nan), edges, color=color, lw=2, label=label, baseline=None)
        ax.stairs(np.where(total > 0, total, np.nan), edges, color=INK, lw=2, label="Total", baseline=None)
        ax.set(xscale="log", yscale="log", xlim=(edges[0], edges[-1]), ylim=(1e-6, 1), xlabel="Energy in the gas [keV]")
        ax.set_title(title, fontsize=14, color=INK)
        ax.xaxis.set_major_formatter("{x:g}")
        ax.grid(axis="y")
    axes[0].set_ylabel("Rate [s$^{-1}$ keV$^{-1}$]")
    axes[0].legend(loc="lower left", ncols=2, fontsize=12)
    axes[0].text(np.sqrt(band[0] * band[1]), 0.97, f"{band[0]:g}–{band[1]:g} keV", ha="center", va="top", color=GREY,
                 transform=axes[0].get_xaxis_transform())
    save(fig, folder, "particles")


def track_length(path):
    """Event number and largest extent of the gas deposits [mm]: diagonal of the box around them."""
    with uproot.open(path) as file:
        gas = file["gas"].arrays(["event", "x_mm", "y_mm", "z_mm"], library="np")
    order = np.argsort(gas["event"], kind="stable")
    event, first = np.unique(gas["event"][order], return_index=True)
    sides = [np.maximum.reduceat(gas[k][order], first) - np.minimum.reduceat(gas[k][order], first)
             for k in ("x_mm", "y_mm", "z_mm")]
    return event, np.sqrt(np.sum(np.square(sides), axis=0))


def plot_length(data, folder, out, band):
    """Track length against energy before the veto: charged particles as rate, photons one by one."""
    photons = PARTICLES["Photons"][1]
    energies, lengths = np.logspace(0, 3, 46), np.linspace(0, 37, 38)
    image, short, total = np.zeros((45, 37)), {}, {}
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True, layout="constrained")
    for name, d in data.items():
        if name == "neutronAlbedo":
            continue
        e = d["events"]
        event, extent = track_length(folder / f"{name}.root")
        length = extent[np.searchsorted(event, e["event"])]
        inside = (e["gas_keV"] >= band[0]) & (e["gas_keV"] < band[1])
        kind = NAMES[name] if name in photons else "Charged particles"
        short[kind] = short.get(kind, 0) + (inside & (length < 5)).sum() / d["time"]
        total[kind] = total.get(kind, 0) + inside.sum() / d["time"]
        if name in photons:
            axes[1].plot(e["gas_keV"], length, "o", ms=6, mec="white", mew=0.7, label=NAMES[name],
                         color=PARTICLES["Photons"][0] if name == "CXB" else GREY)
        else:
            image += np.histogram2d(e["gas_keV"], length, [energies, lengths])[0] / d["time"]
    colors = matplotlib.colors.LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#257de0", "#0e3d7e"])
    mesh = axes[0].pcolormesh(energies, lengths, np.where(image > 0, image, np.nan).T, cmap=colors,
                              norm=matplotlib.colors.LogNorm(1e-5, image.max()), rasterized=True)
    fig.colorbar(mesh, ax=axes[0], label="Rate per bin [s$^{-1}$]", extend="min")
    for ax, title in zip(axes, ("Charged particles", "Photons, one point per event")):
        for edge in band:
            ax.axvline(edge, color=GREY, lw=1, ls="--")
        ax.set(xscale="log", xlim=(1, 1000), ylim=(0, 37), xlabel="Energy in the gas [keV]")
        ax.set_title(title, fontsize=14, color=INK)
        ax.xaxis.set_major_formatter("{x:g}")
    axes[0].set_ylabel("Track length [mm]")
    axes[1].legend(loc="upper right", fontsize=12)
    fig.savefig(out / "length.png")
    plt.close(fig)
    print(f"\nEvents in {band[0]:g}-{band[1]:g} keV shorter than 5 mm, before the veto: "
          + ", ".join(f"{k} {100 * short[k] / total[k]:.0f}%" for k in total if total[k]))


def plot_veto(data, folder, band):
    """What a higher GAGG threshold costs in background and saves in GAGG rate."""
    table = [0, 10, 50, 100, 200, 500]
    thresholds = np.unique(np.concatenate([table, np.logspace(0, 3, 31)]))
    left, error, hits = (np.zeros(len(thresholds)) for _ in range(3))
    for d in data.values():
        e, g = d["events"], d["gagg"]
        energy = np.sort(e["gagg_keV"][(e["gas_keV"] >= band[0]) & (e["gas_keV"] < band[1])])
        n = np.searchsorted(energy, thresholds, side="right")
        left += n / d["time"]
        error += n / d["time"] ** 2
        # Highest pulse of each event with energy in the GAGG.
        event, index = np.unique(g["event"], return_inverse=True)
        highest = np.zeros(len(event))
        np.maximum.at(highest, index, g["edep_keV"])
        hits += (len(event) - np.searchsorted(np.sort(highest), thresholds, side="right")) / d["time"]
    error = np.sqrt(error)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.6))
    x = thresholds[1:]
    axes[0].fill_between(x, (left - error)[1:], (left + error)[1:], color=BLUE, alpha=0.15, lw=0)
    axes[0].plot(x, left[1:], color=BLUE)
    axes[0].set(ylim=(0, None), title=f"Background, {band[0]:g}–{band[1]:g} keV [s$^{{-1}}$]")
    axes[1].plot(x, hits[1:], color=BLUE)
    axes[1].set(ylim=(0, None), title="GAGG events [s$^{-1}$]")
    for ax in axes:
        ax.set(xscale="log", xlim=(1, 1000), xlabel="GAGG threshold [keV]")
        ax.xaxis.set_major_formatter("{x:g}")
        ax.title.set(fontsize=14, color=INK)
        ax.grid(axis="y")
    save(fig, folder, "veto")
    print("\nGAGG threshold [keV]   background left [1/s]   GAGG events [1/s]")
    for i in np.searchsorted(thresholds, table):
        print(f"{thresholds[i]:20.0f}   {left[i]:.4f} +- {error[i]:.4f}   {hits[i]:16.0f}")


def print_timing(data, band):
    """Delay between the first energy in the gas and the nearest GAGG pulse of the same event."""
    windows = np.array([1, 10, 1000, 1e6])
    rate, total = np.zeros(len(windows)), 0
    for d in data.values():
        e, g = d["events"], d["gagg"]
        inside = (e["gas_keV"] >= band[0]) & (e["gas_keV"] < band[1])
        order = np.argsort(e["event"][inside])
        event, start = e["event"][inside][order], e["gas_ns"][inside][order]
        nearest = np.full(len(event), np.inf)
        used = np.isin(g["event"], event)
        index = np.searchsorted(event, g["event"][used])
        np.minimum.at(nearest, index, abs(g["time_ns"][used] - start[index]))
        rate += (nearest[:, None] <= windows).sum(axis=0) / d["time"]
        total += len(event) / d["time"]
    print(f"\nEvents in {band[0]:g}-{band[1]:g} keV with a GAGG pulse within: "
          + ", ".join(f"{t:g} ns {100 * x / total:.1f}%" for t, x in zip(windows, rate)))


def plot_tracks(folder, names, out, band):
    """First event in the band of three components, as energy per pixel seen from above, without diffusion."""
    wanted = [n for n in ("CXB", "primaryProtons", "secondaryElectronsEquator") if n in names]
    if not wanted:
        return
    fig, axes = plt.subplots(1, len(wanted), figsize=(3.2 * len(wanted) + 0.9, 3.9), squeeze=False, layout="constrained")
    colors = matplotlib.colors.LinearSegmentedColormap.from_list("blue", ["#84b9f3", "#257de0", "#0e3d7e"])
    norm = matplotlib.colors.LogNorm(0.03, 3)
    for ax, name in zip(axes[0], wanted):
        with uproot.open(folder / f"{name}.root") as file:
            events = file["events"].arrays(["event", "gas_keV"], library="np")
            gas = file["gas"].arrays(["event", "x_mm", "y_mm", "edep_keV"], library="np")
            limit = file["run"]["gas_x_max_mm"].array(library="np")[0]
        chosen = np.flatnonzero((events["gas_keV"] >= band[0]) & (events["gas_keV"] < band[1]))
        if not len(chosen):
            continue
        event, energy = events["event"][chosen[0]], events["gas_keV"][chosen[0]]
        hit = gas["event"] == event
        edges = np.arange(-limit, limit + PIXEL_MM, PIXEL_MM)
        image = np.histogram2d(gas["x_mm"][hit], gas["y_mm"][hit], [edges, edges], weights=gas["edep_keV"][hit])[0]
        x, y = np.nonzero(image)
        centre = edges[:-1] + PIXEL_MM / 2
        # Square window around a short track, the whole active area for a long one.
        half = max(np.ptp(centre[x]), np.ptp(centre[y])) / 2 + 0.3
        cx, cy = ((centre[i].min() + centre[i].max()) / 2 for i in (x, y))
        if half > limit / 2:
            half, cx, cy = limit, 0, 0
        size = max(3, PIXEL_MM / (2 * half) * 2.5 * 72)  # marker in points: true pixel size, or 3 if smaller
        ax.scatter(centre[x], centre[y], c=image[x, y], s=size ** 2, marker="s", lw=0, cmap=colors, norm=norm)
        ax.set(xlim=(cx - half, cx + half), ylim=(cy - half, cy + half), aspect="equal", xlabel="x [mm]", ylabel="y [mm]")
        ax.set_title(f"{NAMES[name]}, {energy:.1f} keV", fontsize=14)
    fig.colorbar(matplotlib.cm.ScalarMappable(norm, colors), ax=axes[0], label="Energy per pixel [keV]", format="{x:g}",
                 extend="both")
    fig.savefig(out / "tracks.png")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", nargs="?", type=Path, default=Path("output"))
    parser.add_argument("--band", nargs=2, type=float, default=(6, 35), metavar=("LOW", "HIGH"), help="[keV], default 6 35")
    parser.add_argument("--threshold", type=float, default=0, help="veto threshold [keV], default 0")
    args = parser.parse_args()
    out = args.folder / "analysis"

    data = load(args.folder)
    rows = rate_table(data, args.band, args.threshold)
    if not rows[-1][2]:
        raise SystemExit(f"No events in {args.band[0]:g}-{args.band[1]:g} keV")
    out.mkdir(exist_ok=True)
    print(f"Rates in {args.band[0]:g}-{args.band[1]:g} keV [1/s], veto above {args.threshold:g} keV in the GAGG\n")
    print(f"{'':22s}{'time [s]':>10s}{'all events':>24s}{'after veto':>24s}")
    for name, time, n, r, dr, m, s, ds in rows:
        print(f"{NAMES.get(name, name):22s}{f'{time:.3g}' if time else '':>10s}{r:13.3e} ± {dr:.1e}{s:14.3e} ± {ds:.1e}")
    with (out / "rates.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["component", "time_s", "counts", "rate_per_s", "error", "counts_veto", "rate_veto_per_s", "error_veto"])
        writer.writerows(rows)

    plot_rates(rows, out, args.band)
    plot_spectrum(data, out, args.band, args.threshold)
    plot_source(data, out, args.band)
    plot_particles(data, out, args.band, args.threshold)
    plot_length(data, args.folder, out, args.band)
    plot_veto(data, out, args.band)
    print_timing(data, args.band)
    plot_tracks(args.folder, data, out, args.band)
    print(f"\nPlots and rates.csv are in {out}/")


if __name__ == "__main__":
    main()
