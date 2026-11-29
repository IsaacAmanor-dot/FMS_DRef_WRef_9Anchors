from pathlib import Path
import csv
import math
import re
import statistics

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUTDIR = ROOT / "analysis" / "FMS_Distribution"
OUTDIR.mkdir(parents=True, exist_ok=True)

PERCENT_LEVELS = [
    10, 15, 20, 25, 30, 35, 40, 45, 50,
    60, 70, 80, 90, 100,
]

COLORS = {
    "DRef": "blue",
    "WRef": "red",
}


def read_scores(path):
    molecules = []
    metadata = {}
    expect_name = False

    with path.open() as handle:
        for line in handle:
            match = re.match(
                r"^\s*#{3,}\s*([A-Za-z_][A-Za-z0-9_]*)"
                r"\s*:\s*(\S+)",
                line,
            )

            if match:
                metadata[match.group(1)] = match.group(2)

            if line.strip() == "@<TRIPOS>MOLECULE":
                expect_name = True
                continue

            if expect_name:
                expect_name = False

                required = [
                    "Pharmacophore_Score",
                    "Grid_Score",
                    "Descriptor_Score",
                ]

                missing = [
                    key for key in required
                    if key not in metadata
                ]

                if missing:
                    raise RuntimeError(
                        f"{path.name}: missing {missing}"
                    )

                fms = float(metadata["Pharmacophore_Score"])
                grid = float(metadata["Grid_Score"])
                descriptor = float(metadata["Descriptor_Score"])

                if not all(
                    math.isfinite(x)
                    for x in (fms, grid, descriptor)
                ):
                    raise RuntimeError(
                        f"Non-finite score in {path.name}"
                    )

                if not math.isclose(
                    descriptor,
                    grid + fms,
                    rel_tol=0,
                    abs_tol=0.05,
                ):
                    raise RuntimeError(
                        f"Descriptor != Grid + FMS "
                        f"in {path.name}, molecule "
                        f"{len(molecules) + 1}"
                    )

                molecules.append({
                    "index": len(molecules) + 1,
                    "name": line.strip(),
                    "fms": fms,
                    "grid": grid,
                    "descriptor": descriptor,
                })

                metadata = {}

    if not molecules:
        raise RuntimeError(
            f"No scored molecules found: {path}"
        )

    return molecules


def find_rescored_file(method):
    directory = ROOT / method / "zzz.scripts" / "results"

    candidates = sorted(
        p for p in directory.glob("*ranked.mol2")
        if p.stat().st_size > 0
        and "rescor" in p.name.lower()
    )

    if len(candidates) != 1:
        raise RuntimeError(
            f"{method}: expected one rescored MOL2, "
            f"found {len(candidates)}: {candidates}"
        )

    return candidates[0]


def kde(values, grid, bandwidth):
    values = np.asarray(values, dtype=float)
    density = np.zeros_like(grid, dtype=float)

    for value in values:
        z = (grid - value) / bandwidth
        density += np.exp(-0.5 * z * z)

    density /= (
        len(values)
        * bandwidth
        * np.sqrt(2.0 * np.pi)
    )

    return density


def shared_bandwidth(datasets):
    combined = np.concatenate(
        [np.asarray(v, dtype=float) for v in datasets]
    )

    n = len(combined)

    if n < 2:
        return 0.1

    spread = np.std(combined, ddof=1)

    q25, q75 = np.percentile(combined, [25, 75])
    iqr_scale = (q75 - q25) / 1.34

    candidates = [
        value for value in (spread, iqr_scale)
        if value > 0
    ]

    scale = min(candidates) if candidates else 0.1

    return max(
        0.9 * scale * n ** (-1 / 5),
        1e-3,
    )


def count_from_percent(total, percent):
    if percent >= 100:
        return total
    return max(1, math.ceil(total * percent / 100.0))


def percent_label(percent):
    if percent == 100:
        return "Full Ensemble (100%)"
    return f"Top {percent}% by FMS"


def percent_tag(percent):
    if percent == 100:
        return "Top100pct_Full"
    return f"Top{percent:02d}pct"


def select_population(all_molecules, percent):
    populations = {}

    for method in ("DRef", "WRef"):
        total = len(all_molecules[method])
        n_select = count_from_percent(total, percent)
        populations[method] = all_molecules[method][:n_select]

    return populations


def plot_kde(populations, totals, percent):
    datasets = [
        [m["fms"] for m in populations[method]]
        for method in ("DRef", "WRef")
    ]

    bandwidth = shared_bandwidth(datasets)

    minimum = min(min(v) for v in datasets)
    maximum = max(max(v) for v in datasets)

    span = maximum - minimum
    padding = max(
        3 * bandwidth,
        0.05 * span if span > 0 else 0.25,
    )

    x = np.linspace(
        max(0.0, minimum - padding),
        maximum + padding,
        500,
    )

    fig, ax = plt.subplots(figsize=(8.5, 5.8))

    for method, values in zip(("DRef", "WRef"), datasets):
        y = kde(values, x, bandwidth)

        ax.plot(
            x,
            y,
            linewidth=2.5,
            color=COLORS[method],
            label=(
                f"{method} "
                f"(n={len(values)}/{totals[method]})"
            ),
        )

        ax.fill_between(
            x,
            y,
            alpha=0.10,
            color=COLORS[method],
        )

        ax.axvline(
            statistics.median(values),
            linestyle="--",
            linewidth=1.2,
            color=COLORS[method],
            alpha=0.80,
        )

    title = f"FMS Score Distribution: {percent_label(percent)} (2GQG)"
    subtitle = (
        f"DRef: {len(populations['DRef'])}/{totals['DRef']} molecules | "
        f"WRef: {len(populations['WRef'])}/{totals['WRef']} molecules"
    )

    ax.set_title(title, fontsize=14, pad=16)
    ax.text(
        0.5,
        1.01,
        subtitle,
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=10,
    )

    ax.set_xlabel(
        "Full-reference FMS Score (lower is better)"
    )
    ax.set_ylabel("Probability Density")
    ax.legend(frameon=False)
    ax.grid(alpha=0.20)

    fig.tight_layout()

    tag = percent_tag(percent)

    fig.savefig(
        OUTDIR / f"{tag}_FMS_KDE.png",
        dpi=300,
    )
    fig.savefig(
        OUTDIR / f"{tag}_FMS_KDE.pdf",
    )
    plt.close(fig)


def plot_rank(populations, totals, percent):
    fig, ax = plt.subplots(figsize=(8.5, 5.8))

    for method in ("DRef", "WRef"):
        values = [m["fms"] for m in populations[method]]
        ranks = np.arange(1, len(values) + 1)

        ax.plot(
            ranks,
            values,
            linewidth=2.0,
            color=COLORS[method],
            label=(
                f"{method} "
                f"(n={len(values)}/{totals[method]})"
            ),
        )

    title = f"FMS Score by Rank: {percent_label(percent)} (2GQG)"
    subtitle = (
        f"DRef: {len(populations['DRef'])}/{totals['DRef']} molecules | "
        f"WRef: {len(populations['WRef'])}/{totals['WRef']} molecules"
    )

    ax.set_title(title, fontsize=14, pad=16)
    ax.text(
        0.5,
        1.01,
        subtitle,
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=10,
    )

    ax.set_xlabel("Rank within selected subset")
    ax.set_ylabel(
        "Full-reference FMS Score (lower is better)"
    )
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)

    fig.tight_layout()

    tag = percent_tag(percent)

    fig.savefig(
        OUTDIR / f"{tag}_FMS_Rank.png",
        dpi=300,
    )
    fig.savefig(
        OUTDIR / f"{tag}_FMS_Rank.pdf",
    )
    plt.close(fig)


def save_subset_csv(populations, totals, percent):
    tag = percent_tag(percent)

    with (OUTDIR / f"{tag}_FMS.csv").open(
        "w", newline=""
    ) as handle:
        writer = csv.writer(handle)

        writer.writerow([
            "Method",
            "Percent",
            "Selected_Count",
            "Total_Count",
            "FMS_Rank",
            "Original_Index",
            "Molecule",
            "FMS_Score",
            "Grid_Score",
            "Descriptor_Score",
        ])

        for method in ("DRef", "WRef"):
            for rank, mol in enumerate(
                populations[method], 1
            ):
                writer.writerow([
                    method,
                    percent,
                    len(populations[method]),
                    totals[method],
                    rank,
                    mol["index"],
                    mol["name"],
                    mol["fms"],
                    mol["grid"],
                    mol["descriptor"],
                ])


all_molecules = {}

for method in ("DRef", "WRef"):
    source = find_rescored_file(method)

    molecules = read_scores(source)

    all_molecules[method] = sorted(
        molecules,
        key=lambda m: (m["fms"], m["index"]),
    )

    print(
        f"{method}: {len(molecules)} rescored molecules "
        f"from {source.name}"
    )

totals = {
    method: len(all_molecules[method])
    for method in ("DRef", "WRef")
}

summary_rows = []
summary_text = []

for percent in PERCENT_LEVELS:
    populations = select_population(
        all_molecules,
        percent,
    )

    plot_kde(populations, totals, percent)
    plot_rank(populations, totals, percent)
    save_subset_csv(populations, totals, percent)

    summary_text.append(
        f"\n=== {percent_label(percent)} ==="
    )

    for method in ("DRef", "WRef"):
        values = [m["fms"] for m in populations[method]]

        mean_value = statistics.mean(values)
        median_value = statistics.median(values)
        min_value = min(values)
        max_value = max(values)

        summary_rows.append([
            percent,
            method,
            len(values),
            totals[method],
            mean_value,
            median_value,
            min_value,
            max_value,
        ])

        summary_text.extend([
            f"{method}:",
            f"  Total molecules:   {totals[method]}",
            f"  Selected molecules:{len(values)}",
            f"  Mean FMS:          {mean_value:.6f}",
            f"  Median FMS:        {median_value:.6f}",
            f"  Minimum FMS:       {min_value:.6f}",
            f"  Maximum FMS:       {max_value:.6f}",
        ])

with (OUTDIR / "FMS_Percent_Summary.csv").open(
    "w", newline=""
) as handle:
    writer = csv.writer(handle)
    writer.writerow([
        "Percent",
        "Method",
        "Selected_Count",
        "Total_Count",
        "Mean_FMS",
        "Median_FMS",
        "Min_FMS",
        "Max_FMS",
    ])
    writer.writerows(summary_rows)

summary_text = "\n".join(summary_text) + "\n"
(OUTDIR / "FMS_Percent_Summary.txt").write_text(
    summary_text
)

print(summary_text)
print(f"Results saved to: {OUTDIR}")
