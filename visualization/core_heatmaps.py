from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from matplotlib.collections import PatchCollection
from matplotlib.patches import RegularPolygon
from matplotlib.colors import Normalize

from core_map_config import (
    METRIC_LABELS,
    METRIC_FILENAMES,
)


def plot_temperature_map(
    results,
    metric,
    settings,
    output_dir,
):

    output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    heights = settings.relative_heights

    temperatures = np.array([
        row[metric]
        for row in results
    ])

    norm = Normalize(
        vmin=temperatures.min(),
        vmax=temperatures.max(),
    )

    fig, axes = plt.subplots(
        1,
        len(heights),
        figsize=(15, 5.5),
        constrained_layout=True,
        squeeze=False,
    )

    axes = axes.ravel()

    for ax, height in zip(axes, heights):

        rows = [
            row for row in results
            if np.isclose(
                row["relative_height"],
                height,
            )
        ]

        patches = []

        for row in rows:

            patch = RegularPolygon(
                (row["x"], row["y"]),
                numVertices=6,
                radius=1.0,
                orientation=0.0,
            )

            patches.append(patch)

        collection = PatchCollection(
            patches,
            cmap=settings.colormap,
            norm=norm,
            edgecolor="black",
            linewidth=0.35,
        )

        collection.set_array(
            np.array([
                row[metric]
                for row in rows
            ])
        )

        ax.add_collection(collection)

        ax.autoscale_view()

        ax.set_aspect("equal")

        ax.set_axis_off()

        ax.set_title(
            f"z/H = {height:.2f}",
            fontsize=13,
        )

        if settings.show_assembly_numbers:

            for row in rows:

                ax.text(
                    row["x"],
                    row["y"],
                    str(row["assembly_id"]),
                    ha="center",
                    va="center",
                    fontsize=4,
                    color="white",
                )

    fig.colorbar(
        collection,
        ax=axes.tolist(),
        label=METRIC_LABELS[metric],
        shrink=0.85,
        pad=0.02,
    )

    fig.suptitle(
        METRIC_LABELS[metric],
        fontsize=15,
    )

    path = (
        output_dir
        / METRIC_FILENAMES[metric]
    )

    fig.savefig(
        path,
        dpi=settings.dpi,
        bbox_inches="tight",
    )

    plt.close(fig)

    return path


def plot_all_core_maps(
    results,
    settings,
    output_dir,
):

    paths = []

    for metric in METRIC_LABELS:

        path = plot_temperature_map(
            results,
            metric,
            settings,
            output_dir,
        )

        paths.append(path)

    return paths
