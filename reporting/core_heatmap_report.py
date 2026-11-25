import csv
import numpy as np

from pathlib import Path

from core_map_config import METRIC_LABELS


def save_core_heatmap_results(
    results,
    output_dir,
):

    output_dir = Path(output_dir)

    csv_dir = (
        output_dir
        / "csv"
        / "core_heatmap"
    )

    csv_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    csv_path = (
        csv_dir
        / "core_temperature_fields.csv"
    )

    fieldnames = [
        "assembly_id",
        "q",
        "r",
        "s",
        "x",
        "y",
        "ring",
        "relative_height",
        *METRIC_LABELS.keys(),
    ]

    with csv_path.open(
        "w",
        encoding="utf-8-sig",
        newline="",
    ) as file:

        writer = csv.DictWriter(
            file,
            fieldnames=fieldnames,
            delimiter=";",
        )

        writer.writeheader()

        writer.writerows(results)

    txt_path = (
        output_dir
        / "superfr_core_heatmap.txt"
    )

    heights = sorted({
        row["relative_height"]
        for row in results
    })

    with txt_path.open(
        "w",
        encoding="utf-8",
    ) as file:

        file.write(
            "ТЕМПЕРАТУРНЫЕ ПОЛЯ АКТИВНОЙ ЗОНЫ\n\n"
        )

        for height in heights:

            rows = [
                row for row in results
                if row["relative_height"] == height
            ]

            file.write(
                f"z/H = {height:.2f}\n"
            )

            file.write(
                f"Количество ТВС: {len(rows)}\n\n"
            )

            for metric, label in METRIC_LABELS.items():

                values = np.array([
                    row[metric]
                    for row in rows
                ])

                file.write(f"{label}\n")

                file.write(
                    f"Минимум: {values.min():.2f}\n"
                )

                file.write(
                    f"Среднее арифметическое: "
                    f"{values.mean():.2f}\n"
                )

                file.write(
                    f"Максимум: {values.max():.2f}\n\n"
                )

    return csv_path, txt_path
