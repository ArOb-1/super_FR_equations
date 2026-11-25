import csv
import math

from pathlib import Path


def load_radial_power(file_path):

    file_path = Path(file_path)

    distribution = {}

    with file_path.open(
        encoding="utf-8-sig",
        newline="",
    ) as file:

        reader = csv.DictReader(
            file,
            delimiter=";",
        )

        for row in reader:

            assembly_id = int(row["assembly_id"])

            value = float(
                row["relative_power"]
            )

            if not math.isfinite(value) or value < 0:

                raise ValueError(
                    f"Некорректное значение мощности: "
                    f"ТВС {assembly_id}"
                )

            if assembly_id in distribution:

                raise ValueError(
                    f"Повторный номер ТВС: {assembly_id}"
                )

            distribution[assembly_id] = value

    return distribution
