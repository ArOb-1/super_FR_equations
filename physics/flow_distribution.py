import csv
import math

from pathlib import Path


def load_flow_distribution(file_path):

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
                row["mass_flow_kg_s"]
            )

            if not math.isfinite(value) or value <= 0:

                raise ValueError(
                    f"Некорректный расход: "
                    f"ТВС {assembly_id}"
                )

            if assembly_id in distribution:

                raise ValueError(
                    f"Повторный номер ТВС: {assembly_id}"
                )

            distribution[assembly_id] = value

    return distribution
