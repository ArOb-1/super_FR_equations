import csv
import math

from pathlib import Path

from physics.core_geometry import (
    build_core_geometry,
)

from core_map_config import (
    METRIC_LABELS,
)


def load_temperature_fields(file_path):

    file_path = Path(file_path)

    fields = {}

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

            height = round(
                float(row["relative_height"]),
                6,
            )

            key = (assembly_id, height)

            if key in fields:

                raise ValueError(
                    f"Повторная запись: {key}"
                )

            fields[key] = {}

            for metric in METRIC_LABELS:

                value = float(row[metric])

                if not math.isfinite(value):

                    raise ValueError(
                        f"Некорректная температура: "
                        f"{key}, {metric}"
                    )

                fields[key][metric] = value

    return fields


def prepare_core_maps(settings):

    assemblies = build_core_geometry(
        settings.hex_rings
    )

    if len(assemblies) != settings.assembly_count:

        raise ValueError(
            "Количество ТВС не совпадает "
            "с настройками"
        )

    fields = load_temperature_fields(
        settings.input_file
    )

    results = []

    for height in settings.relative_heights:

        for assembly in assemblies:

            assembly_id = assembly["assembly_id"]

            key = (
                assembly_id,
                round(height, 6),
            )

            if key not in fields:

                raise ValueError(
                    f"Отсутствуют данные для ТВС "
                    f"{assembly_id}, z/H={height}"
                )

            results.append({
                **assembly,
                "relative_height": height,
                **fields[key],
            })

    return results
