import csv
import math

from pathlib import Path

from sensitivity_config import (
    PARAMETER_LABELS,
    RESULT_LABELS,
)


def format_value(value):

    if isinstance(value, float):

        if not math.isfinite(value):
            return ""

        return f"{value:.6f}"

    return value


def save_sensitivity_results(results, output_dir):

    if not results:
        raise ValueError("Отсутствуют результаты исследования")

    output_dir = Path(output_dir)

    channel = results[0]["channel"]

    csv_dir = (
        output_dir
        / "csv"
        / "sensitivity"
        / channel
    )

    csv_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    fieldnames = [
        "channel",
        "parameter",
        "value",
        "correlation",
        *PARAMETER_LABELS.keys(),
        *RESULT_LABELS.keys(),
        "status",
        "error",
    ]

    csv_path = csv_dir / "one_parameter.csv"

    errors_path = csv_dir / "failed_cases.csv"

    errors = [
        row for row in results
        if row["status"] != "OK"
    ]

    successful = [
        row for row in results
        if row["status"] == "OK"
    ]

    for path, rows in (
        (csv_path, results),
        (errors_path, errors),
    ):

        with path.open(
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

            for row in rows:

                writer.writerow({
                    key: format_value(row.get(key, ""))
                    for key in fieldnames
                })

    txt_path = (
        output_dir
        / f"superfr_sensitivity_{channel}.txt"
    )

    with txt_path.open(
        "w",
        encoding="utf-8",
    ) as file:

        file.write("АНАЛИЗ ЧУВСТВИТЕЛЬНОСТИ\n\n")

        file.write(f"Канал: {channel}\n")
        file.write(f"Всего расчётов: {len(results)}\n")
        file.write(f"Успешных: {len(successful)}\n")
        file.write(f"Неуспешных: {len(errors)}\n\n")

        for parameter, label in PARAMETER_LABELS.items():

            subset = [
                row for row in successful
                if row["parameter"] == parameter
            ]

            if not subset:
                continue

            file.write(f"{label.upper()}\n")

            correlations = dict.fromkeys(
                row["correlation"]
                for row in subset
            )

            for correlation in correlations:

                rows = [
                    row for row in subset
                    if row["correlation"] == correlation
                ]

                file.write(f"\n{correlation}\n")

                for key, result_label in RESULT_LABELS.items():

                    values = [
                        row[key]
                        for row in rows
                        if key in row
                        and math.isfinite(row[key])
                    ]

                    if values:

                        file.write(
                            f"{result_label}: "
                            f"min = {min(values):.3f}; "
                            f"max = {max(values):.3f}\n"
                        )

            file.write("\n")

    return csv_path, errors_path, txt_path
