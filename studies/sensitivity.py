import numpy as np

from sensitivity_config import (
    PARAMETER_LABELS,
    RESULT_LABELS,
)


def parameter_grid(lower, nominal, upper, points=21):
    """Формирование сетки с обязательной номинальной точкой."""

    if points < 3 or points % 2 == 0:
        raise ValueError(
            "Количество точек должно быть нечётным и не менее трёх"
        )

    if not lower < nominal < upper:
        raise ValueError(
            "Номинальное значение должно находиться внутри диапазона"
        )

    half = points // 2

    left = np.linspace(lower, nominal, half + 1)
    right = np.linspace(nominal, upper, half + 1)

    return np.concatenate((left, right[1:]))


def build_parameter_grids(settings, nominal):
    """Формирование диапазонов варьирования."""

    return {
        "mass_flux": parameter_grid(
            nominal["mass_flux"] * settings.mass_flux_range[0],
            nominal["mass_flux"],
            nominal["mass_flux"] * settings.mass_flux_range[1],
            settings.points,
        ),

        "linear_power": parameter_grid(
            nominal["linear_power"] * settings.linear_power_range[0],
            nominal["linear_power"],
            nominal["linear_power"] * settings.linear_power_range[1],
            settings.points,
        ),

        "inlet_temperature": parameter_grid(
            settings.inlet_temperature_range[0],
            nominal["inlet_temperature"],
            settings.inlet_temperature_range[1],
            settings.points,
        ),

        "pressure": parameter_grid(
            settings.pressure_range[0],
            nominal["pressure"],
            settings.pressure_range[1],
            settings.points,
        ),

        "gas_gap": parameter_grid(
            settings.gas_gap_range[0],
            nominal["gas_gap"],
            settings.gas_gap_range[1],
            settings.points,
        ),
    }


def failed_result():
    """Пустые результаты для неуспешной расчётной точки."""

    return {
        key: float("nan")
        for key in RESULT_LABELS
    }


def run_one_parameter_study(settings, nominal, calculate_case):
    """
    Однопараметрическое исследование.

    calculate_case — функция расчёта одного заданного режима.
    """

    grids = build_parameter_grids(settings, nominal)

    total = (
        len(grids)
        * settings.points
        * len(settings.correlations)
    )

    results = []
    counter = 0

    for parameter, values in grids.items():

        print(f"\nИсследование: {PARAMETER_LABELS[parameter]}")

        for value in values:

            inputs = nominal.copy()
            inputs[parameter] = float(value)

            for correlation in settings.correlations:

                counter += 1

                record = {
                    "channel": settings.channel,
                    "parameter": parameter,
                    "value": float(value),
                    "correlation": correlation,
                    **inputs,
                }

                try:
                    calculated = calculate_case(
                        inputs,
                        correlation,
                    )

                    record.update(calculated)
                    record["status"] = "OK"
                    record["error"] = ""

                except Exception as exc:

                    record.update(failed_result())
                    record["status"] = "ERROR"
                    record["error"] = str(exc)

                results.append(record)

                print(
                    f"[{counter}/{total}] "
                    f"{parameter} = {value:.4f} | "
                    f"{correlation} | "
                    f"{record['status']}"
                )

    return results
