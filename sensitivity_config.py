from dataclasses import dataclass


@dataclass(frozen=True)
class SensitivitySettings:

    channel: str = "hot"

    points: int = 21

    mass_flux_range: tuple = (0.8, 1.2)
    linear_power_range: tuple = (0.8, 1.2)

    inlet_temperature_range: tuple = (260.0, 300.0)
    pressure_range: tuple = (24.0, 26.0)
    gas_gap_range: tuple = (0.05, 0.30)

    correlations: tuple = (
        "Watts & Chou",
        "Mokry",
        "Bishop (без входной поправки)",
    )


PARAMETER_LABELS = {
    "mass_flux": "Массовая скорость, кг/(м²·с)",
    "linear_power": "Максимальная линейная мощность, кВт/м",
    "inlet_temperature": "Температура воды на входе, °C",
    "pressure": "Давление теплоносителя, МПа",
    "gas_gap": "Диаметральный газовый зазор, мм",
}


RESULT_LABELS = {
    "max_wall_temperature":
        "Максимальная температура оболочки, °C",

    "max_fuel_temperature":
        "Максимальная температура центра топлива, °C",

    "min_alpha":
        "Минимальный коэффициент теплоотдачи, Вт/(м²·К)",
}
