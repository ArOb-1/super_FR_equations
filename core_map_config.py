from dataclasses import dataclass
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class CoreMapSettings:

    # Геометрия карты.
    assembly_count: int = 169
    hex_rings: int = 7

    # Относительные высоты.
    relative_heights: tuple = (0.25, 0.50, 1.00)

    # Настройки визуализации.
    colormap: str = "inferno"
    dpi: int = 180
    show_assembly_numbers: bool = False

    # Файл пространственных данных.
    input_file: Path = (
        PROJECT_DIR / "data" / "core_temperature_fields.csv"
    )


METRIC_LABELS = {
    "Tcenter": "Температура центра топлива, °C",
    "Twall": "Температура оболочки, °C",
    "Tbulk": "Температура теплоносителя, °C",
}


METRIC_FILENAMES = {
    "Tcenter": "fuel_temperature.png",
    "Twall": "cladding_temperature.png",
    "Tbulk": "coolant_temperature.png",
}
