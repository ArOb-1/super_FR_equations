# -*- coding: utf-8 -*-
"""Единая точка определения путей к результатам расчёта.

Корень проекта ищется по наличию run_cycle.py / config.py, поэтому файл
работает и из корня, и из подпакета.
"""
from pathlib import Path


def _find_project_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / 'run_cycle.py').exists() or (p / 'config.py').exists():
            return p
    return start


_THIS_FILE = Path(__file__).resolve()
PROJECT_DIR = _find_project_root(_THIS_FILE.parent)

RESULTS_DIR = PROJECT_DIR / "superFR_results"
CSV_DIR = RESULTS_DIR / "csv"
PLOTS_DIR = RESULTS_DIR / "plots"
REPORTS_DIR = RESULTS_DIR / "reports"
LOGS_DIR = RESULTS_DIR / "logs"

GENERAL_PLOTS_DIR = PLOTS_DIR / "general"
THERMAL_PLOTS_DIR = PLOTS_DIR / "thermal"
CHANNEL_PLOTS_DIR = PLOTS_DIR / "channels"
CORRELATION_PLOTS_DIR = PLOTS_DIR / "correlations"
SENSITIVITY_PLOTS_DIR = PLOTS_DIR / "sensitivity"
SENSITIVITY_CSV_DIR = CSV_DIR / "sensitivity"

ALL_DIRECTORIES = (
    RESULTS_DIR,
    CSV_DIR,
    PLOTS_DIR,
    REPORTS_DIR,
    LOGS_DIR,
    GENERAL_PLOTS_DIR,
    THERMAL_PLOTS_DIR,
    CHANNEL_PLOTS_DIR,
    CORRELATION_PLOTS_DIR,
    SENSITIVITY_PLOTS_DIR,
    SENSITIVITY_CSV_DIR,
)


def create_output_directories() -> Path:
    """Создание структуры папок для результатов. Возвращает RESULTS_DIR."""
    for directory in ALL_DIRECTORIES:
        directory.mkdir(parents=True, exist_ok=True)
    return RESULTS_DIR


if __name__ == '__main__':
    print('PROJECT_DIR =', PROJECT_DIR)
    print('RESULTS_DIR =', create_output_directories())
