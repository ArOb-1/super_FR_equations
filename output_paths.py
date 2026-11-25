from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parent

RESULTS_DIR = PROJECT_DIR / "superFR_results"

CSV_DIR = RESULTS_DIR / "csv"
PLOTS_DIR = RESULTS_DIR / "plots"

GENERAL_PLOTS_DIR = PLOTS_DIR / "general"
THERMAL_PLOTS_DIR = PLOTS_DIR / "thermal"
CHANNEL_PLOTS_DIR = PLOTS_DIR / "channels"
CORRELATION_PLOTS_DIR = PLOTS_DIR / "correlations"
SENSITIVITY_PLOTS_DIR = PLOTS_DIR / "sensitivity"
SENSITIVITY_CSV_DIR = CSV_DIR / "sensitivity"


def create_output_directories():
    """Создание структуры папок для результатов."""

    directories = (
        RESULTS_DIR,
        CSV_DIR,
        GENERAL_PLOTS_DIR,
        THERMAL_PLOTS_DIR,
        CHANNEL_PLOTS_DIR,
        CORRELATION_PLOTS_DIR,
    )

    for directory in directories:
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )
