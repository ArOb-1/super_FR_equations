from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from sensitivity_config import PARAMETER_LABELS


METRICS_BY_PARAMETER = {
    "gas_gap": (
        "max_fuel_temperature",
    ),

    "inlet_temperature": (
        "max_wall_temperature",
        "max_fuel_temperature",
        "min_alpha",
    ),

    "linear_power": (
        "max_wall_temperature",
        "max_fuel_temperature",
        "min_alpha",
    ),

    "mass_flux": (
        "max_wall_temperature",
        "max_fuel_temperature",
        "min_alpha",
    ),

    "pressure": (
        "max_wall_temperature",
        "min_alpha",
    ),
}


# Названия графиков и единицы измерения.

PLOT_METRICS = {
    "max_wall_temperature": (
        "Максимальная температура оболочки",
        "Температура, °C",
    ),

    "max_fuel_temperature": (
        "Максимальная температура центра топлива",
        "Температура, °C",
    ),

    "min_alpha": (
        "Минимальный коэффициент теплоотдачи",
        "α, Вт/(м²·К)",
    ),
}


# Стили отображения корреляций.

CORRELATION_STYLES = {
    "Watts & Chou": {
        "color": "tab:blue",
        "marker": "o",
        "linestyle": "-",
    },

    "Mokry": {
        "color": "tab:orange",
        "marker": "s",
        "linestyle": "--",
    },

    "Bishop (без входной поправки)": {
        "color": "tab:green",
        "marker": "^",
        "linestyle": "-.",
    },
}


# ПОДГОТОВКА ДАННЫХ
def get_series(rows, correlation, metric):
    """Получение данных для выбранной корреляции."""

    selected = sorted(
        [
            row for row in rows
            if row["correlation"] == correlation
        ],
        key=lambda row: row["value"],
    )

    x = np.array(
        [row["value"] for row in selected],
        dtype=float,
    )

    y = np.array(
        [
            row[metric]
            if row["status"] == "OK"
            else np.nan
            for row in selected
        ],
        dtype=float,
    )

    return x, y


# ПОСТРОЕНИЕ ОТДЕЛЬНОГО ГРАФИКА
def plot_metric(
    ax,
    parameter_rows,
    parameter,
    metric,
    nominal,
    settings,
):
    """Построение выбранной физической зависимости."""

    title, ylabel = PLOT_METRICS[metric]

    for correlation in settings.correlations:

        x, y = get_series(
            parameter_rows,
            correlation,
            metric,
        )

        style = CORRELATION_STYLES.get(
            correlation,
            {},
        )

        ax.plot(
            x,
            y,
            label=correlation,
            linewidth=1.5,
            markersize=3.5,
            **style,
        )

    # Номинальное значение входного параметра.

    ax.axvline(
        nominal[parameter],
        color="gray",
        linestyle=":",
        linewidth=1.2,
        label="Номинальное значение",
    )

    ax.set_title(
        title,
        fontsize=11,
    )

    ax.set_xlabel(
        PARAMETER_LABELS[parameter],
        fontsize=10,
    )

    ax.set_ylabel(
        ylabel,
        fontsize=10,
    )

    ax.tick_params(
        axis="both",
        labelsize=9,
    )

    ax.grid(
        True,
        alpha=0.3,
    )


# ПОСТРОЕНИЕ ГРАФИКОВ ИССЛЕДОВАНИЯ
def plot_one_parameter_study(
    results,
    nominal,
    settings,
    output_dir,
):
    """Визуализация основных результатов анализа чувствительности."""

    plots_dir = (
        Path(output_dir)
        / "plots"
        / "sensitivity"
        / settings.channel
        / "one_parameter"
    )

    plots_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    saved_files = []

    channel_name = (
        "Условный горячий канал"
        if settings.channel == "hot"
        else "Средний канал"
    )

    for parameter, label in PARAMETER_LABELS.items():

        parameter_rows = [
            row for row in results
            if row["parameter"] == parameter
        ]

        if not parameter_rows:
            continue

        metrics = METRICS_BY_PARAMETER.get(
            parameter,
            (),
        )

        if not metrics:
            continue

        n_plots = len(metrics)

        # Размер рисунка зависит от количества графиков.

        if n_plots == 1:

            figsize = (9, 5.5)

        elif n_plots == 2:

            figsize = (13, 5.5)

        else:

            figsize = (18, 5.5)

        fig, axes = plt.subplots(
            1,
            n_plots,
            figsize=figsize,
            squeeze=False,
        )

        axes = axes.ravel()

        for ax, metric in zip(axes, metrics):

            plot_metric(
                ax=ax,
                parameter_rows=parameter_rows,
                parameter=parameter,
                metric=metric,
                nominal=nominal,
                settings=settings,
            )

        # Одна общая легенда на весь рисунок.

        handles, labels = (
            axes[0].get_legend_handles_labels()
        )

        fig.legend(
            handles,
            labels,
            loc="lower center",
            ncol=min(len(labels), 4),
            fontsize=9,
            frameon=False,
            bbox_to_anchor=(0.5, 0.015),
        )

        fig.suptitle(
            f"{channel_name}\n"
            f"Влияние параметра: {label}",
            fontsize=14,
        )

        fig.tight_layout(
            rect=(0, 0.09, 1, 0.89),
        )

        path = plots_dir / f"{parameter}.png"

        fig.savefig(
            path,
            dpi=150,
            bbox_inches="tight",
        )

        plt.close(fig)

        saved_files.append(path)

    return saved_files
