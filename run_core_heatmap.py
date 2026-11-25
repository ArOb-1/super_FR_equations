from core_map_config import CoreMapSettings

from output_paths import (
    RESULTS_DIR,
    create_output_directories,
)

from studies.core_heatmap import (
    prepare_core_maps,
)

from visualization.core_heatmaps import (
    plot_all_core_maps,
)

from reporting.core_heatmap_report import (
    save_core_heatmap_results,
)


def main():

    settings = CoreMapSettings()

    create_output_directories()

    plots_dir = (
        RESULTS_DIR
        / "plots"
        / "core_heatmap"
    )

    print("=" * 60)
    print("SUPERFR — ТЕПЛОВЫЕ КАРТЫ")
    print("=" * 60)

    results = prepare_core_maps(
        settings
    )

    report_paths = save_core_heatmap_results(
        results,
        RESULTS_DIR,
    )

    plot_paths = plot_all_core_maps(
        results,
        settings,
        plots_dir,
    )

    print(
        f"Количество ТВС: "
        f"{settings.assembly_count}"
    )

    print(
        f"Количество сечений: "
        f"{len(settings.relative_heights)}"
    )

    print(
        f"Количество записей: "
        f"{len(results)}"
    )

    for path in (*report_paths, *plot_paths):

        print(f"Сохранено: {path}")


if __name__ == "__main__":

    main()
