from config import ReactorData
from studies.baseline import run_baseline
from reporting.text_report import write_report
from visualization.axial_plots import plot_baseline
from output_paths import (
    RESULTS_DIR,
    GENERAL_PLOTS_DIR,
    THERMAL_PLOTS_DIR,
    CHANNEL_PLOTS_DIR,
    create_output_directories,
)


def main():
    rd = ReactorData()
    create_output_directories()
    output_dir = RESULTS_DIR
    result = run_baseline(rd)
    report_file = output_dir / 'superfr_results.txt'
    graph_file = GENERAL_PLOTS_DIR / 'superfr_thermal.png'
    fuel_graph_file = THERMAL_PLOTS_DIR / 'superfr_temperatures.png'
    diagnostic_graph_file = GENERAL_PLOTS_DIR / 'superfr_diagnostics.png'
    sensitivity_graph_file = THERMAL_PLOTS_DIR / 'superfr_gap_sensitivity.png'
    conductivity_graph_file = THERMAL_PLOTS_DIR / 'superfr_mox_conductivity.png'
    hot_graph_file = CHANNEL_PLOTS_DIR / 'superfr_hot_channel_comparison.png'

    write_report(rd, report_file, **{key: result[key] for key in (
        'area',
        'flow_cell',
        'dh',
        'dh_coolant',
        'total_flow',
        'flow_rod',
        'mass_flux',
        'n_equiv',
        'peak_factor',
        'pressure',
        'rows',
        'max_wall',
        'max_ratio',
        'hot_avg_linear',
        'hot_mass_flux',
        'hot_rows',
        'hot_pressure',
    )})
    plot_baseline(rd, result["rows"], result["hot_rows"],
                  graph_file=graph_file,
                  fuel_graph_file=fuel_graph_file,
                  diagnostic_graph_file=diagnostic_graph_file,
                  sensitivity_graph_file=sensitivity_graph_file,
                  conductivity_graph_file=conductivity_graph_file,
                  hot_graph_file=hot_graph_file,
                  )
    print(f'Сохранён отчёт: {report_file}')
    for path in (graph_file, fuel_graph_file, diagnostic_graph_file,
                 sensitivity_graph_file, conductivity_graph_file,
                 hot_graph_file):
        print(f'Сохранены графики: {path}')


if __name__ == '__main__':
    main()
