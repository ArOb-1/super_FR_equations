from pathlib import Path
from config import ReactorData
from studies.baseline import run_baseline
from studies.comparison import compare_correlations
from reporting.text_report import write_report
from visualization.axial_plots import plot_baseline


def main():
    rd = ReactorData()
    result = run_baseline(rd)
    output_dir = Path(__file__).resolve().parent / 'superFR_results'
    plots_dir = output_dir / 'plots'
    csv_dir = output_dir / 'csv'
    for directory in (output_dir, plots_dir, csv_dir):
        directory.mkdir(parents=True, exist_ok=True)
    report_file = output_dir / 'superfr_results.txt'
    graph_file = plots_dir / 'superfr_thermal.png'
    fuel_graph_file = plots_dir / 'superfr_temperatures.png'
    diagnostic_graph_file = plots_dir / 'superfr_diagnostics.png'
    sensitivity_graph_file = plots_dir / 'superfr_gap_sensitivity.png'
    conductivity_graph_file = plots_dir / 'superfr_mox_conductivity.png'
    hot_graph_file = plots_dir / 'superfr_hot_channel_comparison.png'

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
    summary, _ = compare_correlations(
        rd, result["flow_cell"], result["dh"], result["h_in"],
        result["flow_rod"], result["hot_flow_rod"],
        result["hot_avg_linear"], output_dir)
    for item in summary:
        print(f"{item['Канал']} | {item['Корреляция']}: "
              f"T оболочки max={item['Макс. температура оболочки, °C']:.2f} °C; "
              f"Δ к Watts={item['ΔTоб,max к Watts, °C']:+.2f} °C")
    print(f'Сравнение корреляций: {output_dir}')

    print(f'Сохранён отчёт: {report_file}')
    for path in (graph_file, fuel_graph_file, diagnostic_graph_file,
                 sensitivity_graph_file, conductivity_graph_file,
                 hot_graph_file):
        print(f'Сохранены графики: {path}')


if __name__ == '__main__':
    main()
