import numpy as np
from physics.heat_transfer import CORRELATIONS
from solvers.channel import heat_transfer
from reporting.correlation_report import write_correlation_reports
from visualization.correlation_plots import plot_correlations


def compare_correlations(rd, flow_cell, dh, h_in, flow_rod, hot_flow_rod,
                         hot_avg_linear, output_dir):
    """Независимый прогон двух каналов для каждой корреляции при одинаковых входных данных."""
    methods = tuple(CORRELATIONS)
    cases = (
        ('Средний канал', flow_rod, rd.avg_linear_heat_kw_m),
        ('Энергонапряжённый твэл', hot_flow_rod, hot_avg_linear),
    )
    results = {}
    summary = []
    for case_name, mass_flow, mean_ql in cases:
        for method in methods:
            rows, mass_flux = heat_transfer(
                rd, flow_cell, dh, h_in, mass_flow,
                avg_linear_kw_m=mean_ql, correlation=method)
            results[(case_name, method)] = rows
            heated = [r for r in rows if np.isfinite(r['alpha'])]
            max_wall = max(rows, key=lambda r: r['Twall'])
            max_fuel = max(rows, key=lambda r: r['Tcenter'])
            summary.append({
                'Канал': case_name,
                'Корреляция': method,
                'Макс. температура оболочки, °C': round(max_wall['Twall'], 2),
                'z максимума оболочки, м': round(max_wall['z'], 3),
                'Макс. температура топлива, °C': round(max_fuel['Tcenter'], 2),
                'z максимума топлива, м': round(max_fuel['z'], 3),
                'Выходная температура воды, °C': round(rows[-1]['Tbulk'], 2),
                'Мин. α, Вт/(м² К)': round(min(r['alpha'] for r in heated), 1),
                'Макс. α, Вт/(м² К)': round(max(r['alpha'] for r in heated), 1),
                'Макс. q″/G, Дж/кг': round(max(r['q_over_G'] for r in rows), 2),
            })
    ref = {(r['Канал'], r['Корреляция']): r for r in summary}
    for item in summary:
        base = ref[(item['Канал'], 'Watts & Chou')]
        item['ΔTоб,max к Watts, °C'] = round(
            item['Макс. температура оболочки, °C'] -
            base['Макс. температура оболочки, °C'], 2)
        item['ΔTц,max к Watts, °C'] = round(
            item['Макс. температура топлива, °C'] -
            base['Макс. температура топлива, °C'], 2)

    (output_dir / 'csv').mkdir(parents=True, exist_ok=True)
    plots_dir = output_dir / 'plots' / 'correlations'
    plots_dir.mkdir(parents=True, exist_ok=True)
    write_correlation_reports(results, summary, output_dir)
    plot_correlations(cases, methods, results, plots_dir)
    return summary, results
