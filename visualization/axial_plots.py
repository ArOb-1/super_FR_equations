import numpy as np
from matplotlib import rcParams
import matplotlib.pyplot as plt
from physics.materials import k_mox
from physics.fuel_thermal import temperature_fuel


def plot_baseline(rd, rows, hot_rows, *, graph_file, fuel_graph_file, diagnostic_graph_file, sensitivity_graph_file, conductivity_graph_file, hot_graph_file):
    rcParams['font.family'] = 'DejaVu Sans'
    rcParams['lines.linewidth'] = 1.15
    rcParams['lines.markersize'] = 3.5
    rcParams['lines.markeredgewidth'] = 0.7
    rcParams['grid.linewidth'] = 0.5
    rcParams['axes.linewidth'] = 0.8

    def style_axes(axes):
        for axis in np.ravel(axes):
            axis.set_xlabel('Высота активной зоны, м')
            axis.grid(True, alpha=0.35)

    z = np.array([r['z'] for r in rows])
    t_water = np.array([r['Tbulk'] for r in rows])
    t_clad = np.array([r['Twall'] for r in rows])
    t_fuel = np.array([r['Tcenter'] for r in rows])
    q_linear = np.array([r['ql'] for r in rows])
    q_flux = np.array([r['qflux'] for r in rows]) / 1000
    alpha = np.array([r['alpha'] for r in rows])
    ratio = np.array([r['q_over_G'] for r in rows])

    # Общие теплогидравлические характеристики среднего канала.
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    ax[0, 0].plot(z, [r['h'] for r in rows])
    ax[0, 0].set_title('Энтальпия теплоносителя')
    ax[0, 0].set_ylabel('Энтальпия, кДж/кг')

    ax[0, 1].plot(z, [r['rho'] for r in rows])
    ax[0, 1].set_title('Плотность теплоносителя')
    ax[0, 1].set_ylabel('Плотность, кг/м³')

    ax[1, 0].plot(z, t_clad, label='Оболочка')
    ax[1, 0].plot(z, t_water, '--', label='Теплоноситель')
    ax[1, 0].set_title('Температура воды и оболочки')
    ax[1, 0].set_ylabel('Температура, °C')
    ax[1, 0].legend()

    ax[1, 1].plot(z, ratio, label='Расчёт')
    ax[1, 1].axhline(600, linestyle='--', label='Ориентир Деева: 600 Дж/кг')
    ax[1, 1].set_title('Отношение теплового потока к массовой скорости')
    ax[1, 1].set_ylabel('q″/G, Дж/кг')
    ax[1, 1].legend()

    style_axes(ax)
    fig.tight_layout()
    fig.savefig(graph_file, dpi=170)
    plt.close(fig)

    # Центр топлива существенно горячее оболочки: показываем оба масштаба.
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
    ax[0].plot(z, t_fuel, color='tab:red', marker='o', label='Центр топлива')
    ax[0].set_title('Температура центра топлива')
    ax[0].set_ylabel('Температура, °C')
    ax[0].legend(loc='best')

    ax[1].plot(z, t_clad, color='tab:blue', marker='o', label='Оболочка')
    ax[1].plot(z, t_water, color='tab:cyan',
               linestyle='--', label='Теплоноситель')
    ax[1].set_ylabel('Температура воды и оболочки, °C', color='tab:blue')
    ax[1].set_title('Центр топлива, оболочка и теплоноситель')
    second = ax[1].twinx()
    second.plot(z, t_fuel, color='tab:red', linestyle='-.', marker='s',
                label='Центр топлива')
    second.set_ylabel('Температура центра топлива, °C', color='tab:red')
    lines_l, labels_l = ax[1].get_legend_handles_labels()
    lines_r, labels_r = second.get_legend_handles_labels()
    ax[1].legend(lines_l + lines_r, labels_l +
                 labels_r, loc='upper left', fontsize=8)

    style_axes(ax)
    fig.tight_layout()
    fig.savefig(fuel_graph_file, dpi=170)
    plt.close(fig)

    # Диагностика: нагрузка, теплообмен и температурный напор.
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    ax[0, 0].plot(z, q_linear, label='Нормированный косинус')
    ax[0, 0].axhline(rd.avg_linear_heat_kw_m, linestyle='--',
                     label='Средняя линейная мощность')
    ax[0, 0].set_title('Осевое распределение энерговыделения')
    ax[0, 0].set_ylabel('Линейная мощность, кВт/м')
    ax[0, 0].legend()

    ax[0, 1].plot(z, q_flux, marker='o')
    ax[0, 1].set_title('Плотность теплового потока')
    ax[0, 1].set_ylabel('Тепловой поток, кВт/м²')

    ax[1, 0].plot(z, alpha, marker='o')
    ax[1, 0].set_title('Коэффициент теплоотдачи по Watts & Chou')
    ax[1, 0].set_ylabel('Коэффициент теплоотдачи, Вт/(м²·К)')

    ax[1, 1].plot(z, t_clad-t_water, marker='o')
    ax[1, 1].set_title('Температурный напор оболочка — вода')
    ax[1, 1].set_ylabel('Температурный напор, °C')
    style_axes(ax)
    fig.tight_layout()
    fig.savefig(diagnostic_graph_file, dpi=170)
    plt.close(fig)

    # Проверяем чувствительность к газовому зазору при фиксированном выгорании.
    peak_row = max(rows, key=lambda r: r['ql'])
    gaps = np.array(rd.gap_scenarios_mm)
    fig, ax = plt.subplots(figsize=(9, 5.7))
    temperatures = [temperature_fuel(rd, peak_row['Twall'],
                    peak_row['ql']*1000, rd.burnup_gwd_t, gap) for gap in gaps]
    ax.plot(gaps, temperatures, marker='o', label='Температура центра топлива')
    ax.axvline(rd.assumed_diametral_gap_m*1000, linestyle='--', color='gray',
               label='Принятый начальный зазор')
    ax.set_xlabel('Диаметральный газовый зазор, мм')
    ax.set_ylabel('Температура центра топлива, °C')
    ax.set_title(
        f'Влияние газового зазора при z={peak_row["z"]:.2f} м (косинус)')
    ax.grid(True, alpha=0.35)
    ax.legend()
    fig.tight_layout()
    fig.savefig(sensitivity_graph_file, dpi=170)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5.7))
    temperatures = np.linspace(600, 2500, 140)
    k_values = [k_mox(t, rd.burnup_gwd_t, rd.oxygen_to_metal, rd.fuel_porosity)
                for t in temperatures]
    ax.plot(temperatures, k_values, label='Принятое выгорание')
    ax.set_xlabel('Температура топлива, °C')
    ax.set_ylabel('Теплопроводность MOX, Вт/(м·К)')
    ax.set_title('Температурная зависимость теплопроводности MOX')
    ax.grid(True, alpha=0.35)
    ax.legend()
    fig.tight_layout()
    fig.savefig(conductivity_graph_file, dpi=170)
    plt.close(fig)

    # Сравниваем одинаковые осевые позиции двух моделей каналов.
    hot_z = np.array([r['z'] for r in hot_rows])
    hot_t_water = np.array([r['Tbulk'] for r in hot_rows])
    hot_t_clad = np.array([r['Twall'] for r in hot_rows])
    hot_t_fuel = np.array([r['Tcenter'] for r in hot_rows])
    hot_ql = np.array([r['ql'] for r in hot_rows])
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    ax[0, 0].plot(z, q_linear, label='Средний')
    ax[0, 0].plot(hot_z, hot_ql, label='Горячий сценарий')
    ax[0, 0].set_title('Линейная мощность')
    ax[0, 0].set_ylabel('кВт/м')
    ax[0, 1].plot(z, t_water, label='Средний')
    ax[0, 1].plot(hot_z, hot_t_water, label='Горячий сценарий')
    ax[0, 1].set_title('Температура теплоносителя')
    ax[0, 1].set_ylabel('°C')
    ax[1, 0].plot(z, t_clad, label='Средний')
    ax[1, 0].plot(hot_z, hot_t_clad, label='Горячий сценарий')
    ax[1, 0].set_title('Температура оболочки')
    ax[1, 0].set_ylabel('°C')
    ax[1, 1].plot(z, t_fuel, label='Средний')
    ax[1, 1].plot(hot_z, hot_t_fuel, label='Горячий сценарий')
    ax[1, 1].set_title('Температура центра топлива')
    ax[1, 1].set_ylabel('°C')
    style_axes(ax)
    for axis in ax.ravel():
        axis.legend(fontsize=8)
    fig.suptitle('Средний канал и условный горячий сценарий (37,5 кВт/м)')
    fig.tight_layout()
    fig.savefig(hot_graph_file, dpi=170)
    plt.close(fig)
