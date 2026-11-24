import numpy as np
from physics.fuel_thermal import temperature_fuel


def write_report(rd, report_file, *, area, flow_cell, dh, dh_coolant, total_flow, flow_rod, mass_flux, n_equiv, peak_factor, pressure, rows, max_wall, max_ratio, hot_avg_linear, hot_mass_flux, hot_rows, hot_pressure):
    with report_file.open('w', encoding='utf-8') as output:
        def line(value=''):
            output.write(value + '\n')

        line('SUPERFR — СРЕДНИЙ КАНАЛ')
        line()
        line('ИСХОДНЫЕ ПАРАМЕТРЫ')
        line(f'Тепловая мощность: {rd.thermal_power_mw:.2f} МВт')
        line(f'Давление: {rd.reactor_pressure_mpa:.2f} МПа')
        line(f'Температура воды на входе: {rows[0]["Tbulk"]:.2f} °C')
        line(f'Температура воды на выходе: {rows[-1]["Tbulk"]:.2f} °C')
        line(f'Корреляция: Watts & Chou')
        line()
        line('ГЕОМЕТРИЯ И ТЕПЛОВОЙ БАЛАНС')
        line(
            f'Площадь активной зоны: {area:.5f} м²; объём: {area * rd.active_height_m:.5f} м³')
        line(
            f'Проходное сечение ячейки: {flow_cell * 1e6:.4f} мм²; гидравлический диаметр: {dh * 1e3:.4f} мм')
        line(
            f'Прирост энтальпии: {dh_coolant:.3f} кДж/кг; общий расход: {total_flow:.3f} кг/с')
        line(
            f'Расход на эквивалентную ячейку: {flow_rod * 1000:.3f} г/с; массовая скорость: {mass_flux:.3f} кг/(м²·с)')
        line(
            f'Эквивалентное число твэлов: {n_equiv:.3f}; на ТВС: {n_equiv / rd.total_tvs_count:.3f}')
        line(
            f'Мощность одной ячейки: {rd.avg_linear_heat_kw_m * rd.active_height_m:.3f} кВт; максимум линейной мощности: {rd.avg_linear_heat_kw_m * peak_factor:.3f} кВт/м')
        line()
        line('ГИДРАВЛИКА')
        line(f'Потери на трение: {pressure["fric"] / 1000:.3f} кПа')
        line(
            f'Гидростатическая составляющая: {pressure["grav"] / 1000:.3f} кПа')
        line(f'Потери на ускорение: {pressure["accel"] / 1000:.3f} кПа')
        line(
            f'Частичный перепад давления: {pressure["partial"] / 1000:.3f} кПа')
        if pressure['total'] is None:
            line('Местные сопротивления: —')
            line('Полный перепад давления: —')
        else:
            line(f'Местные сопротивления: {pressure["local"] / 1000:.3f} кПа')
            line(
                f'Полный перепад давления: {pressure["total"] / 1000:.3f} кПа')
        line()
        line(
            f'Параметры MOX: выгорание {rd.burnup_gwd_t:.2f} ГВт·сут/т; O/M={rd.oxygen_to_metal:.3f}; пористость={rd.fuel_porosity:.3f}')
        line(
            f'Профиль энерговыделения: нормированный косинус, {rd.axial_power_case}')
        line(
            f'Начальный диаметральный зазор: {rd.assumed_diametral_gap_m*1000:.3f} мм')
        line()
        line('ОСЕВЫЕ РАСПРЕДЕЛЕНИЯ')
        line(' z, м  T воды, °C  T обол., °C  qл, кВт/м  α, Вт/(м²·К)       Bu     q″/G, Дж/кг  T центра, °C')
        for r in rows:
            alpha_str = f'{r["alpha"]:11.1f}' if np.isfinite(
                r['alpha']) else '         — '
            line(f'{r["z"]:5.2f}  {r["Tbulk"]:10.2f}  {r["Twall"]:11.2f}  {r["ql"]:10.2f}  '
                 f'{alpha_str}  {r["Bu"]:9.2e}  {r["q_over_G"]:13.2f}  '
                 f'{r["Tcenter"]:13.2f}')
        line()
        line('МАКСИМАЛЬНЫЕ ЗНАЧЕНИЯ')
        line(f'Максимальная температура оболочки: {max_wall:.2f} °C')
        line(
            f'Максимальная температура центра: {max(r["Tcenter"] for r in rows):.2f} °C')
        line(f'Максимум q″/G: {max_ratio:.2f} Дж/кг')
        line()
        line('УСЛОВНЫЙ ГОРЯЧИЙ КАНАЛ')
        line(
            f'Максимальная линейная мощность: {rd.hot_peak_linear_kw_m:.3f} кВт/м.')
        line(
            f'Средняя по высоте линейная мощность горячего канала: {hot_avg_linear:.3f} кВт/м.')
        line(
            f'Отношение расходов горячей и средней ячейки: {rd.hot_flow_factor:.3f} (задано).')
        line(
            f'Массовая скорость горячего канала: {hot_mass_flux:.3f} кг/(м²·с).')
        line(f'Температура воды на выходе: {hot_rows[-1]["Tbulk"]:.2f} °C.')
        line(
            f'Максимальная температура оболочки: {max(r["Twall"] for r in hot_rows):.2f} °C.')
        line(
            f'Максимальная температура центра: {max(r["Tcenter"] for r in hot_rows):.2f} °C.')
        line(
            f'Максимум q″/G: {max(r["q_over_G"] for r in hot_rows):.2f} Дж/кг.')
        line(
            f'Частичный перепад давления: {hot_pressure["partial"]/1000:.3f} кПа.')
        line(' z, м  T воды, °C  T обол., °C  qл, кВт/м  α, Вт/(м²·К)  T центра, °C')
        for r in hot_rows:
            line(f'{r["z"]:5.2f}  {r["Tbulk"]:10.2f}  {r["Twall"]:11.2f}  '
                 f'{r["ql"]:10.2f}  {r["alpha"]:12.1f}  {r["Tcenter"]:13.2f}')
        line()
        line('ЧУВСТВИТЕЛЬНОСТЬ К ГАЗОВОМУ ЗАЗОРУ')
        peak = max(rows, key=lambda r: r['ql'])
        line(
            f'В сечении z={peak["z"]:.2f} м при принятом выгорании {rd.burnup_gwd_t:.2f} ГВт·сут/т:')
        vals = [(gap, temperature_fuel(rd, peak['Twall'], peak['ql']
                 * 1000, rd.burnup_gwd_t, gap)) for gap in rd.gap_scenarios_mm]
        line('; '.join(f'{gap:.2f} мм → {temp:.1f} °C' for gap, temp in vals))
