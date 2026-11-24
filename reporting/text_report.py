import numpy as np
from physics.fuel_thermal import temperature_fuel


def write_report(rd, report_file, *, area, flow_cell, dh, dh_coolant, total_flow, flow_rod, mass_flux, n_equiv, peak_factor, pressure, rows, max_wall, max_ratio, hot_avg_linear, hot_mass_flux, hot_rows, hot_pressure):
    with report_file.open('w', encoding='utf-8') as output:
        def line(value=''):
            output.write(value + '\n')

        line('ПРЕДВАРИТЕЛЬНЫЙ РАСЧЁТ SUPERFR (400 °C) — СРЕДНИЙ КАНАЛ')
        line('Расчёт не является проверкой максимальной температуры оболочки (MCST).')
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
        line('Эквивалентное число твэлов не является реальным конструктивным количеством.')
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
            line('Местные сопротивления: коэффициенты не заданы.')
            line('Полный перепад давления определить нельзя без местных сопротивлений.')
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
        line('ОЦЕНКА РЕЗУЛЬТАТОВ И ОГРАНИЧЕНИЯ')
        line(
            f'Максимальная температура оболочки среднего канала: {max_wall:.2f} °C.')
        line(
            f'Максимум q″/G: {max_ratio:.2f} Дж/кг; ориентир из приложения Деева: 600 Дж/кг.')
        if max_ratio > 600:
            line(
                'ВНИМАНИЕ: ориентир q″/G превышен; отсутствие ухудшения теплоотдачи не доказано.')
        else:
            line(
                'Ориентир q″/G не превышен, но это не доказывает отсутствие ухудшения теплоотдачи.')
        line('Теплопроводность MOX: Duriez/Modified NFI, PNNL-29728, формулы (2-3), (2-4).')
        line('Температура центра вычисляется интегрированием теплопроводности по температуре.')
        line('В сценариях используется постоянный гелиевый зазор; контакт топлива с оболочкой не моделируется.')
        line('Зазор 0,20 мм взят из другого проекта; свойства Zry и Cr сохранены из исходной модели.')
        line('Корреляция Watts & Chou перенесена с трубного канала на стержневую решётку по гидравлическому диаметру.')
        line('Осевой профиль: нормированный косинус, среднее по длине равно единице.')
        line('Форма косинуса является расчётным допущением, а не профилем Muramoto.')
        line('Нулевое выгорание топлива — отдельно принятое допущение для расчёта свойств MOX.')
        line('Модель относится к среднему каналу; по ней нельзя оценивать MCST наиболее нагруженного твэла.')
        line('Графики и отчёт сохранены в папке superFR_results_corrected.')
        line()
        line('УСЛОВНЫЙ ГОРЯЧИЙ КАНАЛ — ЗАДАННЫЙ ПИК 37,5 КВТ/М')
        line('37,5 кВт/м — опубликованный пик нагруженного твэла в истории облучения, не BOEC.')
        line('Для сопоставления использована та же косинусная форма с масштабированием мощности.')
        line(
            f'Максимальная линейная мощность: {rd.hot_peak_linear_kw_m:.3f} кВт/м.')
        line(
            f'Средняя по высоте линейная мощность горячего канала: {hot_avg_linear:.3f} кВт/м.')
        line(
            f'Отношение расходов горячей и средней ячейки: {rd.hot_flow_factor:.3f} (допущение).')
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
        line('Этот сценарий не является вычислением действительной MCST активной зоны.')
        line('Реальные расход и распределение мощности горячей ТВС из статьи не восстановлены.')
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
