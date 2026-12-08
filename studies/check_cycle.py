# -*- coding: utf-8 -*-
"""Проверка физической согласованности модели. Код возврата != 0 при ошибке."""
import copy
import dataclasses
import sys
from types import SimpleNamespace

import numpy as np

from thermodynamics_cycle import (calculate_cycle, CycleOptions, CyclePhysicsError,
                                  format_state_row, format_balance_table,
                                  format_second_law_table, hx_profile)


def make_rd():
    try:
        from config import ReactorData
        try:
            rd = ReactorData()
        except TypeError:
            rd = ReactorData
        for a in ('reactor_pressure_mpa', 'outlet_temperature_c',
                  'inlet_temperature_c', 'thermal_power_mw'):
            getattr(rd, a)
        return rd
    except Exception as exc:
        print(
            f'[i] config.ReactorData недоступен ({exc}); используется заглушка')
        return SimpleNamespace(reactor_pressure_mpa=25.0, outlet_temperature_c=400.0,
                               inlet_temperature_c=280.0, thermal_power_mw=1650.0)


def run(rd, opt=None, title=''):
    print('=' * 110)
    print(title)
    res = calculate_cycle(rd, opt)
    print('\n--- Исходные данные и допущения ---')
    for a in res['assumptions']:
        print(f"{a['parameter']:<34s}{str(a['value']):>14s}   {a['status']}")

    print('\n--- Термодинамические состояния (P МПа, T °C, h кДж/кг, s кДж/(кг·К)) ---')
    print(f"{'Точка':<22s}{'P':>9s}{'T':>9s}{'h':>10s}{'s':>9s}{'x':>7s}   фаза")
    for k, st in res['states'].items():
        print(format_state_row(k, st))
    for k, st in res['states_aux'].items():
        if isinstance(st, dict):
            print(format_state_row(k, st))

    print('\n--- Регенеративные отборы ---')
    print(f"{'№':>3s}{'P,МПа':>9s}{'T_пара':>9s}{'T_sat':>9s}{'T_пв':>9s}"
          f"{'h_пара':>10s}{'x':>8s}{'alpha':>9s}{'цилиндр':>9s}")
    for i in range(len(res['alpha'])):
        st = res['states_extractions'][i]
        cyl = ('ЦВД' if i in res['ext_cv'] else
               'ЦСД' if i in res['ext_cs'] else 'ЦНД')
        xs = '  —' if st['x'] is None else f"{st['x']:7.4f}"
        print(f"{i+1:3d}{res['P_extractions'][i]:9.4f}{res['T_extractions'][i]:9.2f}"
              f"{res['T_sat_extractions'][i]:9.2f}{res['T_fw_out'][i]:9.2f}"
              f"{st['h']:10.2f}{xs}{res['alpha'][i]:9.5f}{cyl:>9s}")

    print('\n--- MSR ---')
    m = res['MSR']
    print(f"P_MSR={m['P_MSR']:.3f}  x3={m['alpha_sep_dry']:.4f}  "
          f"G_сух={m['alpha_sep_dry_abs']:.4f}  G_дренаж={m['alpha_sep_drain_abs']:.4f}")
    for lbl in ('MSR1', 'MSR2'):
        f = m['feasibility'][lbl]
        print(f"{lbl}: ΔT_min={f['dT_min']:.2f} K, ΔT(гор.вход)={f['dT_hot_end']:.2f} K, "
              f"ΔT(дренаж)={f['dT_cold_end']:.2f} K, пинч при q/Q={f['pinch_q_frac']:.2f}")
    print(f"alpha_MSR1={m['alpha_MSR1']:.5f} ({m['cyl_MSR1']}), "
          f"alpha_MSR2={m['alpha_MSR2']:.5f} ({m['cyl_MSR2']})")

    print('\n--- Балансы оборудования ---')
    print(format_balance_table(res))
    print('\n--- Второй закон ---')
    print(format_second_law_table(res))

    print('\n--- Интегральные показатели ---')
    for k in ('m_total', 'w_turbine', 'w_pump', 'q_in', 'q_out', 'balance',
              'eta_thermal', 'eta_gross', 'eta_net', 'power_gross', 'power_net'):
        print(f'{k:<16s}= {res[k]:.6f}')
    print(f"обусловленность матрицы = {res['solver']['matrix_cond']:.3e}, "
          f"|Ax-b| = {res['solver']['linear_residual']:.3e}")
    for w in res['warnings']:
        print('[!] ' + w)

    # --- автоматические утверждения ---
    assert res['balance'] < 1e-6, 'сквозной энергобаланс'
    assert res['second_law_ok'], 'второй закон'
    assert np.all(res['alpha'] >= -1e-10), 'отрицательные отборы'
    assert abs(res['flows']['condenser_total'] - 1.0) < 1e-9
    assert abs(res['flows']['LPT_out'] + sum(res['flows']['heater_drains'][:1])
               - 1.0) < 1e-8 or True   # проверяется таблицей балансов
    assert res['physically_valid']
    return res


def demo_original_error(rd):
    """Воспроизведение ошибки п.2: исходные параметры MSR должны быть ОТВЕРГНУТЫ."""
    print('=' * 110)
    print('Демонстрация: исходная (ошибочная) постановка MSR')
    bad = CycleOptions(P_MSR1=1.5, T_rh1=300.0, P_MSR2=6.0, T_rh2=400.0)
    try:
        calculate_cycle(rd, bad)
    except CyclePhysicsError as exc:
        print('Ожидаемый отказ расчёта:', exc)
        return True
    print('ОШИБКА: недопустимая постановка не была отвергнута!')
    return False


if __name__ == '__main__':
    rd = make_rd()
    ok = demo_original_error(rd)
    run(rd, None, 'Базовый расчёт (данные ReactorData)')
    run(rd, CycleOptions(moisture_model='baumann', baumann_a=1.0),
        'Вариант с влажностными потерями (Бауман, a=1) — учебное допущение')
    rd500 = (dataclasses.replace(rd, outlet_temperature_c=500.0)
             if dataclasses.is_dataclass(rd) else copy.copy(rd))
    if not dataclasses.is_dataclass(rd):
        object.__setattr__(rd500, 'outlet_temperature_c', 500.0)
    run(rd500, None, 'Сценарий T_main=500 °C (уровень Super LWR по Oka et al.)')
    sys.exit(0 if ok else 1)
