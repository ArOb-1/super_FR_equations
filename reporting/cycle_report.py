from __future__ import annotations

import json
import math
from dataclasses import asdict, is_dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

# --- пути к результатам ------------------------------------------------------
try:
    from output_paths import RESULTS_DIR, CSV_DIR, create_output_directories
except ImportError:                                   # запуск из подпакета
    try:
        from ..output_paths import (RESULTS_DIR, CSV_DIR,
                                    create_output_directories)
    except ImportError:                               # автономный режим
        RESULTS_DIR = Path.cwd() / 'superFR_results'
        CSV_DIR = RESULTS_DIR / 'csv'

        def create_output_directories():
            for d in (RESULTS_DIR, CSV_DIR):
                d.mkdir(parents=True, exist_ok=True)
            return RESULTS_DIR

CSV_SEP = ';'
CSV_ENCODING = 'utf-8-sig'      # корректно открывается в Excel с кириллицей
DASH = '—'


# =============================================================================
# ВСПОМОГАТЕЛЬНЫЕ
# =============================================================================
def _f(v) -> Optional[float]:
    """float или None (для None / nan / inf / нечисловых)."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return None if (math.isnan(f) or math.isinf(f)) else f


def _r(v, nd: int):
    f = _f(v)
    return DASH if f is None else round(f, nd)


def _fmt_x(x, nd: int = 4):
    """Сухость: число только для двухфазной области, иначе прочерк."""
    f = _f(x)
    return DASH if f is None else round(f, nd)


def _phase(st: dict) -> str:
    return st.get('phase', DASH)


def _show(df: pd.DataFrame, emit) -> None:
    if df is None or df.empty:
        emit('   (нет данных)')
        return
    emit(df.to_string(index=False, float_format=lambda v: f'{v:.6g}'))


def _save_csv(df: pd.DataFrame, name: str, saved: Dict[str, str]) -> None:
    if df is None or df.empty:
        return
    path = CSV_DIR / f'{name}.csv'
    df.to_csv(path, index=False, sep=CSV_SEP, encoding=CSV_ENCODING)
    saved[name] = str(path)


def _jsonable(obj):
    if is_dataclass(obj):
        return _jsonable(asdict(obj))
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _jsonable(obj.tolist())
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        return _f(obj)
    if isinstance(obj, Path):
        return str(obj)
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


# =============================================================================
# ТАБЛИЦЫ
# =============================================================================
def _df_states(res) -> pd.DataFrame:
    rows = []
    for key, st in res.get('states', {}).items():
        rows.append({'Точка': key,
                     'P, МПа': _r(st['P'], 4),
                     'T, °C': _r(st['T'], 2),
                     'h, кДж/кг': _r(st['h'], 2),
                     's, кДж/(кг·К)': _r(st['s'], 4),
                     'Сухость (x)': _fmt_x(st.get('x')),
                     'Фаза': _phase(st)})
    aux = res.get('states_aux', {})
    for key, st in aux.items():
        if isinstance(st, dict) and 'h' in st:
            rows.append({'Точка': key,
                         'P, МПа': _r(st['P'], 4),
                         'T, °C': _r(st['T'], 2),
                         'h, кДж/кг': _r(st['h'], 2),
                         's, кДж/(кг·К)': _r(st['s'], 4),
                         'Сухость (x)': _fmt_x(st.get('x')),
                         'Фаза': _phase(st)})
    return pd.DataFrame(rows)


def _df_extractions(res) -> pd.DataFrame:
    opt = res.get('options')
    n_lp = int(getattr(opt, 'n_lp', 4)) if opt is not None else 4
    ext_cv = set(res.get('ext_cv', []))
    ext_cs = set(res.get('ext_cs', []))
    D = _f(res.get('m_total')) or 0.0
    T_sat = res.get('T_sat_extractions', [None] * 64)
    T_fw = res.get('T_fw_out', [None] * 64)
    h_dr = res.get('h_drain', [None] * 64)

    rows = []
    for i, (P, T, st, a) in enumerate(zip(res.get('P_extractions', []),
                                          res.get('T_extractions', []),
                                          res.get('states_extractions', []),
                                          res.get('alpha', []))):
        cyl = 'ЦВД' if i in ext_cv else ('ЦСД' if i in ext_cs else 'ЦНД')
        rows.append({'№': i + 1,
                     'Тип': 'ПНД' if i < n_lp else 'ПВД',
                     'Отбор из': cyl,
                     'P, МПа': _r(P, 4),
                     'T пара, °C': _r(T, 2),
                     'T насыщ., °C': _r(T_sat[i], 2),
                     'T пв вых., °C': _r(T_fw[i], 2),
                     'h пара, кДж/кг': _r(st['h'], 2),
                     'x': _fmt_x(st.get('x')),
                     'Фаза': _phase(st),
                     'h дренажа, кДж/кг': _r(h_dr[i], 2),
                     'α, %': _r(_f(a) * 100 if _f(a) is not None else None, 3),
                     'G, кг/с': _r(_f(a) * D if _f(a) is not None else None, 3)})
    return pd.DataFrame(rows)


def _df_msr(res) -> pd.DataFrame:
    m = res.get('MSR', {})
    D = _f(res.get('m_total')) or 0.0
    names = {
        'P_MSR': ('Давление сепарации/перегрева', 'МПа'),
        'P_MSR1': ('P греющего отбора ПП-1', 'МПа'),
        'P_MSR2': ('P греющего отбора ПП-2', 'МПа'),
        'cyl_MSR1': ('Цилиндр отбора ПП-1', ''),
        'cyl_MSR2': ('Цилиндр отбора ПП-2', ''),
        'T_after_1st': ('T после 1-й ступени', '°C'),
        'T_after_2nd': ('T после 2-й ступени (вход ЦНД)', '°C'),
        'alpha_sep_dry': ('Степень сухости x3 (свойство)', '-'),
        'alpha_sep_drain': ('Доля влаги (1-x3)', '-'),
        'alpha_sep_dry_abs': ('G сухого пара (от 1 кг)', 'кг/кг'),
        'alpha_sep_drain_abs': ('G дренажа сепаратора (от 1 кг)', 'кг/кг'),
        'alpha_MSR1': ('α отбора ПП-1 (от 1 кг)', 'кг/кг'),
        'alpha_MSR2': ('α отбора ПП-2 (от 1 кг)', 'кг/кг'),
        'h_sep_drain': ('h дренажа сепаратора', 'кДж/кг'),
        'h_drain_MSR1': ('h дренажа ПП-1', 'кДж/кг'),
        'h_drain_MSR2': ('h дренажа ПП-2', 'кДж/кг'),
    }
    rows = []
    for k, (title, unit) in names.items():
        if k not in m:
            continue
        v = m[k]
        rows.append({'Параметр': title,
                     'Значение': v if isinstance(v, str) else _r(v, 5),
                     'Ед.': unit,
                     'кг/с': _r(_f(v) * D, 3) if unit == 'кг/кг' else DASH})
    return pd.DataFrame(rows)


def _df_msr_feasibility(res) -> pd.DataFrame:
    feas = res.get('msr_feasibility') or res.get(
        'MSR', {}).get('feasibility') or {}
    rows = []
    for lbl, f in feas.items():
        rows.append({'Ступень': lbl,
                     'ΔT_min, K': _r(f.get('dT_min'), 2),
                     'ΔT гор. конец, K': _r(f.get('dT_hot_end'), 2),
                     'ΔT конец дренажа, K': _r(f.get('dT_cold_end'), 2),
                     'Пинч при q/Q': _r(f.get('pinch_q_frac'), 2),
                     'G_хол/G_гор': _r(f.get('G_cold_over_G_hot'), 3),
                     'Физически возможен': 'да' if f.get('feasible') else 'НЕТ',
                     'ΔT допустим': 'да' if f.get('acceptable') else 'НЕТ'})
    return pd.DataFrame(rows)


def _balance_dicts(res) -> List[dict]:
    out = []
    for b in res.get('balances', []):
        out.append(asdict(b) if is_dataclass(b) else dict(b))
    return out


def _df_balances(res) -> pd.DataFrame:
    rows = []
    for b in _balance_dicts(res):
        rows.append({'Элемент': b.get('name', ''),
                     'm_in, кг/кг': _r(b.get('m_in'), 6),
                     'm_out, кг/кг': _r(b.get('m_out'), 6),
                     'H_in, кДж/кг': _r(b.get('H_in'), 3),
                     'H_out, кДж/кг': _r(b.get('H_out'), 3),
                     'Q, кДж/кг': _r(b.get('Q'), 3),
                     'W, кДж/кг': _r(b.get('W'), 3),
                     'Δm': b.get('dm'),
                     'ΔE': b.get('dE'),
                     'σ, кДж/(кг·К)': _r(b.get('sigma'), 6),
                     'Масса': 'OK' if b.get('mass_ok') else 'НЕТ',
                     'Энергия': 'OK' if b.get('energy_ok') else 'НЕТ',
                     'II закон': ('OK' if b.get('entropy_ok') else 'НЕТ')
                     if _f(b.get('sigma')) is not None else 'не оцен.',
                     'Примечание': b.get('note', '')})
    return pd.DataFrame(rows)


def _df_second_law(res) -> pd.DataFrame:
    rows = []
    for b in _balance_dicts(res):
        s = _f(b.get('sigma'))
        rows.append({'Элемент': b.get('name', ''),
                     'σ, кДж/(кг·К)': DASH if s is None else round(s, 6),
                     'Вердикт': ('не оценивается' if s is None
                                 else ('OK' if b.get('entropy_ok') else 'НАРУШЕНИЕ')),
                     'Примечание': b.get('note', '')})
    return pd.DataFrame(rows)


def _df_flows(res) -> pd.DataFrame:
    D = _f(res.get('m_total')) or 0.0
    titles = {'HPT_in': 'Вход ЦВД', 'HPT_out': 'Выход ЦВД',
              'IPT_in': 'Вход ЦСД', 'IPT_out': 'Выход ЦСД',
              'sep_in': 'Вход сепаратора', 'sep_dry': 'Сухой пар после сепаратора',
              'sep_drain': 'Дренаж сепаратора', 'LPT_in': 'Вход ЦНД',
              'LPT_out': 'Выхлоп ЦНД в конденсатор',
              'condenser_total': 'Всего в конденсатор'}
    rows = []
    for k, v in res.get('flows', {}).items():
        if k == 'heater_drains':
            for i, g in enumerate(v):
                rows.append({'Поток': f'Дренаж подогревателя {i+1}',
                             'Доля от 1 кг': _r(g, 6), 'кг/с': _r(_f(g)*D, 3)})
        else:
            rows.append({'Поток': titles.get(k, k),
                         'Доля от 1 кг': _r(v, 6), 'кг/с': _r(_f(v)*D, 3)})
    return pd.DataFrame(rows)


def _df_feedwater(res) -> pd.DataFrame:
    aux = res.get('states_aux', {})
    fw_in, fw_out = aux.get('fw_in'), aux.get('fw_out')
    if not fw_in or not fw_out:
        return pd.DataFrame()
    opt = res.get('options')
    n_lp = int(getattr(opt, 'n_lp', 4)) if opt is not None else 4
    rows = []
    for i, (a, b) in enumerate(zip(fw_in, fw_out)):
        rows.append({'Подогреватель': f'{"ПНД" if i < n_lp else "ПВД"}-{i+1}',
                     'P воды, МПа': _r(b['P'], 3),
                     'T вх., °C': _r(a['T'], 2), 'T вых., °C': _r(b['T'], 2),
                     'h вх., кДж/кг': _r(a['h'], 2),
                     'h вых., кДж/кг': _r(b['h'], 2),
                     'Δh, кДж/кг': _r(b['h'] - a['h'], 2)})
    return pd.DataFrame(rows)


def _df_assumptions(res) -> pd.DataFrame:
    rows = [{'Параметр': a.get('parameter'), 'Значение': a.get('value'),
             'Статус': a.get('status')} for a in res.get('assumptions', [])]
    return pd.DataFrame(rows)


def _df_summary(res) -> pd.DataFrame:
    D = _f(res.get('m_total')) or 0.0
    pw = res.get('powers', {})
    sv = res.get('solver', {})
    items = [
        ('Массовый расход теплоносителя', res.get('m_total'), 'кг/с'),
        ('Работа ЦВД', res.get('W_HPT'), 'кДж/кг'),
        ('Работа ЦСД', res.get('W_IPT'), 'кДж/кг'),
        ('Работа ЦНД', res.get('W_LPT'), 'кДж/кг'),
        ('Удельная работа турбины', res.get('w_turbine'), 'кДж/кг'),
        ('Работа КН', res.get('w_pump_cn'), 'кДж/кг'),
        ('Работа ПН', res.get('w_pump_pn'), 'кДж/кг'),
        ('Удельная работа насосов', res.get('w_pump'), 'кДж/кг'),
        ('Подвод теплоты q_in', res.get('q_in'), 'кДж/кг'),
        ('Отвод теплоты q_out', res.get('q_out'), 'кДж/кг'),
        ('Термический КПД', _f(res.get('eta_thermal'))*100
         if _f(res.get('eta_thermal')) is not None else None, '%'),
        ('КПД брутто', _f(res.get('eta_gross'))*100
         if _f(res.get('eta_gross')) is not None else None, '%'),
        ('КПД нетто', _f(res.get('eta_net'))*100
         if _f(res.get('eta_net')) is not None else None, '%'),
        ('Мощность брутто', res.get('power_gross'), 'МВт'),
        ('Мощность насосов (эл.)', pw.get('pump_electric_MW'), 'МВт'),
        ('Прочие СН', pw.get('aux_other_MW'), 'МВт'),
        ('Мощность нетто', res.get('power_net'), 'МВт'),
        ('Невязка энергобаланса', res.get('balance'), '%'),
        ('Σσ элементов', res.get('ds_total'), 'кДж/(кг·К)'),
        ('Обусловленность матрицы', sv.get('matrix_cond'), '-'),
        ('Невязка линейной системы', sv.get('linear_residual'), '-'),
    ]
    return pd.DataFrame([{'Показатель': n, 'Значение': _r(v, 6), 'Ед.': u}
                         for n, v, u in items])


# =============================================================================
# ОСНОВНАЯ ФУНКЦИЯ
# =============================================================================
def generate_cycle_report(results: Dict[str, Any],
                          save: bool = True,
                          tag: str = 'cycle',
                          verbose: bool = True) -> Dict[str, Any]:
    """Печать отчёта и сохранение всех результатов в superFR_results.

    save=False  — только печать; tag — префикс имён файлов (для вариантов).
    Возвращает {'tables': {...}, 'paths': {...}}.
    """
    create_output_directories()
    lines: List[str] = []

    def emit(text: str = '') -> None:
        lines.append(str(text))
        if verbose:
            print(text)

    def section(title: str) -> None:
        emit('')
        emit(title)
        emit('-' * max(60, len(title)))

    emit('=' * 100)
    emit('ОТЧЁТ ПО ТЕПЛОФИЗИЧЕСКОМУ РАСЧЁТУ ЦИКЛА SuperFR')
    emit(f'Дата формирования: {datetime.now():%Y-%m-%d %H:%M:%S}')
    emit('=' * 100)

    if results.get('physically_valid') is False:
        emit('')
        emit('!!! ВНИМАНИЕ: модель отметила физическую несогласованность.')
        emit('!!! Результаты НЕ могут использоваться как достоверные.')

    tables: Dict[str, pd.DataFrame] = {
        f'{tag}_states': _df_states(results),
        f'{tag}_extractions': _df_extractions(results),
        f'{tag}_msr': _df_msr(results),
        f'{tag}_msr_feasibility': _df_msr_feasibility(results),
        f'{tag}_flows': _df_flows(results),
        f'{tag}_feedwater': _df_feedwater(results),
        f'{tag}_balances': _df_balances(results),
        f'{tag}_second_law': _df_second_law(results),
        f'{tag}_assumptions': _df_assumptions(results),
        f'{tag}_summary': _df_summary(results),
    }

    section('1. Параметры рабочего тела в характерных точках')
    _show(tables[f'{tag}_states'], emit)
    emit('Примечание: x определена только в двухфазной области; '
         f'«{DASH}» — однофазное состояние.')

    section('2. Параметры регенеративных отборов')
    _show(tables[f'{tag}_extractions'], emit)
    emit('Примечание: «T пара» — температура отбираемого пара; '
         '«T пв вых.» — температура питательной воды на выходе подогревателя.')

    section('3. Сепаратор и промежуточный перегрев (MSR)')
    _show(tables[f'{tag}_msr'], emit)
    emit('')
    emit('Проверка достижимости теплообмена (профиль ΔT по длине, контрпоток):')
    _show(tables[f'{tag}_msr_feasibility'], emit)

    section('4. Материальные потоки схемы (нормировка на 1 кг свежего пара)')
    _show(tables[f'{tag}_flows'], emit)

    section('5. Лестница регенеративного подогрева питательной воды')
    _show(tables[f'{tag}_feedwater'], emit)

    section('6. Материальные и энергетические балансы оборудования')
    _show(tables[f'{tag}_balances'], emit)

    section('7. Проверка второго закона термодинамики по элементам')
    _show(tables[f'{tag}_second_law'], emit)
    emit('')
    emit(f"Σσ = {results.get('ds_total', float('nan')):.6f} кДж/(кг·К); "
         f"вердикт: {'ВЫПОЛНЕН' if results.get('second_law_ok') else 'НАРУШЕН'}")

    section('8. Энергетические характеристики')
    _show(tables[f'{tag}_summary'], emit)
    emit('')
    emit('Определения КПД:')
    emit('  η_терм   = (w_турб − w_насосов) / q_in            — по работе на валу;')
    emit('  η_брутто = w_турб·η_мех·η_ген / q_in              — на клеммах генератора;')
    emit('  η_нетто  = η_брутто − w_нас/(η_дв·q_in) − k_СН·η_брутто.')
    emit('Насосы учтены один раз (электропривод), двойного учёта нет.')

    section('9. Исходные данные и допущения')
    _show(tables[f'{tag}_assumptions'], emit)

    warns = results.get('warnings', [])
    section('10. Предупреждения и замечания по физической реализуемости')
    if warns:
        for w in warns:
            emit('  [!] ' + str(w))
    else:
        emit('  нет')

    # ---------------- сохранение ----------------
    saved: Dict[str, str] = {}
    if save:
        for name, df in tables.items():
            _save_csv(df, name, saved)

        txt_path = RESULTS_DIR / f'{tag}_report.txt'
        txt_path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
        saved['report_txt'] = str(txt_path)

        payload = {
            'generated': datetime.now().isoformat(timespec='seconds'),
            'summary': {r['Показатель']: {'value': r['Значение'], 'unit': r['Ед.']}
                        for r in tables[f'{tag}_summary'].to_dict('records')},
            'states': _jsonable(results.get('states', {})),
            'states_aux': _jsonable({k: v for k, v
                                     in results.get('states_aux', {}).items()
                                     if isinstance(v, dict)}),
            'states_extractions': _jsonable(results.get('states_extractions', [])),
            'MSR': _jsonable({k: v for k, v in results.get('MSR', {}).items()
                              if not isinstance(v, dict)}),
            'msr_feasibility': _jsonable(
                {k: {kk: vv for kk, vv in v.items() if kk != 'rows'}
                 for k, v in (results.get('msr_feasibility') or {}).items()}),
            'flows': _jsonable(results.get('flows', {})),
            'balances': _jsonable(_balance_dicts(results)),
            'options': _jsonable(results.get('options')),
            'solver': _jsonable(results.get('solver', {})),
            'warnings': _jsonable(warns),
            'second_law_ok': bool(results.get('second_law_ok', False)),
            'physically_valid': bool(results.get('physically_valid', False)),
        }
        json_path = RESULTS_DIR / f'{tag}_results.json'
        json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                             encoding='utf-8')
        saved['results_json'] = str(json_path)

        emit('')
        emit('=' * 100)
        emit('Результаты сохранены:')
        emit(f'  каталог:  {RESULTS_DIR}')
        emit(f'  отчёт:    {txt_path.name}')
        emit(f'  JSON:     {json_path.name}')
        emit(f'  CSV ({len(tables)} шт., разделитель «{CSV_SEP}», UTF-8-BOM): '
             f'{CSV_DIR}')
        emit('=' * 100)

    return {'tables': tables, 'paths': saved}
