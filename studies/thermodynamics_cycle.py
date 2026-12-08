# -*- coding: utf-8 -*-
"""
thermodynamics_cycle.py
Регенеративный цикл Ренкина сверхкритического давления с сепарацией влаги
и двухступенчатым промежуточным перегревом (MSR) — учебная модель прямого
цикла Super LWR / Super FR.

Литературная основа КОНЦЕПЦИИ (качественно):
  Oka K., Koshizuka S., Ishiwatari Y., Yamaji A.
  "Super Light Water Reactors and Super Fast Reactors", Springer, 2010, §3.4.1.

ВАЖНО: конкретные численные параметры (давления отборов, число подогревателей,
TTD, КПД оборудования, схема дренажей) НЕ являются опубликованными проектными
данными. Они приняты как явные учебные допущения — см. assumptions_table().

Принципы реализации:
  * все расходы нормированы на 1 кг свежего пара из реактора;
  * все балансы элементов ЛИНЕЙНЫ по расходам (энтальпии фиксированы) и решаются
    одним np.linalg.solve — без итераций, без np.clip, без «подгонки»;
  * q_out считается ТОЛЬКО по потокам конденсатора (не как q_in - w_net);
  * второй закон проверяется для КАЖДОГО элемента;
  * физически невозможный теплообмен -> CyclePhysicsError (КПД не выдаётся).
"""
from __future__ import annotations

import os
import sys
import math
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from iapws import IAPWS97

# --- ИСПРАВЛЕНО: было os.path.abspath(file) -> NameError -----------------------
_HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.dirname(_HERE) not in sys.path:
    sys.path.append(os.path.dirname(_HERE))

try:
    from config import ReactorData          # совместимость с проектом
except Exception:                            # модуль остаётся импортируемым
    ReactorData = Any                        # только для аннотаций

__all__ = ['get_state', 'calculate_cycle', 'CycleOptions', 'CyclePhysicsError',
           'assumptions_table', 'hx_profile', 'format_state_row',
           'format_balance_table', 'format_second_law_table']

P_CRIT = 22.064          # МПа
T_CRIT_C = 373.946       # °C
K0 = 273.15
TOL_MASS = 1e-8          # относительная невязка массы
TOL_ENERGY = 1e-8        # относительная невязка энергии
TOL_SIGMA = 1e-8         # кДж/(кг·К) — допуск на численный ноль (сепаратор)


class CyclePhysicsError(RuntimeError):
    """Нарушение законов термодинамики или несовместимость допущений."""

    def __init__(self, message: str, diagnostics: Any = None):
        super().__init__(message)
        self.diagnostics = diagnostics


# =============================================================================
# 1. СВОЙСТВА РАБОЧЕГО ТЕЛА (IAPWS-IF97) + КОРРЕКТНАЯ КЛАССИФИКАЦИЯ ФАЗ
# =============================================================================
def _tsat_C(P: float) -> float:
    return IAPWS97(P=P, x=0.0).T - K0


def _psat(T_C: float) -> float:
    return IAPWS97(T=T_C + K0, x=0.0).P


def _bisect_PT(P: float, prop: str, value: float):
    """Резервный поиск (P,T) бисекцией: обратные уравнения области 3 в iapws
    иногда не сходятся вблизи границы. h(T) и s(T) при P=const монотонны."""
    if P < P_CRIT:
        Ts = _tsat_C(P) + K0
        f, g = IAPWS97(P=P, x=0.0), IAPWS97(P=P, x=1.0)
        vf = f.h if prop == 'h' else f.s
        vg = g.h if prop == 'h' else g.s
        if vf <= value <= vg:
            return IAPWS97(P=P, x=(value - vf) / (vg - vf))
        lo, hi = (273.16, Ts - 1e-4) if value < vf else (Ts + 1e-4, 1073.15)
    else:
        lo, hi = 273.16, 1073.15
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        st = IAPWS97(P=P, T=mid)
        v = st.h if prop == 'h' else st.s
        if v < value:
            lo = mid
        else:
            hi = mid
    return IAPWS97(P=P, T=0.5 * (lo + hi))


def _state_Ph(P: float, h: float):
    try:
        st = IAPWS97(P=P, h=h)
        if abs(st.h - h) <= 1e-6 * max(1.0, abs(h)):
            return st
    except Exception:
        pass
    return _bisect_PT(P, 'h', h)


def _state_Ps(P: float, s: float):
    try:
        st = IAPWS97(P=P, s=s)
        if abs(st.s - s) <= 1e-6 * max(1.0, abs(s)):
            return st
    except Exception:
        pass
    return _bisect_PT(P, 's', s)


def _num(value, default=float('nan')):
    """Безопасное приведение к float.

    В iapws атрибуты cp, cv, w, alfav, x и др. ПРИСУТСТВУЮТ у объекта,
    но равны None там, где свойство физически не определено (например,
    cp и w в двухфазной области 4). Поэтому getattr(st, 'cp', nan) НЕ
    помогает: атрибут есть, значение — None.
    """
    if value is None:
        return float(default)
    try:
        return float(value)
    except (TypeError, ValueError):
        return float(default)


def _pack(st) -> Dict[str, Any]:
    """ИСПРАВЛЕНО (п.14): x определена ТОЛЬКО в двухфазной области."""
    P, T_C = float(st.P), float(st.T) - K0
    region = getattr(st, 'region', None)
    x = None
    if P >= P_CRIT:
        phase = ('сверхкритический флюид' if T_C >= T_CRIT_C
                 else 'сжатая жидкость при P>Pк')
        Ts = None
    else:
        Ts = _tsat_C(P)
        if region == 4:
            xv = getattr(st, 'x', None)
            if xv is None:
                raise CyclePhysicsError(
                    f'IF97: область 4 без степени сухости (P={P:.4f} МПа)')
            x = _num(xv)
        elif abs(T_C - Ts) < 1e-3:
            x = 0.0 if region == 1 else 1.0
        if x is None:
            phase = 'сжатая (недогретая) жидкость' if T_C < Ts else 'перегретый пар'
        elif x <= 1e-9:
            phase = 'насыщенная жидкость'
        elif x >= 1.0 - 1e-9:
            phase = 'сухой насыщенный пар'
        else:
            phase = 'влажный насыщенный пар'

    return {'P': _num(P), 'T': _num(T_C), 'h': _num(st.h), 's': _num(st.s),
            'x': x,                                   # None вне 2-фазной области
            'x_num': (x if x is not None else float('nan')),
            'phase': phase, 'T_sat': Ts, 'region': region,
            'rho': _num(getattr(st, 'rho', None)),
            'cp': _num(getattr(st, 'cp', None))}


def get_state(P, T=None, h=None, s=None, x=None) -> Dict[str, Any]:
    """Универсальная функция получения состояния через iapws (IAPWS-IF97).
    T — в °C, P — в МПа (интерфейс сохранён ради совместимости)."""
    if T is not None:
        st = IAPWS97(P=P, T=T + K0)
    elif x is not None:
        st = IAPWS97(P=P, x=x)
    elif h is not None:
        st = _state_Ph(P, h)
    elif s is not None:
        st = _state_Ps(P, s)
    else:
        raise ValueError('Недостаточно параметров для определения состояния')
    return _pack(st)


def format_state_row(name, st) -> str:
    xs = '   —  ' if st['x'] is None else f"{st['x']:6.4f}"
    return (f"{str(name):<22s}{st['P']:9.4f}{st['T']:9.2f}{st['h']:10.2f}"
            f"{st['s']:9.4f}{xs}   {st['phase']}")


# =============================================================================
# 2. ЛИНЕЙНЫЕ ВЫРАЖЕНИЯ ДЛЯ РАСХОДОВ (все балансы линейны по alpha)
# =============================================================================
class Lin:
    """c + Σ a_i·x_i. Умножение двух Lin запрещено — гарантия линейности."""
    __slots__ = ('c', 'a')

    def __init__(self, c: float, a: np.ndarray):
        self.c = float(c)
        self.a = np.asarray(a, dtype=float)

    @classmethod
    def const(cls, c, n): return cls(c, np.zeros(n))

    @classmethod
    def var(cls, i, n):
        a = np.zeros(n)
        a[i] = 1.0
        return cls(0.0, a)

    def __add__(self, o): return Lin(self.c + o.c, self.a + o.a)
    def __sub__(self, o): return Lin(self.c - o.c, self.a - o.a)

    def __mul__(self, k):
        if isinstance(k, Lin):
            raise TypeError(
                'Произведение расходов: система стала бы нелинейной')
        return Lin(self.c * k, self.a * k)

    __rmul__ = __mul__
    def val(self, x): return self.c + float(self.a @ x)


@dataclass
class Flow:
    name: str
    expr: Lin
    h: float
    s: float
    m: float = 0.0


@dataclass
class Port:
    kind: str          # 'regen' | 'msr1' | 'msr2'
    idx: int
    P: float
    expr: Lin
    cyl: str = ''
    st: Optional[dict] = None
    m: float = 0.0


@dataclass
class ElementBalance:
    name: str
    m_in: float
    m_out: float
    H_in: float
    H_out: float
    Q: float
    W: float
    dm: float
    dE: float
    dm_rel: float
    dE_rel: float
    sigma: float
    mass_ok: bool
    energy_ok: bool
    entropy_ok: bool
    note: str = ''


def make_balance(name, ins, outs, Q=0.0, W=0.0, T_boundary=None,
                 check_entropy=True, note='') -> ElementBalance:
    """ins/outs: списки (m, h, s). Q>0 — подведено ИЗВНЕ, W>0 — отдано НАРУЖУ."""
    m_in = sum(t[0] for t in ins)
    m_out = sum(t[0] for t in outs)
    H_in = sum(t[0] * t[1] for t in ins)
    H_out = sum(t[0] * t[1]
                for t in outs)
    S_in = sum(t[0] * t[2] for t in ins)
    S_out = sum(t[0] * t[2]
                for t in outs)
    dm = m_in - m_out
    dE = H_in + Q - H_out - W
    sm = max(1.0, abs(m_in), abs(m_out))
    se = max(1.0, abs(H_in), abs(H_out), abs(Q), abs(W))
    if check_entropy and T_boundary is not None:
        sigma = S_out - S_in - Q / T_boundary
        s_ok = sigma >= -TOL_SIGMA * max(1.0, abs(S_in))
    elif check_entropy:                      # адиабатный элемент
        sigma = S_out - S_in
        s_ok = sigma >= -TOL_SIGMA * max(1.0, abs(S_in))
    else:
        sigma = float('nan')
        s_ok = True
    return ElementBalance(name, m_in, m_out, H_in, H_out, Q, W,
                          dm, dE, dm / sm, dE / se, sigma,
                          abs(dm) / sm <= TOL_MASS, abs(dE) / se <= TOL_ENERGY,
                          s_ok, note)


# =============================================================================
# 3. ТЕПлообмен: ПРОФИЛИ T(q) И ПИНЧ-АНАЛИЗ (п.2)
# =============================================================================
def hx_profile(P_hot, h_hot_in, h_hot_out, P_cold, h_cold_in, h_cold_out,
               n_nodes=41, dt_min_required=5.0) -> Dict[str, Any]:
    """Контрпоток. Отношение расходов однозначно задано энергобалансом:
        G_c/G_h = (h_h_in - h_h_out)/(h_c_out - h_c_in),
    поэтому профиль ΔT(q) проверяется ДО решения системы расходов."""
    dh_c = h_cold_out - h_cold_in
    dh_h = h_hot_in - h_hot_out
    if dh_c <= 0 or dh_h <= 0:
        raise CyclePhysicsError('Некорректные знаки тепловых нагрузок ПП')
    rows = []
    for f in np.linspace(0.0, 1.0, n_nodes):
        h_c = h_cold_in + f * dh_c
        h_h = h_hot_out + f * dh_h
        T_c = get_state(P=P_cold, h=h_c)['T']
        T_h = get_state(P=P_hot, h=h_h)['T']
        rows.append((float(f), T_h, T_c, T_h - T_c))
    dt_min = min(r[3] for r in rows)
    dt_hot_end = rows[-1][3]
    dt_cold_end = rows[0][3]
    return {'rows': rows, 'dT_min': dt_min, 'dT_hot_end': dt_hot_end,
            'dT_cold_end': dt_cold_end, 'G_cold_over_G_hot': dh_h / dh_c,
            'feasible': dt_min > 0.0,
            'acceptable': dt_min >= dt_min_required,
            'pinch_q_frac': rows[int(np.argmin([r[3] for r in rows]))][0]}


# =============================================================================
# 4. ЛИНИЯ РАСШИРЕНИЯ ЦИЛИНДРА (п.3, п.6, A5)
# =============================================================================
def _seq_state(st_in, P_out, eta_stage, moisture, a):
    hs = get_state(P=P_out, s=st_in['s'])['h']
    eta = eta_stage
    if moisture == 'baumann':
        x_in = st_in['x'] if st_in['x'] is not None else 1.0
        tmp = get_state(P=P_out, h=st_in['h'] - eta * (st_in['h'] - hs))
        x_out = tmp['x'] if tmp['x'] is not None else 1.0
        eta = eta_stage * (1.0 - a * (1.0 - 0.5 * (x_in + x_out)))
        eta = max(0.05, eta)
    return get_state(P=P_out, h=st_in['h'] - eta * (st_in['h'] - hs))


def expansion_line(st_in, pressures_desc, eta_oi, moisture='none', a=1.0):
    """Посегментная линия. Ступенчатый η калибруется так, чтобы ИТОГОВЫЙ
    внутренний относительный КПД цилиндра был ровно eta_oi.
    При moisture='baumann' eta_oi трактуется как КПД сухой ступени."""
    P_last = pressures_desc[-1]
    hs_last = get_state(P=P_last, s=st_in['s'])['h']
    h_target = st_in['h'] - eta_oi * (st_in['h'] - hs_last)

    def walk(eta):
        cur, out = st_in, []
        for P in pressures_desc:
            cur = _seq_state(cur, P, eta, moisture, a)
            out.append(cur)
        return out

    if moisture == 'baumann':
        return walk(eta_oi), eta_oi
    lo, hi = 0.30, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if walk(mid)[-1]['h'] > h_target:
            lo = mid
        else:
            hi = mid
    eta_stage = 0.5 * (lo + hi)
    return walk(eta_stage), eta_stage


def cylinder_of(P, P_cond, P_MSR, P_sep, P_main):
    eps = 1e-9
    if P >= P_main - eps or P <= P_cond + eps:
        raise CyclePhysicsError(f'Отбор P={P:.4f} МПа вне тракта расширения')
    if P > P_sep + eps:
        return 'HPT'
    if P > P_MSR + eps:
        return 'IPT'
    return 'LPT'


# =============================================================================
# 5. ОПЦИИ / ДОПУЩЕНИЯ
# =============================================================================
@dataclass
class CycleOptions:
    P_cond: float = 0.005
    p_sep_frac: float = 0.30
    p_msr_frac: float = 0.30
    n_heaters: int = 8
    n_lp: int = 4
    ttd_lp: float = 3.0
    ttd_hp: float = 2.0
    ttd_msr: float = 15.0
    dt_pinch_min: float = 5.0
    p_msr1_frac: float = 1.10        # от P_sep
    p_msr2_frac: float = 0.70        # от P_main
    P_MSR1: Optional[float] = None   # если задано — «фиксированный» режим
    P_MSR2: Optional[float] = None
    T_rh1: Optional[float] = None
    T_rh2: Optional[float] = None
    eta_t: float = 0.88
    eta_p: float = 0.84
    eta_mech: float = 0.99
    eta_gen: float = 0.98
    eta_motor: float = 0.95
    aux_fraction: float = 0.05       # ПРОЧИЕ СН, без ПН/КН
    P_fw_lp: float = 1.2
    T_cooling: float = 15.0
    pump_drive: str = 'electric'
    moisture_model: str = 'none'     # 'none' | 'baumann'
    baumann_a: float = 1.0
    allow_negative_flows: bool = False   # True — только для диагностики!


def assumptions_table(opt: CycleOptions, rd) -> List[Dict[str, str]]:
    L = 'литература (качественно, Oka et al., 2010, §3.4.1)'
    D = 'УЧЕБНОЕ ДОПУЩЕНИЕ (не проектные данные)'
    I = 'исходные данные ReactorData'
    rows = [
        ('P_main, МПа', rd.reactor_pressure_mpa, I),
        ('T_main, °C', rd.outlet_temperature_c, I + ' ⚠ в книге ≈500 °C'),
        ('T_fw, °C', rd.inlet_temperature_c, I),
        ('Q_th, МВт', rd.thermal_power_mw, I),
        ('Прямой цикл, MSR + регенерация', '—', L),
        ('P_cond, МПа', opt.P_cond, D),
        ('P_sep, МПа', opt.p_sep_frac, D + ' (доля от P_main)'),
        ('P_MSR, МПа', opt.p_msr_frac, D + ' (доля от P_sep)'),
        ('P отбора ПП-1', opt.p_msr1_frac, D + ' (доля от P_sep)'),
        ('P отбора ПП-2', opt.p_msr2_frac, D + ' (доля от P_main)'),
        ('TTD ПП, K', opt.ttd_msr, D),
        ('ΔT_pinch min, K', opt.dt_pinch_min, D),
        ('Число подогревателей', f'{opt.n_heaters} ({opt.n_lp} ПНД)', D),
        ('TTD ПНД/ПВД, K', f'{opt.ttd_lp}/{opt.ttd_hp}', D),
        ('Метод распределения ΔT', 'равные приросты', 'метический (Маргулова Т.Х.)'),
        ('Схема дренажей', 'каскад назад до конденсатора', D),
        ('Охладители дренажей', 'отсутствуют', D),
        ('η_oi цилиндров', opt.eta_t, D),
        ('η насосов', opt.eta_p, D),
        ('η_мех / η_ген / η_дв',
         f'{opt.eta_mech}/{opt.eta_gen}/{opt.eta_motor}', D),
        ('Привод насосов', opt.pump_drive, D),
        ('Прочие СН (без ПН/КН)', opt.aux_fraction, D),
        ('P тракта ПНД, МПа', opt.P_fw_lp, D),
        ('Потери давления в тракте', 'не учитываются', D + ' (завышает КПД)'),
        ('Влажностные потери', opt.moisture_model, D),
        ('T охлаждающей воды, °C', opt.T_cooling, D),
    ]
    return [{'parameter': a, 'value': b, 'status': c} for a, b, c in rows]


# =============================================================================
# 6. ОСНОВНОЙ РАСЧЁТ
# =============================================================================
def calculate_cycle(rd: ReactorData,
                    options: Optional[CycleOptions] = None) -> Dict[str, Any]:
    opt = options or CycleOptions()
    warn: List[str] = []
    balances: List[ElementBalance] = []

    P_main = float(rd.reactor_pressure_mpa)
    T_main = float(rd.outlet_temperature_c)
    T_fw = float(rd.inlet_temperature_c)
    Q_th_MW = float(rd.thermal_power_mw)
    P_cond = float(opt.P_cond)
    n, n_lp = int(opt.n_heaters), int(opt.n_lp)
    N = n + 2
    iM1, iM2 = n, n + 1

    if not (0 < P_cond < P_main and T_fw < T_main and 0 < n_lp < n):
        raise CyclePhysicsError('Несовместимые исходные данные')

    P_sep = opt.p_sep_frac * P_main
    P_MSR = opt.p_msr_frac * P_sep
    if not (P_cond < P_MSR < P_sep < P_main):
        raise CyclePhysicsError('Нарушен порядок давлений цилиндров')

    # --- 6.1. Точка 1 и конденсатор -----------------------------------------
    st1 = get_state(P=P_main, T=T_main)
    st7 = get_state(P=P_cond, x=0.0)
    if P_main > P_CRIT and T_main < T_CRIT_C:
        warn.append('P>Pк, но T<Tк: флюид не сверхкритический по температуре')

    # --- 6.2. Лестница подогревов и давления регенеративных отборов ---------
    dT = (T_fw - st7['T']) / n
    T_fw_out = [st7['T'] + (i + 1) * dT for i in range(n)]
    P_ext = [_psat(T_fw_out[i] + (opt.ttd_lp if i < n_lp else opt.ttd_hp))
             for i in range(n)]
    for i in range(n):
        if not (P_cond < P_ext[i] < P_main):
            raise CyclePhysicsError(f'P отбора ПВД/ПНД-{i+1} вне диапазона')
        if i and P_ext[i] <= P_ext[i - 1]:
            raise CyclePhysicsError('Давления отборов не монотонны')

    # --- 6.3. Насосы и состояния питательной воды (п.9) ----------------------
    v7 = 1.0 / IAPWS97(P=P_cond, x=0.0).rho
    w_cn = v7 * (opt.P_fw_lp - P_cond) * 1000.0 / opt.eta_p
    st_cn = get_state(P=opt.P_fw_lp, h=st7['h'] + w_cn)
    st_fw_lp_out = get_state(P=opt.P_fw_lp, T=T_fw_out[n_lp - 1])
    v_lp = 1.0 / st_fw_lp_out['rho']
    w_pn = v_lp * (P_main - opt.P_fw_lp) * 1000.0 / opt.eta_p
    st8 = get_state(P=P_main, h=st_fw_lp_out['h'] + w_pn)
    w_pump = w_cn + w_pn

    fw_out = [get_state(P=(opt.P_fw_lp if i < n_lp else P_main), T=T_fw_out[i])
              for i in range(n)]
    fw_in = ([st_cn] + fw_out[:n_lp - 1] + [st8] + fw_out[n_lp:n - 1])
    assert len(fw_in) == n
    for i in range(n):
        if 'жидкость' not in fw_out[i]['phase']:
            raise CyclePhysicsError(
                f'Вскипание питательной воды в подогревателе {i+1}: '
                f'{fw_out[i]["phase"]} при P={fw_out[i]["P"]:.3f} МПа')
    st_fw_reactor = get_state(P=P_main, T=T_fw)
    if abs(fw_out[-1]['h'] - st_fw_reactor['h']) > 1e-6:
        raise CyclePhysicsError('Выход последнего ПВД ≠ вход реактора')

    h_drain = [IAPWS97(P=P_ext[i], x=0.0).h for i in range(n)]
    s_drain = [IAPWS97(P=P_ext[i], x=0.0).s for i in range(n)]

    # --- 6.4. Выбор параметров MSR из условия достижимости (п.2) -------------
    T_sat_MSR = _tsat_C(P_MSR)

    def choose(P_fix, T_fix, frac, ref, label):
        if P_fix is not None:
            P_h = float(P_fix)
            if P_h <= P_CRIT:
                T_c = float(T_fix) if T_fix is not None else _tsat_C(
                    P_h) - opt.ttd_msr
            else:
                raise CyclePhysicsError(label + ': греющий отбор сверхкритический — '
                                        'требуется отдельная модель пинча')
        elif T_fix is not None:
            T_c = float(T_fix)
            P_h = _psat(T_c + opt.ttd_msr)
        else:
            P_h = frac * ref
            T_c = _tsat_C(P_h) - opt.ttd_msr
        return P_h, T_c

    P_MSR1, T_rh1 = choose(opt.P_MSR1, opt.T_rh1,
                           opt.p_msr1_frac, P_sep, 'ПП-1')
    P_MSR2, T_rh2 = choose(opt.P_MSR2, opt.T_rh2,
                           opt.p_msr2_frac, P_main, 'ПП-2')
    for lbl, P_h in (('ПП-1', P_MSR1), ('ПП-2', P_MSR2)):
        if not (P_MSR < P_h < P_main):
            raise CyclePhysicsError(
                f'{lbl}: P греющего отбора {P_h:.3f} МПа не принадлежит тракту '
                f'расширения выше сепаратора ({P_MSR:.3f}…{P_main:.3f} МПа). '
                f'Исходная постановка (1.5 / 6.0 МПа при P_MSR=2.25) несовместима.')
    if not (T_sat_MSR < T_rh1 < T_rh2 < T_main + 1e-9):
        raise CyclePhysicsError(
            f'Недостижимая лестница перегрева: {T_sat_MSR:.1f} → {T_rh1:.1f} → '
            f'{T_rh2:.1f} °C при T_main={T_main:.1f} °C')

    # --- 6.5. Порты цилиндров (п.3, п.6) -------------------------------------
    ports: List[Port] = []
    for i in range(n):
        ports.append(Port('regen', i, P_ext[i], Lin.var(i, N)))
    ports.append(Port('msr1', iM1, P_MSR1, Lin.var(iM1, N)))
    ports.append(Port('msr2', iM2, P_MSR2, Lin.var(iM2, N)))
    for p in ports:
        p.cyl = cylinder_of(p.P, P_cond, P_MSR, P_sep, P_main)
    by_cyl = {c: sorted([p for p in ports if p.cyl == c], key=lambda q: -q.P)
              for c in ('HPT', 'IPT', 'LPT')}

    def build(st_in, plist, P_out, label):
        Ps = [p.P for p in plist]
        for k in range(len(Ps) - 1):
            if Ps[k] - Ps[k + 1] < 1e-6:
                raise CyclePhysicsError(
                    f'{label}: совпадающие давления портов')
        if Ps and Ps[-1] - P_out < 1e-6:
            raise CyclePhysicsError(f'{label}: порт на границе цилиндра')
        states, eta_st = expansion_line(st_in, Ps + [P_out], opt.eta_t,
                                        opt.moisture_model, opt.baumann_a)
        for p, s in zip(plist, states):
            p.st = s
        return states[-1], eta_st

    st2, eta_hpt = build(st1, by_cyl['HPT'], P_sep, 'ЦВД')
    st3, eta_ipt = build(st2, by_cyl['IPT'], P_MSR, 'ЦСД')

    # --- 6.6. Сепаратор ------------------------------------------------------
    if st3['x'] is None or not (0.0 < st3['x'] < 1.0):
        raise CyclePhysicsError(
            f'На входе сепаратора x={st3["x"]}: сепарация не нужна/невозможна. '
            f'Пересмотрите P_MSR или T_main.')
    x3 = st3['x']
    st4 = get_state(P=P_MSR, x=1.0)
    sat_liq_MSR = IAPWS97(P=P_MSR, x=0.0)
    h_sep_drain, s_sep_drain = sat_liq_MSR.h, sat_liq_MSR.s
    if x3 < 0.80:
        warn.append(f'Влажность на входе сепаратора {100*(1-x3):.1f} % — '
                    f'недопустимо для реальных лопаток ЦСД (следствие T_main=400 °C)')
    if st2['x'] is not None and st2['x'] < 0.85:
        warn.append(f'Влажность на выходе ЦВД {100*(1-st2["x"]):.1f} % — '
                    f'эрозионно опасно; требуется пересмотр P_sep или T_main')

    st_after1 = get_state(P=P_MSR, T=T_rh1)
    st5 = get_state(P=P_MSR, T=T_rh2)
    st6, eta_lpt = build(st5, by_cyl['LPT'], P_cond, 'ЦНД')
    if st6['x'] is not None and st6['x'] < 0.86:
        warn.append(f'Влажность на выхлопе ЦНД {100*(1-st6["x"]):.1f} %')

    # --- 6.7. Проверка MSR по 2-му закону/пинчу (п.2, п.11) ------------------
    p_m1 = next(p for p in ports if p.kind == 'msr1')
    p_m2 = next(p for p in ports if p.kind == 'msr2')
    h_dr_M1 = IAPWS97(P=P_MSR1, x=0.0).h
    s_dr_M1 = IAPWS97(P=P_MSR1, x=0.0).s
    h_dr_M2 = IAPWS97(P=P_MSR2, x=0.0).h
    s_dr_M2 = IAPWS97(P=P_MSR2, x=0.0).s

    feas = {}
    for lbl, hot, h_out, c_in, c_out in (
            ('MSR1', p_m1.st, h_dr_M1, st4, st_after1),
            ('MSR2', p_m2.st, h_dr_M2, st_after1, st5)):
        pr = hx_profile(hot['P'], hot['h'], h_out, P_MSR, c_in['h'], c_out['h'],
                        dt_min_required=opt.dt_pinch_min)
        feas[lbl] = pr
        if not pr['feasible']:
            raise CyclePhysicsError(
                f'{lbl}: теплообмен физически невозможен. '
                f'ΔT_min={pr["dT_min"]:.2f} K (на входе горячего потока '
                f'{pr["dT_hot_end"]:.2f} K, на выходе дренажа '
                f'{pr["dT_cold_end"]:.2f} K). '
                f'Греющий пар {hot["P"]:.3f} МПа / {hot["T"]:.1f} °C не может '
                f'нагреть пар {P_MSR:.3f} МПа до {c_out["T"]:.1f} °C.',
                diagnostics=pr)
        if not pr['acceptable']:
            warn.append(f'{lbl}: ΔT_min={pr["dT_min"]:.2f} K < '
                        f'{opt.dt_pinch_min} K — теплообменник нереалистично велик')

    # --- 6.8. Маршрутизация дренажей (п.7, п.8, п.10) ------------------------
    def drain_target(P_src):
        cand = [j for j in range(n) if P_ext[j] < P_src * (1 - 1e-9)]
        return max(cand) if cand else -1        # -1 = конденсатор

    incoming: List[List[Flow]] = [[] for _ in range(n)]
    to_condenser: List[Flow] = []
    G_dry_expr = None                            # задаётся ниже

    def add_drain(expr, h, s, name, P_src):
        j = drain_target(P_src)
        fl = Flow(name, expr, h, s)
        (incoming[j] if j >= 0 else to_condenser).append(fl)
        return j

    routing = []
    routing.append(('дренаж ПП-2', add_drain(Lin.var(iM2, N), h_dr_M2, s_dr_M2,
                                             'дренаж ПП-2', P_MSR2)))
    routing.append(('дренаж ПП-1', add_drain(Lin.var(iM1, N), h_dr_M1, s_dr_M1,
                                             'дренаж ПП-1', P_MSR1)))

    # --- 6.9. Расходы как линейные выражения (п.4, п.5) ----------------------
    G = Lin.const(1.0, N)
    G_HPT_in = G
    for p in by_cyl['HPT']:
        G = G - p.expr
    G_HPT_out = G
    G_IPT_in = G
    for p in by_cyl['IPT']:
        G = G - p.expr
    G_IPT_out = G
    G_sep_in = G_IPT_out
    G_dry_expr = G_sep_in * x3
    G_sepdr_expr = G_sep_in * (1.0 - x3)
    routing.append(('дренаж сепаратора',
                    add_drain(G_sepdr_expr, h_sep_drain, s_sep_drain,
                              'дренаж сепаратора', P_MSR)))
    G_LPT_in = G_dry_expr
    G = G_LPT_in
    for p in by_cyl['LPT']:
        G = G - p.expr
    G_LPT_out = G

    G_drain = [None] * n
    for i in range(n - 1, -1, -1):
        g = Lin.var(i, N)
        for fl in incoming[i]:
            g = g + fl.expr
        G_drain[i] = g
        j = drain_target(P_ext[i])
        fl = Flow(f'дренаж {"ПНД" if i < n_lp else "ПВД"}-{i+1}',
                  g, h_drain[i], s_drain[i])
        (incoming[j] if j >= 0 else to_condenser).append(fl)
        routing.append((fl.name, j))
        if j >= 0 and j != i - 1:
            raise CyclePhysicsError('Нарушен каскад дренажей')

    # --- 6.10. Сборка и решение ЛИНЕЙНОЙ системы -----------------------------
    rows, rhs = [], []
    for i in range(n):
        # через все ПВД/ПНД идёт 1 кг
        duty = 1.0 * (fw_out[i]['h'] - fw_in[i]['h'])
        e = Lin.var(i, N) * (next(p for p in ports
                                  if p.kind == 'regen' and p.idx == i).st['h'] - h_drain[i])
        for fl in incoming[i]:
            e = e + fl.expr * (fl.h - h_drain[i])
        e = e - Lin.const(duty, N)
        rows.append(e.a)
        rhs.append(-e.c)
    for iK, hot, h_out, c_in, c_out in ((iM1, p_m1.st, h_dr_M1, st4, st_after1),
                                        (iM2, p_m2.st, h_dr_M2, st_after1, st5)):
        e = Lin.var(iK, N) * (hot['h'] - h_out) - \
            G_dry_expr * (c_out['h'] - c_in['h'])
        rows.append(e.a)
        rhs.append(-e.c)

    A, b = np.array(rows), np.array(rhs)
    cond = float(np.linalg.cond(A))
    try:
        sol = np.linalg.solve(A, b)
    except np.linalg.LinAlgError as exc:
        raise CyclePhysicsError(f'Вырожденная система балансов: {exc}')
    lin_res = float(np.max(np.abs(A @ sol - b)))
    if lin_res > 1e-7:
        raise CyclePhysicsError(
            f'Система балансов не решена: |Ax-b|={lin_res:.3e}')

    alpha = sol[:n].copy()
    aM1, aM2 = float(sol[iM1]), float(sol[iM2])
    negatives = [(f'Подогреватель {i+1}', float(alpha[i]))
                 for i in range(n) if alpha[i] < -1e-10]
    negatives += [('ПП-1', aM1), ('ПП-2', aM2)]
    negatives = [t for t in negatives if t[1] < -1e-10]
    if negatives and not opt.allow_negative_flows:
        raise CyclePhysicsError(
            'Отрицательные расходы — постановка несовместима (np.clip ЗАПРЕЩЁН): '
            + '; '.join(f'{k}: {v:.5f}' for k, v in negatives)
            + '. Причина: избыточная теплота каскадных дренажей относительно '
              'заданной лестницы температур. Измените схему сброса дренажей, '
              'число подогревателей или T_fw.', diagnostics=negatives)
    if negatives:
        warn.append('РЕЖИМ ДИАГНОСТИКИ: разрешены отрицательные расходы')

    # --- 6.11. Числовые расходы, работы, балансы -----------------------------
    for p in ports:
        p.m = p.expr.val(sol)
    for lst in incoming:
        for fl in lst:
            fl.m = fl.expr.val(sol)
    for fl in to_condenser:
        fl.m = fl.expr.val(sol)

    def numeric(G_in, plist):
        g = G_in
        for p in plist:
            g -= p.m
        return g

    gH_in = 1.0
    gH_out = numeric(gH_in, by_cyl['HPT'])
    gI_in = gH_out
    gI_out = numeric(gI_in, by_cyl['IPT'])
    g_sep_in = gI_out
    g_dry = x3 * g_sep_in
    g_sepdr = (1 - x3) * g_sep_in
    gL_in = g_dry
    gL_out = numeric(gL_in, by_cyl['LPT'])
    if abs(gL_in - G_dry_expr.val(sol)) > 1e-10:
        raise CyclePhysicsError('Несогласованность расходов ЦНД')
    if gL_out <= 0:
        raise CyclePhysicsError('Расход в конденсатор ≤ 0')

    def walk(st_in, plist, st_out, g_in):
        W, g, h_prev = 0.0, g_in, st_in['h']
        for p in plist:
            W += g * (h_prev - p.st['h'])
            g -= p.m
            h_prev = p.st['h']
        W += g * (h_prev - st_out['h'])
        return W

    W_HPT = walk(st1, by_cyl['HPT'], st2, gH_in)
    W_IPT = walk(st2, by_cyl['IPT'], st3, gI_in)
    W_LPT = walk(st5, by_cyl['LPT'], st6, gL_in)
    W_t = W_HPT + W_IPT + W_LPT

    def turb_balance(name, st_in, g_in, plist, st_out, g_out, W):
        ins = [(g_in, st_in['h'], st_in['s'])]
        outs = [(p.m, p.st['h'], p.st['s']) for p in plist]
        outs.append((g_out, st_out['h'], st_out['s']))
        balances.append(make_balance(name, ins, outs, Q=0.0, W=W))

    turb_balance('ЦВД', st1, gH_in, by_cyl['HPT'], st2, gH_out, W_HPT)
    turb_balance('ЦСД', st2, gI_in, by_cyl['IPT'], st3, gI_out, W_IPT)
    turb_balance('ЦНД', st5, gL_in, by_cyl['LPT'], st6, gL_out, W_LPT)

    balances.append(make_balance(
        'Сепаратор', [(g_sep_in, st3['h'], st3['s'])],
        [(g_dry, st4['h'], st4['s']), (g_sepdr, h_sep_drain, s_sep_drain)],
        note='идеальная сепарация: σ≈0 (обратимая идеализация)'))

    for lbl, iK, hot, h_out, s_out, c_in, c_out in (
            ('ПП-1 (MSR-1)', iM1, p_m1.st, h_dr_M1, s_dr_M1, st4, st_after1),
            ('ПП-2 (MSR-2)', iM2, p_m2.st, h_dr_M2, s_dr_M2, st_after1, st5)):
        ak = aM1 if iK == iM1 else aM2
        balances.append(make_balance(
            lbl, [(g_dry, c_in['h'], c_in['s']), (ak, hot['h'], hot['s'])],
            [(g_dry, c_out['h'], c_out['s']), (ak, h_out, s_out)],
            note=f'ΔT_min={feas[lbl[-4:-1] if False else ("MSR1" if iK == iM1 else "MSR2")]["dT_min"]:.1f} K'))

    for i in range(n):
        p = next(q for q in ports if q.kind == 'regen' and q.idx == i)
        ins = [(alpha[i], p.st['h'], p.st['s'])]
        ins += [(fl.m, fl.h, fl.s) for fl in incoming[i]]
        ins += [(1.0, fw_in[i]['h'], fw_in[i]['s'])]
        outs = [(G_drain[i].val(sol), h_drain[i], s_drain[i]),
                (1.0, fw_out[i]['h'], fw_out[i]['s'])]
        balances.append(make_balance(
            f'{"ПНД" if i < n_lp else "ПВД"}-{i+1} (отбор из '
            f'{"ЦВД" if p.cyl == "HPT" else "ЦСД" if p.cyl == "IPT" else "ЦНД"})',
            ins, outs, note='дросселирование входящих дренажей учтено в объёме'))

    # Конденсатор: q_out — НЕЗАВИСИМО, только по потокам (п.13)
    ins_c = [(gL_out, st6['h'], st6['s'])] + [(fl.m, fl.h, fl.s)
                                              for fl in to_condenser]
    outs_c = [(1.0, st7['h'], st7['s'])]
    H_in_c = sum(m * h for m, h, _ in ins_c)
    H_out_c = sum(m * h for m, h, _ in outs_c)
    Q_out = H_in_c - H_out_c
    T_cw = opt.T_cooling + K0
    balances.append(make_balance('Конденсатор', ins_c, outs_c, Q=-Q_out,
                                 T_boundary=T_cw,
                                 note='граница при T охлаждающей воды на входе'))

    Q_in = 1.0 * (st1['h'] - st_fw_reactor['h'])
    balances.append(make_balance('Реактор (парогенерация)',
                                 [(1.0, st_fw_reactor['h'], st_fw_reactor['s'])],
                                 [(1.0, st1['h'], st1['s'])], Q=Q_in,
                                 check_entropy=False,
                                 note='σ не оценивается: источник — ядерная реакция, '
                                      'T границы не задана'))
    balances.append(make_balance('КН (конденсатный насос)',
                                 [(1.0, st7['h'], st7['s'])],
                                 [(1.0, st_cn['h'], st_cn['s'])], W=-w_cn))
    balances.append(make_balance('ПН (питательный насос)',
                                 [(1.0, st_fw_lp_out['h'], st_fw_lp_out['s'])],
                                 [(1.0, st8['h'], st8['s'])], W=-w_pn))

    # --- 6.12. Сквозные проверки --------------------------------------------
    balance_pct = abs(Q_in - Q_out - (W_t - w_pump)) / Q_in * 100.0
    bad = [b for b in balances if not (b.mass_ok and b.energy_ok)]
    if bad:
        raise CyclePhysicsError(
            'Незамкнутые балансы: ' +
            '; '.join(f'{b.name} (Δm={b.dm:.3e}, ΔE={b.dE:.3e})' for b in bad),
            diagnostics=bad)
    if balance_pct > 1e-6:
        raise CyclePhysicsError(
            f'Сквозной энергобаланс не сходится: {balance_pct:.3e} %')

    sigma_elems = sum(b.sigma for b in balances if not math.isnan(b.sigma))
    ds_total_indep = Q_out / T_cw - (st1['s'] - st_fw_reactor['s'])
    if abs(sigma_elems - ds_total_indep) > 1e-6:
        raise CyclePhysicsError(
            f'Энтропийный баланс цикла не сходится: Σσ={sigma_elems:.6f}, '
            f'независимая оценка={ds_total_indep:.6f}')
    bad_s = [b for b in balances if not b.entropy_ok]
    second_law_ok = (not bad_s) and ds_total_indep > 0
    if bad_s:
        warn.append('НАРУШЕНИЕ II ЗАКОНА: ' +
                    '; '.join(f'{b.name} σ={b.sigma:.3e}' for b in bad_s))

    # --- 6.13. КПД и мощности (п.12) -----------------------------------------
    eta_th = (W_t - w_pump) / Q_in
    eta_gross = W_t * opt.eta_mech * opt.eta_gen / Q_in
    w_pump_el = w_pump / opt.eta_motor
    eta_net = eta_gross - w_pump_el / Q_in - opt.aux_fraction * eta_gross
    D = Q_th_MW * 1000.0 / Q_in
    P_gross = D * W_t * opt.eta_mech * opt.eta_gen / 1000.0
    P_pump_el = D * w_pump_el / 1000.0
    P_aux = opt.aux_fraction * P_gross
    P_net = P_gross - P_pump_el - P_aux

    ds_turbine = sum(
        b.sigma for b in balances if b.name in ('ЦВД', 'ЦСД', 'ЦНД'))
    ds_pump = sum(b.sigma for b in balances if 'насос' in b.name)
    ds_condenser = next(b.sigma for b in balances if b.name == 'Конденсатор')
    ds_separator = next(b.sigma for b in balances if b.name == 'Сепаратор')

    return {
        # --- совместимость со старым отчётом/диаграммой ---
        'states': {1: st1, 2: st2, 3: st3, 4: st4, 5: st5, 6: st6, 7: st7, 8: st8},
        'MSR': {'P_MSR': P_MSR, 'P_MSR1': P_MSR1, 'P_MSR2': P_MSR2,
                'alpha_MSR1': aM1, 'alpha_MSR2': aM2,
                'alpha_sep_dry': x3, 'alpha_sep_drain': 1.0 - x3,
                'alpha_sep_dry_abs': g_dry, 'alpha_sep_drain_abs': g_sepdr,
                'h_sep_drain': h_sep_drain, 's_sep_drain': s_sep_drain,
                'h_drain_MSR1': h_dr_M1, 'h_drain_MSR2': h_dr_M2,
                'T_after_1st': T_rh1, 'T_after_2nd': T_rh2,
                'cyl_MSR1': p_m1.cyl, 'cyl_MSR2': p_m2.cyl,
                'feasibility': feas},
        'P_extractions': P_ext,
        'T_extractions': [next(p for p in ports if p.kind == 'regen'
                               # ПАР!
                               and p.idx == i).st['T'] for i in range(n)],
        'T_sat_extractions': [_tsat_C(P) for P in P_ext],
        'T_fw_out': T_fw_out,
        'states_extractions': [next(p for p in ports if p.kind == 'regen'
                                    and p.idx == i).st for i in range(n)],
        'alpha': alpha, 'h_drain': h_drain,
        'ext_cv': [i for i in range(n) if P_ext[i] > P_sep],
        'ext_cs': [i for i in range(n) if P_MSR < P_ext[i] <= P_sep],
        'ext_cn': [i for i in range(n) if P_ext[i] <= P_MSR],
        'flow_to_MSR': g_sep_in, 'flow_to_CN': g_dry, 'D_cond': gL_out,
        'W_HPT': W_HPT, 'W_IPT': W_IPT, 'W_LPT': W_LPT,
        'm_total': D, 'w_turbine': W_t, 'w_pump': w_pump,
        'q_in': Q_in, 'q_out': Q_out,
        'eta_thermal': eta_th, 'eta_gross': eta_gross, 'eta_net': eta_net,
        'power_gross': P_gross, 'power_net': P_net, 'balance': balance_pct,
        'ds_turbine': ds_turbine, 'ds_pump': ds_pump,
        'ds_condenser': ds_condenser, 'ds_separator': ds_separator,
        'ds_total': ds_total_indep, 'second_law_ok': second_law_ok,
        # --- новое ---
        'physically_valid': second_law_ok and not bad and not negatives,
        'warnings': warn,
        'balances': balances,
        'assumptions': assumptions_table(opt, rd),
        'options': opt,
        'states_aux': {'CN_out': st_cn, 'FW_reactor_in': st_fw_reactor,
                       'MSR_after_1st': st_after1, 'FW_lp_out': st_fw_lp_out,
                       'fw_in': fw_in, 'fw_out': fw_out},
        'flows': {'HPT_in': gH_in, 'HPT_out': gH_out, 'IPT_in': gI_in,
                  'IPT_out': gI_out, 'sep_in': g_sep_in, 'sep_dry': g_dry,
                  'sep_drain': g_sepdr, 'LPT_in': gL_in, 'LPT_out': gL_out,
                  'condenser_total': 1.0,
                  'heater_drains': [G_drain[i].val(sol) for i in range(n)]},
        'drain_routing': routing,
        'ports': ports,
        'eta_stage': {'HPT': eta_hpt, 'IPT': eta_ipt, 'LPT': eta_lpt},
        'solver': {'matrix_cond': cond, 'linear_residual': lin_res},
        'powers': {'pump_electric_MW': P_pump_el, 'aux_other_MW': P_aux},
        'w_pump_cn': w_cn, 'w_pump_pn': w_pn,
    }


# =============================================================================
# 7. ФОРМАТИРОВАНИЕ ТАБЛИЦ
# =============================================================================
def format_balance_table(res) -> str:
    head = (f"{'Элемент':<34s}{'m_in':>8s}{'m_out':>8s}{'H_in':>10s}{'H_out':>10s}"
            f"{'Q':>10s}{'W':>9s}{'Δm':>10s}{'ΔE':>10s}{'σ':>10s}  OK")
    lines = [head, '-' * len(head)]
    for b in res['balances']:
        ok = 'да' if (b.mass_ok and b.energy_ok and b.entropy_ok) else 'НЕТ'
        sig = '   —   ' if math.isnan(b.sigma) else f'{b.sigma:10.5f}'
        lines.append(f'{b.name:<34s}{b.m_in:8.4f}{b.m_out:8.4f}{b.H_in:10.2f}'
                     f'{b.H_out:10.2f}{b.Q:10.2f}{b.W:9.2f}'
                     f'{b.dm:10.2e}{b.dE:10.2e}{sig}  {ok}')
    return '\n'.join(lines)


def format_second_law_table(res) -> str:
    lines = [f"{'Элемент':<34s}{'σ, кДж/(кг·К)':>16s}{'вердикт':>12s}   примечание",
             '-' * 100]
    for b in res['balances']:
        if math.isnan(b.sigma):
            lines.append(
                f'{b.name:<34s}{"не оцен.":>16s}{"-":>12s}   {b.note}')
        else:
            v = 'OK' if b.entropy_ok else 'НАРУШЕНИЕ'
            lines.append(f'{b.name:<34s}{b.sigma:16.6f}{v:>12s}   {b.note}')
    lines.append('-' * 100)
    lines.append(f'Σσ (независимая проверка q_out/T_охл − Δs_реактора) = '
                 f'{res["ds_total"]:.6f}')
    return '\n'.join(lines)
