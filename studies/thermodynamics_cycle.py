# studies/thermodynamics_cycle.py
import numpy as np
from iapws import IAPWS97
from config import ReactorData


def get_state(P, T=None, h=None, s=None, x=None):
    if T is not None:
        st = IAPWS97(P=P, T=T + 273.15)
    elif h is not None:
        st = IAPWS97(P=P, h=h)
    elif s is not None:
        st = IAPWS97(P=P, s=s)
    elif x is not None:
        st = IAPWS97(P=P, x=x)
    else:
        raise ValueError("Недостаточно параметров")
    return {
        'P': st.P, 'T': st.T - 273.15, 'h': st.h, 's': st.s,
        'x': st.x if st.x is not None else (0.0 if st.region == 1 else 1.0),
    }


def calculate_cycle(rd: ReactorData):
    P_main = rd.reactor_pressure_mpa
    T_main = rd.outlet_temperature_c
    T_fw = rd.inlet_temperature_c
    P_cond = 0.005
    eta_t, eta_p = 0.88, 0.84
    eta_mech, eta_gen = 0.99, 0.98
    ttd_hp, ttd_lp = 2.0, 3.0
    n = 8

    # ---------- 1. Точки основного цикла ----------
    st1 = get_state(P=P_main, T=T_main)
    P_rh1 = P_main * 0.3
    st2 = get_state(P=P_rh1, h=st1['h'] - eta_t *
                    (st1['h'] - get_state(P=P_rh1, s=st1['s'])['h']))
    st3 = get_state(P=P_rh1, T=T_main)
    P_rh2 = P_rh1 * 0.3
    st4 = get_state(P=P_rh2, h=st3['h'] - eta_t *
                    (st3['h'] - get_state(P=P_rh2, s=st3['s'])['h']))
    st5 = get_state(P=P_rh2, T=T_main)
    st6 = get_state(P=P_cond, h=st5['h'] - eta_t *
                    (st5['h'] - get_state(P=P_cond, s=st5['s'])['h']))
    st7 = get_state(P=P_cond, x=0)

    # ---------- 2. Давления отборов ----------
    dT = (T_fw - st7['T']) / n
    T_fw_out = [st7['T'] + (i + 1) * dT for i in range(n)]
    P_ext = []
    for i in range(n):
        ttd = ttd_lp if i < 4 else ttd_hp
        P_ext.append(IAPWS97(T=T_fw_out[i] + ttd + 273.15, x=0).P)

    # ---------- 3. Распределение отборов по цилиндрам ----------
    ext_cv = sorted([i for i in range(n) if P_ext[i] > P_rh1],
                    key=lambda i: -P_ext[i])
    ext_cs = sorted([i for i in range(n) if P_rh2 < P_ext[i]
                    <= P_rh1], key=lambda i: -P_ext[i])
    ext_cn = sorted([i for i in range(n) if P_ext[i]
                    <= P_rh2], key=lambda i: -P_ext[i])

    st_ext = [None] * n
    for i in ext_cv:
        hs = get_state(P=P_ext[i], s=st1['s'])
        st_ext[i] = get_state(P=P_ext[i], h=st1['h'] -
                              eta_t * (st1['h'] - hs['h']))
    for i in ext_cs:
        hs = get_state(P=P_ext[i], s=st3['s'])
        st_ext[i] = get_state(P=P_ext[i], h=st3['h'] -
                              eta_t * (st3['h'] - hs['h']))
    for i in ext_cn:
        hs = get_state(P=P_ext[i], s=st5['s'])
        st_ext[i] = get_state(P=P_ext[i], h=st5['h'] -
                              eta_t * (st5['h'] - hs['h']))

    h_drain = [IAPWS97(P=P_ext[i], x=0).h for i in range(n)]

    # ---------- 4. Энтальпии питательной воды ----------
    h_fw_reactor_in = IAPWS97(P=P_main, T=T_fw + 273.15).h
    h_fw_out = [IAPWS97(T=T_fw_out[i] + 273.15, x=0).h for i in range(n)]
    h_fw_in = [st7['h']] + h_fw_out[:-1]

    # ---------- 5. МАТРИЧНЫЙ МЕТОД для отборов ----------
    # Для поверхностных подогревателей с дренажом в конденсатор (ПНД) или предыдущий (ПВД):
    # D_i * h_fw_in_i + alpha_i * h_ext_i = D_i * h_fw_out_i + alpha_i * h_drain_i
    # alpha_i = D_i * (h_fw_out_i - h_fw_in_i) / (h_ext_i - h_drain_i)

    # Итерационное решение (т.к. D_cond зависит от всех alpha)
    alpha = np.zeros(n)
    for iteration in range(100):
        D_cond = 1.0 - alpha.sum()

        # ПНД (i=0..3): дренаж в конденсатор, расход через ПНД = D_cond
        for i in range(4):
            alpha[i] = D_cond * (h_fw_out[i] - h_fw_in[i]) / \
                (st_ext[i]['h'] - h_drain[i])

        # ПВД (i=4..7): дренаж в предыдущий ПВД, расход через ПВД = 1.0
        for i in range(4, 8):
            alpha[i] = 1.0 * (h_fw_out[i] - h_fw_in[i]) / \
                (st_ext[i]['h'] - h_drain[i])

        alpha = np.clip(alpha, 0, None)

        # Проверка сходимости
        if iteration > 0 and abs(alpha.sum() - alpha_prev_sum) < 1e-6:
            break
        alpha_prev_sum = alpha.sum()

    D_cond = 1.0 - alpha.sum()

    # ---------- 6. Работа турбины ----------
    def section_work(h_in, h_out, ext_list):
        W, flow, h_prev = 0.0, 1.0, h_in
        for i in ext_list:
            W += flow * (h_prev - st_ext[i]['h'])
            flow -= alpha[i]
            h_prev = st_ext[i]['h']
        W += flow * (h_prev - h_out)
        return W, flow

    W_cv, D_to_cs = section_work(st1['h'], st2['h'], ext_cv)
    W_cs, D_to_cn = section_work(st3['h'], st4['h'], ext_cs)
    W_cn, D_to_cond = section_work(st5['h'], st6['h'], ext_cn)
    W_t = W_cv + W_cs + W_cn

    # ---------- 7. Насосы ----------
    v7 = 1.0 / IAPWS97(P=P_cond, x=0).rho
    W_p = v7 * (P_main - P_cond) * 1000 / eta_p

    # ---------- 8. Тепловой баланс (ПРАВИЛЬНЫЙ) ----------
    # Q_in: нагрев в реакторе + два перегрева
    Q_in = 1.0 * (st1['h'] - h_fw_reactor_in) + 1.0 * \
        (st3['h'] - st2['h']) + D_to_cn * (st5['h'] - st4['h'])

    # Q_out: отвод тепла в конденсаторе
    # В конденсатор приходит: D_cond кг пара (h6) + дренаж ПНД (alpha[i] * h_drain[i] для i=0..3)
    # Из конденсатора уходит: 1.0 кг конденсата (h7)
    Q_drain_PND = sum(alpha[i] * h_drain[i] for i in range(4))
    Q_out = D_cond * st6['h'] + Q_drain_PND - 1.0 * st7['h']

    W_net = W_t - W_p

    eta_th = W_net / Q_in
    eta_gross = eta_th * eta_mech * eta_gen
    eta_net = eta_gross * 0.95

    D_pw = rd.thermal_power_mw * 1000 / Q_in
    P_gross = D_pw * W_net * eta_mech * eta_gen / 1000
    P_net = P_gross * 0.95

    balance = abs(Q_in - Q_out - W_net) / Q_in * 100

    return {
        'states': {1: st1, 2: st2, 3: st3, 4: st4, 5: st5, 6: st6, 7: st7, 8: get_state(P=P_main, h=st7['h'] + W_p)},
        'P_extractions': P_ext, 'T_extractions': T_fw_out,
        'states_extractions': st_ext, 'alpha': alpha, 'h_drain': h_drain,
        'ext_cv': ext_cv, 'ext_cs': ext_cs, 'ext_cn': ext_cn,
        'D_cond': D_cond, 'W_cv': W_cv, 'W_cs': W_cs, 'W_cn': W_cn,
        'm_total': D_pw, 'w_turbine': W_t, 'w_pump': W_p,
        'q_in': Q_in, 'q_out': Q_out, 'eta_thermal': eta_th,
        'eta_gross': eta_gross, 'eta_net': eta_net,
        'power_gross': P_gross, 'power_net': P_net, 'balance': balance,
    }
