import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from physics.geometry import geometry
from physics.materials import k_mox, k_cr, k_zry, k_he_matpro


def t_center_integral(T_surface, q_linear_w_m, rd, burnup):
    """Находим температуру центра из интеграла теплопроводности MOX."""
    target = q_linear_w_m/(4*np.pi)
    if target < 1e-12:
        return T_surface

    def balance(t_center):
        integral = quad(lambda tc: k_mox(tc, burnup, rd.oxygen_to_metal,
                                         rd.fuel_porosity), T_surface, t_center,
                        epsrel=1e-6)[0]
        return integral-target
    hi = max(T_surface + 100.0, 500.0)
    while balance(hi) < 0 and hi < 10000:
        hi = T_surface + 2*(hi-T_surface)
    if balance(hi) < 0:
        raise RuntimeError(
            'Температура центра не найдена в допустимом интервале')
    return brentq(balance, T_surface, hi, xtol=0.005)


def temperature_fuel(rd, t_wall, q_linear_w_m, burnup=None, gap_mm=None):
    """Оболочка → газовый зазор → поверхность и центр топлива."""
    if burnup is None:
        burnup = rd.burnup_gwd_t
    if gap_mm is None:
        gap_mm = rd.assumed_diametral_gap_m*1000
    _, _, _, r_outer, r_cr, r_clad, _ = geometry(rd)
    r_fuel = r_clad - gap_mm*1e-3/2
    if not 0 < r_fuel < r_clad:
        raise ValueError('Недопустимый диаметральный зазор')
    t_cr = t_wall + q_linear_w_m/(2*np.pi*k_cr(t_wall))*np.log(r_outer/r_cr)
    t_clad = t_cr + q_linear_w_m/(2*np.pi*k_zry(t_cr))*np.log(r_cr/r_clad)
    t_pellet = t_clad + 50.0
    for _ in range(80):
        k_gas = k_he_matpro((t_clad+t_pellet)/2 + 273.15)
        new = t_clad + q_linear_w_m*np.log(r_clad/r_fuel)/(2*np.pi*k_gas)
        if abs(new-t_pellet) < 0.01:
            t_pellet = new
            break
        t_pellet = 0.5*(new+t_pellet)
    else:
        raise RuntimeError('Не сошлась температура поверхности таблетки')
    return t_center_integral(t_pellet, q_linear_w_m, rd, burnup)
