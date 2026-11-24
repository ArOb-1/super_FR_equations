import numpy as np
from scipy.integrate import quad
from iapws import IAPWS97


def watts_alpha(P_mpa, h_bulk, t_wall_c, G, D_h):
    """Корреляция Watts & Chou с усреднённой плотностью для Gr."""
    sb = IAPWS97(P=P_mpa, h=h_bulk)
    t_bulk = sb.T - 273.15
    if t_wall_c <= t_bulk:
        raise ValueError(
            'Для расчёта нагреваемого канала стенка должна быть горячее воды')
    sw = IAPWS97(P=P_mpa, T=t_wall_c + 273.15)
    rho_b, mu_b, lam_b = sb.rho, sb.mu, sb.k
    Re = G * D_h / mu_b
    cp_av = (sw.h - h_bulk) * 1000 / (t_wall_c - t_bulk)
    Pr_av = cp_av * mu_b / lam_b
    # Усредняем плотность между температурами воды и стенки.
    rho_av = quad(lambda t: IAPWS97(P=P_mpa, T=t+273.15).rho,
                  t_bulk, t_wall_c, epsrel=2e-4)[0] / (t_wall_c - t_bulk)
    gr_av = 9.81 * D_h**3 * (rho_b - rho_av) * rho_b / (mu_b**2)
    Bu = max(0, gr_av / (Re**2.7 * np.sqrt(Pr_av)))
    if Bu <= 1.e-5:
        phi = 1.
    elif Bu <= 1.e-4:
        phi = (1 - 3000*Bu)**.295
    else:
        phi = (7000*Bu)**.295
    Nu = .021*Re**.8 * Pr_av**.55 * (sw.rho/rho_b)**.35 * phi
    return Nu * lam_b / D_h, Bu, Re, gr_av


# Дополнительные корреляции теплоотдачи при сверхкритическом давлении.
def _wall_and_bulk_properties(P_mpa, h_bulk, t_wall_c, G, D_h):
    sb = IAPWS97(P=P_mpa, h=h_bulk)
    t_bulk = sb.T - 273.15
    if t_wall_c <= t_bulk:
        raise ValueError(
            'Температура стенки должна превышать температуру воды')
    sw = IAPWS97(P=P_mpa, T=t_wall_c + 273.15)
    re = G * D_h / sb.mu
    cp_av = (sw.h - h_bulk)*1000.0/(t_wall_c - t_bulk)
    pr_av = cp_av * sb.mu / sb.k
    if re <= 0 or pr_av <= 0 or sb.rho <= 0 or sw.rho <= 0:
        raise ValueError('Недопустимые теплофизические свойства')
    return sb, sw, re, pr_av


def mokry_alpha(P_mpa, h_bulk, t_wall_c, G, D_h):
    """Mokry et al.: вертикальная гладкая труба, обычная/улучшенная теплоотдача."""
    sb, sw, re, pr_av = _wall_and_bulk_properties(
        P_mpa, h_bulk, t_wall_c, G, D_h)
    nu = 0.0061 * re**0.904 * pr_av**0.684 * (sw.rho/sb.rho)**0.564
    return nu * sb.k / D_h, np.nan, re, np.nan


def bishop_alpha(P_mpa, h_bulk, t_wall_c, G, D_h):
    """Bishop et al.: базовая формула без поправки входного участка (1+2.4D/z)."""
    sb, sw, re, pr_av = _wall_and_bulk_properties(
        P_mpa, h_bulk, t_wall_c, G, D_h)
    nu = 0.0069 * re**0.9 * pr_av**0.66 * (sw.rho/sb.rho)**0.43
    return nu * sb.k / D_h, np.nan, re, np.nan


CORRELATIONS = {
    'Watts & Chou': watts_alpha,
    'Mokry': mokry_alpha,
    'Bishop (без входной поправки)': bishop_alpha,
}


def calculate_alpha(method, P_mpa, h_bulk, t_wall_c, G, D_h):
    if method not in CORRELATIONS:
        raise ValueError(f'Неизвестная корреляция: {method}')
    return CORRELATIONS[method](P_mpa, h_bulk, t_wall_c, G, D_h)
