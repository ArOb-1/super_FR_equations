import numpy as np


def k_he_matpro(T_k):
    """Теплопроводность гелия: MATPRO, NUREG/CR-7024, табл. 4.1-1."""
    return 2.639e-3 * T_k**0.7085


def k_zry(T_c):
    """Исходная модель теплопроводности Zry; здесь не верифицирована."""
    T = T_c + 273.15
    return 11.3 + 2.25e-3 * T + 7.25e-6 * T*T


def k_cr(T_c):
    """Исходная модель теплопроводности Cr; здесь не верифицирована."""
    T = T_c + 273.15
    return -2.07e-8*T**3 + 4.85e-5*T**2 - .06*T + 101.75


def k_mox(T_c, burnup_gwd_t, oxygen_to_metal=2.0, porosity=0.05):
    """Duriez/Modified NFI, PNNL-29728, формулы (2-3) и (2-4)."""
    T = T_c + 273.15
    Bu = burnup_gwd_t
    if T <= 0 or Bu < 0 or not 0 <= porosity < 1:
        raise ValueError('Недопустимые параметры теплопроводности MOX')
    x = 2.0 - oxygen_to_metal
    A = 2.85*x + 0.035
    B = (2.86 - 7.15*x)*1e-4
    f_bu = 0.00187*Bu
    g_bu = 0.038*Bu**0.28
    h_t = 1.0/(1.0 + 396.0*np.exp(-6380.0/T))
    defect = (1.0 - 0.9*np.exp(-0.04*Bu))*g_bu*h_t
    k95 = 1.0/(A+B*T+f_bu+defect) + 1.5e9/T**2*np.exp(-13520.0/T)
    density = 1.0 - porosity
    return 1.0789*k95*density/(1.0+0.5*(1.0-density))
