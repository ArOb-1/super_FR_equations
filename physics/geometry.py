import numpy as np


def geometry(rd):
    d, p = rd.fuel_rod_diameter_m, rd.lattice_pitch_m
    area_core = np.pi * rd.core_equiv_diameter_m**2 / 4
    area_cell = np.sqrt(3) * p**2 / 2 - np.pi * d**2 / 4
    dh = 4 * area_cell / (np.pi * d)
    r_cr_outer = d / 2
    r_zry_outer = r_cr_outer - rd.cr_layer_thickness_m
    r_clad_inner = r_zry_outer - rd.zry_layer_thickness_m
    r_pellet = r_clad_inner - rd.assumed_diametral_gap_m / 2
    if r_pellet <= 0 or area_cell <= 0:
        raise ValueError('Некорректная геометрия топлива или решётки')
    return area_core, area_cell, dh, r_cr_outer, r_zry_outer, r_clad_inner, r_pellet
