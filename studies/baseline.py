import numpy as np
from iapws import IAPWS97
from physics.geometry import geometry
from physics.hydraulics import hydraulics
from solvers.channel import heat_transfer


def run_baseline(rd):
    area, flow_cell, dh, *_ = geometry(rd)
    h_in = IAPWS97(P=rd.reactor_pressure_mpa,
                   T=rd.inlet_temperature_c + 273.15).h
    h_out = IAPWS97(P=rd.reactor_pressure_mpa,
                    T=rd.outlet_temperature_c + 273.15).h
    dh_coolant = h_out - h_in
    total_flow = rd.thermal_power_mw * 1000 / dh_coolant
    flow_rod = rd.avg_linear_heat_kw_m * rd.active_height_m / dh_coolant
    n_equiv = rd.thermal_power_mw * 1000 / \
        (rd.avg_linear_heat_kw_m * rd.active_height_m)
    rows, mass_flux = heat_transfer(rd, flow_cell, dh, h_in, flow_rod)
    pressure = hydraulics(rd, flow_cell, dh, flow_rod, rows)
    # Пик горячего твэла задан отдельно от средней мощности.
    peak_factor = np.pi / 2
    hot_avg_linear = rd.hot_peak_linear_kw_m / peak_factor
    hot_flow_rod = flow_rod * rd.hot_flow_factor
    hot_rows, hot_mass_flux = heat_transfer(
        rd, flow_cell, dh, h_in, hot_flow_rod, avg_linear_kw_m=hot_avg_linear
    )
    hot_pressure = hydraulics(rd, flow_cell, dh, hot_flow_rod, hot_rows)
    max_ratio = max(r['q_over_G'] for r in rows)
    max_wall = max(r['Twall'] for r in rows)
    return dict(
        area=area,
        flow_cell=flow_cell,
        dh=dh,
        h_in=h_in,
        h_out=h_out,
        dh_coolant=dh_coolant,
        total_flow=total_flow,
        flow_rod=flow_rod,
        n_equiv=n_equiv,
        rows=rows,
        mass_flux=mass_flux,
        pressure=pressure,
        peak_factor=peak_factor,
        hot_avg_linear=hot_avg_linear,
        hot_flow_rod=hot_flow_rod,
        hot_rows=hot_rows,
        hot_mass_flux=hot_mass_flux,
        hot_pressure=hot_pressure,
        max_ratio=max_ratio,
        max_wall=max_wall,
    )
