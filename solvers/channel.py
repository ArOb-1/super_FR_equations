import numpy as np
from iapws import IAPWS97
from physics.power_profile import axial_profile, axial_integral
from physics.heat_transfer import calculate_alpha
from physics.fuel_thermal import temperature_fuel


def heat_transfer(rd, flow_area, D_h, h_in, flow_rod, n=11,
                  avg_linear_kw_m=None, correlation='Watts & Chou'):
    G = flow_rod / flow_area
    if avg_linear_kw_m is None:
        avg_linear_kw_m = rd.avg_linear_heat_kw_m
    # Расчётные сечения по высоте активной зоны.
    dz = np.r_[0.0, (np.arange(20) + 0.5) *
               rd.active_height_m / 20, rd.active_height_m]
    data = []
    for z in dz:
        x = z / rd.active_height_m
        # Интеграл профиля обеспечивает баланс мощности и энтальпии.
        norm_integral = axial_integral(x, rd.axial_power_case)
        enthalpy = h_in + avg_linear_kw_m*rd.active_height_m/flow_rod * norm_integral
        st = IAPWS97(P=rd.reactor_pressure_mpa, h=enthalpy)
        tb = st.T - 273.15
        q_linear = avg_linear_kw_m*1000 * axial_profile(x, rd.axial_power_case)
        q_flux = q_linear / (np.pi*rd.fuel_rod_diameter_m)
        if q_flux < 1e-9:
            t_wall, alpha, Bu, Re, Gr = tb, np.nan, 0., np.nan, 0.
        else:
            t_wall = tb + 20
            converged = False
            alpha_prev = None
            for it in range(100):
                alpha, Bu, Re, Gr = calculate_alpha(
                    correlation, rd.reactor_pressure_mpa, enthalpy, t_wall, G, D_h)
                next_t = tb + q_flux / alpha
                alpha_rel = (abs(alpha-alpha_prev)/alpha
                             if alpha_prev is not None else np.inf)
                if abs(next_t - t_wall) < .05 and alpha_rel < .02:
                    t_wall = next_t
                    converged = True
                    break
                alpha_prev = alpha
                t_wall = .5*t_wall + .5*next_t
            if not converged:
                raise RuntimeError(
                    f'Нет сходимости температуры стенки при z={z:.3f} м')
            alpha, Bu, Re, Gr = calculate_alpha(
                correlation, rd.reactor_pressure_mpa, enthalpy, t_wall, G, D_h)
        t_center = (temperature_fuel(rd, t_wall, q_linear)
                    if rd.calculate_fuel_temperature else np.nan)
        # Сравниваем q/G с ориентиром из приложения Деева.
        q_over_G = q_flux/G
        data.append(dict(z=z, h=enthalpy, Tbulk=tb, rho=st.rho, ql=q_linear/1000,
                         qflux=q_flux, alpha=alpha, Twall=t_wall,
                         Tcenter=t_center, Bu=Bu, Re=Re,
                         Grbar=Gr, q_over_G=q_over_G))
    return data, G
