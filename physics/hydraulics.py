import numpy as np
from iapws import IAPWS97


def hydraulics(rd, area, Dh, mass_rod, rows):
    G = mass_rod/area
    # Интегрируем трение и гидростатику с учётом изменения плотности.
    rho = np.array([r['rho'] for r in rows])
    z = np.array([r['z'] for r in rows])
    mu = np.array(
        [IAPWS97(P=rd.reactor_pressure_mpa, h=r['h']).mu for r in rows])
    re = G*Dh/mu
    f = np.where(re < 3e4, .316*re**(-.25), .184*re**(-.2))
    dp_fric = np.trapezoid(f*G**2/(2*rho*Dh), z)
    dp_grav = np.trapezoid(rho*9.81, z)
    dp_accel = G**2*(1/rho[-1]-1/rho[0])

    if rd.local_resistance_sum_K is None:
        dp_local = None
    else:
        # Коэффициент K должен быть приведён к входной плотности и скорости.
        dp_local = rd.local_resistance_sum_K*G**2/(2*rho[0])
    partial = dp_fric+dp_grav+dp_accel
    return dict(fric=dp_fric, grav=dp_grav, accel=dp_accel,
                local=dp_local, partial=partial,
                total=partial+dp_local if dp_local is not None else None,
                Re_min=np.min(re), Re_max=np.max(re))
