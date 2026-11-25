import numpy as np
from iapws import IAPWS97

from config import ReactorData
from output_paths import RESULTS_DIR, create_output_directories
from physics.geometry import geometry
from studies.comparison import compare_correlations


def main():
    rd = ReactorData()
    create_output_directories()

    _, flow_cell, dh, *_ = geometry(rd)
    h_in = IAPWS97(P=rd.reactor_pressure_mpa,
                   T=rd.inlet_temperature_c + 273.15).h
    h_out = IAPWS97(P=rd.reactor_pressure_mpa,
                    T=rd.outlet_temperature_c + 273.15).h
    flow_rod = rd.avg_linear_heat_kw_m * rd.active_height_m / (h_out - h_in)
    hot_flow_rod = flow_rod * rd.hot_flow_factor
    hot_avg_linear = rd.hot_peak_linear_kw_m / (np.pi / 2)

    summary, _ = compare_correlations(
        rd, flow_cell, dh, h_in, flow_rod, hot_flow_rod,
        hot_avg_linear, RESULTS_DIR,
    )
    for item in summary:
        print(f"{item['Канал']} | {item['Корреляция']}: "
              f"T оболочки max={item['Макс. температура оболочки, °C']:.2f} °C; "
              f"Δ к Watts={item['ΔTоб,max к Watts, °C']:+.2f} °C")
    print(f"Результаты: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
