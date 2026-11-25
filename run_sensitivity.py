import numpy as np
from iapws import IAPWS97

from config import ReactorData
from physics.geometry import geometry
from physics.hydraulics import hydraulics
from solvers.channel import heat_transfer

from output_paths import RESULTS_DIR

from sensitivity_config import SensitivitySettings

from studies.sensitivity import (
    run_one_parameter_study,
)

from reporting.sensitivity_report import (
    save_sensitivity_results,
)

from visualization.sensitivity_plots import (
    plot_one_parameter_study,
)


def run_sensitivity(nominal, calculate_case, settings=None):

    if settings is None:
        settings = SensitivitySettings()

    output_dir = RESULTS_DIR

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("=" * 65)
    print("SUPERFR — АНАЛИЗ ЧУВСТВИТЕЛЬНОСТИ")
    print("=" * 65)

    print(f"Канал: {settings.channel}")
    print(f"Точек на параметр: {settings.points}")

    results = run_one_parameter_study(
        settings=settings,
        nominal=nominal,
        calculate_case=calculate_case,
    )

    report_paths = save_sensitivity_results(
        results=results,
        output_dir=output_dir,
    )

    plot_paths = plot_one_parameter_study(
        results=results,
        nominal=nominal,
        settings=settings,
        output_dir=output_dir,
    )

    successful = sum(
        row["status"] == "OK"
        for row in results
    )

    print("\nРЕЗУЛЬТАТЫ ИССЛЕДОВАНИЯ")
    print(f"Всего расчётов: {len(results)}")
    print(f"Успешных: {successful}")
    print(f"Неуспешных: {len(results) - successful}")

    for path in (*report_paths, *plot_paths):
        print(f"Сохранено: {path}")

    return results



def build_nominal(settings):
    rd = ReactorData()
    _, area, _, *_ = geometry(rd)
    h_in = IAPWS97(P=rd.reactor_pressure_mpa,
                   T=rd.inlet_temperature_c + 273.15).h
    h_out = IAPWS97(P=rd.reactor_pressure_mpa,
                    T=rd.outlet_temperature_c + 273.15).h
    flow = rd.avg_linear_heat_kw_m * rd.active_height_m / (h_out - h_in)
    peak = rd.avg_linear_heat_kw_m * np.pi / 2
    if settings.channel == "hot":
        flow *= rd.hot_flow_factor
        peak = rd.hot_peak_linear_kw_m
    elif settings.channel != "average":
        raise ValueError("Неизвестный тип канала")
    return {
        "mass_flux": flow / area,
        "linear_power": peak,
        "inlet_temperature": rd.inlet_temperature_c,
        "pressure": rd.reactor_pressure_mpa,
        "gas_gap": rd.assumed_diametral_gap_m * 1000,
    }


def calculate_case(inputs, correlation):
    """Передача параметров существующему решателю без изменения моделей."""
    rd = ReactorData()
    rd.reactor_pressure_mpa = inputs["pressure"]
    rd.inlet_temperature_c = inputs["inlet_temperature"]
    rd.assumed_diametral_gap_m = inputs["gas_gap"] / 1000
    _, area, dh, *_ = geometry(rd)
    h_in = IAPWS97(P=rd.reactor_pressure_mpa,
                   T=rd.inlet_temperature_c + 273.15).h
    flow = inputs["mass_flux"] * area
    mean_power = inputs["linear_power"] / (np.pi / 2)
    rows, _ = heat_transfer(rd, area, dh, h_in, flow,
                            avg_linear_kw_m=mean_power,
                            correlation=correlation)
    pressure = hydraulics(rd, area, dh, flow, rows)
    heated = [r for r in rows if np.isfinite(r["alpha"])]
    wall = max(rows, key=lambda r: r["Twall"])
    fuel = max(rows, key=lambda r: r["Tcenter"])
    return {
        "max_wall_temperature": float(wall["Twall"]),
        "max_fuel_temperature": float(fuel["Tcenter"]),
        "outlet_temperature": float(rows[-1]["Tbulk"]),
        "min_alpha": float(min(r["alpha"] for r in heated)),
        "max_alpha": float(max(r["alpha"] for r in heated)),
        "pressure_drop": float(pressure["partial"] / 1000),
        "max_q_over_G": float(max(r["q_over_G"] for r in rows)),
        "z_max_wall": float(wall["z"]),
        "z_max_fuel": float(fuel["z"]),
    }


def main():
    settings = SensitivitySettings()
    nominal = build_nominal(settings)
    run_sensitivity(nominal, calculate_case, settings)


if __name__ == "__main__":
    main()
