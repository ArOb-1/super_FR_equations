

class ReactorData:
    thermal_power_mw = 1650.0
    reactor_pressure_mpa = 25.0
    inlet_temperature_c = 280.0
    outlet_temperature_c = 400.0
    total_tvs_count = 169
    active_height_m = 2.0
    core_equiv_diameter_m = 2.58
    fuel_rod_diameter_m = 10.0e-3
    cr_layer_thickness_m = 0.025e-3
    zry_layer_thickness_m = 0.625e-3
    lattice_pitch_m = 11.0e-3
    avg_linear_heat_kw_m = 18.0
    # Начальный зазор: параметр, заимствованный из другого варианта SuperFR.
    assumed_diametral_gap_m = 0.20e-3
    # Местные сопротивления не задаём без исходных коэффициентов.
    local_resistance_sum_K = None

    # Выгорание задаётся как сценарий, не как среднее выгорание всех сечений.
    burnup_gwd_t = 0.0
    oxygen_to_metal = 2.00
    fuel_porosity = 0.05
    # На данном этапе рассматриваем только начало топливного цикла.
    axial_power_case = "COSINE"
    gap_scenarios_mm = (0.02, 0.05, 0.10, 0.20, 0.30)
    calculate_fuel_temperature = True
    hot_peak_linear_kw_m = 37.5
    # Условный сценарий: расход горячей ячейки равен расходу средней.
    hot_flow_factor = 1.0
