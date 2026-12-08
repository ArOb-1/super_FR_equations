# reporting/cycle_report.py
import pandas as pd


def generate_cycle_report(results):
    print("="*80)
    print("ОТЧЕТ ПО ТЕПЛОФИЗИЧЕСКОМУ РАСЧЕТУ ЦИКЛА SuperFR")
    print("="*80)

    # Таблица состояний
    states_data = []
    for key, state in results['states'].items():
        states_data.append({
            'Точка': key,
            'P, МПа': round(state['P'], 3),
            'T, °C': round(state['T'], 2),
            'h, кДж/кг': round(state['h'], 2),
            's, кДж/(кг·К)': round(state['s'], 4),
            'Сухость (x)': round(state['x'], 4) if state['x'] >= 0 else 'Переохлажд.'
        })

    df_states = pd.DataFrame(states_data)
    print("\n1. Параметры рабочего тела в характерных точках:")
    print(df_states.to_string(index=False))

    # Таблица отборов
    print("\n2. Параметры регенеративных отборов:")
    extractions_data = []
    for i, (P_ext, T_ext, st_ext, alpha_i) in enumerate(
        zip(results['P_extractions'], results['T_extractions'],
            results['states_extractions'], results['alpha'])):
        extractions_data.append({
            'Отбор': f'{i+1}',
            'Тип': 'ПНД' if i < 4 else 'ПВД',
            'P, МПа': round(P_ext, 3),
            'T, °C': round(T_ext, 2),
            'h, кДж/кг': round(st_ext['h'], 2),
            'x': round(st_ext['x'], 4) if st_ext['x'] >= 0 else 'Переохлажд.',
            'Доля, %': round(alpha_i * 100, 2)
        })

    df_extractions = pd.DataFrame(extractions_data)
    print(df_extractions.to_string(index=False))

    # Энергетические характеристики
    print("\n3. Энергетические характеристики:")
    print(f"Массовый расход теплоносителя:      {results['m_total']:.2f} кг/с")
    print(
        f"Удельная работа турбины:           {results['w_turbine']:.2f} кДж/кг")
    print(f"Удельная работа насосов:           {results['w_pump']:.2f} кДж/кг")
    print(f"Подвод теплоты в реакторе (q_in):  {results['q_in']:.2f} кДж/кг")
    print("-" * 40)
    print(
        f"Термический КПД цикла:             {results['eta_thermal']*100:.2f} %")
    print(
        f"КПД брутто (с мех. и эл. потерями):{results['eta_gross']*100:.2f} %")
    print(f"КПД нетто (с учетом СН):           {results['eta_net']*100:.2f} %")
    print("-" * 40)
    print(
        f"Электрическая мощность брутто:     {results['power_gross']:.2f} МВт")
    print(f"Электрическая мощность нетто:      {results['power_net']:.2f} МВт")

    Q_out = results['q_out']

    W_net = results['w_turbine'] - results['w_pump']
    balance_mismatch = abs(
        results['q_in'] - Q_out - W_net) / results['q_in'] * 100

    print(f"Отвод теплоты в конденсаторе (q_out):   {Q_out:.2f} кДж/кг")
    print(f"Невязка энергетического баланса:   {balance_mismatch:.6f} %")
    print("="*80)
