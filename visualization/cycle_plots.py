import matplotlib.pyplot as plt
from iapws import IAPWS97
import numpy as np
from output_paths import THERMAL_PLOTS_DIR


def plot_ts_diagram(results):
    # Построение пограничной кривой (бинодали)
    T_crit = IAPWS97(x=0).Tc - 273.15  # Критическая температура в °C

    # Левая ветвь (насыщенная жидкость)
    T_liq = np.linspace(0, T_crit, 100)
    s_liq = [IAPWS97(T=t + 273.15, x=0).s for t in T_liq]

    # Правая ветвь (сухой насыщенный пар)
    T_vap = np.linspace(0, T_crit, 100)
    s_vap = [IAPWS97(T=t + 273.15, x=1).s for t in T_vap]

    plt.figure(figsize=(10, 7))
    plt.plot(s_liq, T_liq, 'b-', label='Насыщенная жидкость (x=0)')
    plt.plot(s_vap, T_vap, 'r-', label='Сухой насыщенный пар (x=1)')
    plt.fill_betweenx(T_liq, s_liq, s_vap, color='lightblue', alpha=0.3)

    # Нанесение точек цикла
    states = results['states']
    s_cycle = [states[i]['s'] for i in sorted(states.keys())]
    T_cycle = [states[i]['T'] for i in sorted(states.keys())]

    plt.plot(s_cycle, T_cycle, 'o-', color='green',
             linewidth=2, markersize=6, label='Цикл SuperFR')

    # Подписи точек
    for i in sorted(states.keys()):
        plt.annotate(f'{i}', (states[i]['s'], states[i]['T']),
                     textcoords="offset points", xytext=(5, -5), fontsize=9)

    plt.title('T-s диаграмма цикла SuperFR с промежуточным перегревом', fontsize=14)
    # Исправленная размерность
    plt.xlabel('Энтропия s, кДж/(кг·К)', fontsize=12)
    plt.ylabel('Температура T, °C', fontsize=12)
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.legend()
    plt.xlim(0, 9)
    plt.ylim(0, 450)

    # Сохранение в вашу стандартную папку
    plot_path = THERMAL_PLOTS_DIR / 'superfr_ts_diagram.png'
    plt.savefig(plot_path, dpi=300)
    print(f"Диаграмма T-s сохранена: {plot_path}")
    plt.close()
