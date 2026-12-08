from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from iapws import IAPWS97
from output_paths import THERMAL_PLOTS_DIR


def plot_ts_diagram(results, *, show_heat_input=True, show_extractions=False, show_heaters=True):
    st = results['states']
    aux = results.get('states_aux', {})
    required = ('CN_out', 'FW_lp_out', 'FW_reactor_in', 'MSR_after_1st')
    if any(k not in aux for k in required):
        raise ValueError(
            'Для диаграммы необходимы states_aux новой версии расчёта.')
    fig, ax = plt.subplots(figsize=(11, 7.5))
    ts = np.unique(np.r_[np.linspace(273.16, 640, 350),
                         647.096 - np.geomspace(7.096, 0.0001, 180)])
    sl = [IAPWS97(T=float(t), x=0).s for t in ts]
    sv = [IAPWS97(T=float(t), x=1).s for t in ts]
    s_crit = 4.41202148223476
    sl.append(s_crit)
    sv.append(s_crit)
    tc = np.r_[ts - 273.15, 373.946]
    ax.fill_betweenx(tc, sl, sv, color='#dceaf2', alpha=.65)
    ax.plot(sl, tc, color='#547d9b', lw=1.2, label='Граница насыщения')
    ax.plot(sv, tc, color='#547d9b', lw=1.2)
    ax.scatter(s_crit, 373.946, marker='D', s=28, color='#547d9b', zorder=5)
    ax.annotate('Критическая точка', (s_crit, 373.946),
                xytext=(0, 27), textcoords='offset points', ha='center', fontsize=9,
                color='#365b76')
    used = set()

    def line(points, color, label, style='-', width=1.8):
        ax.plot([p['s'] for p in points], [p['T'] for p in points],
                linestyle=style, color=color, lw=width,
                label=label if label not in used else '_nolegend_', zorder=3)
        used.add(label)
        x = np.array([p['s'] for p in points])
        y = np.array([p['T'] for p in points])
        distance = np.hypot(np.diff(x) / 9, np.diff(y) / 450)
        total = distance.sum()
        if total > .022:
            d = np.r_[0, np.cumsum(distance)]
            a, b = .43 * total, .60 * total
            ax.annotate('', xy=(np.interp(b, d, x), np.interp(b, d, y)),
                        xytext=(np.interp(a, d, x), np.interp(a, d, y)),
                        arrowprops=dict(arrowstyle='-|>', color=color, lw=1.3,
                                        mutation_scale=11), zorder=4)

    def isobar(a, b, color, label):
        if abs(a['P'] - b['P']) > 1e-6:
            raise ValueError('Изобарный процесс: давления концов различаются')
        pts = [a]
        for h in np.linspace(a['h'], b['h'], 100)[1:-1]:
            v = IAPWS97(P=a['P'], h=float(h))
            pts.append({'s': v.s, 'T': v.T - 273.15})
        line(pts + [b], color, label)

    for i, j, cyl in [(1, 2, 'HPT'), (2, 3, 'IPT'), (5, 6, 'LPT')]:
        ports = [p.st for p in results.get('ports', [])
                 if p.cyl == cyl and p.st is not None
                 and st[j]['P'] < p.st['P'] < st[i]['P']]
        ports.sort(key=lambda p: -p['P'])
        line([st[i], *ports, st[j]], '#246746',
             'Расширение в турбинах (по точкам)')
        if show_extractions and ports:
            ax.scatter([p['s'] for p in ports], [p['T'] for p in ports],
                       marker='x', color='#246746', s=25, zorder=5)

    line([st[3], st[4]], '#777777', 'Сепарация (выделение сухого пара)', '--')
    isobar(st[4], aux['MSR_after_1st'], '#bb6534', 'Промежуточный перегрев')
    isobar(aux['MSR_after_1st'], st[5], '#bb6534', 'Промежуточный перегрев')
    isobar(st[6], st[7], '#377ea6', 'Конденсация выхлопного пара')
    line([st[7], aux['CN_out']], '#805a9b', 'Насосы (по точкам)', '--')
    line([aux['FW_lp_out'], st[8]], '#805a9b', 'Насосы (по точкам)', '--')
    if 'fw_in' in aux and 'fw_out' in aux:
        for i, (a, b) in enumerate(zip(aux['fw_in'], aux['fw_out']), 1):
            isobar(a, b, '#a17a28', 'Регенеративный подогрев воды')
    else:
        isobar(aux['CN_out'], aux['FW_lp_out'],
               '#a17a28', 'Регенеративный подогрев воды')
        isobar(st[8], aux['FW_reactor_in'], '#a17a28',
               'Регенеративный подогрев воды')
    if show_heaters and 'fw_out' in aux:
        n_lp = sum(p['P'] < st[8]['P'] for p in aux['fw_out'])
        for i, p in enumerate(aux['fw_out'], 1):
            ax.scatter(p['s'], p['T'], color='#a17a28', s=16, zorder=5)
            if i == len(aux['fw_out']):
                continue
            label = f'ПНД-{i}' if i <= n_lp else f'ПВД-{i}'
            ax.annotate(label, (p['s'], p['T']), xytext=(-12, -9) if i == n_lp else (-12, 8),
                        textcoords='offset points', ha='right', fontsize=8,
                        color='#77591c')
    if show_heat_input:
        isobar(aux['FW_reactor_in'], st[1],
               '#ad3939', 'Основной подвод теплоты')

    offsets = {1: (7, 5), 2: (8, 3), 3: (-16, -15), 4: (7, -14),
               5: (8, 3), 6: (8, -12), 7: (-17, -14), 8: (10, -9)}
    for i in range(1, 9):
        p = st[i]
        ax.scatter(p['s'], p['T'], color='#253b33', s=26, zorder=6)
        ax.annotate('ПП-2' if i == 5 else str(i),
                    (p['s'], p['T']), xytext=offsets[i],
                    textcoords='offset points', fontsize=10, zorder=7)
    for key, label, offset in [('FW_reactor_in', 'ПВД-8 / вход в реактор' if show_heaters else 'Вход в реактор', (8, -10)),
                               ('MSR_after_1st', 'ПП-1', (8, -8))]:
        p = aux[key]
        ax.scatter(p['s'], p['T'], color='#444444', s=23, zorder=6)
        ax.annotate(label, (p['s'], p['T']), xytext=offset,
                    textcoords='offset points', fontsize=9)
    ax.set(title='T–s-диаграмма основного тракта энергетического цикла SuperFR',
           xlabel='Удельная энтропия s, кДж/(кг·К)', ylabel='Температура T, °C',
           xlim=(0, 9), ylim=(0, max(450, st[1]['T']+30)))
    ax.grid(alpha=.22, linestyle='--')
    ax.legend(loc='upper left', fontsize=9, framealpha=.95)
    fig.tight_layout()
    folder = Path(THERMAL_PLOTS_DIR)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / 'superfr_ts_diagram.png'
    fig.savefig(path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Диаграмма T–s сохранена: {path}')
    return path
