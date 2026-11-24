import matplotlib.pyplot as plt


def plot_correlations(cases, methods, results, output_dir):
    for case_name, _, _ in cases:
        fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.5))
        for method in methods:
            rows = results[(case_name, method)]
            z = [r['z'] for r in rows]
            axes[0, 0].plot(z, [r['Twall'] for r in rows], label=method)
            axes[0, 1].plot(z, [r['alpha'] for r in rows], label=method)
            axes[1, 0].plot(z, [r['Tcenter'] for r in rows], label=method)
            base = results[(case_name, 'Watts & Chou')]
            axes[1, 1].plot(z, [a['Twall']-b['Twall'] for a, b in zip(rows, base)],
                            label=method)
        for ax, title, ylabel in zip(
                axes.flat,
                ['Температура оболочки', 'Коэффициент теплоотдачи',
                 'Температура центра топлива', 'Отклонение T оболочки от Watts & Chou'],
                ['T оболочки, °C', 'α, Вт/(м²·К)', 'T центра, °C', 'ΔT, °C']):
            ax.set(title=title, xlabel='Высота активной зоны, м', ylabel=ylabel)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        fig.suptitle(f'Сравнение корреляций — {case_name}')
        fig.tight_layout()
        filename = ('superfr_correlations_average.png' if case_name == 'Средний канал'
                    else 'superfr_correlations_hot.png')
        fig.savefig(output_dir/filename, dpi=170)
        plt.close(fig)
