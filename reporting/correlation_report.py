import csv
import numpy as np


def write_correlation_reports(results, summary, output_dir):
    detail_path = output_dir/'superfr_correlations_axial.csv'
    with detail_path.open('w', encoding='utf-8-sig', newline='') as f:
        fieldnames = ['Канал', 'Корреляция', 'z, м', 'T воды, °C',
                      'T оболочки, °C', 'α, Вт/(м²·К)', 'T центра, °C',
                      'q″/G, Дж/кг']
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter=';')
        writer.writeheader()
        for (case_name, method), rows in results.items():
            for row in rows:
                writer.writerow({
                    'Канал': case_name, 'Корреляция': method,
                    'z, м': row['z'], 'T воды, °C': row['Tbulk'],
                    'T оболочки, °C': row['Twall'],
                    'α, Вт/(м²·К)': (round(row['alpha'], 2) if np.isfinite(row['alpha']) else ''),
                    'T центра, °C': row['Tcenter'],
                    'q″/G, Дж/кг': row['q_over_G'],
                })

    csv_path = output_dir/'superfr_correlation_comparison.csv'
    with csv_path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter=';')
        w.writeheader()
        w.writerows(summary)

    txt_path = output_dir/'superfr_correlation_comparison.txt'
    with txt_path.open('w', encoding='utf-8') as f:
        f.write('СРАВНЕНИЕ КОРРЕЛЯЦИЙ ТЕПЛООТДАЧИ ДЛЯ SUPERFR\n')
        f.write(
            'Косинусоидальное энерговыделение, 25 МПа. Все исходные данные, кроме корреляции α, одинаковы.\n')
        f.write('Bishop: без поправки на входной участок.\n')
        f.write(
            'Mokry: применима к нормальной/улучшенной теплоотдаче в гладких вертикальных трубах;\n')
        f.write('при ухудшенной теплоотдаче её применение не подтверждено.\n')
        f.write(
            'Сравнение в эквивалентной ячейке стержневой решётки — экстраполяция.\n')
        f.write(
            'Сходство результатов между моделями не является экспериментальной валидацией.\n')
        f.write(
            'При q″/G выше ориентира 600 Дж/кг отсутствие ухудшения теплоотдачи не доказано.\n\n')
        for item in summary:
            f.write(f"{item['Канал']} — {item['Корреляция']}\n")
            for key, value in item.items():
                if key not in ('Канал', 'Корреляция'):
                    f.write(f'  {key}: {value}\n')
            f.write('\n')
