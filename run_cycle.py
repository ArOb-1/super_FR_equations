from config import ReactorData
from visualization.cycle_plots import plot_ts_diagram
from reporting.cycle_report import generate_cycle_report
from studies.thermodynamics_cycle import calculate_cycle
import sys
import os
sys.path.append(os.path.dirname(os.path.abspath(__file__)))


def main():
    print("Запуск термодинамического расчета цикла SuperFR...")
    rd = ReactorData()
    results = calculate_cycle(rd)
    generate_cycle_report(results)
    plot_ts_diagram(results)


if __name__ == "__main__":
    main()
