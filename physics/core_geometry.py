import numpy as np


def build_core_geometry(rings=7):
    """Формирование шестигранной сетки сборок."""

    assemblies = []

    for q in range(-rings, rings + 1):

        for r in range(-rings, rings + 1):

            s = -q - r

            ring = max(
                abs(q),
                abs(r),
                abs(s),
            )

            if ring > rings:
                continue

            x = np.sqrt(3) * (q + r / 2)
            y = 1.5 * r

            assemblies.append({
                "q": q,
                "r": r,
                "s": s,
                "x": float(x),
                "y": float(y),
                "ring": ring,
            })

    assemblies.sort(
        key=lambda row: (
            row["ring"],
            row["q"],
            row["r"],
        )
    )

    for number, assembly in enumerate(
        assemblies,
        start=1,
    ):

        assembly["assembly_id"] = number

    expected = 1 + 3 * rings * (rings + 1)

    if len(assemblies) != expected:

        raise RuntimeError(
            "Некорректное количество сборок"
        )

    return assemblies
