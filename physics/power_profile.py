import numpy as np

# Нормированный косинусный профиль энерговыделения.


def axial_profile(x, cycle='COSINE'):
    x = float(np.clip(x, 0.0, 1.0))
    return float(0.5 * np.pi * np.sin(np.pi * x))


def axial_integral(x, cycle='COSINE'):
    x = float(np.clip(x, 0.0, 1.0))
    return float(0.5 * (1.0 - np.cos(np.pi * x)))
