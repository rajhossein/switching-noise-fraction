import numpy as np
def f2(a, b, g):
    a, b, g = map(lambda v: np.asarray(v, float), (a, b, g))
    A, B, C = -np.expm1(-a), -np.expm1(-b), -np.expm1(-(a + b))
    P = a**2 * (b + 1) + a * b * (b * g + b + 2) + b**2
    return g * (a + b) / (a * P) * ((a + b) * A * B - a * b * (np.exp(-b) * A + np.exp(-a) * B)) / C
def f2_from_rates(kon, koff, keff, p):
    return f2(1 / np.asarray(koff, float), 1 / np.asarray(kon, float), np.asarray(keff, float) / p)
