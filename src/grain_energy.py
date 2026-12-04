import numpy as np


def moduli_terms(E_alpha, E_beta, nu):
    dE = E_alpha - E_beta
    base = (1 - 2 * nu) * E_alpha + E_beta
    return dE, base


def elastic_energy(R, R_alpha, E_alpha, E_beta, nu, strain):
    x = np.asarray(R, dtype=float) / R_alpha
    dE, base = moduli_terms(E_alpha, E_beta, nu)
    den = base + dE * x**2
    a_alpha = base * strain / den
    a_beta = 2 * (1 - nu) * E_alpha * strain / den
    zeta = dE / base
    pref = np.pi * R_alpha**2 / ((1 + nu) * (1 - 2 * nu))
    q_alpha = pref * E_alpha * a_alpha**2 * (1 - x**2) * (1 + (1 - 2 * nu) * zeta**2 * x**2)
    q_beta = pref * E_beta * a_beta**2 * x**2
    return q_alpha + q_beta


def boundary_energy(R, gamma):
    return 2 * np.pi * gamma * np.asarray(R, dtype=float)


def elastic_energy_numerical(R, R_alpha, E_alpha, E_beta, nu, strain):
    def lame(E):
        return E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    la, ma = lame(E_alpha)
    lb, mb = lame(E_beta)
    R = max(float(R), 1e-12 * R_alpha)
    M = np.array([[0.0, R_alpha, 1.0 / R_alpha],
                  [R, -R, -1.0 / R],
                  [2 * (lb + mb), -2 * (la + ma), 2 * ma / R**2]])
    B, C, D = np.linalg.solve(M, np.array([strain * R_alpha, 0.0, 0.0]))
    srr = 2 * (la + ma) * C - 2 * ma * D / R_alpha**2
    return np.pi * srr * strain * R_alpha**2


def elastic_release_rate(R, R_alpha, E_alpha, E_beta, nu, strain=1.0, h=None):
    h = 1e-6 * R_alpha if h is None else h
    return (elastic_energy(R + h, R_alpha, E_alpha, E_beta, nu, strain)
            - elastic_energy(R - h, R_alpha, E_alpha, E_beta, nu, strain)) / (2 * h)


def critical_strain(R, R_alpha, E_alpha, E_beta, nu, gamma):
    slope = elastic_release_rate(R, R_alpha, E_alpha, E_beta, nu, 1.0)
    return np.where(slope < 0, np.sqrt(2 * np.pi * gamma / np.abs(slope)), np.nan)


def lame_constants(R, R_alpha, E_alpha, E_beta, nu, strain):
    dE, base = moduli_terms(E_alpha, E_beta, nu)
    x = R / R_alpha
    den = base + dE * x**2
    a_alpha = base * strain / den
    a_beta = 2 * (1 - nu) * E_alpha * strain / den
    return a_beta, a_alpha, dE / base * a_alpha * R**2


def fields(r, R, R_alpha, E_alpha, E_beta, nu, strain):
    B, C, D = lame_constants(R, R_alpha, E_alpha, E_beta, nu, strain)
    r = np.asarray(r, dtype=float)
    inside = r < R
    k_b = E_beta / ((1 + nu) * (1 - 2 * nu))
    k_a = E_alpha / ((1 + nu) * (1 - 2 * nu))
    g_a = E_alpha / (1 + nu)
    rr = np.where(r == 0, 1e-30, r)
    u = np.where(inside, B * r, C * r + D / rr)
    s_rr = np.where(inside, k_b * B, k_a * C - g_a * D / rr**2)
    s_tt = np.where(inside, k_b * B, k_a * C + g_a * D / rr**2)
    return u, s_rr, s_tt


def release_rate_exact(R, R_alpha, E_alpha, E_beta, nu, strain=1.0):
    dE, base = moduli_terms(E_alpha, E_beta, nu)
    den = base + dE * (R / R_alpha) ** 2
    return -4 * np.pi * E_alpha * dE * (1 - nu) * base * R * strain**2 / ((1 + nu) * (1 - 2 * nu) * den**2)


def critical_strain_exact(R, R_alpha, E_alpha, E_beta, nu, gamma):
    dE, base = moduli_terms(E_alpha, E_beta, nu)
    den = base + dE * (R / R_alpha) ** 2
    return den * np.sqrt((1 + nu) * (1 - 2 * nu) * gamma / (2 * (1 - nu) * E_alpha * dE * base * R))
