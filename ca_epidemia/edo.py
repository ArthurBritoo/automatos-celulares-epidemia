"""Modelos determinísticos de campo médio (Keeling & Rohani, 2008, caps. 1 e 2).

Todas as variáveis são frações da população (S + E + I + R = 1).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def sir(beta: float, gamma: float, mu: float, y0, T: float, n_pontos: int = 2001):
    """SIR fechado (mu = 0) ou com demografia (mu > 0)."""
    def f(_, y):
        s, i = y
        return [mu - beta * s * i - mu * s, beta * s * i - (gamma + mu) * i]

    t = np.linspace(0, T, n_pontos)
    sol = solve_ivp(f, (0, T), y0, t_eval=t, rtol=1e-9, atol=1e-12, method="LSODA")
    s, i = sol.y
    return t, s, i, 1 - s - i


def seir(beta: float, sigma: float, gamma: float, mu: float, y0, T: float,
         n_pontos: int = 4001):
    """SEIR com demografia."""
    def f(_, y):
        s, e, i = y
        return [mu - beta * s * i - mu * s,
                beta * s * i - (sigma + mu) * e,
                sigma * e - (gamma + mu) * i]

    t = np.linspace(0, T, n_pontos)
    sol = solve_ivp(f, (0, T), y0, t_eval=t, rtol=1e-9, atol=1e-12, method="LSODA")
    s, e, i = sol.y
    return t, s, e, i, 1 - s - e - i


def tamanho_final(R0: float) -> float:
    """Solução não trivial de r_inf = 1 - exp(-R0 r_inf)."""
    if R0 <= 1:
        return 0.0
    return brentq(lambda r: r - 1 + np.exp(-R0 * r), 1e-12, 1.0)


def equilibrio_endemico_seir(beta, sigma, gamma, mu):
    """Equilíbrio endêmico do SEIR com demografia."""
    R0 = beta * sigma / ((sigma + mu) * (gamma + mu))
    s = 1 / R0
    e = mu * (1 - s) / (sigma + mu)
    i = mu * (R0 - 1) / beta
    return R0, s, e, i


def periodo_oscilacoes(R0, mu, gamma, sigma=None):
    """Período das oscilações amortecidas, T ~ 2 pi sqrt(A G),
    com A = 1/(mu (R0-1)) (idade média de infecção) e G o tempo de geração."""
    A = 1 / (mu * (R0 - 1))
    G = 1 / (gamma + mu) + (0 if sigma is None else 1 / (sigma + mu))
    return 2 * np.pi * np.sqrt(A * G)
