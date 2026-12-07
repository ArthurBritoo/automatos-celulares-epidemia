"""Autômato celular estocástico para os modelos SIR/SEIR (Keeling & Rohani, cap. 1-2).

Cada célula de uma rede quadrada L x L (contorno periódico) é um indivíduo em
um dos estados S (suscetível), E (exposto), I (infeccioso) ou R (recuperado).
A atualização é síncrona e em tempo discreto (1 passo = 1 unidade de tempo):

* S -> I (SIR) ou S -> E (SEIR) com probabilidade
      P_inf = 1 - (1 - p) ** n_eff,
  onde n_eff = (1 - eps) * k + eps * z * i_global, k é o número de vizinhos
  infecciosos (vizinhança de Moore, z = 8, ou de von Neumann, z = 4) e
  i_global é a fração de infecciosos na rede inteira. eps = 0 é o autômato
  puramente local; eps = 1 é a mistura homogênea (campo médio) do modelo de EDO.
* E -> I com probabilidade sigma por passo (período latente geométrico).
* I -> R com probabilidade gamma por passo (período infeccioso geométrico).
* Demografia (opcional): cada célula morre com probabilidade mu por passo e é
  substituída por um recém-nascido suscetível (população constante).
* Importação (opcional): cada suscetível pode ser infectado de fora com
  probabilidade `importacao` por passo, evitando a extinção estocástica.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

S, E, I, R = 0, 1, 2, 3
NOMES_ESTADOS = ("S", "E", "I", "R")

VIZINHANCAS = {
    "moore": ((-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)),
    "von_neumann": ((-1, 0), (1, 0), (0, -1), (0, 1)),
}


def contar_vizinhos(mascara: np.ndarray, deslocamentos) -> np.ndarray:
    """Número de vizinhos com `mascara` verdadeira (contorno periódico)."""
    m = mascara.astype(np.int8)
    total = np.zeros(mascara.shape, dtype=np.int8)
    for dy, dx in deslocamentos:
        total += np.roll(m, (dy, dx), axis=(0, 1))
    return total


@dataclass
class ParametrosAC:
    p: float                    # prob. de transmissão por contato infeccioso por passo
    gamma: float                # prob. de recuperação por passo (I -> R)
    sigma: float | None = None  # prob. E -> I por passo; None => modelo SIR
    mu: float = 0.0             # taxa de natalidade = mortalidade por passo
    epsilon: float = 0.0        # fração de contatos globais (0 = local, 1 = campo médio)
    importacao: float = 0.0     # prob. de infecção externa por suscetível por passo
    vizinhanca: str = "moore"

    @property
    def z(self) -> int:
        return len(VIZINHANCAS[self.vizinhanca])

    @property
    def seir(self) -> bool:
        return self.sigma is not None

    # --- correspondência com o modelo de EDO (tempo contínuo) -------------
    @property
    def beta(self) -> float:
        """Taxa de transmissão equivalente: 1-(1-p)^(z i) = 1-exp(-beta i)."""
        return -self.z * np.log1p(-self.p)

    @property
    def taxa_gamma(self) -> float:
        return -np.log1p(-self.gamma)

    @property
    def taxa_sigma(self) -> float | None:
        return None if self.sigma is None else -np.log1p(-self.sigma)

    @property
    def taxa_mu(self) -> float:
        return -np.log1p(-self.mu) if self.mu > 0 else 0.0

    @property
    def R0_campo_medio(self) -> float:
        """R0 do modelo de EDO equivalente (Keeling & Rohani, caps. 1-2)."""
        g, m = self.taxa_gamma, self.taxa_mu
        r0 = self.beta / (g + m)
        if self.seir:
            s = self.taxa_sigma
            r0 *= s / (s + m)
        return r0

    @property
    def transmissibilidade(self) -> float:
        """Prob. T de um infeccioso transmitir a um vizinho suscetível fixo
        durante todo o seu período infeccioso (sem demografia):
        T = 1 - E[(1-p)^D], D ~ Geométrica(gamma) => T = p / (p + gamma - p*gamma)."""
        return self.p / (self.p + self.gamma - self.p * self.gamma)

    @staticmethod
    def p_para_R0(R0: float, gamma: float, z: int = 8, mu: float = 0.0,
                  sigma: float | None = None) -> float:
        """Inverte R0_campo_medio para obter p."""
        g = -np.log1p(-gamma)
        m = -np.log1p(-mu) if mu > 0 else 0.0
        fator = 1.0
        if sigma is not None:
            s = -np.log1p(-sigma)
            fator = s / (s + m)
        beta = R0 * (g + m) / fator
        return float(-np.expm1(-beta / z))


class AutomatoEpidemico:
    def __init__(self, L: int, params: ParametrosAC, seed: int | None = None):
        self.L = L
        self.par = params
        self.rng = np.random.default_rng(seed)
        self.grade = np.full((L, L), S, dtype=np.int8)
        self.ja_infectado = np.zeros((L, L), dtype=bool)
        self._desloc = VIZINHANCAS[params.vizinhanca]
        self.t = 0

    # ------------------------------------------------------------------
    def semear(self, n: int = 1, centro: bool = False, estado: int = I) -> None:
        if centro:
            c = self.L // 2
            self.grade[c, c] = estado
            self.ja_infectado[c, c] = True
            return
        idx = self.rng.choice(self.L * self.L, size=n, replace=False)
        self.grade.flat[idx] = estado
        self.ja_infectado.flat[idx] = True

    def condicao_endemica(self, s: float, e: float, i: float) -> None:
        """Inicializa a rede aleatoriamente com frações (s, e, i, 1-s-e-i)."""
        u = self.rng.random((self.L, self.L))
        g = np.full((self.L, self.L), R, dtype=np.int8)
        g[u < s + e + i] = I
        g[u < s + e] = E
        g[u < s] = S
        self.grade = g
        self.ja_infectado = g != S

    # ------------------------------------------------------------------
    def passo(self) -> None:
        par, g = self.par, self.grade
        infecciosos = g == I
        k = contar_vizinhos(infecciosos, self._desloc)
        n_eff = (1.0 - par.epsilon) * k
        if par.epsilon > 0:
            n_eff = n_eff + par.epsilon * par.z * infecciosos.mean()
        p_inf = -np.expm1(n_eff * np.log1p(-par.p))  # 1 - (1-p)^n_eff
        if par.importacao > 0:
            p_inf = 1.0 - (1.0 - p_inf) * (1.0 - par.importacao)

        u = self.rng.random(g.shape)
        novo = g.copy()
        infectados_agora = (g == S) & (u < p_inf)
        if par.seir:
            novo[infectados_agora] = E
            novo[(g == E) & (u < par.sigma)] = I
        else:
            novo[infectados_agora] = I
        novo[infecciosos & (u < par.gamma)] = R
        self.ja_infectado |= infectados_agora

        if par.mu > 0:
            mortes = self.rng.random(g.shape) < par.mu
            novo[mortes] = S
        self.grade = novo
        self.t += 1

    def contagens(self) -> np.ndarray:
        return np.bincount(self.grade.ravel(), minlength=4)

    def rodar(self, T: int, parar_sem_infeccao: bool = True,
              instantaneos: tuple[int, ...] = ()) -> tuple[np.ndarray, dict]:
        """Simula T passos. Devolve (historico[t, estado] em frações, {t: grade})."""
        N = self.L * self.L
        hist = [self.contagens() / N]
        fotos = {0: self.grade.copy()} if 0 in instantaneos else {}
        for _ in range(T):
            self.passo()
            c = self.contagens()
            hist.append(c / N)
            if self.t in instantaneos:
                fotos[self.t] = self.grade.copy()
            if parar_sem_infeccao and c[I] == 0 and c[E] == 0 and self.par.importacao == 0:
                break
        return np.array(hist), fotos
