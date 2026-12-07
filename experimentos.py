"""Reproduz todas as figuras e números do artigo.

Uso:  python experimentos.py            (todos; ≈ 10-20 min)
      python experimentos.py 1 3        (só os experimentos 1 e 3)
Saídas: figuras/*.pdf|png  e  resultados/resultados.json
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
from scipy.signal import find_peaks

from ca_epidemia import AutomatoEpidemico, ParametrosAC, S, E, I, R, edo, fractal

RAIZ = Path(__file__).resolve().parent
FIG = RAIZ / "figuras"
RES = RAIZ / "resultados"
FIG.mkdir(exist_ok=True)
RES.mkdir(exist_ok=True)

CMAP = ListedColormap(["#e8eef4", "#f2b134", "#c8102e", "#3b6ea5"])  # S E I R
CORES_EPS = {0.0: "#c8102e", 0.1: "#f2b134", 1.0: "#3b6ea5"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 200})

resultados: dict = {}


def salvar(fig, nome):
    fig.savefig(FIG / f"{nome}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{nome}.png", bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------
# Experimento 1: SIR fechado — AC local x mistura parcial x campo médio (EDO)
# ----------------------------------------------------------------------------
def experimento1(L=200, R0=3.0, gamma=0.1, reps=10):
    p = ParametrosAC.p_para_R0(R0, gamma)
    base = ParametrosAC(p=p, gamma=gamma)
    t_ode, s_ode, i_ode, r_ode = edo.sir(base.beta, base.taxa_gamma, 0.0,
                                         [1 - 10 / L**2, 10 / L**2], 1500)
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6))
    res = {"p": p, "R0_campo_medio": R0, "T": base.transmissibilidade,
           "r_inf_edo": edo.tamanho_final(R0)}
    for eps in (0.0, 0.1, 1.0):
        par = ParametrosAC(p=p, gamma=gamma, epsilon=eps)
        finais, picos, t_picos, duracoes = [], [], [], []
        for k in range(reps):
            ac = AutomatoEpidemico(L, par, seed=100 + k)
            ac.semear(10)
            h, _ = ac.rodar(3000)
            finais.append(h[-1, R]); picos.append(h[:, I].max())
            t_picos.append(int(h[:, I].argmax())); duracoes.append(len(h) - 1)
            ax[0].plot(h[:, I], color=CORES_EPS[eps], lw=0.7, alpha=0.5,
                       label=rf"AC, $\varepsilon={eps:g}$" if k == 0 else None)
            ax[1].plot(h[:, R], color=CORES_EPS[eps], lw=0.7, alpha=0.5)
        res[f"eps={eps:g}"] = {
            "r_inf_media": float(np.mean(finais)), "r_inf_dp": float(np.std(finais)),
            "pico_I_media": float(np.mean(picos)), "t_pico_media": float(np.mean(t_picos)),
            "duracao_media": float(np.mean(duracoes))}
    ax[0].plot(t_ode, i_ode, "k--", lw=1.2, label="EDO (campo médio)")
    ax[1].plot(t_ode, r_ode, "k--", lw=1.2)
    for a, lab, tag in ((ax[0], "Fração infecciosa $I$", "a"),
                        (ax[1], "Fração recuperada $R$", "b")):
        a.set_xlabel("tempo (passos)"); a.set_ylabel(lab); a.set_xlim(0, 1500)
        a.text(-0.18, 1.02, tag, transform=a.transAxes, fontweight="bold", fontsize=11)
    ax[0].set_yscale("log"); ax[0].set_ylim(1e-4, 0.5)
    ax[0].legend(frameon=False, fontsize=7)
    salvar(fig, "fig1_sir_curvas")

    # instantâneos da onda epidêmica local
    par = ParametrosAC(p=ParametrosAC.p_para_R0(5.0, gamma), gamma=gamma)
    ac = AutomatoEpidemico(L, par, seed=7)
    c = L // 2   # bloco 3x3 central de infecciosos (evita extinção imediata)
    ac.grade[c - 1:c + 2, c - 1:c + 2] = I
    ac.ja_infectado[c - 1:c + 2, c - 1:c + 2] = True
    tempos = (40, 100, 160)
    _, fotos = ac.rodar(max(tempos), parar_sem_infeccao=False, instantaneos=tempos)
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    for a, t in zip(ax, tempos):
        a.imshow(fotos[t], cmap=CMAP, vmin=0, vmax=3, interpolation="nearest")
        a.set_title(f"t = {t}"); a.axis("off")
    salvar(fig, "fig2_onda_sir")
    resultados["exp1_sir"] = res


# ----------------------------------------------------------------------------
# Experimento 2: tamanho final x R0 — limiar local de percolação
# ----------------------------------------------------------------------------
def experimento2(L=150, gamma=0.1, reps=6):
    R0s = np.round(np.arange(0.5, 6.01, 0.25), 2)
    res = {"R0": R0s.tolist(), "T": [], "edo": [], "transmissibilidade": []}
    for eps in (0.0, 0.1, 1.0):
        med, dp = [], []
        for R0 in R0s:
            par = ParametrosAC(p=ParametrosAC.p_para_R0(R0, gamma), gamma=gamma, epsilon=eps)
            vals = []
            for k in range(reps):
                ac = AutomatoEpidemico(L, par, seed=1000 + k)
                ac.semear(10)
                h, _ = ac.rodar(5000)
                vals.append(h[-1, R])
            med.append(float(np.mean(vals))); dp.append(float(np.std(vals)))
        res[f"eps={eps:g}"] = {"media": med, "dp": dp}
    res["edo"] = [edo.tamanho_final(r) for r in R0s]
    res["transmissibilidade"] = [ParametrosAC(p=ParametrosAC.p_para_R0(r, gamma),
                                              gamma=gamma).transmissibilidade for r in R0s]

    fig, ax = plt.subplots(figsize=(3.6, 2.7))
    for eps in (0.0, 0.1, 1.0):
        d = res[f"eps={eps:g}"]
        ax.errorbar(R0s, d["media"], yerr=d["dp"], fmt="o", ms=3, capsize=1.5,
                    color=CORES_EPS[eps], label=rf"AC, $\varepsilon={eps:g}$")
    ax.plot(R0s, res["edo"], "k--", lw=1.2, label=r"EDO: $r_\infty=1-e^{-R_0 r_\infty}$")
    ax.axvline(1, color="gray", lw=0.6, ls=":")
    ax.set_xlabel(r"$R_0$ de campo médio"); ax.set_ylabel(r"tamanho final $r_\infty$")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    salvar(fig, "fig3_tamanho_final")

    # limiar empírico do AC local: primeiro R0 em que r_inf médio > 0.5
    loc = np.array(res["eps=0"]["media"])
    idx = int(np.argmax(loc > 0.5))
    res["limiar_local_R0"] = float(R0s[idx])
    res["limiar_local_T"] = float(res["transmissibilidade"][idx])
    resultados["exp2_tamanho_final"] = res


# ----------------------------------------------------------------------------
# Experimento 3: SEIR com demografia — equilíbrio endêmico e oscilações
# ----------------------------------------------------------------------------
def experimento3(L=300, T=6000, R0=8.0, gamma=0.1, sigma=0.2, mu=1 / 1000,
                 importacao=1e-6):
    p = ParametrosAC.p_para_R0(R0, gamma, mu=mu, sigma=sigma)
    res = {"p": p, "R0_campo_medio": R0, "mu": mu, "sigma": sigma, "gamma": gamma}
    base = ParametrosAC(p=p, gamma=gamma, sigma=sigma, mu=mu)
    b, s_, g_, m_ = base.beta, base.taxa_sigma, base.taxa_gamma, base.taxa_mu
    R0_ode, s_eq, e_eq, i_eq = edo.equilibrio_endemico_seir(b, s_, g_, m_)
    t_ode, s_o, e_o, i_o, _ = edo.seir(b, s_, g_, m_, [1 - 1e-3, 0, 1e-3], T)
    picos_ode, _ = find_peaks(s_o, prominence=1e-3)
    res.update({"S_eq_edo": s_eq, "I_eq_edo": i_eq,
                "periodo_previsto": float(edo.periodo_oscilacoes(R0_ode, m_, g_, s_)),
                "periodo_edo_medido": float(np.diff(t_ode[picos_ode[:4]]).mean())})

    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05])
    axs = fig.add_subplot(gs[0, :2]); axi = fig.add_subplot(gs[1, :2])
    axs.plot(t_ode, s_o, "k--", lw=1, label="EDO")
    axi.plot(t_ode, i_o, "k--", lw=1)
    fotos_local = None
    for eps in (1.0, 0.0):
        par = ParametrosAC(p=p, gamma=gamma, sigma=sigma, mu=mu, epsilon=eps,
                           importacao=importacao)
        ac = AutomatoEpidemico(L, par, seed=42)
        ac.semear(int(1e-3 * L * L))
        h, fotos = ac.rodar(T, parar_sem_infeccao=False,
                            instantaneos=(T,) if eps == 0 else ())
        if eps == 0:
            fotos_local = fotos[T]
        cauda = h[T // 2:]
        res[f"eps={eps:g}"] = {"S_medio": float(cauda[:, S].mean()),
                               "I_medio": float(cauda[:, I].mean()),
                               "I_cv": float(cauda[:, I].std() / cauda[:, I].mean())}
        if eps == 0:   # período das oscilações sustentadas: distância média entre picos de S
            picos, _ = find_peaks(h[:, S], prominence=0.1, distance=300)
            res["eps=0"]["picos_S"] = picos.tolist()
            res["eps=0"]["periodo_medido"] = float(np.diff(picos).mean())
        axs.plot(h[:, S], color=CORES_EPS[eps], lw=0.8, label=rf"AC, $\varepsilon={eps:g}$")
        axi.plot(h[:, I], color=CORES_EPS[eps], lw=0.8)
    axs.axhline(s_eq, color="gray", lw=0.6, ls=":")
    axs.set_ylabel("$S$"); axs.legend(frameon=False, fontsize=7, ncol=3)
    axi.set_ylabel("$I$"); axi.set_yscale("log"); axi.set_xlabel("tempo (passos)")
    axs.text(-0.1, 1.02, "a", transform=axs.transAxes, fontweight="bold", fontsize=11)
    axr = fig.add_subplot(gs[:, 2])
    axr.imshow(fotos_local, cmap=CMAP, vmin=0, vmax=3, interpolation="nearest")
    axr.set_title(rf"$\varepsilon=0$, t = {T}", fontsize=8); axr.axis("off")
    axr.text(-0.05, 1.02, "b", transform=axr.transAxes, fontweight="bold", fontsize=11)
    fig.tight_layout()
    salvar(fig, "fig4_seir_endemico")
    resultados["exp3_seir"] = res


# ----------------------------------------------------------------------------
# Experimento 4: dimensão de similaridade — Regra 90 e aglomerado epidêmico
# ----------------------------------------------------------------------------
def rodar_ate_borda(ac: AutomatoEpidemico, T_max: int) -> None:
    """Evolui até a epidemia acabar ou o conjunto já infectado tocar a borda
    (evita que o aglomerado 'dê a volta' no contorno periódico)."""
    m = ac.ja_infectado
    for _ in range(T_max):
        ac.passo()
        if not (ac.grade == I).any():
            break
        if m[0].any() or m[-1].any() or m[:, 0].any() or m[:, -1].any():
            break


def experimento4(gamma=0.1, L=257, reps=10):
    res = {}
    # (a) Regra 90 -> triângulo de Sierpinski: D_sim = log 3 / log 2
    tri = fractal.automato_elementar(90, 2 * 512 + 1, 512)
    D90, e90, tam90, n90 = fractal.dimensao_box_counting(tri[:, 1:], faixa=(1, 8))
    # (escala 1 excluída: a Regra 90 ocupa só sítios alternados da rede)
    res["regra90"] = {"D_box": D90, "erro": e90,
                      "D_similaridade": fractal.dimensao_similaridade(3, 0.5)}

    # (b) conjunto de células já infectadas no AC local, a partir de 1 semente
    Ts = [0.28, 0.30, 0.35, 0.50]
    res["aglomerados"] = []
    maiores = {}
    c = L // 2
    for Tt in Ts:
        p = Tt * gamma / (1 - Tt * (1 - gamma))   # inverte T = p/(p+g-pg)
        par = ParametrosAC(p=p, gamma=gamma)
        Ds, mascaras = [], []
        for k in range(reps):
            ac = AutomatoEpidemico(L, par, seed=5000 + k)
            ac.grade[c - 1:c + 2, c - 1:c + 2] = I
            ac.ja_infectado[c - 1:c + 2, c - 1:c + 2] = True
            rodar_ate_borda(ac, 8000)
            m = ac.ja_infectado
            tocou = m[0].any() or m[-1].any() or m[:, 0].any() or m[:, -1].any()
            if not tocou:   # só aglomerados que atravessam a janela (percolantes)
                continue
            janela = m[c - 64:c + 64, c - 64:c + 64]   # região central 128x128
            D, e, tam, n = fractal.dimensao_box_counting(janela, faixa=(0, 6))
            Ds.append(D)
            mascaras.append(m.copy())
        res["aglomerados"].append({"T": Tt, "p": p, "n_validos": len(Ds),
                                   "D_media": float(np.mean(Ds)) if Ds else None,
                                   "D_dp": float(np.std(Ds)) if Ds else None})
        # aglomerado típico: o de D mais próximo da mediana
        maiores[Tt] = (mascaras[int(np.argmin(np.abs(np.array(Ds) - np.median(Ds))))]
                       if Ds else None)

    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    ax[0].imshow(tri[:256, 256:769], cmap="Greys", interpolation="nearest")
    ax[0].set_title("Regra 90 (Sierpinski)"); ax[0].axis("off")
    Tcrit = 0.30
    if maiores[Tcrit] is not None:
        ax[1].imshow(maiores[Tcrit], cmap="Greys", interpolation="nearest")
    ax[1].set_title(f"já infectados, T = {Tcrit:.2f}", fontsize=9); ax[1].axis("off")
    ax[0].set_title("Regra 90 (Sierpinski)", fontsize=9)
    ax[2].loglog(tam90, n90, "o-", ms=3, color="k",
                 label=f"Regra 90: D = {D90:.3f}")
    if maiores[Tcrit] is not None:
        Dc, _, tc, nc = fractal.dimensao_box_counting(
            maiores[Tcrit][c - 64:c + 64, c - 64:c + 64], faixa=(0, 6))
        ax[2].loglog(tc, nc, "s-", ms=3, color="#c8102e",
                     label=f"AC, T = {Tcrit:.2f}: D = {Dc:.3f}")
    ax[2].set_xlabel(r"lado da caixa $\epsilon$ (células)"); ax[2].set_ylabel(r"$N(\epsilon)$")
    ax[2].legend(frameon=False, fontsize=7)
    for a, tag in zip(ax, "abc"):
        a.text(-0.08, 1.04, tag, transform=a.transAxes, fontweight="bold", fontsize=11)
    fig.tight_layout()
    salvar(fig, "fig5_fractal")
    resultados["exp4_fractal"] = res


if __name__ == "__main__":
    import sys
    todos = {1: experimento1, 2: experimento2, 3: experimento3, 4: experimento4}
    escolhidos = [int(a) for a in sys.argv[1:]] or list(todos)   # ex.: python experimentos.py 1 4
    arq = RES / "resultados.json"
    if arq.exists() and len(escolhidos) < len(todos):   # preserva resultados não refeitos
        resultados.update(json.loads(arq.read_text(encoding="utf-8")))
    for n in escolhidos:
        t0 = time.time()
        todos[n]()
        print(f"{todos[n].__name__} concluído em {time.time() - t0:.0f} s", flush=True)
    with open(arq, "w", encoding="utf-8") as fh:
        json.dump(resultados, fh, indent=2, ensure_ascii=False)
    print(json.dumps(resultados, indent=1, ensure_ascii=False))
