"""Autômatos elementares de Wolfram e dimensão de similaridade / box-counting.

Para um conjunto autossimilar formado por N cópias de si mesmo reduzidas pelo
fator s, a dimensão de similaridade é D = log N / log(1/s). Para conjuntos
gerados por simulação, estimamos D pelo método de contagem de caixas:
N(eps) ~ eps^(-D), em que N(eps) é o número de caixas de lado eps que tocam o
conjunto.
"""
from __future__ import annotations

import numpy as np


def automato_elementar(regra: int, largura: int, passos: int,
                       inicial: np.ndarray | None = None) -> np.ndarray:
    """Evolui o autômato celular elementar `regra` (0-255) de Wolfram.
    Linha t do resultado = configuração no tempo t (contorno fixo em 0)."""
    tabela = np.array([(regra >> k) & 1 for k in range(8)], dtype=np.uint8)
    if inicial is None:
        inicial = np.zeros(largura, dtype=np.uint8)
        inicial[largura // 2] = 1
    hist = np.zeros((passos, largura), dtype=np.uint8)
    hist[0] = inicial
    for t in range(1, passos):
        x = hist[t - 1]
        esq = np.concatenate(([0], x[:-1]))
        dir_ = np.concatenate((x[1:], [0]))
        hist[t] = tabela[4 * esq + 2 * x + dir_]
    return hist


def dimensao_similaridade(n_copias: int, fator: float) -> float:
    return np.log(n_copias) / np.log(1 / fator)


def contagem_caixas(mascara: np.ndarray, tamanhos=None):
    """Devolve (tamanhos, N(tamanho)) para a máscara booleana 2D."""
    mascara = np.asarray(mascara, dtype=bool)
    h, w = mascara.shape
    if tamanhos is None:
        lado_max = min(h, w)
        tamanhos = 2 ** np.arange(0, int(np.log2(lado_max)) - 1)
    contagens = []
    for s in tamanhos:
        H, W = (h // s) * s, (w // s) * s
        blocos = mascara[:H, :W].reshape(H // s, s, W // s, s).any(axis=(1, 3))
        contagens.append(blocos.sum())
    return np.asarray(tamanhos), np.asarray(contagens)


def dimensao_box_counting(mascara: np.ndarray, tamanhos=None, faixa=None):
    """Ajuste linear de log N vs log(1/eps). `faixa` = (i0, i1) índices usados.
    Devolve (D, erro_padrao, tamanhos, contagens)."""
    tam, cont = contagem_caixas(mascara, tamanhos)
    sel = slice(*(faixa or (0, len(tam))))
    x, y = np.log(1 / tam[sel]), np.log(cont[sel])
    coef, cov = np.polyfit(x, y, 1, cov=True)
    return coef[0], float(np.sqrt(cov[0, 0])), tam, cont
