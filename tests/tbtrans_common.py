"""Potencial compartilhado pelos dois lados da comparação wtb2kwant x TBtrans (sem dependências além de numpy).

Átomo = (c, p, j, s): c = célula do lead (N períodos) ao longo do transporte, p = período dentro da célula,
j = fileira de células unitárias ao longo da largura, s = átomo da célula unitária (0 Mo, 1 S de baixo, 2 S de cima).
O dispositivo tem ncell = nwin + 2 células: a primeira e a última são os eletrodos (V = 0).
"""
import numpy as np

V_BARRIER = 0.4      # eV, nas duas células centrais
V_ANDERSON = 0.15    # eV, desordem uniforme em [-V, V] nas células de dentro
SEED = 7


def potential(ncell, N, Nw):
    """Array V[c, p, j, s] (eV)."""
    rng = np.random.default_rng(SEED)
    V = V_ANDERSON * (2 * rng.random((ncell, N, Nw, 3)) - 1)
    V[0] = 0.0
    V[-1] = 0.0
    V[ncell // 2 - 1: ncell // 2 + 1] += V_BARRIER
    return V
