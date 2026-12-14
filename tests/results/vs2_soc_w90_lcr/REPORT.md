# VS2 com SOC (HSE06): transporte do wtb2kwant (Kwant) x Wannier90 (transport_mode = lcr)

Fita zigzag W = 6 Å, região de 5+2 células. O Wannier90 só lê matrizes reais: o H complexo foi incorporado em [[Re H, -Im H], [Im H, Re H]], para o qual T_W90 = 2 T (a metade dele é comparada).

| sistema | orbitais/célula (reais) | max abs(T_W90/2 - T_Kwant) | rms | media(T) |
|---|---|---|---|---|
| ideal | 560 | 5.39e-06 | 1.01e-06 | 4.161 |
| desordenado | 560 | 2.01e-03 | 3.62e-04 | 1.878 |
