# VS2 SP: transporte do wtb2kwant (Kwant) x Wannier90 (transport_mode = lcr)

Fita zigzag, W = 12 Å. Região de 4+2 células do lead (o attach_lead acrescenta uma de cada lado): a primeira e a última são os leads do Wannier90 e as 4 do meio, o condutor. "desordenado" = barreira de 0.4 eV nas duas células centrais + desordem de Anderson (±0.15 eV) nas do condutor. 41 energias em [-1.5, 1.5] eV.

| sistema | spin | orbitais/célula | max abs(T_W90 - T_Kwant) | rms | media(T) |
|---|---|---|---|---|---|
| ideal | up | 275 | 3.51e-02 | 5.49e-03 | 3.293 |
| ideal | dn | 275 | 4.98e-05 | 7.79e-06 | 2.390 |
| desordenado | up | 275 | 7.95e-04 | 1.49e-04 | 0.586 |
| desordenado | dn | 275 | 5.59e-04 | 9.22e-05 | 0.413 |

Notas: (1) o Wannier90 usa eta fixo nos leads: com o eta original (5e-4 eV) o desvio chegou a 0,70 nos
pontos E = -0,750 e 1,125 eV (T = 3 e 7 no Kwant); com eta = 1e-5 eV (tests/w90_tran_read_ht_v3.patch) sobra só
E = -0,750 eV (spin up, sistema ideal), colado numa borda de banda (T_W90 = 2,965 contra 3, e 2,999 em E = -0,74).
(2) Fora desse ponto o acordo é de 8e-4 no caso desordenado e de 5e-5 (spin dn) a 1e-4 no ideal.
(3) O H da região é o mesmo nos dois códigos (a matriz do Kwant), então isto compara o algoritmo de transporte
(funções de Green de superfície e de Landauer) e não a conversão do hamiltoniano.
