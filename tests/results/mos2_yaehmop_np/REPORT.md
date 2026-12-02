# Validação wtb2kwant: base não ortogonal, MoS2 (YAeHMOP, Hückel estendido)

Gerado em 2026-12-02 12:43 por `tests/validate_mos2_yaehmop_np.py`.
Dados: `tests/data/mos2_yaehmop_np` (`huckel-NP.dat` + `basis_set-NP`). Referência: `MoS2.bind.band` (YAeHMOP).
Base: Mo 5s5p4d (9 orbitais), S 3s3p (4 orbitais); 17 orbitais, S ≠ 1.

## 1. Bandas do bulk (problema generalizado) × YAeHMOP

Energias relativas ao VBM, como no script de comparação da interface. A interface do
YAeHMOP desloca o zero de energia por uma constante (7,83 eV), o que não altera as bandas
relativas.

| cutoff H (eV) | cutoff S | vetores R | erro máx. janela VBM−6…+4 eV (meV) | erro máx. todas (meV) | gap (eV) |
|---|---|---|---|---|---|
| 0 | 0 | 97 | 0.008 | 0.44 | 2.312981 |
| 1e-05 | 1e-06 | 55 | 0.095 | 30.16 | 2.313025 |
| 0.0001 | 1e-05 | 37 | 1.347 | 416.85 | 2.311694 |
| 0.001 | 0.0001 | 37 | 10.757 | 3122.27 | 2.316930 |

Referência YAeHMOP: gap = 2.312981 eV.

Modelo usado daqui em diante: cutoff H 0.001 eV, S 0.0001; E_F no meio do gap (-0.0526 eV no zero de energia do arquivo).
- base não ortogonal (S incluído); dimensões periódicas: [0, 1]
- cutoff H 0.001 eV: 2957/14675 elementos; cutoff S 0.0001: 2995/12635 elementos; 37 vetores R
- 0/3 átomos fora da célula de origem (R corrigidos)
- menor autovalor de S(k) (malha 24x24): 2.129e-02

- Script gerado, `bulk_bands` × YAeHMOP: janela 10.76 meV, todas 3125.6 meV

![bulk](bulk_bands_vs_yaehmop.png)

## 2. Termos dependentes da energia no Kwant

- `syst[s(0), t(R)](E) == (H - E_F S) - E S` para 3 energias: 285/285 corretos.

## 3. Nanofitas (W = 12 Å): bandas generalizadas e transmissão

A transmissão usa H' = H − E(S − 1) (exata). Numa fita perfeita ela deve ser igual ao
número de bandas do problema generalizado que cruzam E com velocidade positiva.

| tipo | N (supercélula do lead) | sites/célula | max \|T − canais\| (41 energias) | E_F^fita − E_F^bulk |
|---|---|---|---|---|
| zigzag | 4 | {'Mo1': 5, 'S1': 5, 'S2': 5} | 0.0e+00 | -1.280 eV |
| armchair | 2 | {'Mo1': 8, 'S1': 8, 'S2': 8} | 0.0e+00 | -1.070 eV (isolante, gap 0.188 eV) |

A figura marca o E_F do bulk (meio do gap do cristal 2D) e o da fita neutra.

Tempo (bandas + transmissão): 237 s

![fitas](bands_ribbons.png)

## 4. Curvas I-V (Landauer, banda rígida, 300 K)

T(E) com passo de 0,02 eV, modelo já com o alcance curto (sem cutoff extra); tempo 26 s.
Potencial químico em V = 0: nível de Fermi de cada fita neutra (padrão de `run_iv`).

- zigzag: μ0 − E_F^bulk = -1.280 eV
- armchair: μ0 − E_F^bulk = -1.070 eV

| V (V) | 0.5 | 1 | 1.5 | 2 | 2.5 | 3 |
|---|---|---|---|---|---|---|
| I zigzag (µA) | 57.64 | 140.01 | 228.27 | 388.00 | 505.16 | 603.35 |
| I armchair (µA) | 32.69 | 89.09 | 165.43 | 247.34 | 376.18 | 460.07 |

![iv](iv_ribbons.png)

Tempo total da validação: 266 s.
