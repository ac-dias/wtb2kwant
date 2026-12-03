# Validação wtb2kwant: transporte numa lâmina infinita de MoS2

Gerado em 2026-12-03 09:34 por `tests/validate_sheet.py`.
Modelo: MoS2 NP do Wannier90 (`tests/data/mos2_np`), cutoff 1e-5 eV, energias relativas ao E_F do bulk.

A região de espalhamento é uma faixa da lâmina, finita ao longo do transporte e periódica na direção transversal (vetor b, perpendicular ao transporte); os leads são a própria lâmina semi-infinita. A periodicidade transversal entra pelo `kwant.wraparound`: o momento transversal vira o parâmetro k_x (fase por b), e

G/W = (e²/h) (1/2π) ∫ T(E, k⊥) dk⊥ = (e²/h) ⟨T⟩_k / |b|  (por spin).

Referência independente: na lâmina perfeita, T(E, k⊥) = nº de bandas do cristal com velocidade positiva ao longo do transporte naquele k⊥ (`sheet_channel_count`, a partir de H(k) do cristal, sem o Kwant).

## 1. Geometria

| transporte | período do lead T' | período transversal b | \|b\| (Å) | supercélula do lead N | sites na região (30 Å) |
|---|---|---|---|---|---|
| zigzag | (0, -1) | (1, 2) | 5.4829 | 15 | 132 |
| armchair | (0, 1) | (1, 0) | 3.1655 | 8 | 69 |

O período do lead T' forma uma célula primitiva com b (det = ±1) e não precisa ser paralelo ao transporte; a direção de transporte é a normal a b.

## 2. T(E, k⊥) contra as bandas

- zigzag: 121 energias × 48 k⊥: máx. |T − canais| = 2.8e-10 (719 s).
- armchair: 121 energias × 48 k⊥: máx. |T − canais| = 1.8e-10 (373 s).

Convergência em k⊥ da condutância por largura (pelas bandas): máx. |G/W(48 k) − G/W(400 k)| = zigzag 0.207 e²/h/nm, armchair 0.411 e²/h/nm.

![T(E,k)](sheet_T_E_k.png)

## 3. Lâmina × nanofitas

Condutância por largura, G/W (e²/h por nm, por spin). Fitas de 20 Å (perfeitas: T = canais das bandas da fita), divididas pela largura nominal.

| E − E_F (eV) | lâmina zigzag | lâmina armchair | fita zigzag | fita armchair |
|---|---|---|---|---|
| -2.0 | 8.180 | 7.898 | 5.500 | 7.000 |
| -1.5 | 6.365 | 6.176 | 5.500 | 4.000 |
| -1.0 | 3.192 | 3.222 | 2.000 | 1.000 |
| -0.5 | 4.259 | 4.044 | 3.500 | 3.500 |
| +0.0 | 0.000 | 0.000 | 0.500 | 0.500 |
| +1.0 | 0.000 | 0.000 | 0.500 | 0.000 |
| +1.5 | 0.000 | 0.000 | 0.500 | 1.000 |
| +2.0 | 4.979 | 4.975 | 3.000 | 3.500 |

- Lâmina: G = 0 em [-0.05, +1.68] eV (o gap do bulk, sem bordas). As fitas conduzem dentro do gap pelos estados de borda.
- Anisotropia da lâmina na valência (E < −1,2 eV): máx. |G/W_zz − G/W_ac| = 0.666 e²/h/nm; perto das bordas das bandas G/W é praticamente isotrópico.

![lâmina x fitas](sheet_vs_ribbons.png)

Tempo total: 1344 s.
