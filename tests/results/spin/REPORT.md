# Validação wtb2kwant: sistemas com spin (SP e SOC)

Gerado em 2026-12-03 11:29 por `tests/validate_spin.py`.

Convenção do transporte resolvido em spin: T_σ'σ, com σ = spin injetado no lead 0 e
σ' = spin coletado no lead 1 (`uu`, `ud` = entra ↓ e sai ↑, `du`, `dd`). Padrão (`modes`):
spin dos modos propagantes dos leads, T_σ'σ = Tr[t† W₁^σ' t W₀^σ], com t da matriz S e W^σ o
peso de spin dos modos, com a precessão rápida em média ao longo do lead: sem as coerências entre
modos cuja precessão relativa 2π/|Δk| é mais curta que o comprimento de coerência ℓ_c = 1000 Å, e
com a sobreposição de Bloch S(k) do lead. `modes-local`: o mesmo peso medido na célula do lead
vizinha à região, com as coerências. Para comparação: NEGF com Γ projetado nos orbitais da
interface, Γ^σ = {P_σ, Γ}/2 (`sym`) ou P_σ Γ P_σ (`block`). Com spin conservado (SP) todas coincidem.

## 1. Grafeno SP (FHI-aims): bandas contra o DFT

Dados: `tests/data/graphene_aims_sp` (`fhi_tb.ham` + `geometry.in`); referência: `band1xxx.out` (spin ↑) e `band2xxx.out` (spin ↓) do FHI-aims, em 9 pontos k da malha 9×9 usada pela interface (dados reduzidos do repo: entradas com |H| > 1e-5 eV ou |S| > 1e-6 e 9 dos 81 pontos k).
Modelo: 56 spin-orbitais, 2 sites com 28 orbitais (base tier do FHI-aims, 14 por spin e por átomo); acoplamento ↑↓ máximo em H e S: 0.0e+00.

| spin | bandas DFT | desvio constante (= E_F) | máx. desvio, E−E_F ∈ [−20, 10] eV | máx. desvio, todas |
|---|---|---|---|---|
| ↑ | 17 | -5.00957 eV | 6.8e-05 eV | 3.7e-04 eV |
| ↓ | 17 | -5.00957 eV | 6.8e-05 eV | 3.7e-04 eV |

- ↑ e ↓ idênticos (grafeno não magnético): máx. |E↑ − E↓| = 0.0e+00 eV.
- Os `band*.out` do FHI-aims dão energias relativas ao E_F (−5,0096 eV), daí o desvio constante. O FHI-aims escreve 5 casas decimais, o que limita a comparação a ~1e-5 eV.
- Ponto de Dirac em K = (1/3, 1/3): gap 3.6e-04 eV, a 0.000 eV de E_F.

![grafeno SP](graphene_sp_bands_vs_aims.png)

Tempo: 2 s.

## 2. h-BN SP (CRYSTAL)

Dados: `tests/data/hbn_crystal_sp` (`hbn_sp_tb.ham` + `hbn_sp.out`, `--norb B=14,N=14`). O `.out` do CRYSTAL tem só as matrizes de Fock em espaço real, sem bandas, então não há referência DFT direta.

- wtb2kwant × soma de Fourier direta do `.ham` (23 pontos k): 2.9e-12 eV. O leitor, o folding e o agrupamento por site reproduzem o arquivo.
- ↑ e ↓ idênticos (sistema não magnético, acoplamento ↑↓ = 0e+00): 7.7e-13 eV.
- **O próprio `.ham` está com defeito**: H(R) ≠ H(−R)† (máx. 37.2 eV; em S, 0.82), 0 vetor R sem o parceiro −R. As bandas saem metálicas (com 6 bandas ocupadas por spin, VBM em -0.76 eV e CBM em -2.75 eV relativos a E_F), mas o h-BN é isolante com gap de ~6 eV. O problema está na interface do CRYSTAL (`crystal2wtb`), não no wtb2kwant: este conjunto não serve como referência até a interface ser corrigida.

Tempo: 1 s.

## 3. MoS2 SOC (YAeHMOP): bandas contra o YAeHMOP

Dados: `tests/data/mos2_yaehmop_soc` (`huckel-SOC.dat` reduzido + `basis_set-SOC`); referência: `MoS2.bind.band` (YAeHMOP com SOC, 121 pontos k em Γ-M-K-Γ). 34 spin-orbitais; acoplamento ↑↓ máximo 0.10 eV (o SOC mistura os spins).

| grandeza | wtb2kwant | YAeHMOP | diferença |
|---|---|---|---|
| bandas em VBM−6 … VBM+4 eV | | | 7.2e-06 eV |
| todas as bandas | | | 4.4e-04 eV |
| gap | 2.268108 eV | 2.268108 eV | 2.6e-08 eV |
| desdobramento SOC do topo da valência em K | 165.011 meV | 165.011 meV | 2.7e-05 meV |

![MoS2 SOC](mos2_soc_bands_vs_yaehmop.png)

Tempo: 1 s.

## 4. Transporte resolvido em spin

### 4a. SP magnético sintético (MoS2 NP do YAeHMOP + troca ±Δ)

Fita zigzag W = 10 Å (cutoff 1e-3 eV em H, 1e-4 em S), Δ = 0.3 eV, 81 energias. Resultado exato esperado: T↑↑(E) = T_NP(E + Δ), T↓↓(E) = T_NP(E − Δ), sem spin-flip.

- máx. |T↑↑(E) − T_NP(E+Δ)| = 2.5e-12; máx. |T↓↓(E) − T_NP(E−Δ)| = 4.3e-12
- spin-flip: máx. |T↑↓|, |T↓↑| = 1.8e-15; máx. |T − ΣT_σ'σ| = 1.8e-15
- Fita perfeita, canais por spin das bandas (`spin_channel_count`): máx. |T↑↑ − N↑| = 2.6e-12, máx. |T↓↓ − N↓| = 7.3e-13.
- Rota do próprio Kwant (`conservation`: lei de conservação S_z nos leads, `smatrix.transmission((1, s'), (0, s))`): máx. |T↑↑ − T↑↑(modes)| = 5.6e-12, máx. |T↓↓ − T↓↓(modes)| = 2.0e-12; contra o exato: 7.1e-12 e 4.1e-12; spin-flip 0.0e+00.
- Tempo: 49 s.

![SP magnético](sp_magnetic_spin_transmission.png)

### 4b. Grafeno SP (FHI-aims): canais ↑ e ↓

Fita zigzag W = 8 Å (cutoff 1e-3 eV em H, 1e-4 em S).

| E − E_F (eV) | canais (bandas) | T | T↑↑ | T↓↓ | T↑↓ + T↓↑ |
|---|---|---|---|---|---|
| -1.0 | 2 | 2.000000 | 1.000000 | 1.000000 | -5.7e-16 |
| -0.2 | 2 | 2.000000 | 1.000000 | 1.000000 | 2.2e-16 |
| +0.3 | 2 | 2.000000 | 1.000000 | 1.000000 | 5.4e-16 |
| +1.0 | 10 | 10.000000 | 5.000000 | 5.000000 | 1.9e-15 |

T↑↑ = T↓↓ = T/2 = canais/2 (máx. desvio 5.9e-12). Rota do próprio Kwant (`conservation`): máx. diferença para `modes` 1.3e-11. Tempo: 70 s.

### 4c. MoS2 SOC: componentes de spin e spin-flip

Fitas W = 12 Å (cutoff 1e-3 eV em H, 1e-4 em S), 81 energias em [−2, 2] eV.

| fita | projeção | máx. \|T − ΣT_σ'σ\| | componente mínima | máx. spin-flip / T | mediana spin-flip / T | máx. \|N↑ − (T↑↑ + T↑↓)\| |
|---|---|---|---|---|---|---|
| zigzag | `modes` | 1.8e-15 | +0.001 | 0.226 | 1.6e-03 | 0.001 |
| zigzag | `modes`, ℓ_c = 0 | 2.7e-15 | +0.001 | 0.226 | 1.6e-03 | 0.003 |
| zigzag | `modes-local` | 1.8e-15 | +0.001 | 0.224 | 1.5e-03 | 0.002 |
| zigzag | `sym` | 4.4e-14 | -0.385 | 0.267 | 2.3e-03 | 0.799 |
| zigzag | `block` | 1.4e+00 | +0.000 | 0.269 | 6.5e-05 | 0.301 |
| armchair | `modes` | 1.8e-15 | +0.001 | 0.016 | 5.8e-03 | 0.002 |
| armchair | `modes`, ℓ_c = 0 | 2.7e-15 | +0.003 | 0.492 | 1.7e-02 | 0.003 |
| armchair | `modes-local` | 2.7e-15 | +0.001 | 0.016 | 6.0e-03 | 0.002 |
| armchair | `sym` | 7.5e-14 | -0.178 | 0.112 | 6.0e-03 | 0.089 |
| armchair | `block` | 4.7e+00 | +0.000 | 0.699 | 4.1e-04 | 1.506 |

T total = canais das bandas em todas as energias (máx. desvio 6.1e-12).

Energias com maior spin-flip em `modes`, comparadas com `sym`:

| fita | E − E_F (eV) | T | `modes`: ↑↑ / ↓↓ / ↑↓ / ↓↑ | `sym`: ↑↑ / ↓↓ / ↑↓ / ↓↑ | canais ↑ / ↓ |
|---|---|---|---|---|---|
| zigzag | -1.40 | 4.000 | 1.988 / 1.735 / 0.138 / 0.138 | 2.115 / 2.379 / -0.268 / -0.226 | 2.13 / 1.87 |
| zigzag | -1.35 | 4.000 | 1.810 / 1.461 / 0.365 / 0.365 | 1.567 / 1.365 / +0.437 / +0.631 | 2.17 / 1.83 |
| zigzag | -1.25 | 2.000 | 0.960 / 0.589 / 0.226 / 0.226 | 1.062 / 1.345 / -0.153 / -0.254 | 1.19 / 0.81 |
| zigzag | -1.20 | 2.000 | 0.992 / 0.852 / 0.078 / 0.078 | 1.002 / 1.104 / -0.038 / -0.069 | 1.07 / 0.93 |
| armchair | -2.00 | 8.000 | 3.955 / 3.955 / 0.045 / 0.045 | 3.952 / 3.943 / +0.052 / +0.053 | 4.00 / 4.00 |
| armchair | -1.20 | 4.000 | 1.980 / 1.980 / 0.020 / 0.020 | 2.040 / 2.046 / -0.047 / -0.039 | 2.00 / 2.00 |
| armchair | -0.95 | 4.000 | 1.968 / 1.968 / 0.032 / 0.032 | 1.945 / 2.059 / -0.034 / +0.030 | 2.00 / 2.00 |
| armchair | +1.90 | 2.000 | 0.990 / 0.990 / 0.010 / 0.010 | 0.994 / 0.999 / -0.004 / +0.011 | 1.00 / 1.00 |

- `modes` mede o spin nos modos propagantes dos leads, a mesma grandeza dos canais por spin (N_σ): as componentes são ≥ 0, somam exatamente T, e o T coletado em cada spin acompanha N_σ.
- Perto de E_F e na banda de condução o spin é quase conservado, como esperado para o MoS2, em que o SOC dominante (tipo Ising) conserva S_z. O spin-flip só cresce em cruzamentos de bandas da valência em que o SOC mistura orbitais pares e ímpares.
- `modes` com ℓ_c = 0 (média completa, só k iguais coerentes) mostra por que há um comprimento de coerência: na banda de condução da fita armchair os dois spins formam pares quase degenerados (|Δk| ~ 1e-4–1e-3 por célula, precessão em microns) cujos modos de Bloch têm spin misturado; a média completa conta essa precessão lenta como spin-flip (até ~0,5 T), embora um spin puro injetado continue puro na escala do dispositivo.
- `sym` e `block` projetam o spin nos orbitais da interface, onde Γ inclui o acoplamento lead-região, que mistura os spins. Nesses cruzamentos as componentes ficam instáveis: negativas com `sym` e com soma muito maior que T com `block` (colunas acima). Ficam só como comparação.
- Tempo: 1111 s.

![MoS2 SOC spin](mos2_soc_spin_transmission.png)

### 4d. Separação por spin com SOC: dependência da interface do lead

Com SOC, modos com k diferentes podem ter spins não ortogonais: o spin de uma superposição precessa ao longo do lead, e as componentes medidas num ponto (`modes-local`, `sym`, `block`) dependem de onde se mede. `modes` usa o spin médio ao longo do lead e não deveria depender nem do comprimento da região de espalhamento nem da supercélula do lead. Fita perfeita; a região cresce em células inteiras do lead (o Kwant completa a última célula).

| sistema | projeção | máx. spin-flip | máx. variação com o comprimento (1→2, 3 células) | máx. variação com a supercélula (N₀→N₀+1, N₀+2) |
|---|---|---|---|---|
| MoS2 SOC zigzag 12 Å (N₀ = 4; 6 energias de maior spin-flip) | `modes` | 0.730 | 5.9e-12 | 1.8e-06 |
| MoS2 SOC zigzag 12 Å (N₀ = 4; 6 energias de maior spin-flip) | `modes`, ℓ_c = 0 | 0.730 | 5.9e-12 | 4.1e-12 |
| MoS2 SOC zigzag 12 Å (N₀ = 4; 6 energias de maior spin-flip) | `modes-local` | 0.732 | 1.3e-05 | 9.4e-04 |
| MoS2 SOC zigzag 12 Å (N₀ = 4; 6 energias de maior spin-flip) | `sym` | 1.068 | 1.2e-02 | 1.6e-02 |
| MoS2 SOC armchair 12 Å (N₀ = 2; 6 energias de maior spin-flip) | `modes` | 0.090 | 8.1e-07 | 3.6e-07 |
| MoS2 SOC armchair 12 Å (N₀ = 2; 6 energias de maior spin-flip) | `modes`, ℓ_c = 0 | 0.727 | 6.3e-12 | 7.0e-09 |
| MoS2 SOC armchair 12 Å (N₀ = 2; 6 energias de maior spin-flip) | `modes-local` | 0.093 | 5.5e-05 | 1.7e-03 |
| MoS2 SOC armchair 12 Å (N₀ = 2; 6 energias de maior spin-flip) | `sym` | 0.104 | 2.8e-03 | 2.8e-03 |
| teste: SOC com S descartado, zigzag 8 Å (N₀ = 3; 37 energias) | `modes` | 1.905 | 1.0e-02 | 6.4e-03 |
| teste: SOC com S descartado, zigzag 8 Å (N₀ = 3; 37 energias) | `modes`, ℓ_c = 0 | 1.905 | 1.1e-11 | 7.8e-11 |
| teste: SOC com S descartado, zigzag 8 Å (N₀ = 3; 37 energias) | `modes-local` | 2.069 | 2.9e-01 | 1.8e-01 |
| teste: SOC com S descartado, zigzag 8 Å (N₀ = 3; 37 energias) | `sym` | 2.164 | 1.7e-01 | 1.7e-01 |

- `modes` com ℓ_c = 0 (média completa) não depende da interface do lead: diferenças de arredondamento, mesmo com spin-flip da ordem de 2. Com ℓ_c = 1000 Å sobra uma dependência pequena e esperada: os pares com precessão um pouco mais longa que ℓ_c são mantidos coerentes, e o spin deles gira ~Δk ΔL quando a interface se desloca ΔL (aqui ~20 Å), com |Δk| < 2π/ℓ_c. No modelo de teste isso dá ~1e-2 (varredura: 0,35 com ℓ_c = 300 Å, 6e-4 com 3000 Å, < 1e-7 com 1e4 Å); no MoS2, ≤ 2e-6. A métrica dos modos e o peso de spin usam a sobreposição de Bloch S(k) do lead; com o S só da célula (truncado na borda) sobrava uma dependência de ~1e-3 com a supercélula na base não ortogonal.
- `modes-local` e `sym` medem o spin num ponto e mudam com o comprimento e com a supercélula, pouco no MoS2 real (spin-flip pequeno) e até ~0,3 no modelo de teste, 30 vezes mais que `modes`.

![sensibilidade](soc_lead_interface_sensitivity.png)

Tempo: 437 s.

### 4e. Spin-flip criado na região de espalhamento

**Campo de troca transversal** b σ_x (b = 0.15 eV) em todos os sites da região (zigzag 10 Å, comprimento 15 Å), com leads de spin puro (`add_onsite`). Com Δ = 0 os estados |±x⟩ desacoplam e o resultado é exato: t↑↑ = (t₊ + t₋)/2 e t↓↑ = (t₊ − t₋)/2, com t± do modelo NP com ±b na região. Com Δ ≠ 0 (ferromagneto) não há fórmula fechada, mas a rota `conservation` do Kwant continua exata (os leads conservam S_z; a região não).

| caso | grandeza | máx. diferença |
|---|---|---|
| Δ = 0 eV | `modes` × `conservation` | 5.2e-12 |
| Δ = 0 eV | `modes-local` × `conservation` | 5.2e-12 |
| Δ = 0 eV | `modes` × exato (T↑↑, T↓↓, T↑↓, T↓↑) | 1.6e-12 |
| Δ = 0.3 eV | `modes` × `conservation` | 5.9e-12 |
| Δ = 0.3 eV | `modes-local` × `conservation` | 5.9e-12 |

![campo transversal](spin_flip_transverse_field.png)

**Desordem de Anderson no MoS2 SOC** (`add_potential`, V uniforme em [−w/2, w/2] por site, com a sobreposição S): fita zigzag 8 Å (cutoff 3e-3 eV em H, 3e-4 em S), região de 30 Å, média de 6 realizações.

| w (eV) | componente mínima | máx. \|T − ΣT_σ'σ\| | ⟨spin-flip⟩/⟨T⟩, \|E\| < 0,5 eV | ⟨spin-flip⟩/⟨T⟩, banda de condução (E > 0,9 eV) | ⟨spin-flip⟩/⟨T⟩, valência (E < −1 eV) |
|---|---|---|---|---|---|
| 0 | +0.0e+00 | 8.9e-16 | 1.2e-03 | 1.8e-03 | 2.0e-02 |
| 0.5 | +0.0e+00 | 1.3e-15 | 1.2e-03 | 2.1e-03 | 2.0e-02 |
| 1 | +0.0e+00 | 6.7e-16 | 1.2e-03 | 2.9e-03 | 4.3e-02 |

- A desordem não depende do spin: o spin-flip vem do SOC. Perto do E_F e na banda de condução o SOC do MoS2 é do tipo Ising (conserva S_z) e a fração de spin-flip continua pequena mesmo com T bem reduzida. Na valência, onde o SOC mistura os spins, o espalhamento pela desordem aumenta a fração de spin-flip.

![desordem](soc_disorder_spin_flip.png)

Tempo: 131 s.

### 4f. Curvas I-V resolvidas em spin (MoS2 SOC, `run_iv`)

T(E) com passo de 0,02 eV, 300 K; tempo 578 s.
Potencial químico em V = 0: nível de Fermi de cada fita neutra (padrão de `run_iv`): zigzag -1.257 eV, armchair -1.060 eV em relação ao E_F do bulk.

| fita | V (V) | I total (µA) | I↑↑ | I↓↓ | I↑↓ | I↓↑ | I total − ΣI_σ'σ |
|---|---|---|---|---|---|---|---|
| zigzag | 1 | 128.386 | 63.819 | 60.966 | 1.8003 | 1.8003 | -0.0000 |
| zigzag | 2 | 367.937 | 184.188 | 176.506 | 3.6217 | 3.6217 | -0.0000 |
| zigzag | 3 | 579.109 | 288.151 | 279.955 | 5.5014 | 5.5014 | -0.0000 |
| armchair | 1 | 87.522 | 43.381 | 43.381 | 0.3803 | 0.3803 | -0.0000 |
| armchair | 2 | 242.420 | 120.326 | 120.326 | 0.8836 | 0.8836 | -0.0000 |
| armchair | 3 | 453.859 | 214.962 | 214.956 | 11.9709 | 11.9709 | -0.0000 |

![iv](iv_soc.png)

![iv spin](iv_soc_spin.png)

Tempo total: 2380 s.
