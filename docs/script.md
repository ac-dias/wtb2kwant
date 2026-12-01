# The generated script

## Structure

1.  A header comment with run instructions, and a docstring with the input files, sites, conversion notes and conventions.

2.  **Parameters:** `SYSTYPE`, `EFERMI`, `SCISSORS`, `SHIFT_TO_FERMI`, `PRIM_VECS` (Å), `SITES` (name, species, position, orbital labels), `ONSITE` (one block per site) and `HOPPINGS` (list of `(R, s, t, block)` with $\text{block}=\left\langle s,\mathbf{0}\right|\hat H\left|t,\mathbf{R}\right\rangle$).

3.  **Builders and tools** ([Table 1](#tab-api)).

4.  `main()`: the zigzag/armchair example, with bands, top views and transmission.

<a id="tab-api"></a>
**Table 1.** Functions available in the generated script. Energies are relative to $E_F$ when `SHIFT_TO_FERMI = True`.

| Function                                              | Description                                                                                                                                                                                |
|:------------------------------------------------------|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `make_lattice()`                                      | Kwant polyatomic lattice (one sublattice per site).                                                                                                                                        |
| `make_bulk(lat=None)`                                 | Bulk builder with 2D symmetry (template for `fill`).                                                                                                                                       |
| `bulk_hk(kfrac)`, `bulk_sk(kfrac)`                    | Bulk $H(\mathbf{k})$ and $S(\mathbf{k})$, $\mathbf{k}$ fractional (NumPy only).                                                                                                            |
| `bulk_bands(kfrac)`                                   | Bulk eigenvalues (generalized problem if $S\neq\mathbb{1}$).                                                                                                                               |
| `ribbon_period(kind)`                                 | Period vector for `"zigzag"` ($\mathbf{a}_1$), `"armchair"` (shortest integer vector $\perp\mathbf{a}_1$) or any `(m, n)`.                                                                 |
| `make_ribbon(kind, width, supercell=1)`               | Infinite ribbon of width `width` (Å).                                                                                                                                                      |
| `ribbon_hsk(rib)`, `ribbon_bands(rib, nk)`            | Exact ribbon $H(k)$, $S(k)$ and bands for any hopping range (generalized problem if $S\neq\mathbb{1}$).                                                                                    |
| `min_supercell(kind, width)`                          | Smallest lead supercell that Kwant can finalize.                                                                                                                                           |
| `make_two_terminal(kind, width, length)`              | Scattering region and two ribbon leads.                                                                                                                                                    |
| `conductance(syst, energies, nproc)`                  | $T_{0\to1}(E)$ in $e^2/h$ (no spin factor), parallelized over energies.                                                                                                                    |
| `spin_conductance(syst, energies, nproc, projection)` | SP/SOC: dict with the total $T$ and the spin components `uu`, `ud`, `du`, `dd` and `mix` ([Spin-resolved transport](#spin-resolved-transport)). |
| `spin_transmission(fsyst, E)`                         | The same at one energy, from the NEGF formula.                                                                                                                                             |
| `orbital_spins()`, `has_spin_labels()`                | Spin ($\pm1$) of each orbital from the `up:`/`dn:` labels; whether spin-resolved transport is available.                                                                                   |
| `channel_count(rib, energies)`                        | Number of right-moving bands: the expected $T$ of a perfect ribbon.                                                                                                                        |
| `ribbon_fermi_level(rib, kT, nk, info)` | Fermi level of the neutral ribbon (charge neutrality with the bulk Mulliken charges of each site); see [Fermi level of a ribbon](#ribbon-fermi-level). |
| `bulk_site_occupations(mesh, kT)` | Mulliken occupation of each site in the neutral 2D crystal. |
| `ribbon_info`, `plot_ribbon_top`                      | Sites per cell; top view of the ribbon.                                                                                                                                                    |
| `landauer_current(E, T, V, kT)`                       | Landauer current $I(V)$ in $\mu$A from a tabulated $T(E)$.                                                                                                                                 |
| `run_iv(widths, vmax, ...)`                           | Fine $T(E)$ and $I$–$V$ curves of both ribbons, with figure and data files (spin-resolved for SP/SOC), with $\mu_0$ = Fermi level of each neutral ribbon by default (`fermi_ref`). Returns `(energies, biases, res)`, with `res[kind] = (T, I, spin)`.                 |

## Command-line options of the example

    python kwant_model.py [--width-zz W] [--width-ac W] [--emin E] [--emax E]
                          [--nk NK] [--no-transport] [--ne NE] [--length L]
                          [--nproc P] [--hop-cutoff X] [-o FIGURE]
    python kwant_model.py --iv [--vrange VMIN VMAX] [--nv NV] [--de DE] [--temperature K]
                          [--hop-cutoff X] [--length L] [--nproc P] [-o FIGURE]
    # SP/SOC only
                          [--no-spin] [--spin-projection {modes,sym,block,conservation}]
# --iv only
                          [--fermi {ribbon,bulk}]

Widths and lengths are in Å (default 20 and 30). The energy window defaults to $[-3, 3]$ eV around $E_F$, sampled with `--ne` 61 energies for $T(E)$. The output is the figure (default `bands_ribbons.png`) and, when transport is enabled, `<figure>_transmission.dat` with the columns $E$, $T_\text{zigzag}$ and $T_\text{armchair}$.

With `--iv`, the script skips the band plots. It computes $T(E)$ on a fine grid (step `--de`, default 0.01 eV) and the $I$–$V$ curves at `--temperature` (default 300 K), using the method of [Current–voltage characteristics](validation.md#current-voltage). The bias range is set with `--vrange VMIN VMAX`. The default is 0 to 3 V; `--vmax V` is a shortcut for `--vrange 0 V`. Negative biases are allowed: with symmetric bias $I(-V)=-I(V)$. The energy window of $T(E)$ automatically covers $E_F \pm [\max(|V_\text{min}|,|V_\text{max}|)/2 + 10k_BT]$. The number of bias points is set with `--nv` (default 61). If `--hop-cutoff` is not given, it uses $10^{-3}$ eV. The outputs are `iv_ribbons.png`, `iv_ribbons_T.dat` and `iv_ribbons_IV.dat`. The zero-bias chemical potential $\mu_0$ is, by default (`--fermi ribbon`), the Fermi level of each neutral ribbon ([Fermi level of a ribbon](#ribbon-fermi-level)), computed with the same hopping cutoff as the transmission; $T(E)$ is then tabulated and written relative to that level, one per ribbon, and the `.dat` headers record the shift from the bulk $E_F$. `--fermi bulk` uses the bulk Fermi level instead, as before version 0.4.0.

For SP and SOC models whose orbitals carry `up:`/`dn:` labels, both modes also resolve the transmission (and, with `--iv`, the current) by spin channel ([Spin-resolved transport](#spin-resolved-transport)). The components are drawn in the transmission panels and appended as extra columns to the `.dat` files (`T_<ribbon>_<s'><s>`, `I_<ribbon>_<s'><s>`). With `--iv`, a second figure `iv_ribbons_spin.png` shows $T_{\sigma'\sigma}(E)$ and $I_{\sigma'\sigma}(V)$ for each ribbon. `--no-spin` turns this off.

## Spin-resolved transport {#spin-resolved-transport}

SP and SOC Hamiltonians carry the spin explicitly: each Kwant site holds the up and down spin-orbitals of an atom, and the orbital labels in `SITES` start with `up:` or `dn:`. The labels come from the `.basis` file, from the spin blocks of the `.ham` or SP `tb_hr.dat`, or, for Wannier90 SOC, from `--soc-spin-order`. By default (`projection="modes"`) `spin_conductance` measures the spin on the propagating modes of the leads:

$$
T_{\sigma'\sigma}(E) = \operatorname{Tr}\!\left[t^\dagger\, W_1^{\sigma'}\, t\, W_0^{\sigma}\right],
$$

where $\sigma$ is the spin injected from lead 0, $\sigma'$ the spin collected in lead 1, $t$ the $1\leftarrow0$ block of the scattering matrix (`kwant.smatrix`), $W_0^\sigma$ the spin weight of the incoming modes of lead 0 and $W_1^{\sigma'}$ that of the outgoing modes of lead 1. $W^\uparrow = M^{-1/2} A^\dagger P_\uparrow A\, M^{-1/2}$, with $A = S^{1/2}\phi$ the propagating-mode wave functions on the lead cell next to the scattering region (with the cell overlap $S$ in a non-orthogonal basis) and $M = A^\dagger A$; $W^\downarrow = \mathbb{1} - W^\uparrow$. Both are positive, so the components are never negative, and they add up to $T$ exactly. The matrices are coherent over all modes: a pure spin injected into the lead is in general a superposition of modes with different $k$ (with SOC, nearly degenerate pairs of opposite-spin bands hybridize), and its spin only precesses over a length $2\pi/\Delta k$; weighting each mode separately would count that hybridization as spin flip. Only the propagating modes enter, not the lead–device coupling, so the transmission collected in each spin follows the spin channel counts. The keys are `uu`, `ud` (down in, up out), `du` and `dd`.

For comparison, `projection="sym"` or `"block"` uses the NEGF formula $T_{\sigma'\sigma} = \operatorname{Tr}[\Gamma_1^{\sigma'} G_{10}\Gamma_0^{\sigma} G_{10}^\dagger]$, with $G_{10}$ the Green’s function between the lead interfaces, $\Gamma_i =
i(\Sigma_i-\Sigma_i^\dagger)$, and the spin projected on the interface orbitals: $\Gamma^\sigma = \tfrac12\{P_\sigma,\Gamma\}$ (`sym`, sum $=T$) or $P_\sigma\Gamma P_\sigma$ (`block`, components $\ge 0$, sum $\neq T$, key `mix`). With SOC the interface $\Gamma$ contains the lead–device coupling, which mixes the spins even when the lead modes have a pure spin. Near band crossings these components become unstable: negative with `sym`, adding up to more than $2T$ with `block` ([Spin-polarized and spin-orbit models](validation.md#spin-models)).

When the lead modes have a pure spin (SP, or SOC with only $S_z$ terms) all three definitions coincide and are exact; in the SP case the spin-flip terms vanish, $T_\uparrow =$ `uu` and $T_\downarrow =$ `dd`. For SP models a fourth route, `projection="conservation"` (`--spin-projection conservation`), checks this independently of the projections above, with Kwant’s own machinery: `make_two_terminal(..., spin_conservation=True)` gives the leads the conservation law $S_z=\mathrm{diag}(\pm1)$ (from the `up:`/`dn:` labels), Kwant splits the lead modes into a spin-down and a spin-up block, and each component is `smatrix(...).transmission((1, s'), (0, s))`. It applies only when the spin is conserved (SP); with SOC the conservation law does not commute with the lead Hamiltonian. With general SOC the lead modes themselves can mix the spins, and the spin-flip terms of `modes` measure that mixing. The Landauer currents of the components use a spin degeneracy of 1, $I_{\sigma'\sigma} = (e/h)\int T_{\sigma'\sigma}(f_L-f_R)\,dE$, so the four components add up to the total current. The cost is the same as `conductance`.

```python
from kwant_model import make_two_terminal, spin_conductance
syst = make_two_terminal("zigzag", width=20.0, length=30.0).finalized()
Ts = spin_conductance(syst, [-0.5, 0.0, 0.5])
Ts["uu"], Ts["dd"], Ts["ud"] + Ts["du"], Ts["mix"]
```

## Fermi level of a ribbon {#ribbon-fermi-level}

Kwant has no Fermi level of its own: the energy is just the argument of `kwant.smatrix`, and its meaning comes from the zero of the Hamiltonian. In the generated script that zero is the DFT Fermi level of the **2D crystal** (`SHIFT_TO_FERMI = True`), and a ribbon cut from it keeps the same zero. The edges, however, add states (for example the metallic edge bands of MoS₂ ribbons), and the neutral ribbon generally has a different Fermi level.

`ribbon_fermi_level(rib)` estimates it from charge neutrality:

1.  `bulk_site_occupations()` computes the Mulliken occupation $q_s$ of every site in the neutral crystal, $q_i=\sum_{n\mathbf{k}} f_{n\mathbf{k}}\,\mathrm{Re}\,[c_{in}^*(S c_n)_i]$, on a $24\times24$ mesh. If a gap lies within 0.1 eV of the file's $E_F$ (VASP usually puts $E_F$ at the valence-band top), the bands below the gap are full and the count is an integer.
2.  Every site of the ribbon cell gets the charge of its site in the crystal, which also works for edges that are not stoichiometric, and $\mu$ solves $\frac{1}{N_k}\sum_{nk} f(E_{nk}-\mu) = \sum_{\text{sites}} q_s$ (Fermi–Dirac, default $k_BT$ = 300 K).
3.  If the ribbon is insulating (the same number of states below $\mu$ at every $k$) the count does not fix $\mu$, and the function returns midgap.

It is fast: $H(k)$ and $S(k)$ are built in batches from their Fourier components, only eigenvalues are computed (generalized problem through a Cholesky factorization), half of the zone is used when $E(k)=E(-k)$, and the $k$ mesh is doubled from 64 points until $\mu$ changes by less than 1 meV. For the 20 Å MoS₂ ribbons it takes 0.3–0.6 s (the bulk occupations, about 5 s, are cached) and agrees with a direct count on 4000 $k$-points to 0.1 meV.

```python
from kwant_model import make_ribbon, ribbon_fermi_level
rib = make_ribbon("zigzag", width=20.0)
mu, info = ribbon_fermi_level(rib, info=True)   # same energy scale as the script
info["shift"], info["insulator"], info["gap"]   # shift from the bulk E_F (eV)
```

The example `main()` draws this level on the ribbon bands (blue dash-dot line) and prints the shift. For the 20 Å MoS₂ ribbons it is −0.11 eV (zigzag) and +0.18 eV (armchair): in both cases $E_F$ is pinned in the edge bands. It is the default zero-bias chemical potential of the Landauer current in `run_iv` and `--iv` (`fermi_ref="ribbon"`, `--fermi ribbon`); with `landauer_current`, pass `mu0=mu`. The estimate is rigid-band: there is no self-consistent charge redistribution and no edge reconstruction or passivation.

## Ribbon geometry

The ribbon is the strip $0 \le (\mathbf{r}-\mathbf{r}_0)\cdot\hat{\mathbf{n}} < W$, where $\hat{\mathbf{n}}$ is the in-plane direction perpendicular to the period and $\mathbf{r}_0$ is chosen so that the home cell is included. The strip is filled from the bulk template with `Builder.fill`, so the edge termination follows from where the strip boundaries fall. Check it in the top-view panels. To get a specific termination, or to passivate or remove dangling atoms, edit the `shape` functions or post-process the builder.

## Performance notes

The cost of a transmission point is dominated by the lead-mode computation. That cost grows with the lead cell, i.e. with $N\times$ the number of orbitals per ribbon period. For the 20 Å MoS₂ ribbons, one energy takes about 7–8 s on one core.

-   `conductance` distributes the energies over processes using `multiprocessing` with `fork`.

-   The calculation is memory-bound. On a 12-core/24-thread workstation, throughput peaks at about one process per *physical* core, which is why the default is half the number of logical CPUs. With 12 processes, the default 61-energy example takes about 4 minutes per ribbon.

-   The script sets `OMP_NUM_THREADS=1` (unless already defined) to avoid oversubscribing BLAS threads.

-   For quick exploration, `--hop-cutoff X` (or `HOP_CUTOFF` in the script) drops hoppings with $|H|<X$. This shrinks the lead supercell. With $X=10^{-3}$ eV, the zigzag lead goes from $N=9$ to $N=5$ and each point becomes about 4 times faster, but the band structure changes by up to about 30 meV and channel counts can change deep in the valence band. Use the full model for production results.

-   `--no-transport` computes only the bands, which takes seconds.
