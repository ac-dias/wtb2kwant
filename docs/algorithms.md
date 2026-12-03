# Conventions and algorithms

## Matrix-element convention

Inside `wtb2kwant` and in the generated script,

$$
H_{ij}(\mathbf{R}) = \left\langle i,\mathbf{0}\right|\hat H\left|j,\mathbf{R}\right\rangle, \qquad
  H(\mathbf{k}) = \sum_{\mathbf{R}} H(\mathbf{R})\, e^{2\pi i\,\mathbf{k}\cdot\mathbf{R}},
$$

where $\mathbf{R}$ is an integer vector in units of the lattice vectors and $\mathbf{k}$ is in fractional reciprocal coordinates. This is the Wannier90 convention. Energies are in eV and lengths in Å.

## Folding of Wannier centres {#folding}

Wannier90 does not keep WF centres inside the home cell. In the MoS₂ test, all 11 centres lie in neighbouring cells: the Mo-$d$ WFs sit at $\mathbf{r}_\text{Mo}-\mathbf{a}_2$ and the S-$p$ WFs at $\mathbf{r}_\text{S}-\mathbf{a}_1$. Because the `hr` matrix elements refer to the WFs *where they actually are*, you cannot move a centre without also changing the $\mathbf{R}$ labels of its hoppings.

Let WF $w$ have centre $\mathbf{c}_w$, and assign it to a site with home-cell position $\mathbf{p}_s$ such that $\mathbf{c}_w \simeq \mathbf{p}_s + \mathbf{n}_w\cdot A$, with $\mathbf{n}_w$ an integer vector. The site is the nearest atom over all periodic images, or, with `--sites centres`, the centre itself. The old orbital $(w,\mathbf{R})$ is the new orbital $(w,\mathbf{R}+\mathbf{n}_w)$, hence

$$
H^\text{new}_{ij}\big(\mathbf{R}+\mathbf{n}_j-\mathbf{n}_i\big) = H^\text{old}_{ij}(\mathbf{R}).
$$

This is a diagonal gauge transformation of $H(\mathbf{k})$, so the eigenvalues are unchanged. It is nevertheless essential for Kwant: without it, a ribbon edge would cut through the wrong bonds.

## Post-processing

-   **Hermitization:** $H(\mathbf{R}) \leftarrow \tfrac12\big[H(\mathbf{R}) + H(-\mathbf{R})^\dagger\big]$.

-   **Cutoff:** elements with $|H|<$ `cutoff` are set to zero, and empty $\mathbf{R}$ blocks are removed. Imaginary parts below $10^{-5}$ eV are omitted from the script.

-   **Periodic directions:** direction $d$ counts as periodic if some element with $R_d\neq 0$ survives the cutoff. For a slab with vacuum this gives two directions.

-   **Energy reference:** with `SHIFT_TO_FERMI = True` (the default in the script), $E_F$ is subtracted from the on-site blocks, so all energies are relative to the DFT Fermi level of the bulk crystal.

-   **Scissors operator:** it is recorded in the script (`SCISSORS`) and deliberately *not* applied: it is a gap correction for the optical and excitonic properties computed by WanTiBEXOS, not part of the transport model.

## Kwant representation

A `kwant.lattice.general` is built with one sublattice per site and `norbs` equal to the number of WFs on it. The bulk template has the full 2D translational symmetry. Kwant’s convention is `syst[a, b]` $=\left\langle a\right|\hat H\left|b\right\rangle$, and `HoppingKind(d, a, b)` denotes the pairs $(a(\mathbf{x}+\mathbf{d}), b(\mathbf{x}))$. Therefore

$$
\texttt{bulk[HoppingKind}(-\mathbf{R},\, s,\, t)\texttt{]} = \left\langle s,\mathbf{0}\right|\hat H\left|t,\mathbf{R}\right\rangle.
$$

The script stores only one block of each Hermitian pair $\{(\mathbf{R},s,t),(-\mathbf{R},t,s)\}$. Kwant generates the conjugate block.

## Long-range hoppings, ribbon bands and lead supercells

Wannier hoppings decay slowly. In MoS₂, elements above $10^{-5}$ eV reach 7 lattice constants. Kwant’s `InfiniteSystem` (used for leads and for `kwant.physics.Bands`) only accepts hoppings between *neighbouring* unit cells. `wtb2kwant` deals with this in two ways:

1.  **Ribbon bands** are computed by `ribbon_hk`. It builds the Bloch Hamiltonian $H(k)=\sum_n h_n e^{ikn}$ directly from the hoppings of a Kwant builder with the *primitive* ribbon period, using `symmetry.which` and `symmetry.to_fd`, without finalizing it. The bands are therefore exact and not folded.

2.  **Leads** use a supercell of $N$ primitive periods. `min_supercell` starts from a geometric estimate and increases $N$ until Kwant can finalize the ribbon. A purely geometric choice is not enough, because Kwant’s fundamental domain is defined in tag space and is oblique in real space. For 20 Å MoS₂ ribbons, $N=9$ (zigzag) and $N=4$ (armchair).

The scattering region must be at least one lead cell long. `make_two_terminal` lengthens it automatically if needed.

## Non-orthogonal bases in Kwant {#non-orthogonal-bases}

In a non-orthogonal basis the Schrödinger equation is the generalized problem $(H - E S)\,\psi = 0$, and Kwant has no overlap matrix. At a *fixed* energy $E$, however,

$$
(H - E S)\,\psi = 0 \quad\Longleftrightarrow\quad (H' - E)\,\psi = 0, \qquad
  H'(E) = H - E\,(S - \mathbb{1}).
$$

`wtb2kwant` therefore writes the on-site terms as $H_{ss} - E(S_{ss}-\mathbb{1})$ and the hoppings as $H_{st}(\mathbf{R}) - E\,S_{st}(\mathbf{R})$, as Python functions of the Kwant parameter `E`. The transmission is then computed with `kwant.smatrix(syst, E, params=dict(E=E))`, which `conductance()` does automatically. The result is *exact*, not an approximation, for three reasons:

-   the scattering states at energy $E$ solve exactly the original generalized problem;

-   the lead modes are computed from the same equation;

-   the probability current between two cells in a non-orthogonal basis is $j \propto \mathrm{Im}\,\psi_n^\dagger (V - E S_V)\,\psi_{n+1}$, where $V$ and $S_V$ are the inter-cell blocks of $H$ and $S$. This is precisely the hopping of $H'$.

Hence the mode normalization, the transmission and the Landauer current are all correct. What *does* change is that $H'$ depends on $E$:

-   Kwant’s own band-structure tools (`kwant.physics.Bands`, `wraparound` at fixed parameters) solve $H'(E)$ at a single $E$, not the generalized problem. The generated script instead builds $H(k)$ and $S(k)$ directly from the builder: `ribbon_hsk` evaluates each term at $E=0$ and $E=1$, which recovers $H$ and $S$. It then solves $H(k)c=ES(k)c$ with `scipy.linalg.eigh` (`ribbon_bands`, `bulk_bands`).

-   The energy origin is moved with $H \to H - E_F S$, not $H - E_F\mathbb{1}$, so that all eigenvalues shift rigidly by $E_F$.

-   Local densities of states and local current operators from `kwant.operator` need the metric $S$ and are not yet adapted.

The overlap has its own cutoff (`--s-cutoff`, and `OVL_CUTOFF` or `--ovl-cutoff` in the script). Errors in $S$ enter the eigenvalues as $E\,\delta S$, so high-lying bands are more sensitive. After the cutoff, `wtb2kwant` checks that $S(k)$ is positive definite on a $24\times24$ mesh and reports the smallest eigenvalue.
