# Validation: monolayer MoS₂

The test case is a VASP + Wannier90 calculation of monolayer MoS₂ without spin polarization: 11 WFs (Mo-$d$, S-$p$), $a=3.1655$ Å, 16 Å of vacuum and $E_F=-0.9676$ eV. Running `tests/validate_mos2_np.py` reproduces every number below and writes `tests/results/mos2_np/REPORT.md`.

## Folding

All 11 WFs had centres outside the home cell. The Mo WFs were shifted by $\mathbf{n}=(0,-1,0)$ and the S WFs by $(-1,0,0)$. The distance from each centre to its atom is between 0.006 and 0.12 Å. The vacuum direction was correctly identified as non-periodic.

## Bulk bands

**Table 2.** Maximum deviation from `wannier90_band.dat` along $\Gamma$–K–K$'$–$\Gamma$ (301 $k$-points).

|    cutoff (eV)   | elements kept | $\mathbf{R}$ vectors | max. error (meV) |
|:----------------:|:-------------:|:--------------------:|:----------------:|
|         0        | 15431 / 15431 |          197         |       0.022      |
|     $10^{-5}$    | 13621 / 15431 |          197         |       0.130      |
| $3\times10^{-5}$ | 11053 / 15431 |          195         |       0.80       |
|     $10^{-4}$    |  7619 / 15431 |          153         |       3.75       |
|     $10^{-3}$    |  3293 / 15431 |          63          |       31.0       |

The residual 0.022 meV comes from the 6-decimal precision of the `hr` file. [Figure 1](#fig-bulk) compares the bands of the generated script with the Wannier90 reference.

<a id="fig-bulk"></a>
<figure markdown="span">
  ![Figure 1](figures/bulk_bands_vs_w90.png)
  <figcaption markdown="1">**Figure 1.** Left: bulk MoS₂ bands from Wannier90 (grey) and from `bulk_hk` of the generated script (red dashed). Right: maximum deviation at each $k$-point (default cutoff).</figcaption>
</figure>

## Kwant conventions

-   In a finite flake of radius 40 Å built from the bulk template, all 660 hopping blocks satisfy `syst[s(0), t(R)]` $=\left\langle s,\mathbf{0}\right|\hat H\left|t,\mathbf{R}\right\rangle$.

-   The bands of `kwant.wraparound` applied to the bulk builder agree with `bulk_hk` to $10^{-14}$ eV.

-   The ribbon bands from `ribbon_hk` (primitive period), unfolded onto the supercell, agree with `kwant.physics.Bands` on the $N$-period supercell to $3\times10^{-14}$ eV for both orientations.

## Nanoribbons and transmission

[Figure 2](#fig-ribbons) shows 20 Å-wide zigzag (period $a$, 23 atoms per cell) and armchair (period $\sqrt3 a$, 38 atoms per cell) ribbons. Both have edge bands inside the bulk gap. The Fermi level of each neutral ribbon ([Fermi level of a ribbon](script.md#ribbon-fermi-level), blue dash-dot line) is 0.113 eV below the bulk $E_F$ (red dashed line) in the zigzag ribbon and 0.178 eV above it in the armchair ribbon. In both cases it lies in an edge band, and both ribbons are metallic with one open channel at their own $E_F$. For perfect ribbons the Kwant transmission is an integer and equals the number of right-moving bands at every energy computed (to $6\times10^{-11}$).

<a id="fig-ribbons"></a>
<figure markdown="span">
  ![Figure 2](figures/bands_ribbons.png)
  <figcaption markdown="1">**Figure 2.** MoS₂ nanoribbons, $W=20$ Å, produced by `python kwant_model.py`. Top: band structures with the bulk Fermi level (red dashed) and the Fermi level of the neutral ribbon (blue dash-dot), and Kwant transmission (black), compared with the number of open channels counted from the bands (grey). Energies are relative to the bulk $E_F$. Bottom: top views of the ribbons.</figcaption>
</figure>

## Current–voltage characteristics {#current-voltage}

The current is obtained from the Landauer formula,

$$
I(V) = g_s\,\frac{e}{h}\int T(E)\,\big[f(E-\mu_L) - f(E-\mu_R)\big]\,dE,
  \qquad \mu_{L,R} = \mu_0 \pm \frac{eV}{2},
$$

where $f$ is the Fermi–Dirac distribution, $\mu_0$ is the zero-bias chemical potential (by default the Fermi level of each neutral ribbon, [Fermi level of a ribbon](script.md#ribbon-fermi-level)), and $g_s=2$ for spin-degenerate (NP) models and $g_s=1$ for SP/SOC models, whose $T$ already includes both spins. With $T$ in units of $e^2/h$ and energies in eV, $I[\mu\text{A}] = 38.74\,g_s\int T\,(f_L-f_R)\,dE$. Two approximations are made:

-   **Rigid band:** $T(E)$ is computed at zero bias. There is no potential drop or self-consistent charge redistribution in the scattering region; only the Fermi windows of the leads move.

-   **Cheaper Hamiltonian:** to make the fine energy grid affordable, hoppings with $|H|<10^{-3}$ eV are dropped. As shown in the bulk table above, this changes the bands by up to 31 meV. It also reduces the lead supercells from $N=9$ to $N=5$ (zigzag) and from $N=4$ to $N=3$ (armchair).

The implementation was checked against the analytic case $T=1$, which gives $I/V = 2e^2/h = 77.48\,\mu$A/V for $g_s=2$.

[Figure 3](#fig-iv) shows $T(E)$ (355 energies, step 0.01 eV, relative to the Fermi level of each ribbon) and the $I$–$V$ curves from 0 to 3 V at 300 K for the 20 Å MoS₂ ribbons, obtained with `python kwant_model.py --iv`. The zero-bias chemical potential $\mu_0$ is the Fermi level of each neutral ribbon, computed with the same cheaper Hamiltonian: −0.113 eV (zigzag) and +0.178 eV (armchair) from the bulk $E_F$, within 0.4 meV of the full model. With 12 processes the whole calculation took 5 minutes: 192 s for the zigzag ribbon and 110 s for the armchair ribbon. Selected values are listed in [Table 3](#tab-iv).

-   **Low bias:** both ribbons have a single channel at $\mu_0$, but the next band edge is only about 0.03 eV away: below $\mu_0$ in the zigzag ribbon ($T=2$ from −0.03 eV, 4 from −0.07 eV) and above it in the armchair ribbon ($T=2$ from +0.04 eV). At 300 K the zero-bias conductance, $dI/dV|_{V\to0} = (2e^2/h)\int T(E)\,[-f'(E-\mu_0)]\,dE$, is therefore larger than one quantum: 1.32 (zigzag) and 1.19 (armchair) $\times\,2e^2/h$.

-   **Zigzag:** the window $\mu_0\pm V/2$ reaches the many valence-band channels ($T\ge4$ below −0.2 eV) already at a few tenths of a volt, so the current rises steadily; the slope drops between about 1.5 and 2 V, where the upper edge of the window crosses the region of 1–2 channels above +0.5 eV.

-   **Armchair:** below the Fermi level the ribbon has a transmission gap ($T=0$ from −0.32 to −0.26 eV) and above it a wider one (from +0.46 to +0.84 eV), so the current grows slowly up to about 1 V and rises once the window reaches the valence band. The plateau around 2.2 V comes from the small number of channels between about 0.5 and 1.4 eV above $\mu_0$.

These curves are rigid-band estimates for perfect ribbons. They are meant as a demonstration of the workflow, not as a quantitative prediction of device characteristics.

<a id="tab-iv"></a>
**Table 3.** Landauer current of 20 Å MoS₂ ribbons (300 K, hopping cutoff $10^{-3}$ eV, $\mu_0$ = Fermi level of each neutral ribbon).

| $V$ (V)                      |  0.5 |  1.0  |  1.5  |  2.0  |  2.5  |  3.0  |
|:-----------------------------|:----:|:-----:|:-----:|:-----:|:-----:|:-----:|
| $I_\text{zigzag}$ ($\mu$A)   | 88.8 | 255.7 | 466.8 | 610.4 | 840.5 | 1097.5 |
| $I_\text{armchair}$ ($\mu$A) | 48.7 | 105.9 | 226.9 | 381.5 | 455.9 | 585.9 |

<a id="fig-iv"></a>
<figure markdown="span">
  ![Figure 3](figures/iv_ribbons.png)
  <figcaption markdown="1">**Figure 3.** Left: transmission of the 20 Å zigzag and armchair MoS₂ ribbons computed with the cheaper Hamiltonian (hopping cutoff $10^{-3}$ eV), relative to the Fermi level of each neutral ribbon. Right: Landauer $I$–$V$ curves in the rigid-band approximation, with symmetric bias and $T=300$ K.</figcaption>
</figure>

**Effect of the cheaper Hamiltonian.** At 35 energies in $[-1.7, 1.7]$ eV around $\mu_0$ (every tenth point of the grid), the transmission of the cut Hamiltonian equals the open channels of the full model at the same energy in 33/35 (zigzag) and 34/35 (armchair) points. The differences, of at most 2 channels, occur next to band edges, which the 31 meV band shifts move across the sampled energy. The $I$–$V$ curves are therefore reliable on the scale of the figure. For quantitative work, repeat the calculation with `--hop-cutoff 0`.

## Non-orthogonal basis: MoS₂ from YAeHMOP {#yaehmop}

The non-orthogonal path is validated with an extended-Hückel model of monolayer MoS₂ produced by YAeHMOP and `yaehmop2wtb`. The basis has 17 orbitals (Mo 5s5p4d, S 3s3p), with neighbour overlaps up to $|S|=0.44$, which makes it a demanding test. The positions come from `basis_set-NP`. The data are in `tests/data/mos2_yaehmop_np`, and `tests/validate_mos2_yaehmop_np.py` reproduces everything below in about 3 minutes. To keep the test fast, the transport calculations use narrow ribbons ($W=12$ Å) and a short-range Hamiltonian (cutoff $10^{-3}$ eV on $H$ and $10^{-4}$ on $S$).

**Bulk bands.** The generalized eigenvalues agree with YAeHMOP, with energies measured from the VBM, to 0.008 meV in the window VBM$-6$…VBM$+4$ eV without cutoffs. The gap is reproduced to six decimals (2.312981 eV). With the default cutoffs ($10^{-5}$ eV, $10^{-6}$) the error is 0.1 meV. With the short-range model used below it is 11 meV in the window and larger for the high-lying antibonding bands, as expected from the $E\,\delta S$ sensitivity ([Figure 4](#fig-yae-bulk)).

<a id="fig-yae-bulk"></a>
<figure markdown="span">
  ![Figure 4](figures/bulk_bands_vs_yaehmop.png){ width="62%" }
  <figcaption markdown="1">**Figure 4.** Bulk MoS₂ with the non-orthogonal extended-Hückel basis: YAeHMOP (grey) and the generated Kwant script (red dashed, short-range model).</figcaption>
</figure>

**Energy-dependent terms and transmission**

-   In a finite flake built from the bulk template, all checked hopping functions return $(H-E_FS)-ES$ at three energies (285/285).

-   For both 12 Å ribbons ([Figure 5](#fig-yae-ribbons)), the Kwant transmission computed with $H'=H-E(S-\mathbb{1})$ equals, at all 41 energies, the number of right-moving bands of the generalized ribbon problem. The difference is exactly zero. This is the end-to-end test of the exact substitution of [Non-orthogonal bases in Kwant](algorithms.md#non-orthogonal-bases).

-   Fermi level of the neutral ribbons: in this extended-Hückel model the edge bands that cross the bulk gap are empty, and $E_F$ falls near the top of the valence band, 1.28 eV (zigzag) and 1.07 eV (armchair) below the bulk mid-gap $E_F$. The 12 Å armchair ribbon is an insulator (gap 0.188 eV); its level is the middle of that gap. The 12 Å ribbons are stoichiometric, so the electron count does not depend on how the Mulliken populations are split between sites.

-   The Landauer $I$–$V$ curves ([Figure 6](#fig-yae-iv)), with $\mu_0$ at these levels, took 25 s.

<a id="fig-yae-ribbons"></a>
<figure markdown="span">
  ![Figure 5](figures/yaehmop_bands_ribbons.png)
  <figcaption markdown="1">**Figure 5.** Non-orthogonal MoS₂ ribbons ($W=12$ Å, extended Hückel): generalized band structures and Kwant transmission obtained with $H-E(S-\mathbb{1})$ (blue), compared with the number of open channels (grey). Red dashed: bulk $E_F$ (mid-gap); blue dash-dot: Fermi level of the neutral ribbon.</figcaption>
</figure>

<a id="fig-yae-iv"></a>
<figure markdown="span">
  ![Figure 6](figures/yaehmop_iv_ribbons.png)
  <figcaption markdown="1">**Figure 6.** Transmission and Landauer $I$–$V$ curves of the non-orthogonal MoS₂ ribbons (300 K, rigid band, $\mu_0$ = Fermi level of each neutral ribbon).</figcaption>
</figure>

## Spin-polarized and spin-orbit models {#spin-models}

`tests/validate_spin.py` (about 40 min on 12 cores) writes `tests/results/spin/REPORT.md`. All data sets ship with the repository. The FHI-aims and CRYSTAL files are reduced copies made by `tests/data/reduce_interface_data.py` (graphene: entries with $|H|>10^{-5}$ eV or $|S|>10^{-6}$ and 9 of the 81 $k$ points per spin; h-BN: $|H|>10^{-4}$ eV or $|S|>10^{-5}$, and only the lattice and atoms of the CRYSTAL `.out`). To run on the original files, point `WTB2KWANT_INTERFACES_TEST` to them.

**Bands**

-   **Graphene SP, FHI-aims** (56 spin-orbitals, tier basis): the bands of each spin block agree with the FHI-aims `band1xxx.out` (up) and `band2xxx.out` (down) at the 9 $k$ points of the reduced data to $7\times10^{-5}$ eV in $E-E_F\in[-20,10]$ eV ([Figure 7](#fig-graphene-sp)). The deviation comes from the cut of the reduced data; the full file agrees to $8\times10^{-6}$ eV, the 5 decimals of the FHI-aims output. Up and down are identical, and the Dirac point sits at $E_F$, with a gap of $4\times10^{-4}$ eV opened by the cut.

-   **MoS₂ SOC, YAeHMOP** (34 spin-orbitals, up-down coupling up to 0.10 eV): $7\times10^{-6}$ eV in VBM$-6$…VBM$+4$ eV; the gap (2.268108 eV) and the SOC splitting of the top valence band at K (165.011 meV) are reproduced ([Figure 8](#fig-mos2-soc)). The data set in `tests/data/mos2_yaehmop_soc` is a sparse copy (entries with $|H|>10^{-8}$ eV or $|S|>10^{-9}$), which changes the bands by less than $10^{-7}$ eV in that window.

-   **h-BN SP, CRYSTAL:** `wtb2kwant` reproduces a direct Fourier sum of the `.ham` to $3\times10^{-12}$ eV, but the file itself is defective: $H(\mathbf R)\neq
            H(-\mathbf R)^\dagger$ by up to 37 eV, one $\mathbf R$ of the full file has no $-\mathbf R$ partner, and the bands are metallic, whereas h-BN is an insulator. The problem lies in the CRYSTAL interface of WanTiBEXOS; this data set cannot serve as a reference until it is fixed.

<a id="fig-graphene-sp"></a>
<figure markdown="span">
  ![Figure 7](figures/graphene_sp_bands_vs_aims.png)
  <figcaption markdown="1">**Figure 7.** Graphene SP from FHI-aims. Left: bands of the converted model. Right: deviation from the FHI-aims eigenvalues at the 9 $k$ points of the reduced data, both spins.</figcaption>
</figure>

<a id="fig-mos2-soc"></a>
<figure markdown="span">
  ![Figure 8](figures/mos2_soc_bands_vs_yaehmop.png){ width="60%" }
  <figcaption markdown="1">**Figure 8.** MoS₂ with SOC: bulk bands of `wtb2kwant` (circles) and YAeHMOP (lines).</figcaption>
</figure>

**Spin-resolved transport.** All ribbons are perfect, so each spin channel can be compared with the band structure (`spin_channel_count`).

-   **Synthetic ferromagnet** (exact test): the YAeHMOP MoS₂ NP model doubled with an exchange splitting, $H_{\uparrow,\downarrow} = H \mp \Delta S$ with $\Delta=0.3$ eV. Then $T_{\uparrow\uparrow}(E)=T_\text{NP}(E+\Delta)$ and $T_{\downarrow\downarrow}(E)=T_\text{NP}(E-\Delta)$: both hold to $10^{-11}$ on 81 energies, the spin-flip terms are $10^{-15}$, and $T_{\uparrow\uparrow}$, $T_{\downarrow\downarrow}$ equal the spin channel counts to $10^{-11}$ ([Figure 9](#fig-sp-magnetic)).

-   **Graphene SP:** $T_{\uparrow\uparrow}=T_{\downarrow\downarrow}=T/2$ equals half the channel count to $6\times10^{-12}$.

-   **Independent check of the SP channels** with Kwant’s own route, the projection `conservation` ($S_z$ conservation law in the leads; each component from the `transmission` of Kwant’s `smatrix` between spin blocks): it agrees with `modes` to $6\times10^{-12}$ (synthetic ferromagnet) and $1.3\times10^{-11}$ (graphene SP), and with the exact $T_\text{NP}(E\pm\Delta)$ to $7\times10^{-12}$.

-   **MoS₂ SOC** (12 Å ribbons): $T$ equals the channel count to $10^{-11}$. With `modes` (the default) the four components are non-negative and add up to $T$ to $10^{-14}$. Near $E_F$ and in the conduction band the spin is almost conserved (median spin flip $1.6\times10^{-3}\,T$ zigzag, $6\times10^{-3}\,T$ armchair); at a few valence-band energies, band crossings where the SOC mixes even and odd orbitals, it reaches $0.23\,T$ (zigzag). There the interface projections become unstable: `sym` components go down to $-0.39$ and `block` ones add up to $T+4.7$, which is why `modes` is the default. With `modes` the transmission collected in each spin, $T_{\uparrow\uparrow}+T_{\uparrow\downarrow}$ and $T_{\downarrow\downarrow}+T_{\downarrow\uparrow}$, equals the spin-weighted channel counts $N_\sigma$ of the bands to 0.002 at every energy, since both measure the spin of the lead modes ([Figure 10](#fig-mos2-soc-iv), left and centre). With $\ell_c=0$ (full average) the armchair ribbon shows a spurious spin flip of up to $0.49\,T$ in the conduction band, from the slow precession of nearly degenerate opposite-spin pairs; with $\ell_c=1000$ Å the largest spin flip is $0.016\,T$, the same as `modes-local`.

-   **Dependence on the lead interface:** for perfect ribbons, the scattering region grown from 1 to 3 lead cells and the lead supercell from $N_0$ to $N_0+2$. For MoS₂ SOC, `modes` changes by at most $2\times10^{-6}$, `modes-local` by $2\times10^{-3}$ and `sym` by $10^{-2}$. In a strong-SOC test model (the MoS₂ SOC Hamiltonian with $S$ dropped, spin flip up to 2), `modes` with $\ell_c=0$ changes only by rounding, `modes` with $\ell_c=1000$ Å by $10^{-2}$ (pairs kept coherent, whose spin turns by $\Delta k\,\Delta L$), and `modes-local` and `sym` by up to 0.3.

-   **Spin flip created in the scattering region:** a transverse exchange field $b\,\sigma_x$ ($b=0.15$ eV) on the region of an SP ribbon, with pure-spin leads (`add_onsite`). Without exchange in the leads the result is exact, $t_{\uparrow\uparrow}=(t_++t_-)/2$ and $t_{\downarrow\uparrow}=(t_+-t_-)/2$ with $t_\pm$ from the NP model with $\pm b$: `modes` agrees with it to $2\times10^{-12}$, and `modes`, `modes-local` and `conservation` agree with each other to $6\times10^{-12}$, also with exchange $\Delta=0.3$ eV in the leads. Anderson disorder on MoS₂ SOC (`add_potential`, up to $w=1$ eV, 6 realizations) keeps the spin flip near $E_F$ at $10^{-3}$ of $T$, since the Ising-type SOC conserves $S_z$; in the valence band it grows from 2% to 4% of $T$.

-   **$I$–$V$:** `run_iv` resolves the current by spin; the four components add up to the total current exactly, and with $\mu_0$ at the Fermi level of each neutral ribbon (1.26 eV (zigzag) and 1.06 eV (armchair) below the bulk mid-gap level, near the top of the valence band) the spin-flip currents stay below 3% of the total up to 3 V ([Figure 10](#fig-mos2-soc-iv), right).

<a id="fig-sp-magnetic"></a>
<figure markdown="span">
  ![Figure 9](figures/sp_magnetic_spin_transmission.png){ width="62%" }
  <figcaption markdown="1">**Figure 9.** Synthetic ferromagnet: spin-resolved transmission compared with the shifted NP transmission and with the spin channel counts of the ribbon bands.</figcaption>
</figure>

<a id="fig-mos2-soc-iv"></a>
<figure markdown="span">
  ![Figure 10](figures/mos2_soc_iv_spin.png)
  <figcaption markdown="1">**Figure 10.** Output `iv_ribbons_spin.png` of `run_iv` for MoS₂ with SOC, 12 Å zigzag (top) and armchair (bottom) ribbons, projection `modes`: spin-conserving transmission $T_{\uparrow\uparrow}$, $T_{\downarrow\downarrow}$ with the total and the spin channel counts of the bands (left), spin-flip transmission $T_{\uparrow\downarrow}$, $T_{\downarrow\uparrow}$ on its own scale (centre), and the spin-resolved Landauer current at 300 K (right).</figcaption>
</figure>

## Infinite sheet {#sheet}

Transport through the infinite MoS₂ monolayer ([Infinite sheet](script.md#sheet)), Wannier90 model, cutoff $10^{-5}$ eV, scattering region 30 Å long (`tests/validate_sheet.py`, report in `tests/results/sheet/`):

-   **Geometry:** along zigzag, $\mathbf b=\mathbf a_1+2\mathbf a_2$ ($\lvert\mathbf b\rvert=5.48$ Å) and lead supercell $N=15$; along armchair, $\mathbf b=\mathbf a_1$ ($\lvert\mathbf b\rvert=3.17$ Å) and $N=8$.
-   **$T(E,k_\perp)$ against the bands:** on 121 energies in $[-3,3]$ eV and 48 transverse momenta, Kwant agrees with the number of bulk bands with positive velocity (`sheet_channel_count`) to $3\times10^{-10}$ in both directions ([Figure 11](#fig-sheet-tek)). The band count needs a dense line along the transport: with 2001 points it missed small pockets near band extrema and differed by 1–2 channels at a few energies; the default is 20001.
-   **Transverse convergence:** 48 momenta reproduce $G/W$ of a 400-point grid to 0.2 (zigzag) and 0.4 (armchair) $e^2/h$ per nm, the largest errors at the van Hove peaks.
-   **Sheet against ribbons:** $G=0$ in $[-0.05,+1.68]$ eV, the bulk gap, while the 20 Å ribbons conduct inside it through edge states; in the bands the sheet conducts more per width than the ribbons, and it is nearly isotropic (largest $\lvert G/W_{zz}-G/W_{ac}\rvert$ = 0.67 $e^2/h$ per nm, in the valence band below −1.2 eV; [Figure 12](#fig-sheet-ribbons)).

<a id="fig-sheet-tek"></a>
<figure markdown="span">
  ![Figure 11](figures/mos2_sheet_T_E_k.png)
  <figcaption markdown="1">**Figure 11.** Infinite MoS₂ sheet: $T(E,k_\perp)$ for transport along zigzag (left) and armchair (right), 48 transverse momenta. $k_\perp$ is the phase per transverse period $\mathbf b$.</figcaption>
</figure>

<a id="fig-sheet-ribbons"></a>
<figure markdown="span">
  ![Figure 12](figures/mos2_sheet_vs_ribbons.png){ width="75%" }
  <figcaption markdown="1">**Figure 12.** Conductance per width of the infinite sheet (lines: band count on 400 transverse momenta; circles: Kwant on 48) and of 20 Å ribbons (dashed, $T$ divided by the nominal width), per spin.</figcaption>
</figure>

## Ferromagnetic VS₂ and the Wannier90 transport module {#vs2-w90}

The only real spin-polarized Wannier90 data set is monolayer VS₂ (PBE, VASP, 1 μB per cell; two Wannier90 runs, up and down; `tests/data/vs2_pbe_sp`, converted with `wannier2wtb.py`). Its bands agree with the VASP `EIGENVAL` to 0.5 meV for both spins, and the zigzag and armchair ribbons give $T=$ number of channels to $10^{-11}$ (`tests/test_vs2_sp.py`).

`tests/validate_vs2_w90_lcr.py` compares the transmission with that of Wannier90 itself (`transport = true`, `transport_mode = lcr`, `tran_read_ht = true`). The Hamiltonian of a zigzag ribbon (W = 12 Å, 6 lead cells) is cut by lead cell and by spin from the Kwant system and written as `seed_htL/htR/htC/htLC/htCR.dat`; since the two spins do not mix, each spin is one Wannier90 run. Two systems: the pristine ribbon, and one with a 0.4 eV barrier in the two central cells plus ±0.15 eV Anderson disorder in the conductor. Both codes use the same matrix, so this checks the transport algorithm (surface Green's functions and Landauer formula), not the conversion.

![Figure 13](figures/vs2_w90_lcr.png)

| system | spin | max abs(ΔT) | rms |
|---|---|---|---|
| pristine | up | 3.5e-2 (at one band edge) | 5.5e-3 |
| pristine | down | 5.0e-5 | 7.8e-6 |
| disordered | up | 8.0e-4 | 1.5e-4 |
| disordered | down | 5.6e-4 | 9.2e-5 |

Neither the unmodified `wannier90.x` 3.1.0 nor 4.0.4 can run this: with `tran_read_ht = true` both segfault (`fermi_energy_list` is never allocated; 3.1.0 also runs `kmesh_get` without k points, and 4.0.4 still tries to read `seed.mmn`/`seed.eig`), and both fix the imaginary energy added to the lead surface Green's functions at $\eta=5\times10^{-4}$ eV, which removes up to 0.7 $e^2/h$ from $T$ close to a band edge (two energies out of 41 in the pristine ribbon). `tests/w90_tran_read_ht_v3.patch` (3.1.0) and `tests/w90_tran_read_ht_v4.patch` (4.0.4) fix the crashes and set $\eta=10^{-5}$ eV; build Wannier90 with one of them, set `WANNIER90_X` and, for version 4, `WANNIER90_V4=1` (version 4 insists on dummy `num_wann`, `mp_grid`, `fermi_energy` and `unit_cell_cart` keys in the `.win`, which version 3.1.0 rejects). Both versions agree with Kwant to the same accuracy (quick run with 4.0.4: 1.5e-4 disordered, 1.7e-5 pristine). The wall time is dominated by Wannier90 (about 12 s per energy for 4 cells of 275 orbitals).

## Spin-orbit VS₂ and the Wannier90 transport module {#vs2-soc-w90}

The Wannier90 transport module reads only real matrices, and a model with spin-orbit coupling is complex. A Hermitian $H=A+iB$ is equivalent to the real symmetric matrix $\begin{pmatrix}A&-B\\B&A\end{pmatrix}$, which preserves products and adjoints, so Wannier90 applied to it returns $T(H)+T(H^*)=2\,T(H)$ exactly. `tests/validate_vs2_soc_w90_lcr.py` uses this on the HSE06 + SOC VS₂ model (22 Wannier functions, `tests/data/vs2_hse_soc`), for a zigzag ribbon of W = 6 Å (280 spinor orbitals, 560 real ones per lead cell, 5+2 cells), pristine and with the same barrier and Anderson disorder as above. The total transmission of Kwant is compared with half of the Wannier90 one at 31 energies.

![Figure 14](figures/vs2_soc_w90_lcr.png)

| system | max abs(ΔT) | rms |
|---|---|---|
| pristine | 5.4e-6 | 1.0e-6 |
| disordered | 2.0e-3 | 3.6e-4 |

The largest deviation of the disordered ribbon is at $E=-1.0$ eV ($T=2.105$ in Kwant, 2.107 in Wannier90); it was not examined further. Only the total transmission is compared: Wannier90 has no spin-resolved output. The same patched `wannier90.x` is needed (previous section).

## MoS₂ from SIESTA 5 and TBtrans {#siesta-tbtrans}

`tests/validate_mos2_siesta_tbtrans.py` compares the transmission with that of TBtrans (SIESTA 5.4.1) on exactly the same Hamiltonian. SIESTA runs monolayer MoS₂ at the PBE level (default DZP basis, 18×18×1 k points; `tests/data/mos2_siesta_pbe`, with the pseudopotentials taken from the SIESTA basis set); the bands of the converted model agree with the SIESTA `.EIG` file to 0.02 meV. A basis block with very diffuse functions was tried first and abandoned: its overlap matrix is almost singular (smallest eigenvalue $3\times10^{-7}$), which breaks the generalized eigenproblem in both codes. The same zigzag ribbon (4 rows of unit cells, an electrode of 2 periods, a device of 4+2 cells) is built from the HSX file with `sisl` for TBtrans and from `tb-NP.dat` by `wtb2kwant` for Kwant, with the same barrier (0.4 eV in the two central cells) and the same Anderson disorder (±0.15 eV per atom, entering as $V_{ab}=(V_a+V_b)S_{ab}/2$ in both).

![Figure 15](figures/mos2_siesta_tbtrans.png)

| system | energies | max abs(ΔT) | rms |
|---|---|---|---|
| pristine (T = channels) | 80 | 8.0e-5 | 2.3e-5 |
| barrier + disorder | 80 | 3.0e-4 | 6.3e-5 |

The residual was not traced to a single cause (`TBT.Elecs.Eta` is 10⁻⁶ eV and the HSX file is single precision). The pristine zigzag ribbon carries one conducting edge channel inside the gap ($|E-E_F|<0.8$ eV), as in the Wannier90 model. Run `python tests/validate_mos2_siesta_tbtrans.py` (needs an environment with `sisl` and `tbtrans`, set `SISL_ENV_BIN`).

## Running the tests

```bash
python -m pytest -q                         # fast regression tests (~7 min)
python tests/validate_mos2_np.py            # Wannier90 MoS2, full report (~13 min)
python tests/validate_mos2_yaehmop_np.py    # non-orthogonal MoS2 (~3 min)
python tests/validate_spin.py               # SP and SOC (~40 min)
python tests/validate_sheet.py              # infinite sheet (~22 min)
python tests/validate_vs2_soc_w90_lcr.py    # VS2 SOC vs Wannier90 lcr (~25 min; needs the patched wannier90.x)
python tests/validate_mos2_siesta_tbtrans.py   # SIESTA 5 + TBtrans, MoS2 (~4 min; needs sisl and tbtrans)
WANNIER90_X=/path/to/patched/wannier90.x python tests/validate_vs2_w90_lcr.py   # VS2 vs Wannier90 lcr (~15 min)
```

`validate_mos2_yaehmop_np.py` (non-orthogonal, about 3 min) uses `tests/data/mos2_yaehmop_np` (override with `WTB2KWANT_MOS2_YAEHMOP_DIR`). The Wannier scripts use the MoS₂ data set that ships with the repository in `tests/data/mos2_np/` (`tb_hr.dat`, `wannier90.wout`, `wannier90.win` and the Wannier90 band-structure files). To use another data set, set the environment variable `WTB2KWANT_MOS2_DIR`. The validation script accepts `--quick` (no transmission in the example and no $I$–$V$, about 5 min) and `--skip-iv`. The full run takes about 13 min on 12 cores.
