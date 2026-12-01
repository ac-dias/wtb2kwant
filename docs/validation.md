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

[Figure 2](#fig-ribbons) shows 20 Å-wide zigzag (period $a$, 23 atoms per cell) and armchair (period $\sqrt3 a$, 38 atoms per cell) ribbons. The zigzag ribbon is metallic, with edge bands crossing $E_F$, as known for MoS₂ zigzag ribbons. The armchair ribbon has edge states inside the bulk gap. For perfect ribbons the Kwant transmission is an integer and equals the number of right-moving bands at every energy computed.

<a id="fig-ribbons"></a>
<figure markdown="span">
  ![Figure 2](figures/bands_ribbons.png)
  <figcaption markdown="1">**Figure 2.** MoS₂ nanoribbons, $W=20$ Å, produced by `python kwant_model.py`. Top: band structures and Kwant transmission (blue), compared with the number of open channels counted from the bands (grey). Bottom: top views of the ribbons.</figcaption>
</figure>

## Current–voltage characteristics {#current-voltage}

The current is obtained from the Landauer formula,

$$
I(V) = g_s\,\frac{e}{h}\int T(E)\,\big[f(E-\mu_L) - f(E-\mu_R)\big]\,dE,
  \qquad \mu_{L,R} = E_F \pm \frac{eV}{2},
$$

where $f$ is the Fermi–Dirac distribution, and $g_s=2$ for spin-degenerate (NP) models and $g_s=1$ for SP/SOC models, whose $T$ already includes both spins. With $T$ in units of $e^2/h$ and energies in eV, $I[\mu\text{A}] = 38.74\,g_s\int T\,(f_L-f_R)\,dE$. Two approximations are made:

-   **Rigid band:** $T(E)$ is computed at zero bias. There is no potential drop or self-consistent charge redistribution in the scattering region; only the Fermi windows of the leads move.

-   **Cheaper Hamiltonian:** to make the fine energy grid affordable, hoppings with $|H|<10^{-3}$ eV are dropped. As shown in the bulk table above, this changes the bands by up to 31 meV. It also reduces the lead supercells from $N=9$ to $N=5$ (zigzag) and from $N=4$ to $N=3$ (armchair).

The implementation was checked against the analytic case $T=1$, which gives $I/V = 2e^2/h = 77.48\,\mu$A/V for $g_s=2$.

[Figure 3](#fig-iv) shows $T(E)$ (355 energies, step 0.01 eV) and the $I$–$V$ curves from 0 to 3 V at 300 K for the 20 Å MoS₂ ribbons, obtained with `python kwant_model.py --iv`. With 12 processes the whole calculation took 2.7 minutes: 51 s for the zigzag ribbon and 108 s for the armchair ribbon. Selected values are listed in [Table 3](#tab-iv).

-   **Low bias:** both ribbons have a single channel at $E_F$, so $dI/dV|_{V\to0}\approx 2e^2/h$ ($77.9$ and $74.6\,\mu$A/V for zigzag and armchair).

-   **Above about 0.4 V:** the bias window starts to include the valence band. The current then rises steeply, much more in the zigzag ribbon, which has more channels below $E_F$.

-   **Plateau around 2 V:** it reflects the reduced number of channels between about 1 and 1.8 eV above $E_F$.

These curves are rigid-band estimates for perfect ribbons. They are meant as a demonstration of the workflow, not as a quantitative prediction of device characteristics.

<a id="tab-iv"></a>
**Table 3.** Landauer current of 20 Å MoS₂ ribbons (300 K, hopping cutoff $10^{-3}$ eV).

| $V$ (V)                      |  0.5 |  1.0  |  1.5  |  2.0  |  2.5  |  3.0  |
|:-----------------------------|:----:|:-----:|:-----:|:-----:|:-----:|:-----:|
| $I_\text{zigzag}$ ($\mu$A)   | 57.2 | 207.8 | 409.1 | 574.1 | 745.7 | 994.3 |
| $I_\text{armchair}$ ($\mu$A) | 47.6 | 173.3 | 330.5 | 422.8 | 531.3 | 681.7 |

<a id="fig-iv"></a>
<figure markdown="span">
  ![Figure 3](figures/iv_ribbons.png)
  <figcaption markdown="1">**Figure 3.** Left: transmission of the 20 Å zigzag and armchair MoS₂ ribbons computed with the cheaper Hamiltonian (hopping cutoff $10^{-3}$ eV). Right: Landauer $I$–$V$ curves in the rigid-band approximation, with symmetric bias and $T=300$ K.</figcaption>
</figure>

**Effect of the cheaper Hamiltonian.** At the 35 energies in $[-1.7, 1.7]$ eV shared with the full-model calculation of [Figure 2](#fig-ribbons), the transmission of the cut Hamiltonian is identical in 33/35 (zigzag) and 32/35 (armchair) points. The differences, of at most 2 channels, occur next to band edges, which the 31 meV band shifts move across the sampled energy. The $I$–$V$ curves are therefore reliable on the scale of the figure. For quantitative work, repeat the calculation with `--hop-cutoff 0`.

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

-   The Landauer $I$–$V$ curves ([Figure 6](#fig-yae-iv)) took 11 s.

<a id="fig-yae-ribbons"></a>
<figure markdown="span">
  ![Figure 5](figures/yaehmop_bands_ribbons.png)
  <figcaption markdown="1">**Figure 5.** Non-orthogonal MoS₂ ribbons ($W=12$ Å, extended Hückel): generalized band structures and Kwant transmission obtained with $H-E(S-\mathbb{1})$ (blue), compared with the number of open channels (grey).</figcaption>
</figure>

<a id="fig-yae-iv"></a>
<figure markdown="span">
  ![Figure 6](figures/yaehmop_iv_ribbons.png)
  <figcaption markdown="1">**Figure 6.** Transmission and Landauer $I$–$V$ curves of the non-orthogonal MoS₂ ribbons (300 K, rigid band).</figcaption>
</figure>

## Spin-polarized and spin-orbit models {#spin-models}

`tests/validate_spin.py` (about 28 min on 12 cores) writes `tests/results/spin/REPORT.md`. The MoS₂ data ship with the repository; the FHI-aims and CRYSTAL data are large and are read from `$WTB2KWANT_INTERFACES_TEST` (the sections are skipped if they are missing).

**Bands**

-   **Graphene SP, FHI-aims** (56 spin-orbitals, tier basis): the bands of each spin block agree with the FHI-aims `band1xxx.out` (up) and `band2xxx.out` (down) at the 81 mesh points to $8\times10^{-6}$ eV in $E-E_F\in[-20,10]$ eV, limited by the 5 decimals of the FHI-aims output ([Figure 7](#fig-graphene-sp)). Up and down are identical, and the Dirac point sits at $E_F$.

-   **MoS₂ SOC, YAeHMOP** (34 spin-orbitals, up-down coupling up to 0.10 eV): $7\times10^{-6}$ eV in VBM$-6$…VBM$+4$ eV; the gap (2.268108 eV) and the SOC splitting of the top valence band at K (165.011 meV) are reproduced ([Figure 8](#fig-mos2-soc)). The data set in `tests/data/mos2_yaehmop_soc` is a sparse copy (entries with $|H|>10^{-8}$ eV or $|S|>10^{-9}$), which changes the bands by less than $10^{-7}$ eV in that window.

-   **h-BN SP, CRYSTAL:** `wtb2kwant` reproduces a direct Fourier sum of the `.ham` to $3\times10^{-12}$ eV, but the file itself is defective: $H(\mathbf R)\neq
            H(-\mathbf R)^\dagger$ by up to 37 eV, one $\mathbf R$ has no $-\mathbf R$ partner, and the bands are metallic, whereas h-BN is an insulator. The problem lies in the CRYSTAL interface of WanTiBEXOS; this data set cannot serve as a reference until it is fixed.

<a id="fig-graphene-sp"></a>
<figure markdown="span">
  ![Figure 7](figures/graphene_sp_bands_vs_aims.png)
  <figcaption markdown="1">**Figure 7.** Graphene SP from FHI-aims. Left: bands of the converted model. Right: deviation from the FHI-aims eigenvalues at the 81 mesh points, both spins.</figcaption>
</figure>

<a id="fig-mos2-soc"></a>
<figure markdown="span">
  ![Figure 8](figures/mos2_soc_bands_vs_yaehmop.png){ width="60%" }
  <figcaption markdown="1">**Figure 8.** MoS₂ with SOC: bulk bands of `wtb2kwant` (circles) and YAeHMOP (lines).</figcaption>
</figure>

**Spin-resolved transport.** All ribbons are perfect, so each spin channel can be compared with the band structure (`spin_channel_count`).

-   **Synthetic ferromagnet** (exact test): the YAeHMOP MoS₂ NP model doubled with an exchange splitting, $H_{\uparrow,\downarrow} = H \mp \Delta S$ with $\Delta=0.3$ eV. Then $T_{\uparrow\uparrow}(E)=T_\text{NP}(E+\Delta)$ and $T_{\downarrow\downarrow}(E)=T_\text{NP}(E-\Delta)$: both hold to $10^{-11}$ on 81 energies, the spin-flip terms are $10^{-24}$, and $T_{\uparrow\uparrow}$, $T_{\downarrow\downarrow}$ equal the spin channel counts to $10^{-11}$ ([Figure 9](#fig-sp-magnetic)).

-   **Graphene SP:** $T_{\uparrow\uparrow}=T_{\downarrow\downarrow}=T/2$ equals half the channel count to $6\times10^{-12}$.

-   **Independent check of the SP channels** with Kwant’s own route, the projection `conservation` ($S_z$ conservation law in the leads; each component from the `transmission` of Kwant’s `smatrix` between spin blocks): it agrees with `modes` to $6\times10^{-12}$ (synthetic ferromagnet) and $1.3\times10^{-11}$ (graphene SP), and with the exact $T_\text{NP}(E\pm\Delta)$ to $7\times10^{-12}$.

-   **MoS₂ SOC** (12 Å ribbons): $T$ equals the channel count to $10^{-11}$. With `modes` (the default) the four components are non-negative and add up to $T$ to $10^{-14}$. Near $E_F$ and in the conduction band the spin is almost conserved (median spin flip $1.5\times10^{-3}\,T$ zigzag, $6\times10^{-3}\,T$ armchair); at a few valence-band energies, band crossings where the SOC mixes even and odd orbitals, it reaches $0.22\,T$ (zigzag). There the interface projections become unstable: `sym` components go down to $-0.39$ and `block` ones add up to $T+4.7$, which is why `modes` is the default. With `modes` the transmission collected in each spin, $T_{\uparrow\uparrow}+T_{\uparrow\downarrow}$ and $T_{\downarrow\downarrow}+T_{\downarrow\uparrow}$, equals the spin-weighted channel counts $N_\sigma$ of the bands to 0.002 at every energy, since both measure the spin of the lead modes ([Figure 10](#fig-mos2-soc-iv), left and centre).

-   **$I$–$V$:** `run_iv` resolves the current by spin; the four components add up to the total current exactly, and the spin-flip currents stay below 1% of the total up to 3 V ([Figure 10](#fig-mos2-soc-iv), right).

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

## Running the tests

```bash
python -m pytest -q                         # fast regression tests (~2 min)
python tests/validate_mos2_np.py            # Wannier90 MoS2, full report (~13 min)
python tests/validate_mos2_yaehmop_np.py    # non-orthogonal MoS2 (~3 min)
python tests/validate_spin.py               # SP and SOC (~20 min)
```

`validate_mos2_yaehmop_np.py` (non-orthogonal, about 3 min) uses `tests/data/mos2_yaehmop_np` (override with `WTB2KWANT_MOS2_YAEHMOP_DIR`). The Wannier scripts use the MoS₂ data set that ships with the repository in `tests/data/mos2_np/` (`tb_hr.dat`, `wannier90.wout`, `wannier90.win` and the Wannier90 band-structure files). To use another data set, set the environment variable `WTB2KWANT_MOS2_DIR`. The validation script accepts `--quick` (no transmission in the example and no $I$–$V$, about 5 min) and `--skip-iv`. The full run takes about 13 min on 12 cores.
