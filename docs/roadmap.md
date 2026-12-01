# Limitations and roadmap

-   **$I$–$V$ beyond the rigid-band picture:** include a bias-dependent electrostatic potential (for example a linear drop or a self-consistent Poisson solution) as on-site terms that depend on Kwant `params`.

-   **Non-orthogonal bases:** adapt `kwant.operator` densities and currents to the metric $S$; validate the remaining interfaces (SIESTA, DFTB+) with reference band structures.

-   **Pending: results with the ribbon Fermi level.** The figures, tables and $I$–$V$ curves shown in the repository (README, manual, this site, `tests/results/`) were computed with the bulk Fermi level as $E=0$ and as the zero-bias chemical potential (since version 0.4.0 `--iv` uses the ribbon level by default). They must be recomputed with the Fermi level of the neutral ribbon ([`ribbon_fermi_level`](script.md#ribbon-fermi-level)); for the 20 Å MoS₂ ribbons it is shifted by −0.11 eV (zigzag) and +0.18 eV (armchair). Statements that depend on it (channels at $E_F$, $dI/dV(0)$) must be revised.

-   **Pending tests: inputs and band structures.**

    -   Wannier90 SP: no data set yet (two `.wout` files, up and down);

    -   Wannier90 SOC: no data set yet, needed to test `--soc-spin-order` on real data;

    -   CRYSTAL SP: a correct `.ham` is needed; the current h-BN file is not Hermitian ([Spin-polarized and spin-orbit models](validation.md#spin-models));

    -   SIESTA and DFTB+ inputs on 2D systems. The available SIESTA example (Sn$_3$O$_4$) is 3D, and the DFTB+ example has no geometry;

    -   reduced FHI-aims and CRYSTAL data sets in the automated tests (today `validate_spin.py` reads them from outside the repository).

-   **Pending tests: transport separated by spin channel.** Already validated: an exact synthetic ferromagnet, graphene SP, the SP channels against Kwant’s own conservation-law route and MoS₂ SOC ribbons ([Spin-polarized and spin-orbit models](validation.md#spin-models)). Still pending:

    -   a real magnetic SP system (ferromagnetic or half-metallic 2D crystal) with reference data;

    -   the SOC components $T_{\uparrow\uparrow}$, $T_{\downarrow\downarrow}$, $T_{\uparrow\downarrow}$, $T_{\downarrow\uparrow}$ against an independent spin-resolved NEGF code (e.g. TBtrans) on the same Hamiltonian;

    -   the sensitivity of the SOC split to the position of the lead interface (lead supercell, scattering-region length); with `modes` it should not depend on it;

    -   physical spin flip from scattering rather than from the lead modes: SOC ribbons with defects or disorder, or a Rashba term from an out-of-plane field;

    -   spin-resolved currents beyond the rigid band, once a bias-dependent potential is implemented.

-   **Nanotubes:** roll the 2D sheet along a chiral vector $\mathbf{C}_h=(n,m)$ with periodic boundary conditions, neglecting curvature corrections to the hoppings.

-   **3D crystals and slabs:** at present only systems with two periodic directions are supported.

-   **Scissors operator:** not applied.

## Repository layout

    wtb2kwant/
      wtb2kwant/readers.py    readers: tb_hr.dat, wannier90.wout
      wtb2kwant/model.py      TBModel, site assignment, folding, cutoff
      wtb2kwant/codegen.py    generator of the Kwant script
      wtb2kwant/cli.py        command-line interface
      tests/                  pytest tests, validation script and results
      tests/data/mos2_np/     MoS2 test data (Wannier90/VASP)
      tests/data/mos2_yaehmop_np/  MoS2 test data (YAeHMOP, non-orthogonal)
      tests/data/mos2_yaehmop_soc/ MoS2 with SOC (YAeHMOP, sparse copy)
      docs/                   logo (PNG, SVG)
      bin/                    launchers written by install.sh (not versioned)
      manual/                 this manual (LaTeX)
      install.sh              conda installer
      pyproject.toml, README.md, LICENSE (MIT)
