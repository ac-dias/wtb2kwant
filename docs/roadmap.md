# Limitations and roadmap

-   **$I$–$V$ beyond the rigid-band picture:** include a bias-dependent electrostatic potential (for example a linear drop or a self-consistent Poisson solution) with `add_potential`, as terms that depend on Kwant `params`.

-   **Non-orthogonal bases:** adapt `kwant.operator` densities and currents to the metric $S$; validate the remaining interfaces (SIESTA, DFTB+) with reference band structures.

-   **Pending tests: inputs and band structures.**

    -   Wannier90 SOC: the HSE06 VS₂ data set validates the total transport against Wannier90 itself, but the spin order of the Wannier functions is not recorded in `hr.dat`, so `--soc-spin-order` is still untested on real data;

    -   CRYSTAL SP: a correct `.ham` is needed; the current h-BN file is not Hermitian ([Spin-polarized and spin-orbit models](validation.md#spin-models)). A reduced copy is in the automated tests, which check that the reader reproduces the file;

    -   DFTB+ input on a 2D system (the example has no geometry). SIESTA is validated on monolayer MoS₂ ([SIESTA and TBtrans](validation.md#siesta-tbtrans));

-   **Pending tests: transport separated by spin channel.** Already validated: an exact synthetic ferromagnet, graphene SP (FHI-aims, also in the automated tests), the SP channels against Kwant’s own conservation-law route, MoS₂ SOC ribbons, the independence of the SOC split from the lead interface, and spin flip created in the scattering region (transverse exchange field, exact; Anderson disorder in MoS₂ SOC) ([Spin-polarized and spin-orbit models](validation.md#spin-models)). Still pending:

    -   a real magnetic SP system (ferromagnetic or half-metallic 2D crystal) with reference data;

    -   the SOC components $T_{\uparrow\uparrow}$, $T_{\downarrow\downarrow}$, $T_{\uparrow\downarrow}$, $T_{\downarrow\uparrow}$ against an independent spin-resolved NEGF code (e.g. TBtrans) on the same Hamiltonian;

    -   spin flip from a Rashba term (out-of-plane field), which needs a Rashba term in the model;

    -   spin-resolved currents beyond the rigid band, once a bias-dependent potential is implemented (`add_potential` is the building block).

-   **Nanotubes:** roll the 2D sheet along a chiral vector $\mathbf{C}_h=(n,m)$ with periodic boundary conditions, neglecting curvature corrections to the hoppings.

-   **3D crystals and slabs:** at present only systems with two periodic directions are supported.

-   **Scissors operator:** recorded but not applied, by design (it is a gap correction for the optical and excitonic properties computed by WanTiBEXOS).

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
