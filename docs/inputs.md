# Input files

## WanTiBEXOS Wannier-type Hamiltonian (`tb_hr.dat`)

This file is produced by `param_gen_vasp`. It is a short header followed by the full `wannier90_hr.dat`:

    NP                         ! NP | SP | SOC
    0.5   !scissors operator   ! eV
    -0.9676                    ! Fermi energy (eV), from OUTCAR
      3.1655459  0.0000000  0.0000000     ! a1 (Angstrom), from unit_cell_cart
     -1.5827730  2.7414432  0.0000000     ! a2
      0.0000000  0.0000000 16.0000000     ! a3
     written on 24Apr2026 at 09:20:43     ! --- wannier90_hr.dat starts here
     11                                   ! num_wann
     147                                  ! nrpts
     1 1 1 1 1 2 1 ...                    ! degeneracies, 15 per line
     R1 R2 R3  m  n  Re(H)  Im(H)         ! nrpts * num_wann^2 lines

For spin-polarized (SP) calculations, the file contains two `hr` blocks, one after the other: spin up, then spin down. The matrix elements are $H_{mn}(\mathbf{R})=\left\langle m,\mathbf{0}\right|\hat H\left|n,\mathbf{R}\right\rangle$ in eV, with $\mathbf{R}$ given as integer lattice indices. `wtb2kwant` divides each element by the degeneracy of its $\mathbf{R}$ vector, as Wannier90 does.

## Wannier90 output (`wannier90.wout`)

The `hr` file does *not* contain the positions of the orbitals, but Kwant needs them to cut nanostructures. `wtb2kwant` takes them from `wannier90.wout`, which every Wannier90 run writes:

-   lattice vectors (block `Lattice Vectors (Ang)`);

-   atoms (block `Site Fractional Coordinate Cartesian Coordinate`);

-   the final WF centres (block `Final State`, lines `WF centre and spread`). If there are several such blocks (for example after a restart), the last one is used.

Spin-polarized runs have one `.wout` per spin channel, and the centres of the two channels can differ. Both files are required and are handled independently.

**Alternative: `wannier90_centres.xyz`.** Adding `write_xyz = true` to the `.win` file and rerunning `wannier90.x` (it reuses `.amn`, `.mmn` and `.eig`, so no new DFT run is needed) produces `wannier90_centres.xyz` with the same information. `wtb2kwant` does not need this file. If you enable `translate_home_cell`, remember that the centres it writes are shifted but the `hr` file is *not*. [Folding of Wannier centres](algorithms.md#folding) explains why this matters.

## Non-orthogonal Hamiltonians (`.ham`) {#non-orthogonal-hamiltonians}

The WanTiBEXOS interfaces for codes with localized basis sets write the same non-orthogonal format. These interfaces are `siesta2wtb`, `dftb2wtb`, `aims2wtb`, `crystal2wtb` and `yaehmop2wtb`:

    NP                     ! NP | SP | SOC
    0.000000               ! scissors operator (eV)
    -3.203856              ! Fermi energy (eV)
     a1x a1y a1z           ! lattice vectors (Angstrom)
     a2x a2y a2z
     a3x a3y a3z
    182                    ! nbasis (2 x orbitals for SP/SOC)
    75                     ! number of cells
    #rcell_x rcell_y rcell_z i j ReH ImH S
     Rx Ry Rz  i  j  Re(H)  Im(H)  S     ! R Cartesian (Angstrom)

Each line gives $H_{ij}(\mathbf{R})=\left\langle i,\mathbf{0}\right|\hat H\left|j,\mathbf{R}\right\rangle$ and $S_{ij}(\mathbf{R})=\langle i,\mathbf{0}|j,\mathbf{R}\rangle$. `wtb2kwant` converts the Cartesian $\mathbf{R}$ into integer lattice indices and stops if they are not integer combinations of the lattice vectors. For SP and SOC, the orbitals form two blocks: spin up ($1\ldots n$), then spin down ($n+1\ldots 2n$).

**Orbital positions.** Kwant needs to know on which atom each orbital sits. There are two ways to provide this:

1.  **`--basis basis_set-*.basis`** (written by the SIESTA and YAeHMOP interfaces). Each line is `index species x y z l m spin`. Orbitals at the same position with the same species form one site. A `.basis` with a single spin block is duplicated for SP/SOC.

2.  **`--structure FILE`** for DFTB+, FHI-aims and CRYSTAL, which do not write a `.basis`. Supported structure formats:

    -   VASP `POSCAR`/`CONTCAR`;

    -   FHI-aims `geometry.in` (`atom` and `atom_frac`);

    -   DFTB+ `.gen` (`C`, `S` and `F` types);

    -   the CRYSTAL output (`.out`), using the block `CARTESIAN COORDINATES - PRIMITIVE CELL` or the block `ATOM N.AT. SHELL X(A) Y(A) Z(A)`;

    -   any format readable by ASE, if it is installed (`--structure-format ase[:fmt]`).

    The orbitals are assumed to be contiguous per atom and in the order of the structure; this is the convention of all these codes. The number of orbitals *per spin* of each species is given with `--norb`, e.g. `--norb Mo=9,S=4`. It can be omitted when there is a single species. The total must match the Hamiltonian.

Atoms outside the home cell are folded back with the same $\mathbf{R}$ correction as the Wannier centres ([Folding of Wannier centres](algorithms.md#folding)).

**Energy reference.** Some interfaces write $E_F=0$ in the header: YAeHMOP, and FHI-aims in the test data. In that case, give the Fermi level with `--efermi`. For example, the FHI-aims graphene test needs `--efermi -5.0096`, the chemical potential printed in its output. The YAeHMOP interface also shifts all energies by a constant; band energies relative to the VBM are not affected.
