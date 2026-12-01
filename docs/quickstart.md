# Quick start

In the folder of a Wannier90 + WanTiBEXOS calculation:

```bash
# 1) convert
wtb2kwant tb_hr.dat --wout wannier90.wout -o kwant_model.py

# 2) run the built-in example: bands + transmission of zigzag and
#    armchair nanoribbons -> bands_ribbons.png, bands_ribbons_transmission.dat
python kwant_model.py
python kwant_model.py --no-transport          # bands only (fast)
python kwant_model.py --help
```

For spin-polarized calculations, give the two `.wout` files, spin up first:

```bash
wtb2kwant tb_hr.dat --wout wannier90.up.wout wannier90.dn.wout
```

**Non-orthogonal Hamiltonians.** For a `.ham` file from a localized-basis interface, the format is detected automatically. Instead of `--wout`, give the orbital positions ([Non-orthogonal Hamiltonians (.ham)](inputs.md#non-orthogonal-hamiltonians)):

```bash
# SIESTA and YAeHMOP write a .basis file with the orbital positions
wtb2kwant tb-NP.ham --basis basis_set-NP.basis -o kwant_model.py

# DFTB+, FHI-aims, CRYSTAL: crystal structure + orbitals per spin of each species
wtb2kwant dftb.ham --structure geo.gen --norb Mo=9,S=4
wtb2kwant hbn_sp_tb.ham --structure hbn_sp.out --norb B=14,N=14
wtb2kwant fhi_tb.ham --structure geometry.in --efermi -5.0096   # E_F not in the file

# the generated script is used exactly as in the orthogonal case
python kwant_model.py
```

The overlap matrix is kept, and transport is exact ([Non-orthogonal bases in Kwant](algorithms.md#non-orthogonal-bases)). In the script, the on-site terms and hoppings depend on the energy through the Kwant parameter `E`, and `conductance()` sets it automatically. Ribbon bands are computed from the generalized problem $H(k)c=E\,S(k)c$. Check the Fermi level: some interfaces write $E_F=0$ in the header, and then `--efermi` is needed.

To use the script as a module:

```python
from kwant_model import make_ribbon, ribbon_bands, make_two_terminal, conductance

rib = make_ribbon("zigzag", width=25.0)            # infinite ribbon
k, E = ribbon_bands(rib)                           # E relative to E_F

syst = make_two_terminal("armchair", width=20.0, length=40.0)
# ... add disorder, potentials, vacancies to `syst` here ...
T = conductance(syst.finalized(), [-0.5, 0.0, 0.5])  # e^2/h, parallel
```
