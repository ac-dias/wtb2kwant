"""VS2 ferromagnético (PBE, VASP + Wannier90, spin-polarizado): único caso W90 SP real.

Dados reduzidos em tests/data/vs2_pbe_sp: tb_hr.dat SP gerado pelo wannier2wtb.py, os .wout
(sem o log das iterações) e o EIGENVAL do VASP (E_F = -1.4403 eV).
"""
import importlib.util
import os

import kwant
import numpy as np

from wtb2kwant.codegen import generate_script
from wtb2kwant.model import from_wannier
from wtb2kwant.readers import read_wout, read_wtb_wannier

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "vs2_pbe_sp")
EF = -1.4403


def _module(tmp_path):
    m = from_wannier(read_wtb_wannier(f"{D}/vs2-SP.dat"), [read_wout(f"{D}/vs2_up.wout"), read_wout(f"{D}/vs2_dn.wout")],
                     cutoff=1e-5)
    path = tmp_path / "kwant_vs2.py"
    path.write_text(generate_script(m, ["test"]))
    spec = importlib.util.spec_from_file_location("kwant_vs2", path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)
    return km


def _eigenval():
    L = open(f"{D}/EIGENVAL").read().split("\n")
    nk, nb = int(L[5].split()[1]), int(L[5].split()[2])
    i, ks, eu, ed = 7, [], [], []
    for _ in range(nk):
        ks.append([float(x) for x in L[i].split()[:3]])
        i += 1
        u, d = [], []
        for _ in range(nb):
            t = L[i].split()
            u.append(float(t[1]))
            d.append(float(t[2]))
            i += 1
        eu.append(u)
        ed.append(d)
        i += 1
    return np.array(ks), np.array(eu), np.array(ed)


def test_vs2_bands_match_vasp(tmp_path):
    """Bandas de cada spin = EIGENVAL do VASP em |E - E_F| < 3 eV (medido: < 0,5 meV)."""
    km = _module(tmp_path)
    assert km.SYSTYPE == "SP" and len(km.SITES) == 3
    up = np.array([o.startswith("up:") for s in km.SITES for o in s["orbitals"]])
    ks, eu, ed = _eigenval()
    for sel, ref in ((up, eu), (~up, ed)):
        err = []
        for k, dft in zip(ks, ref):
            H = km.bulk_hk(k[:2])
            tb = np.linalg.eigvalsh(H[np.ix_(sel, sel)])
            x = dft - EF
            err += [np.min(np.abs(tb - v)) for v in x[np.abs(x) < 3]]
        assert len(err) > 150 and max(err) < 2e-3


def test_vs2_armchair_transmission_equals_channels(tmp_path):
    """Fita ideal: T = número de canais. Regressão do GEOM_TOL: com margem de 1e-6 Å as
    posições arredondadas faziam a região perder um sítio em relação ao lead (T = 0,34 com N = 2)."""
    km = _module(tmp_path)
    km.HOP_CUTOFF = 1e-3
    syst = km.make_two_terminal("armchair", 12.0, 30.0)
    fsyst = syst.finalized()
    for e in (-0.15, 0.3):
        sm = kwant.smatrix(fsyst, e, params=km._params(e))
        assert abs(sm.transmission(1, 0) - sm.num_propagating(0)) < 1e-8
        assert abs(sm.transmission(1, 0) + sm.transmission(0, 0) - sm.num_propagating(0)) < 1e-8
