"""Outras interfaces do WanTiBEXOS com dados reduzidos no repo (tests/data/reduce_interface_data.py):
grafeno SP do FHI-aims e h-BN SP do CRYSTAL.

Roda com:  python -m pytest tests -q
"""
import glob
import importlib.util
import os

import numpy as np
import pytest
from scipy.linalg import eigh

from wtb2kwant.codegen import generate_script
from wtb2kwant.model import from_wtb_ham
from wtb2kwant.readers import read_structure, read_wtb_ham

HERE = os.path.dirname(os.path.abspath(__file__))
DAIMS = os.path.join(HERE, "data", "graphene_aims_sp")
DCRY = os.path.join(HERE, "data", "hbn_crystal_sp")
AIMS_EF = -5.0096          # E_F do FHI-aims (não vem no .ham); os band*.out são relativos a ele


def _aims_bands(prefix):
    ks, ev = [], []
    for f in sorted(glob.glob(f"{DAIMS}/band{prefix}0*.out")):
        row = open(f).readline().split()
        ks.append([float(x) for x in row[1:4]])
        ev.append([float(x) for x in row[5::2]])
    return np.array(ks), np.array(ev)


def _spin_block_bands(m, ks, spin):
    lab = [o for s in m.sites for o in s.orbitals]
    msk = np.array([x.startswith(spin + ":") for x in lab])
    return np.array([eigh(m.hk(k)[np.ix_(msk, msk)], m.sk(k)[np.ix_(msk, msk)],
                          eigvals_only=True) for k in ks])


def _aims_model(**kw):
    return from_wtb_ham(read_wtb_ham(f"{DAIMS}/fhi_tb.ham"),
                        structure=read_structure(f"{DAIMS}/geometry.in"), **kw)


def test_aims_graphene_sp_bands():
    """Bandas de cada spin = FHI-aims (dados reduzidos: |H| > 1e-5 eV, |S| > 1e-6)."""
    m = _aims_model(cutoff=0, s_cutoff=0)
    assert m.systype == "SP" and len(m.sites) == 2
    assert [len(s.orbitals) for s in m.sites] == [28, 28]          # 14 orbitais por spin e átomo
    assert m.sites[0].orbitals[0].startswith("up:") and m.sites[0].orbitals[14].startswith("dn:")
    for p, sp in (("1", "up"), ("2", "dn")):
        ks, ref = _aims_bands(p)
        assert len(ks) == 9
        E = _spin_block_bands(m, ks, sp)[:, :ref.shape[1]] - AIMS_EF
        win = (ref > -20) & (ref < 10)
        assert np.abs(E - ref)[win].max() < 2e-4, sp
    # ponto de Dirac em K = (1/3, 1/3) (rede a 120°), no E_F
    Ek = _spin_block_bands(m, [[1 / 3, 1 / 3, 0]], "up")[0] - AIMS_EF
    occ = int(np.sum(Ek < -0.5))
    assert abs(Ek[occ + 1] - Ek[occ]) < 1e-3 and abs(Ek[occ]) < 0.05


def test_aims_graphene_sp_spin_transport(tmp_path):
    """Grafeno não magnético: T↑↑ = T↓↓ = T/2 = canais/2, sem spin-flip; rota conservation = modes."""
    pytest.importorskip("kwant")
    path = tmp_path / "km_graphene.py"
    path.write_text(generate_script(_aims_model(cutoff=1e-3, s_cutoff=1e-4, efermi=AIMS_EF),
                                    ["test"]))
    spec = importlib.util.spec_from_file_location("km_graphene", path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)
    E = [-1.0, 0.3]
    nch = km.channel_count(km.make_ribbon("zigzag", 8.0), E)
    r = km.spin_conductance(km.make_two_terminal("zigzag", 8.0, 10.0).finalized(), E, nproc=2)
    assert np.all(nch > 0)
    assert np.allclose(r["total"], nch, atol=1e-6)
    assert np.allclose(r["uu"], nch / 2, atol=1e-6) and np.allclose(r["dd"], nch / 2, atol=1e-6)
    assert np.allclose(r["ud"], 0, atol=1e-8) and np.allclose(r["du"], 0, atol=1e-8)
    sc = km.make_two_terminal("zigzag", 8.0, 10.0, spin_conservation=True).finalized()
    rc = km.spin_conductance(sc, E, nproc=2, projection="conservation")
    for k in km.SPIN_KEYS:
        assert np.allclose(rc[k], r[k], atol=1e-8), k


def test_crystal_hbn_sp_reader():
    """CRYSTAL SP: o wtb2kwant reproduz o .ham (soma de Fourier direta); o arquivo em si é
    defeituoso (H(R) != H(-R)†), problema conhecido do crystal2wtb."""
    ham = read_wtb_ham(f"{DCRY}/hbn_sp_tb.ham")
    st = read_structure(f"{DCRY}/hbn_sp.out")
    assert st.species == ["B", "N"]
    m = from_wtb_ham(ham, structure=st, norb="B=14,N=14", cutoff=0, s_cutoff=0)
    assert [len(s.orbitals) for s in m.sites] == [28, 28]
    ks = np.array([[0, 0, 0], [1 / 3, 1 / 3, 0], [0.5, 0, 0], [0.13, 0.71, 0], [0.42, 0.05, 0]])
    B = 2 * np.pi * np.linalg.inv(ham.lattice).T
    Rc = ham.rvecs @ ham.lattice
    Ed = []
    for k in ks:
        ph = np.exp(1j * (Rc @ (k @ B)))
        H, S = np.tensordot(ph, ham.ham, 1), np.tensordot(ph, ham.ovl, 1)
        Ed.append(eigh(0.5 * (H + H.conj().T), 0.5 * (S + S.conj().T), eigvals_only=True))
    Em = m.bands(ks)
    assert np.abs(np.array(Ed) - Em).max() < 1e-8
    assert np.abs(Em[:, ::2] - Em[:, 1::2]).max() < 1e-8          # ↑ = ↓ (não magnético)
    idx = {tuple(r): i for i, r in enumerate(ham.rvecs)}
    herm = max(np.abs(ham.ham[i] - ham.ham[idx[tuple(-r)]].conj().T).max()
               for i, r in enumerate(ham.rvecs) if tuple(-r) in idx)
    assert herm > 1.0                     # defeito do arquivo: se um dia sumir, revisar o teste
