"""Lâmina infinita (periódica na direção transversal, kwant.wraparound): transporte ao longo
de zigzag e armchair. Na lâmina perfeita T(E, k_perp) = nº de bandas do cristal com
velocidade positiva naquele k_perp (sheet_channel_count, sem o Kwant).

Roda com:  python -m pytest tests -q
"""
import importlib.util
import os

import numpy as np
import pytest

from wtb2kwant.codegen import generate_script
from wtb2kwant.model import from_wannier, from_wtb_ham
from wtb2kwant.readers import read_basis, read_wout, read_wtb_ham, read_wtb_wannier

HERE = os.path.dirname(os.path.abspath(__file__))
DW90 = os.environ.get("WTB2KWANT_MOS2_DIR", os.path.join(HERE, "data", "mos2_np"))
DNP = os.environ.get("WTB2KWANT_MOS2_YAEHMOP_DIR", os.path.join(HERE, "data", "mos2_yaehmop_np"))
DSOC = os.environ.get("WTB2KWANT_MOS2_SOC_DIR", os.path.join(HERE, "data", "mos2_yaehmop_soc"))
kwant = pytest.importorskip("kwant")


def _load(model, path, name):
    path.write_text(generate_script(model, ["test"]))
    spec = importlib.util.spec_from_file_location(name, path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)
    return km


@pytest.fixture(scope="module")
def kw90(tmp_path_factory):
    m = from_wannier(read_wtb_wannier(f"{DW90}/tb_hr.dat"), [read_wout(f"{DW90}/wannier90.wout")],
                     cutoff=1e-5)
    km = _load(m, tmp_path_factory.mktemp("w90") / "km_sheet_w90.py", "km_sheet_w90")
    km.HOP_CUTOFF = 1e-3
    return km


@pytest.fixture(scope="module")
def kyae(tmp_path_factory):
    m = from_wtb_ham(read_wtb_ham(f"{DNP}/huckel-NP.dat"), basis=read_basis(f"{DNP}/basis_set-NP"),
                     cutoff=3e-3, s_cutoff=3e-4, efermi=-0.05)
    return _load(m, tmp_path_factory.mktemp("yae") / "km_sheet_yae.py", "km_sheet_yae")


def test_sheet_vectors(kw90):
    """b perpendicular ao transporte; T' forma célula primitiva com b."""
    for kind in ("zigzag", "armchair"):
        Tl, b = kw90.sheet_vectors(kind)
        assert abs(Tl[0] * b[1] - Tl[1] * b[0]) == 1
        d = kw90._int_vec(kw90.ribbon_period(kind))
        assert abs(np.dot(kw90._int_vec(b), d)) < 1e-2
    a = np.linalg.norm(kw90.PRIM_VECS[0])
    assert np.isclose(kw90.sheet_width("zigzag"), np.sqrt(3) * a, rtol=1e-3)
    assert np.isclose(kw90.sheet_width("armchair"), a, rtol=1e-3)


@pytest.mark.parametrize("kind", ["zigzag", "armchair"])
def test_sheet_w90_T_equals_channels(kw90, kind):
    s = kw90.make_sheet_two_terminal(kind, 12.0)
    E = [-1.5, -1.0, 0.0, 1.8]
    r = kw90.sheet_conductance(s, E, nk=6, nproc=3)
    n = kw90.sheet_channel_count(kind, E, r["k"])
    assert n.max() > 0 and np.all(n[2] == 0)              # E_F no gap da lâmina
    assert np.abs(r["T"] - n).max() < 1e-8
    assert np.allclose(r["T_width"], r["T_cell"] / s.wtb_width)


def test_sheet_transverse_supercell(kw90):
    """tsupercell = 2: dobra T por célula, mantém T por largura (no limite de k denso;
    com a malha de ponto médio, nk e 2nk dão exatamente a mesma amostragem primitiva)."""
    E = [-1.5, 1.8]
    r1 = kw90.sheet_conductance(kw90.make_sheet_two_terminal("armchair", 12.0), E, nk=8, nproc=3)
    s2 = kw90.make_sheet_two_terminal("armchair", 12.0, tsupercell=2)
    r2 = kw90.sheet_conductance(s2, E, nk=4, nproc=3)
    n2 = kw90.sheet_channel_count("armchair", E, r2["k"], tsupercell=2)
    assert np.abs(r2["T"] - n2).max() < 1e-8
    assert np.allclose(r2["T_width"], r1["T_width"], atol=1e-8)


def test_sheet_nonorthogonal_and_potential(kyae):
    """Base não ortogonal: T = canais; add_potential no builder enrolado: V constante
    desloca rigidamente os autovalores de (H(k), S(k)) da região isolada, em qualquer k_x."""
    from scipy.linalg import eigh
    for kind in ("zigzag", "armchair"):
        s = kyae.make_sheet_two_terminal(kind, 10.0)
        E = [-1.3, 1.2]
        r = kyae.sheet_conductance(s, E, nk=4, nproc=2)
        assert np.abs(r["T"] - kyae.sheet_channel_count(kind, E, r["k"])).max() < 1e-8
    s = kyae.make_sheet_two_terminal("zigzag", 10.0)
    s.leads = []

    def eig(b, k):
        f = b.finalized()
        H0 = f.hamiltonian_submatrix(params=dict(E=0.0, k_x=k))
        S = np.eye(len(H0)) + H0 - f.hamiltonian_submatrix(params=dict(E=1.0, k_x=k))
        return eigh(H0, S, eigvals_only=True)

    e0 = {k: eig(s, k) for k in (0.0, 1.1)}
    kyae.add_potential(s, lambda site: 0.25)
    for k in e0:
        assert np.abs(eig(s, k) - e0[k] - 0.25).max() < 1e-9


@pytest.mark.skipif(not os.path.isdir(DSOC), reason="dados SOC indisponíveis")
def test_sheet_soc_spin(tmp_path):
    m = from_wtb_ham(read_wtb_ham(f"{DSOC}/huckel-SOC.dat"), basis=read_basis(f"{DSOC}/basis_set-SOC"),
                     cutoff=3e-3, s_cutoff=3e-4, efermi=-0.05)
    km = _load(m, tmp_path / "km_sheet_soc.py", "km_sheet_soc")
    E = [-1.3, 1.2]
    r = km.sheet_conductance(km.make_sheet_two_terminal("armchair", 10.0), E, nk=4, nproc=2, spin=True)
    assert np.abs(r["T"] - km.sheet_channel_count("armchair", E, r["k"])).max() < 1e-8
    tot = sum(r["spin"][k] for k in km.SPIN_KEYS)
    assert np.allclose(tot, r["T"], atol=1e-10)
    assert all(np.all(r["spin"][k] >= -1e-10) for k in km.SPIN_KEYS)
    assert np.all(r["spin_cell"]["ud"][1] + r["spin_cell"]["du"][1] < 0.01 * r["T_cell"][1])
