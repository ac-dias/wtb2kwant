"""MoS2 do SIESTA 5 (PBE, DZP): leitura do basis_set com cabeçalho e bandas do modelo contra o .EIG do SIESTA."""
import gzip
import importlib.util
import os
import shutil

import numpy as np

from wtb2kwant.codegen import generate_script
from wtb2kwant.model import from_wtb_ham
from wtb2kwant.readers import read_basis, read_wtb_ham

DATA = os.path.join(os.path.dirname(__file__), "data", "mos2_siesta_pbe")
A_LAT = 3.185


def test_siesta_bands_match_eig(tmp_path):
    with gzip.open(f"{DATA}/tb-NP.dat.gz", "rt") as f, open(tmp_path / "tb-NP.dat", "w") as g:
        shutil.copyfileobj(f, g)
    basis = read_basis(f"{DATA}/basis_set-NP")
    m = from_wtb_ham(read_wtb_ham(str(tmp_path / "tb-NP.dat")), basis=basis, cutoff=0, s_cutoff=0)
    path = tmp_path / "km.py"
    path.write_text(generate_script(m, ["test"]))
    spec = importlib.util.spec_from_file_location("km_siesta", path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)

    kp = open(f"{DATA}/mos2.KP").read().split("\n")
    nk = int(kp[0])
    ks = np.array([[float(x) for x in kp[1 + i].split()[1:3]] for i in range(nk)])   # 1/bohr
    e = open(f"{DATA}/mos2.EIG").read().split()
    ef, nb = float(e[0]), int(e[1])
    A = np.array([[A_LAT, 0], [-A_LAT / 2, A_LAT * 3 ** .5 / 2]])
    err = 0.0
    for i in range(0, nk, 12):
        pos = 4 + i * (nb + 1) + 1
        d = np.array(e[pos:pos + nb], float) - ef
        kf = (ks[i] / 0.529177) @ A.T / (2 * np.pi)
        tb = np.sort(km.bulk_bands(kf))
        sel = np.abs(d) < 4
        err = max(err, max(np.min(np.abs(tb[:, None] - d[sel][None, :]), axis=0)))
    assert err < 1e-3, err
