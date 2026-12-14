"""Compara o transporte do wtb2kwant (Kwant) com o do TBtrans (SIESTA 5), para o MoS2 em PBE.

SIESTA 5.4.1 (PBE, DZP padrão, 18x18x1) -> HSX -> (a) siesta2wtb.py -> tb-NP.dat + basis_set-NP -> wtb2kwant,
(b) sisl -> eletrodo e dispositivo -> tbtrans. As duas rotas usam o mesmo H e S, a mesma fita zigzag (Nw fileiras
de células unitárias), a mesma barreira e a mesma desordem de Anderson por átomo (tests/tbtrans_common.py).

    python tests/validate_mos2_siesta_tbtrans.py [--quick]

Precisa do ambiente do Kwant (este) e de um ambiente com sisl e tbtrans: SISL_ENV_BIN (padrão
/opt/anaconda3/envs/siesta/bin). Dados em tests/data/mos2_siesta_pbe; saída em tests/results/mos2_siesta_tbtrans/.
"""
import argparse
import gzip
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import kwant                                           # noqa: E402
from tbtrans_common import potential                   # noqa: E402
from wtb2kwant.codegen import generate_script          # noqa: E402
from wtb2kwant.model import from_wtb_ham               # noqa: E402
from wtb2kwant.readers import read_basis, read_wtb_ham   # noqa: E402

DATA = os.path.join(HERE, "data", "mos2_siesta_pbe")
OUT = os.path.join(HERE, "results", "mos2_siesta_tbtrans")
NW, NWIN = 4, 4                  # fileiras de células unitárias (largura ~ 11 Å); células do condutor
SISL_BIN = os.environ.get("SISL_ENV_BIN", "/opt/anaconda3/envs/siesta/bin")


def load_module(tmp):
    with gzip.open(f"{DATA}/tb-NP.dat.gz", "rt") as f, open(f"{tmp}/tb-NP.dat", "w") as g:
        shutil.copyfileobj(f, g)
    m = from_wtb_ham(read_wtb_ham(f"{tmp}/tb-NP.dat"), basis=read_basis(f"{DATA}/basis_set-NP"),
                     cutoff=0, s_cutoff=0)
    path = f"{tmp}/kwant_mos2.py"
    open(path, "w").write(generate_script(m, ["validate_mos2_siesta_tbtrans"]))
    spec = importlib.util.spec_from_file_location("kwant_mos2_siesta", path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)
    return km


def build(km, N, with_potential):
    """Fita de NW fileiras e NWIN + 2 células de N períodos, com os leads fora; o V vem de tbtrans_common."""
    lat = km.make_lattice()
    bulk = km.make_bulk(lat)
    starts = [sub(0, 0) for sub in lat.sublattices]

    def rows(s):
        return 0 <= s.tag[1] < NW

    syst = kwant.Builder()
    syst.fill(bulk, lambda s: rows(s) and 0 <= s.tag[0] < NWIN * N, starts)
    lead = kwant.Builder(kwant.TranslationalSymmetry(-lat.vec((N, 0))))
    lead.fill(bulk, rows, starts)
    syst.attach_lead(lead)
    syst.attach_lead(lead.reversed())
    if with_potential:
        # a janela [0, NWIN*N) do Kwant = células 1..NWIN do dispositivo do TBtrans; fora dela (períodos de
        # interface que o attach_lead acrescenta) as células 0 e NWIN + 1 são os eletrodos, com V = 0
        V = potential(NWIN + 2, N, NW)
        names = [s["name"] for s in km.SITES]
        km.add_potential(syst, lambda s: V[s.tag[0] // N + 1, s.tag[0] % N, s.tag[1], names.index(s.family.name)])
    return syst.finalized()


def min_cell(km):
    for N in range(1, 7):
        try:
            build(km, N, False)
            return N
        except ValueError as err:
            if "Further-than-nearest-neighbor" not in str(err):
                raise
    raise RuntimeError("sem supercélula finalizável")


def run_tbtrans(tmp, N, E0, E1, dE, potential_on, np_proc, eta):
    d = f"{tmp}/tbt_{'pot' if potential_on else 'ideal'}"
    for f in ("mos2.fdf", "mos2.HSX"):
        shutil.copy(f"{DATA}/{f}", tmp)
    cmd = [f"{SISL_BIN}/python", f"{HERE}/tbtrans_side.py", f"{tmp}/mos2.fdf", d, str(NW), str(N), str(NWIN),
           str(E0), str(E1), str(dE), "--np", str(np_proc), "--eta", str(eta)]
    if not potential_on:
        cmd.append("--no-potential")
    env = dict(os.environ, PATH=SISL_BIN + os.pathsep + os.environ["PATH"])
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=7200)
    if r.returncode:
        raise RuntimeError("tbtrans_side falhou:\n" + (r.stdout + r.stderr)[-1500:])
    return np.loadtxt(f"{d}/tbtrans_T.dat")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--nproc", type=int, default=None)
    ap.add_argument("--np-tbtrans", type=int, default=4)
    ap.add_argument("--eta", default="1e-6", help="TBT.Elecs.Eta em eV [1e-6]")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="mos2_tbt_")
    km = load_module(tmp)
    N = max(min_cell(km), 2)
    print(f"supercélula do eletrodo: {N} períodos", flush=True)
    dE = 0.2 if a.quick else 0.05
    rows = ["# MoS2 (SIESTA 5, PBE): transmissão do wtb2kwant (Kwant) x TBtrans\n\n",
            f"Fita zigzag de {NW} fileiras de células unitárias, eletrodo de {N} períodos, dispositivo de {NWIN} + 2 células "
            f"({a.eta} eV no TBT.Elecs.Eta). \"potencial\" = barreira de 0,4 eV nas duas células centrais + desordem de Anderson "
            "de ±0,15 eV por átomo.\n\n| sistema | energias | max abs(dT) | rms | media(T) |\n|---|---|---|---|---|\n"]
    res = {}
    for label, pot in (("ideal", False), ("potencial", True)):
        t0 = time.time()
        tb = run_tbtrans(tmp, N, -2.0, 2.0, dE, pot, a.np_tbtrans, a.eta)
        E, Tt = tb[:, 0], tb[:, 1]
        t1 = time.time()
        syst = build(km, N, pot)
        Tk = np.array(km.conductance(syst, list(E), nproc=a.nproc))
        print(f"[{label}] TBtrans {t1 - t0:.0f} s, Kwant {time.time() - t1:.0f} s", flush=True)
        res[label] = (E, Tk, Tt)
        np.savetxt(f"{OUT}/{label}.dat", np.c_[E, Tk, Tt], fmt="%.9f", header="E(eV, rel. E_F) T_Kwant T_TBtrans")
        d = Tt - Tk
        rows.append(f"| {label} | {len(E)} | {np.abs(d).max():.2e} | {np.sqrt(np.mean(d ** 2)):.2e} | {Tk.mean():.3f} |\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(10, 6), sharex=True)
        for j, label in enumerate(("ideal", "potencial")):
            E, Tk, Tt = res[label]
            ax[0, j].plot(E, Tk, "-", lw=3, alpha=.5, label="Kwant (wtb2kwant)")
            ax[0, j].plot(E, Tt, "o", ms=3, label="TBtrans")
            ax[1, j].semilogy(E, np.abs(Tt - Tk) + 1e-16)
            ax[0, j].set_title({"ideal": "pristine ribbon (T = channels)", "potencial": "barrier + Anderson disorder"}[label])
            ax[0, j].set_ylabel("T (e²/h)")
            ax[1, j].set_ylabel("|T_TBtrans - T_Kwant|")
            ax[1, j].set_xlabel("E - E_F (eV)")
            ax[0, j].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{OUT}/comparison.png", dpi=150)
    except Exception as err:
        print("figura não gerada:", err)
    open(f"{OUT}/REPORT.md", "w").write("".join(rows))
    print("".join(rows))
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
