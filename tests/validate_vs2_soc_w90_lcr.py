"""VS2 com SOC (HSE06, base ortogonal do Wannier90): transmissão do wtb2kwant x Wannier90 (transport_mode = lcr).

O Wannier90 só lê matrizes REAIS, e o H com SOC é complexo. Usa-se a incorporação real exata de um H hermitiano
complexo H = A + iB:  H_R = [[A, -B], [B, A]]  (2n x 2n, real simétrica). A incorporação preserva produtos e
adjuntos (H_R^T = (H^†)_R), então o transporte do sistema real é T(H) + T(H*) = 2 T(H): o Wannier90 deve dar
EXATAMENTE o dobro da transmissão total do Kwant (o eta é escalar e fica igual nos dois blocos).

    WANNIER90_X=/caminho/wannier90.x [WANNIER90_V4=1] python tests/validate_vs2_soc_w90_lcr.py [--quick]

Saída: tests/results/vs2_soc_w90_lcr/. Dados: tests/data/vs2_hse_soc (wannier2wtb.py + .wout reduzido; HSE06+SOC).
"""
import argparse
import os
import shutil
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import validate_vs2_w90_lcr as v                      # noqa: E402
from wtb2kwant.codegen import generate_script          # noqa: E402
from wtb2kwant.model import from_wannier               # noqa: E402
from wtb2kwant.readers import read_wout, read_wtb_wannier   # noqa: E402
import importlib.util                                  # noqa: E402

DATA = os.path.join(HERE, "data", "vs2_hse_soc")
OUT = os.path.join(HERE, "results", "vs2_soc_w90_lcr")
v.WIDTH, v.NCELL = 6.0, 5
Ef = None


def load_module(path):
    m = from_wannier(read_wtb_wannier(f"{DATA}/vs2-SOC.dat"), [read_wout(f"{DATA}/vs2_soc.wout")], cutoff=1e-5,
                     soc_spin_order="blocks")
    open(path, "w").write(generate_script(m, ["validate_vs2_soc_w90_lcr"]))
    spec = importlib.util.spec_from_file_location("kwant_vs2_soc", path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)
    km.HOP_CUTOFF = 1e-3
    return km


def embed(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--nproc", type=int, default=None)
    a = ap.parse_args()
    exe = os.environ.get("WANNIER90_X") or shutil.which("wannier90.x")
    if not exe:
        sys.exit("defina WANNIER90_X=/caminho/wannier90.x (ver tests/w90_tran_read_ht_v3.patch / _v4.patch)")
    os.makedirs(OUT, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="vs2soc_lcr_")
    km = load_module(f"{tmp}/kwant_vs2_soc.py")
    ne = 8 if a.quick else 31
    energies = np.linspace(-1.5, 1.5, ne)
    de = energies[1] - energies[0]
    jobs, Tkw = {}, {}
    for label, dis in (("ideal", False), ("desordenado", True)):
        t0 = time.time()
        fsyst, cells, N, ncell = v.build_system(km, dis)
        Tk = np.array(km.conductance(fsyst, list(energies), nproc=a.nproc))
        B, m = v.cell_blocks(km, fsyst, cells, N, ncell, None)
        assert max(abs(B[i][j].imag).max() for i in range(ncell) for j in range(ncell)) > 1e-4, "H sem parte imaginária?"
        Be = [[embed(B[i][j]) for j in range(ncell)] for i in range(ncell)]
        d = f"{tmp}/{label}"
        v.write_w90(d, Be, 2 * m, energies[0], energies[-1], de)
        jobs[label] = (d, 2 * m)
        Tkw[label] = Tk
        print(f"[{label}] {len(fsyst.sites)} sites, {ncell} células, {m} orbitais (SOC) = {2*m} reais por célula; "
              f"Kwant {time.time()-t0:.0f} s", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(len(jobs)) as ex:
        futs = {k: ex.submit(v.run_w90, exe, d) for k, (d, m) in jobs.items()}
        res = {k: f.result() for k, f in futs.items()}
    print(f"  Wannier90: {time.time()-t0:.0f} s", flush=True)
    rep = ["# VS2 com SOC (HSE06): transporte do wtb2kwant (Kwant) x Wannier90 (transport_mode = lcr)\n\n",
           f"Fita zigzag W = {v.WIDTH:g} Å, região de {v.NCELL}+2 células. O Wannier90 só lê matrizes reais: o H complexo "
           "foi incorporado em [[Re H, -Im H], [Im H, Re H]], para o qual T_W90 = 2 T (a metade dele é comparada).\n\n"
           "| sistema | orbitais/célula (reais) | max abs(T_W90/2 - T_Kwant) | rms | media(T) |\n|---|---|---|---|---|\n"]
    out = {}
    for label, (e, q) in res.items():
        tk = Tkw[label]
        dd = q / 2 - tk
        rep.append(f"| {label} | {jobs[label][1]} | {np.abs(dd).max():.2e} | {np.sqrt(np.mean(dd**2)):.2e} | {tk.mean():.3f} |\n")
        np.savetxt(f"{OUT}/{label}.dat", np.c_[energies, tk, q / 2], fmt="%.9f", header="E(eV) T_Kwant T_Wannier90/2")
        out[label] = (tk, q / 2)
    open(f"{OUT}/REPORT.md", "w").write("".join(rep))
    print("".join(rep))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(10, 6), sharex=True)
        for j, label in enumerate(out):
            tk, q = out[label]
            ax[0, j].plot(energies, tk, "-", lw=3, alpha=.5, label="Kwant")
            ax[0, j].plot(energies, q, "o", ms=3, label="Wannier90 / 2")
            ax[1, j].semilogy(energies, np.abs(q - tk) + 1e-16)
            ax[0, j].set_title(label)
            ax[0, j].set_ylabel("T (e²/h)")
            ax[1, j].set_ylabel("|ΔT|")
            ax[1, j].set_xlabel("E - E_F (eV)")
            ax[0, j].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{OUT}/comparison.png", dpi=150)
    except Exception as err:
        print("figura não gerada:", err)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
