"""Compara o transporte do wtb2kwant (Kwant) com o do Wannier90 (transport_mode = lcr).

Sistema: fita zigzag do VS2 ferromagnético (tests/data/vs2_pbe_sp), região de espalhamento com uma
barreira de potencial e desordem de Anderson no meio. Como não há acoplamento entre spins, cada canal
de spin é uma rodada do wannier90.x: o H da região (a matriz do próprio Kwant, fatiada em células
do lead e num spin) vai para os arquivos seed_htL/htR/htC/htLC/htCR.dat, e o T de cada spin é
comparado com T_uu e T_dd do Kwant.

O Wannier90 lê só matrizes reais (as nossas têm |Im| < 1e-5). Com eta = 1e-5 eV (patch), espera-se
acordo de ~1e-3 ou melhor, exceto a menos de ~eta de uma borda de banda.

    WANNIER90_X=/caminho/wannier90.x python tests/validate_vs2_w90_lcr.py [--quick]

Nem o wannier90.x 3.1.0 nem o 4.0.4 originais rodam com tran_read_ht = true (segfault em fermi_energy_list; a v3 ainda
chama kmesh_get sem k-pontos e a v4 ainda lê .mmn/.eig), e as duas usam eta = 5e-4 eV fixo nos leads (perto das bordas
de banda isso tira até 0,7 de T). Compile com tests/w90_tran_read_ht_v3.patch (3.1.0) ou tests/w90_tran_read_ht_v4.patch
(4.0.4; rode com WANNIER90_V4=1, que acrescenta ao .win as chaves que a v4 exige). Os dois põem eta = 1e-5 eV.

Saída: tests/results/vs2_w90_lcr/ (REPORT.md, comparison.png, *.dat).
"""
import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from wtb2kwant.codegen import generate_script          # noqa: E402
from wtb2kwant.model import from_wannier               # noqa: E402
from wtb2kwant.readers import read_wout, read_wtb_wannier   # noqa: E402

DATA = os.path.join(HERE, "data", "vs2_pbe_sp")
OUT = os.path.join(HERE, "results", "vs2_w90_lcr")
WIDTH, NCELL = 12.0, 4
V_BARRIER, V_ANDERSON, SEED = 0.4, 0.15, 1


def proj(site, v):
    """site.pos é um tinyarray (sem slicing)."""
    return site.pos[0] * v[0] + site.pos[1] * v[1]


def load_module(path):
    m = from_wannier(read_wtb_wannier(f"{DATA}/vs2-SP.dat"),
                     [read_wout(f"{DATA}/vs2_up.wout"), read_wout(f"{DATA}/vs2_dn.wout")], cutoff=1e-5)
    with open(path, "w") as f:
        f.write(generate_script(m, ["validate_vs2_w90_lcr"]))
    spec = importlib.util.spec_from_file_location("kwant_vs2_lcr", path)
    km = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(km)
    km.HOP_CUTOFF = 1e-3
    return km


def build_system(km, disordered):
    """Região zigzag; as células do lead são faixas no espaço das tags (tag[0] // N): as fileiras
    da fita são deslocadas em x, e o attach_lead acrescenta uma célula de cada lado.
    Devolve (sistema finalizado, célula de cada site, N, número de células)."""
    N = km.min_supercell("zigzag", WIDTH)
    cell = N * np.linalg.norm(km._ribbon_frame(km.ribbon_period("zigzag"))[0])
    syst = km.make_two_terminal("zigzag", WIDTH, NCELL * cell)
    n0 = min(s.tag[0] for s in syst.sites())

    def cid(s):
        return int((s.tag[0] - n0) // N)

    ncell = max(cid(s) for s in syst.sites()) + 1
    if disordered:
        rng = np.random.default_rng(SEED)
        v = {}
        for s in sorted(syst.sites(), key=lambda s: (cid(s), s.family.name, tuple(s.tag))):
            c = cid(s)
            v[s] = ((V_BARRIER if c in (ncell // 2 - 1, ncell // 2) else 0.0)
                    + (V_ANDERSON * (2 * rng.random() - 1) if 1 <= c <= ncell - 2 else 0.0))
        km.add_potential(syst, lambda s: v[s])
    fsyst = syst.finalized()
    cells = np.array([cid(s) for s in fsyst.sites])
    assert cells.min() == 0 and ncell >= 5, (cells.min(), ncell)
    return fsyst, cells, N, ncell


def cell_blocks(km, fsyst, cells, N, ncell, spin):
    """Matriz H da região restrita a um spin (spin=None: todos os orbitais, H complexa), fatiada em
    ncell x ncell blocos (mesma ordem de orbitais em todas as células)."""
    H = fsyst.hamiltonian_submatrix(params=km._params(0.0), sparse=False)
    if spin is not None:
        assert np.abs(H.imag).max() < 1e-5, "H complexo: o Wannier90 só lê matrizes reais"
        H = H.real
    spins = km.orbital_spins() if spin is not None else None
    first = {i0: (norb, o0) for i0, norb, o0 in fsyst.site_ranges}
    starts = sorted(first)
    order = [[] for _ in range(ncell)]
    n0 = min(s.tag[0] for s in fsyst.sites)
    for i, s in enumerate(fsyst.sites):
        j = max(k for k in starts if k <= i)
        norb, o0 = first[j]
        o = o0 + (i - j) * norb
        msk = spins[s.family.name] == spin if spin is not None else np.ones(norb, bool)
        key = (s.family.name, int(s.tag[1]), int(s.tag[0] - n0 - cells[i] * N))
        order[cells[i]].append((key, [o + k for k in range(norb) if msk[k]]))
    idx = [np.array([o for _, ol in sorted(c, key=lambda z: z[0]) for o in ol]) for c in order]
    m = len(idx[0])
    assert all(len(i) == m for i in idx), [len(i) for i in idx]
    B = [[H[np.ix_(idx[a], idx[b])] for b in range(ncell)] for a in range(ncell)]
    return B, m


def wmat(f, a):
    np.savetxt(f, a.flatten(order="F"), fmt="%.14e")      # ((h(i,j), i), j): coluna a coluna


def write_w90(d, B, m, e0, e1, de):
    """Escreve seed.win e seed_ht*.dat. Convenção do Wannier90 para H01: <célula i|H|célula i+1>,
    com as células crescendo para a direita nos dois leads (conferida no sistema ideal: T inteiro)."""
    os.makedirs(d, exist_ok=True)
    ncell = len(B)
    nc = ncell - 2
    A = B[0][1]                                            # <célula 0| H |célula 1>
    A2 = B[ncell - 2][ncell - 1]
    for name, h0, h1 in (("L", B[0][0], A), ("R", B[ncell - 1][ncell - 1], A2)):
        with open(f"{d}/seed_ht{name}.dat", "w") as f:
            f.write("lead\n%d\n" % m)
            wmat(f, h0)
            f.write("%d\n" % m)
            wmat(f, h1)
    C = np.block([[B[1 + a][1 + b] for b in range(nc)] for a in range(nc)])
    with open(f"{d}/seed_htC.dat", "w") as f:
        f.write("conductor\n%d\n" % (nc * m))
        wmat(f, C)
    with open(f"{d}/seed_htLC.dat", "w") as f:
        f.write("LC\n%d %d\n" % (m, m))
        wmat(f, B[0][1])
    with open(f"{d}/seed_htCR.dat", "w") as f:
        f.write("CR\n%d %d\n" % (m, m))
        wmat(f, B[ncell - 2][ncell - 1])
    with open(f"{d}/seed.win", "w") as f:
        f.write(f"""transport = true
transport_mode = lcr
tran_read_ht = true
tran_use_same_lead = false
tran_num_ll = {m}
tran_num_rr = {m}
tran_num_cc = {nc * m}
tran_num_lc = {m}
tran_num_cr = {m}
tran_num_bandc = {2 * m}
tran_win_min = {e0}
tran_win_max = {e1 + 0.01 * de}
tran_energy_step = {de}
""")
        if os.environ.get("WANNIER90_V4"):   # a v4 exige estas chaves, mesmo sem usá-las (a v3.1.0 recusa num_wann)
            f.write(f"num_wann = {m}\nmp_grid = 1 1 1\nfermi_energy = 0.0\n"
                    "begin unit_cell_cart\n 10 0 0\n 0 10 0\n 0 0 10\nend unit_cell_cart\n")


def run_w90(exe, d):
    # pilha ilimitada: o wannier90.x tem matrizes automáticas grandes (segfault com a pilha padrão)
    r = subprocess.run(["bash", "-c", 'ulimit -s unlimited; exec "$0" seed', exe], cwd=d, capture_output=True, text=True, timeout=3600)
    qc = f"{d}/seed_qc.dat"
    if not os.path.exists(qc):
        werr = open(f"{d}/seed.werr").read() if os.path.exists(f"{d}/seed.werr") else ""
        raise RuntimeError("wannier90.x falhou:\n" + (r.stdout + r.stderr)[-800:] + werr)
    a = np.atleast_2d(np.loadtxt(qc, comments="#"))
    return a[:, 0], a[:, 1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="12 energias em vez de 41")
    ap.add_argument("--nproc", type=int, default=None)
    a = ap.parse_args()
    exe = os.environ.get("WANNIER90_X") or shutil.which("wannier90.x")
    if not exe:
        sys.exit("defina WANNIER90_X=/caminho/wannier90.x (build com tests/w90_tran_read_ht_v3.patch ou _v4.patch)")
    os.makedirs(OUT, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix="vs2_lcr_")
    km = load_module(f"{tmp}/kwant_vs2.py")
    ne = 12 if a.quick else 41
    energies = np.linspace(-1.5, 1.5, ne)
    de = energies[1] - energies[0]
    jobs, Tkw = {}, {}
    for label, dis in (("ideal", False), ("desordenado", True)):
        t0 = time.time()
        fsyst, cells, N, ncell = build_system(km, dis)
        Tk = km.spin_conductance(fsyst, list(energies), nproc=a.nproc)
        print(f"[{label}] {len(fsyst.sites)} sites em {ncell} células; Kwant: {time.time() - t0:.0f} s", flush=True)
        for spin, key, name in ((1, "uu", "up"), (-1, "dd", "dn")):
            B, m = cell_blocks(km, fsyst, cells, N, ncell, spin)
            d = f"{tmp}/{label}_{name}"
            write_w90(d, B, m, energies[0], energies[-1], de)
            jobs[(label, name)] = (d, m)
            Tkw[(label, name)] = np.asarray(Tk[key])
    print(f"Wannier90 (lcr), {len(jobs)} rodadas em paralelo ...", flush=True)
    t0 = time.time()
    with ThreadPoolExecutor(len(jobs)) as ex:
        futs = {k: ex.submit(run_w90, exe, d) for k, (d, m) in jobs.items()}
        res = {k: f.result() for k, f in futs.items()}
    print(f"  Wannier90: {time.time() - t0:.0f} s", flush=True)
    results = {}
    for k, (e, q) in res.items():
        assert np.allclose(e, energies, atol=1e-6), "malha de energias diferente"
        results[k] = (q, Tkw[k], jobs[k][1])
        np.savetxt(f"{OUT}/{k[0]}_{k[1]}.dat", np.c_[energies, Tkw[k], q],
                   header=f"E(eV) T_Kwant T_Wannier90   [{k[0]}, spin {k[1]}, {jobs[k][1]} orbitais por célula]",
                   fmt="%.9f")
    rep = ["# VS2 SP: transporte do wtb2kwant (Kwant) x Wannier90 (transport_mode = lcr)\n\n",
           f"Fita zigzag, W = {WIDTH:g} Å. Região de {NCELL}+2 células do lead (o attach_lead acrescenta uma de cada "
           f"lado): a primeira e a última são os leads do Wannier90 e as {NCELL} do meio, o condutor. "
           f"\"desordenado\" = barreira de {V_BARRIER:g} eV nas duas células centrais + desordem de Anderson "
           f"(±{V_ANDERSON:g} eV) nas do condutor. {ne} energias em [-1.5, 1.5] eV.\n\n"
           "| sistema | spin | orbitais/célula | max abs(T_W90 - T_Kwant) | rms | media(T) |\n|---|---|---|---|---|---|\n"]
    for (label, name), (q, tk, m) in results.items():
        dd = q - tk
        rep.append(f"| {label} | {name} | {m} | {np.abs(dd).max():.2e} | {np.sqrt(np.mean(dd**2)):.2e} | {tk.mean():.3f} |\n")
    rep.append('\nNotas: (1) o Wannier90 usa eta fixo nos leads: com o eta original (5e-4 eV) o desvio chegou a 0,70 nos\npontos E = -0,750 e 1,125 eV (T = 3 e 7 no Kwant); com eta = 1e-5 eV (tests/w90_tran_read_ht_v3.patch ou _v4.patch) sobra só\nE = -0,750 eV (spin up, sistema ideal), colado numa borda de banda (T_W90 = 2,965 contra 3, e 2,999 em E = -0,74).\n(2) Fora desse ponto o acordo é de 8e-4 no caso desordenado e de 5e-5 (spin dn) a 1e-4 no ideal.\n(3) O H da região é o mesmo nos dois códigos (a matriz do Kwant), então isto compara o algoritmo de transporte\n(funções de Green de superfície e de Landauer) e não a conversão do hamiltoniano.\n')
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(10, 6), sharex=True)
        for j, label in enumerate(("ideal", "desordenado")):
            for name, c in (("up", "tab:red"), ("dn", "tab:blue")):
                q, tk, _ = results[(label, name)]
                ax[0, j].plot(energies, tk, "-", c=c, lw=2, alpha=.5, label=f"Kwant {name}")
                ax[0, j].plot(energies, q, "o", c=c, ms=3, label=f"Wannier90 {name}")
                ax[1, j].semilogy(energies, np.abs(q - tk) + 1e-16, c=c, label=name)
            ax[0, j].set_title({"ideal": "ideal (T = channels)", "desordenado": "barrier + Anderson disorder"}[label])
            ax[0, j].set_ylabel("T (e²/h)")
            ax[1, j].set_ylabel("|T_W90 - T_Kwant|")
            ax[1, j].set_xlabel("E - E_F (eV)")
            ax[0, j].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(f"{OUT}/comparison.png", dpi=150)
    except Exception as err:                        # figura é opcional
        print("figura não gerada:", err)
    with open(f"{OUT}/REPORT.md", "w") as f:
        f.write("".join(rep))
    print("".join(rep))
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
