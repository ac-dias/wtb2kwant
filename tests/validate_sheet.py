#!/usr/bin/env python
"""Transporte numa lâmina infinita de MoS2 (periódica na direção transversal), nas duas
direções (zigzag e armchair), comparado com as nanofitas. Relatório e figuras em
tests/results/sheet/.

Modelo: MoS2 NP do Wannier90 (tests/data/mos2_np), cutoff 1e-5 eV.
Uso:  python tests/validate_sheet.py [--nk 48] [--de 0.05]     (~25 min com 12 núcleos)
"""
import argparse
import datetime
import importlib.util
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from wtb2kwant.codegen import generate_script  # noqa: E402
from wtb2kwant.model import from_wannier  # noqa: E402
from wtb2kwant.readers import read_wout, read_wtb_wannier  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--nk", type=int, default=48, help="pontos k transversais no Kwant")
ap.add_argument("--de", type=float, default=0.05, help="passo de energia do Kwant (eV)")
cli = ap.parse_args()

D = os.environ.get("WTB2KWANT_MOS2_DIR", os.path.join(HERE, "data", "mos2_np"))
OUT = os.path.join(HERE, "results", "sheet")
os.makedirs(OUT, exist_ok=True)
rep = []
w = rep.append
t_start = time.time()

m = from_wannier(read_wtb_wannier(f"{D}/tb_hr.dat"), [read_wout(f"{D}/wannier90.wout")],
                 cutoff=1e-5)
path = os.path.join(OUT, "kwant_model_sheet.py")
with open(path, "w") as f:
    f.write(generate_script(m, ["validate_sheet"]))
spec = importlib.util.spec_from_file_location("kwant_model_sheet", path)
km = importlib.util.module_from_spec(spec)
spec.loader.exec_module(km)

KINDS = ("zigzag", "armchair")
WR = 20.0                                          # largura das fitas para comparação
E = np.round(np.arange(-3.0, 3.0 + 1e-9, cli.de), 6)
Ef = np.round(np.arange(-3.0, 3.0 + 1e-9, 0.01), 6)   # malha fina (só bandas)
kf = km._kgrid(400)

w("# Validação wtb2kwant: transporte numa lâmina infinita de MoS2")
w("")
w(f"Gerado em {datetime.datetime.now():%Y-%m-%d %H:%M} por `tests/validate_sheet.py`.")
w(f"Modelo: MoS2 NP do Wannier90 (`{os.path.relpath(D, os.path.dirname(HERE))}`), cutoff 1e-5 eV, "
  "energias relativas ao E_F do bulk.")
w("")
w("A região de espalhamento é uma faixa da lâmina, finita ao longo do transporte e periódica na "
  "direção transversal (vetor b, perpendicular ao transporte); os leads são a própria lâmina "
  "semi-infinita. A periodicidade transversal entra pelo `kwant.wraparound`: o momento "
  "transversal vira o parâmetro k_x (fase por b), e")
w("")
w("G/W = (e²/h) (1/2π) ∫ T(E, k⊥) dk⊥ = (e²/h) ⟨T⟩_k / |b|  (por spin).")
w("")
w("Referência independente: na lâmina perfeita, T(E, k⊥) = nº de bandas do cristal com "
  "velocidade positiva ao longo do transporte naquele k⊥ (`sheet_channel_count`, "
  "a partir de H(k) do cristal, sem o Kwant).")
w("")

w("## 1. Geometria")
w("")
w("| transporte | período do lead T' | período transversal b | \\|b\\| (Å) | supercélula do lead N | "
  "sites na região (30 Å) |")
w("|---|---|---|---|---|---|")
systs = {}
for kind in KINDS:
    Tl, b = km.sheet_vectors(kind)
    s = km.make_sheet_two_terminal(kind, 30.0)
    systs[kind] = s
    w(f"| {kind} | {Tl} | {b} | {s.wtb_width:.4f} | {km.min_supercell_sheet(kind)} | "
      f"{len(list(s.sites()))} |")
w("")
w("O período do lead T' forma uma célula primitiva com b (det = ±1) e não precisa ser paralelo "
  "ao transporte; a direção de transporte é a normal a b.")
w("")

w("## 2. T(E, k⊥) contra as bandas")
w("")
res, nch, gfine, gconv = {}, {}, {}, {}
for kind in KINDS:
    t0 = time.time()
    res[kind] = km.sheet_conductance(systs[kind], E, nk=cli.nk)
    nch[kind] = km.sheet_channel_count(kind, E, res[kind]["k"])
    gfine[kind] = km.sheet_channel_count(kind, Ef, kf).mean(1) / systs[kind].wtb_width
    gconv[kind] = km.sheet_channel_count(kind, E, km._kgrid(cli.nk)).mean(1) / systs[kind].wtb_width
    d = np.abs(res[kind]["T"] - nch[kind]).max()
    w(f"- {kind}: {len(E)} energias × {cli.nk} k⊥: máx. |T − canais| = {d:.1e} "
      f"({time.time() - t0:.0f} s).")
w("")
w(f"Convergência em k⊥ da condutância por largura (pelas bandas): máx. |G/W({cli.nk} k) − "
  "G/W(400 k)| = " + ", ".join(
      f"{kind} {np.abs(gconv[kind] - np.interp(E, Ef, gfine[kind])).max() * 10:.3f} e²/h/nm"
      for kind in KINDS) + ".")
w("")

fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
for ax, kind in zip(axs, KINDS):
    r = res[kind]
    im = ax.pcolormesh(r["k"] / np.pi, E, r["T"], shading="nearest", cmap="viridis")
    ax.set_xlabel(r"$k_\perp |b| / \pi$")
    ax.set_title(f"MoS$_2$ sheet, transport along {kind}: $T(E, k_\\perp)$", fontsize=10)
    fig.colorbar(im, ax=ax, label=r"$T$ (channels)")
axs[0].set_ylabel(r"$E - E_F$ (eV)")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "sheet_T_E_k.png"), dpi=150)
plt.close(fig)
w("![T(E,k)](sheet_T_E_k.png)")
w("")

w("## 3. Lâmina × nanofitas")
w("")
rib = {}
for kind in KINDS:
    rib[kind] = km.channel_count(km.make_ribbon(kind, WR), Ef) / WR
w(f"Condutância por largura, G/W (e²/h por nm, por spin). Fitas de {WR:g} Å (perfeitas: T = "
  "canais das bandas da fita), divididas pela largura nominal.")
w("")
w("| E − E_F (eV) | lâmina zigzag | lâmina armchair | fita zigzag | fita armchair |")
w("|---|---|---|---|---|")
for e in (-2.0, -1.5, -1.0, -0.5, 0.0, 1.0, 1.5, 2.0):
    i = int(np.argmin(np.abs(Ef - e)))
    w(f"| {e:+.1f} | {gfine['zigzag'][i] * 10:.3f} | {gfine['armchair'][i] * 10:.3f} | "
      f"{rib['zigzag'][i] * 10:.3f} | {rib['armchair'][i] * 10:.3f} |")
w("")
gap = Ef[(gfine["zigzag"] == 0) & (gfine["armchair"] == 0)]
w(f"- Lâmina: G = 0 em [{gap.min():+.2f}, {gap.max():+.2f}] eV (o gap do bulk, sem bordas). "
  "As fitas conduzem dentro do gap pelos estados de borda.")
iv = Ef < -1.2
w(f"- Anisotropia da lâmina na valência (E < −1,2 eV): máx. |G/W_zz − G/W_ac| = "
  f"{np.abs(gfine['zigzag'] - gfine['armchair'])[iv].max() * 10:.3f} e²/h/nm; "
  f"perto das bordas das bandas G/W é praticamente isotrópico.")
w("")
fig, ax = plt.subplots(figsize=(7, 4.6))
for i, kind in enumerate(KINDS):
    ax.plot(Ef, gfine[kind] * 10, color=f"C{i}", lw=1.4, label=f"sheet, {kind} (bands, 400 k)")
    ax.plot(E, res[kind]["T_width"] * 10, "o", ms=3, mfc="none", color=f"C{i}",
            label=f"sheet, {kind} (Kwant, {cli.nk} k)")
    ax.plot(Ef, rib[kind] * 10, "--", color=f"C{i}", lw=1.0, alpha=0.7,
            label=f"ribbon {WR:g} Å, {kind} (T/W)")
ax.set_xlabel(r"$E - E_F$ (eV)"); ax.set_ylabel(r"$G/W$ ($e^2/h$ per nm, per spin)")
ax.set_title("MoS$_2$ (Wannier90): infinite sheet vs nanoribbons", fontsize=10)
ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "sheet_vs_ribbons.png"), dpi=150)
plt.close(fig)
w("![lâmina x fitas](sheet_vs_ribbons.png)")
w("")
w(f"Tempo total: {time.time() - t_start:.0f} s.")
os.remove(path)
with open(os.path.join(OUT, "REPORT.md"), "w") as f:
    f.write("\n".join(rep) + "\n")
print("\n".join(rep))
