#!/usr/bin/env python
"""Gera as versões reduzidas dos dados de teste do FHI-aims (grafeno SP) e do CRYSTAL (h-BN SP).

Os originais (20 MB e 14 MB) ficam fora do repo, nos testes das interfaces do WanTiBEXOS.
Redução:
  - .ham: só as entradas com |H| > TOL_H ou |S| > TOL_S (o leitor põe zero no que falta);
  - grafeno: 9 dos 81 band*.out por spin (referência DFT das bandas);
  - h-BN: do .out do CRYSTAL só o trecho com a rede e os átomos.

Uso:  python tests/data/reduce_interface_data.py [DIR_DOS_TESTES_DAS_INTERFACES]
      (padrão: $WTB2KWANT_INTERFACES_TEST ou ~/work/development/wantibexos-files/interfaces_wtb/test)
"""
import glob
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.environ.get(
    "WTB2KWANT_INTERFACES_TEST",
    os.path.expanduser("~/work/development/wantibexos-files/interfaces_wtb/test"))


def reduce_ham(src, dst, tol_h, tol_s):
    with open(src) as f:
        head = [f.readline() for _ in range(9)]
        data = np.loadtxt(f, comments="#", ndmin=2)
    keep = (np.hypot(data[:, 5], data[:, 6]) > tol_h) | (np.abs(data[:, 7]) > tol_s)
    with open(dst, "w") as f:
        f.writelines(head[:8])
        f.write(f"# rcell_x rcell_y rcell_z i j ReH ImH S   (reduzido: |H| > {tol_h:g} eV "
                f"ou |S| > {tol_s:g}; {keep.sum()} de {len(data)} linhas)\n")
        for r in data[keep]:
            f.write(f"{r[0]:.8f} {r[1]:.8f} {r[2]:.8f} {int(r[3])} {int(r[4])} "
                    f"{r[5]:.8f} {r[6]:.8f} {r[7]:.8f}\n")
    print(f"{dst}: {keep.sum()} de {len(data)} linhas")


# grafeno SP (FHI-aims)
s, d = os.path.join(SRC, "aims", "graphene-sp"), os.path.join(HERE, "graphene_aims_sp")
os.makedirs(d, exist_ok=True)
reduce_ham(f"{s}/fhi_tb.ham", f"{d}/fhi_tb.ham", 1e-5, 1e-6)
shutil.copy(f"{s}/geometry.in", d)
for f in glob.glob(f"{d}/band*.out"):
    os.remove(f)
for p in ("1", "2"):
    for f in sorted(glob.glob(f"{s}/band{p}0*.out"))[::9]:
        shutil.copy(f, d)

# h-BN SP (CRYSTAL): o .ham é defeituoso (não hermitiano); serve para testar o leitor
s, d = os.path.join(SRC, "crystal", "sp"), os.path.join(HERE, "hbn_crystal_sp")
os.makedirs(d, exist_ok=True)
reduce_ham(f"{s}/hbn_sp_tb.ham", f"{d}/hbn_sp_tb.ham", 1e-4, 1e-5)
L = open(f"{s}/hbn_sp.out").read().splitlines()
i0 = next(k for k, ln in enumerate(L) if "CRYSTAL - PROPERTIES" in ln) - 1
i1 = next(k for k, ln in enumerate(L) if ln.split()[:3] == ["ATOM", "N.AT.", "SHELL"]) + 5
with open(f"{d}/hbn_sp.out", "w") as f:
    f.write(" Trecho da saída do CRYSTAL (rede e átomos), extraído por reduce_interface_data.py\n")
    f.write("\n".join(L[i0:i1]) + "\n")
