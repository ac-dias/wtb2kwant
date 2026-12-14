"""Lado SIESTA/TBtrans da comparação com o wtb2kwant (roda no ambiente com sisl e tbtrans).

Monta, a partir do H e do S de um cálculo do SIESTA (fdf + HSX), a fita zigzag de Nw fileiras de células
unitárias, o eletrodo (N períodos), o dispositivo (nwin + 2 células, com a barreira e a desordem de
tests/tbtrans_common.py) e roda o tbtrans. Escreve <out>/tbtrans_T.dat: E (eV, relativa ao E_F do SIESTA) e T.

    python tbtrans_side.py mos2.fdf OUTDIR Nw N nwin E0 E1 dE [--np 4] [--eta 1e-5]
"""
import argparse
import os
import subprocess
import sys

import numpy as np
import scipy.sparse as sp
import sisl

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tbtrans_common import potential      # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("fdf")
ap.add_argument("out")
ap.add_argument("Nw", type=int)
ap.add_argument("N", type=int)
ap.add_argument("nwin", type=int)
ap.add_argument("E0", type=float)
ap.add_argument("E1", type=float)
ap.add_argument("dE", type=float)
ap.add_argument("--np", type=int, default=4)
ap.add_argument("--eta", default="1e-5")
ap.add_argument("--no-potential", action="store_true")
a = ap.parse_args()

os.makedirs(a.out, exist_ok=True)
H = sisl.get_sile(a.fdf).read_hamiltonian()
ncell = a.nwin + 2

Hr = H.tile(a.Nw, 1)
Hr.set_nsc(b=1)                         # fita: sem acoplamento entre as imagens ao longo da largura
Hel = Hr.tile(a.N, 0)
if Hel.nsc[0] != 3:
    sys.exit(f"nsc do eletrodo = {Hel.nsc[0]} (precisa ser 3): aumente N")
Hel.write(os.path.join(a.out, "elec.nc"))

Hdev = Hel.tile(ncell, 0)
Hdev.set_nsc(a=1)
V = np.zeros((ncell, a.N, a.Nw, 3)) if a.no_potential else potential(ncell, a.N, a.Nw)
atom_V = V.reshape(-1)                  # átomo = ((c*N + p)*Nw + j)*3 + s (ordem de tile)
assert len(atom_V) == Hdev.na
vo = atom_V[Hdev.geometry.o2a(np.arange(Hdev.no))]
Hm = Hdev.tocsr(0)
Sm = Hdev.tocsr(Hdev.S_idx)
D = sp.diags(vo)
Hn = (Hm + 0.5 * (D @ Sm + Sm @ D)).tocsr()          # V_ab = (V_a + V_b)/2 S_ab, como o add_potential
Hnew = sisl.Hamiltonian.fromsp(Hdev.geometry, Hn, Sm)
Hnew.write(os.path.join(a.out, "device.nc"))

fdf = f"""SystemLabel dev
TBT.HS device.nc
%block TBT.Elec.Left
  HS elec.nc
  semi-inf-direction -a1
  electrode-position 1
%endblock
%block TBT.Elec.Right
  HS elec.nc
  semi-inf-direction +a1
  electrode-position end -1
%endblock
TBT.Elecs.Eta {a.eta} eV
%block TBT.Contour.line
  part line
   from {a.E0} eV to {a.E1} eV
    delta {a.dE} eV
     method mid-rule
%endblock
"""
open(os.path.join(a.out, "RUN.fdf"), "w").write(fdf)
r = subprocess.run(["mpirun", "-np", str(a.np), "tbtrans", "RUN.fdf"], cwd=a.out, capture_output=True, text=True)
open(os.path.join(a.out, "tbtrans.out"), "w").write(r.stdout + r.stderr)
tbt = sisl.get_sile(os.path.join(a.out, "dev.TBT.nc"))
E = tbt.E
T = tbt.transmission("Left", "Right")
np.savetxt(os.path.join(a.out, "tbtrans_T.dat"), np.c_[E, T], header="E(eV) T_TBtrans", fmt="%.9f")
print(f"tbtrans: {len(E)} energias; orbitais do dispositivo: {Hdev.no}")
