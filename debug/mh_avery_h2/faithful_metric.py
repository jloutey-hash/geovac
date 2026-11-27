"""Post-scoring diagnostic for record MH (review finding L1, 2026-11-26): Avery's eq. 12.48 in a truncated basis.

12.48: sum_nu <Phi_nu'| V - beta_nu V0 |Phi_nu> B_nu = 0.  With T = -(1/p)<Phi|V|Phi> and the diagonal of
<Phi|V0|Phi> fixed to 2E/beta, dividing by -p gives  T B = p N B,  N_nu'nu = beta_nu <Phi_nu'|V0|Phi_nu> / (2E),
unit diagonal.  The identity form (12.50) is N = 1, which holds only for exact molecular Sturmians.
From the builder's T0 = -(1/p) D V0 D:  N = T0 diag(beta) / p.
Measured per K at the identity-form energy: cond(N), ||N - 1||_max, and the top eigenvalue of the pencil
(T, N); then the faithful self-consistent energy (T B = p N B) for n_orb <= 6.
"""
import json
import sys

import numpy as np
from scipy.linalg import eig, svdvals

sys.path.insert(0, r"C:\Users\jlout\Desktop\Project_Geometric")
from geovac.avery_molecular_sturmian import MolecularSturmianH2, grid_pair

R, NB = float(sys.argv[1]), int(sys.argv[2])
key = {(1.4, 3): "R1.4_nb3", (1.4, 4): "R1.4_nb4", (2.0, 3): "R2.0_nb3"}[(R, NB)]
DATA = json.load(open(r"C:\Users\jlout\Desktop\Project_Geometric\tests\data\paper60_mh_ladder.json"))
rows = {r["n_orb"]: r for r in DATA["setups"][key]}
mh, g = MolecularSturmianH2(R, NB), grid_pair(R)


def pencil_top(cfgs, E):
    p = np.sqrt(-2 * E)
    T0, Tp, betas = mh.secular(cfgs, E, g)
    N = T0 @ np.diag(betas) / p
    w = eig(T0 + Tp, N, right=False)
    w = np.real(w[np.isfinite(w) & (np.abs(np.imag(w)) < 1e-9)])
    s = svdvals(N)
    pencil.last_norms = (float(np.abs(T0 + Tp).sum()), float(np.abs(np.linalg.solve(N, T0 + Tp)).sum()))
    return float(w.max()), float(s.max() / s.min()), float(np.abs(N - np.eye(len(N))).max())


def pencil():
    pass


out = []
for n in range(2, 11):
    cfgs = mh.configs(n)
    E_id = rows[n]["E"]
    lam, condN, dev = pencil_top(cfgs, E_id)
    nT, nNT = pencil.last_norms
    rec = dict(setup=key, n_orb=n, K=len(cfgs), E_identity=E_id, condN=condN, maxdev_N=dev,
               pencil_top_at_E_identity=lam, p_identity=float(np.sqrt(-2 * E_id)),
               norm1_T=nT, norm1_NinvT=nNT)
    if n <= 6:
        E = E_id
        for _ in range(30):
            lam_e = pencil_top(cfgs, E)[0]
            E_new = -0.5 * lam_e ** 2
            if abs(E_new - E) < 1e-8:
                E = E_new
                break
            E = E_new
        rec["E_faithful"] = E
        rec["dE_faithful_minus_identity_mHa"] = 1e3 * (E - E_id)
    out.append(rec)
    print(json.dumps(rec), flush=True)
json.dump(out, open(rf"C:\Users\jlout\Desktop\Project_Geometric\debug\data\mh_faithful_{key}.json", "w"), indent=1)
