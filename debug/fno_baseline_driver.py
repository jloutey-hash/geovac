"""Frozen-natural-orbital (FNO) Gaussian baseline for Paper 62's water result (record FN, 2026-11-28).

Question: after MP2 frozen-natural-orbital truncation of a large Gaussian parent basis (the recipe of
Ollitrault et al., arXiv:2509.05733, Sec. 3.2), how many orbitals, Pauli terms and how large a 1-norm does the
Gaussian side need to reach the Slater DZP's fc-CCSD(T) energy (-76.281739 Ha)?

Pipeline (same geometry, solver and Pauli counter as records MA, SZ, AM):
  1. RHF in the parent basis (w.rhf).
  2. Frozen-core MP2 (O 1s frozen) over the canonical RHF orbitals; unrelaxed virtual-virtual MP2 density
     D_ab = 2 sum_ijc t_ij^ac (2 t_ij^bc - t_ji^bc), spin-summed.
  3. Natural virtuals = eigenvectors of D_ab, ordered by decreasing occupation. Keep the first n_v.
  4. Semicanonicalize the kept virtuals (diagonalize the Fock operator in their span); occupied orbitals stay
     canonical, the O 1s stays frozen in the Fock operator exactly as in w.run.
  5. fc-CCSD(T) energy = parent RHF + CCSD(T) correlation in the space [4 occupied + n_v virtuals].
     No MP2 correction for the discarded virtuals (it is not part of the Hamiltonian the qubits carry).
  6. Qubit cost of that space: MO integrals over [1s, occ, kept virtuals], w.freeze_core(nfc=1),
     w.jw_pauli_stats (identity counted in N_Pauli, excluded from the 1-norm, |c| > 1e-10), as in v5.20.11.
  7. Symmetry purity: every kept orbital is checked to be an eigenvector of the two C2v reflections
     (characters +-1 to 1e-8); a mixed orbital would remove C2v zeros and inflate the count.

    python debug/fno_baseline_driver.py control ccpvdz        # FNO-all = canonical cc-pVDZ (Paper 62 numbers)
    python debug/fno_baseline_driver.py sweep_dz              # non-scored truncation sweep, cc-pVDZ parent
    python debug/fno_baseline_driver.py control ccpvtz        # FNO-all = canonical cc-pVTZ (parent sanity point)
    python debug/fno_baseline_driver.py score ccpvtz          # SCORED -- only after the registration commit
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(HERE, 'data')
BASIS = os.path.join(DATA, 'basis')
_s = importlib.util.spec_from_file_location('w', os.path.join(ROOT, 'tests', 'test_water_ccsd.py'))
w = importlib.util.module_from_spec(_s)
_s.loader.exec_module(w)

FILES = {'ccpvdz': 'cc-pvdz_H_O_Ne.json', 'ccpvtz': 'cc-pvtz_H_O_Ne.json'}
SLATER_DZP_FC = -76.281739
NELEC, NFC = 10, 1
CACHE = os.environ.get('FNO_CACHE', os.path.join(os.environ.get('TEMP', HERE), 'fno_baseline_cache'))


# ------------------------------------------------------------------ integrals + symmetry
def reflection_matrices(fns, T):
    """C2v reflections (x -> -x, y -> -y) in the normalized spherical basis used by w.ao_integrals.
    Water lies in the xz plane with the H atoms at +-x (w.water_nuclei)."""
    out = []
    for axis in (0, 1):
        n = len(fns)
        R = np.zeros((n, n))
        for i, f in enumerate(fns):
            c = f.center.copy(); c[axis] = -c[axis]
            hit = [j for j, g in enumerate(fns) if g.lmn == f.lmn and np.allclose(g.center, c, atol=1e-12)
                   and len(g.alphas) == len(f.alphas) and np.allclose(g.alphas, f.alphas)
                   and np.allclose(g.coeffs, f.coeffs)]
            assert len(hit) == 1, (i, hit)
            R[hit[0], i] = (-1) ** f.lmn[axis]
        out.append(np.linalg.pinv(T) @ R @ T)
    return out


def parent(name):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, 'water_%s.npz' % name)
    nuclei = w.water_nuclei()
    fns, T = w.gaussian_basis(os.path.join(BASIS, FILES[name]), nuclei)
    t0 = time.time()
    if os.path.exists(path):
        z = np.load(path)
        S, h, g = z['S'], z['h'], z['g']
    else:
        S, h, g = w.ao_integrals(fns, nuclei, T)
        np.savez(path, S=S, h=h, g=g)
    t_int = time.time() - t0
    # w.ao_integrals rescales each spherical column to unit norm. pinv(T) R T is a signed permutation of the
    # spherical columns (mirror partners have equal norms), so it commutes with that rescaling.
    Rs = reflection_matrices(fns, T)
    for M in Rs:
        assert np.allclose(np.abs(M).sum(0), 1) and np.allclose(np.round(M), M, atol=1e-9)
    return nuclei, S, h, g, Rs, t_int


def characters(C, S, Rs):
    """Diagonal of C^T S R C for each reflection, and the largest off-diagonal leak."""
    ch, leak = [], 0.0
    for R in Rs:
        M = C.T @ S @ R @ C
        ch.append(np.diag(M))
        leak = max(leak, float(np.max(np.abs(M - np.diag(np.diag(M))))) if M.size else 0.0)
    return np.array(ch), leak


# ------------------------------------------------------------------ FNO
def mp2_natural_virtuals(eps, gm, nocc, nfc):
    """Frozen-core MP2 amplitudes over canonical orbitals; returns (E_MP2, occupations, U) with U the
    natural virtuals as columns over the canonical virtuals, ordered by decreasing occupation."""
    o, v = slice(nfc, nocc), slice(nocc, len(eps))
    ovov = gm[o, v, o, v]                                  # (ia|jb)
    eo, ev = eps[o], eps[v]
    D = eo[:, None, None, None] - ev[None, :, None, None] + eo[None, None, :, None] - ev[None, None, None, :]
    t = (ovov / D).transpose(0, 2, 1, 3)                   # t[i,j,a,b]
    e2 = float(np.einsum('ijab,ijab->', t, 2 * ovov.transpose(0, 2, 1, 3) - ovov.transpose(0, 2, 3, 1)))
    tt = 2 * t - t.transpose(1, 0, 2, 3)
    Dvv = 2 * np.einsum('ijac,ijbc->ab', t, tt)
    Dvv = 0.5 * (Dvv + Dvv.T)
    occ, U = np.linalg.eigh(Dvv)
    idx = np.argsort(-occ)
    return e2, occ[idx], U[:, idx]


def fno_space(C, eps, U, nocc, n_v):
    """Orbitals [core+occ canonical, n_v semicanonical natural virtuals] and their orbital energies."""
    Cv = C[:, nocc:] @ U[:, :n_v]
    Fv = U[:, :n_v].T @ np.diag(eps[nocc:]) @ U[:, :n_v]
    ev, V = np.linalg.eigh(Fv)
    return np.hstack([C[:, :nocc], Cv @ V]), np.concatenate([eps[:nocc], ev])


def evaluate(S, h, g, enuc, Rs, Ehf, Cs, es, triples=True, count=True):
    t0 = time.time()
    fs, so = w.spin_orbital(h, g, Cs[:, NFC:], es[NFC:])
    Ec, Et = w.ccsd(fs, so, NELEC - 2 * NFC, triples=triples)
    del fs, so
    t1 = time.time()
    row = {'n_act': Cs.shape[1] - NFC, 'CCSD': Ehf + Ec, 'CCSD(T)': Ehf + Ec + Et, 't_cc': round(t1 - t0, 1)}
    ch, leak = characters(Cs, S, Rs)
    row['sym_leak'] = leak
    row['sym_char_dev'] = float(np.max(np.abs(np.abs(ch) - 1)))
    labs = {(1, 1): 'A1', (-1, -1): 'A2', (-1, 1): 'B1', (1, -1): 'B2'}   # (sigma_yz, sigma_xz)
    irr = [labs.get((int(round(a)), int(round(b))), '?') for a, b in ch.T[NFC:]]
    row['irreps_active'] = {k: irr.count(k) for k in ('A1', 'A2', 'B1', 'B2')}
    if count:
        hm = Cs.T @ h @ Cs
        gm = np.einsum('pqrs,pa,qb,rc,sd->abcd', g, Cs, Cs, Cs, Cs, optimize=True)
        hh, gg, ecore = w.freeze_core(hm, gm, NFC)
        st = w.jw_pauli_stats(hh, gg, enuc + ecore)
        row.update({'qubits': 2 * hh.shape[0], 'n_pauli': st['n_pauli'], 'one_norm': st['one_norm'],
                    't_count': round(time.time() - t1, 1)})
    return row


def setup(name):
    nuclei, S, h, g, Rs, t_int = parent(name)
    enuc = w.vnn(nuclei)
    Ehf, eps, C = w.rhf(S, h, g, NELEC, enuc)
    gm = np.einsum('pqrs,pa,qb,rc,sd->abcd', g, C, C, C, C, optimize=True)
    e2, occ, U = mp2_natural_virtuals(eps, gm, NELEC // 2, NFC)
    del gm
    return dict(nuclei=nuclei, S=S, h=h, g=g, Rs=Rs, enuc=enuc, Ehf=Ehf, eps=eps, C=C, e2=e2, occ=occ, U=U,
                t_int=round(t_int, 1))


def write(fname, row):
    with open(os.path.join(DATA, fname), 'a') as f:
        f.write(json.dumps(row) + '\n')
    print(json.dumps(row), flush=True)


def mode_control(name):
    P = setup(name)
    nocc = NELEC // 2
    nv = P['C'].shape[1] - nocc
    # canonical (no FNO) reference row, then FNO with every virtual kept
    ref = evaluate(P['S'], P['h'], P['g'], P['enuc'], P['Rs'], P['Ehf'], P['C'], P['eps'])
    Cs, es = fno_space(P['C'], P['eps'], P['U'], nocc, nv)
    fno = evaluate(P['S'], P['h'], P['g'], P['enuc'], P['Rs'], P['Ehf'], Cs, es)
    write('fno_baseline_controls.jsonl', {
        'mode': 'control', 'parent': name, 'nbf': P['C'].shape[1], 'RHF': P['Ehf'], 'E_MP2_fc_corr': P['e2'],
        'occ_sum': float(P['occ'].sum()), 'occ': [float(x) for x in P['occ']], 'canonical': ref, 'fno_all': fno,
        't_integrals': P['t_int']})


def mode_sweep_dz():
    """Non-scored: FNO truncation of the cc-pVDZ parent (cannot reach the target: canonical cc-pVDZ is
    40.7 mHa above it). Tests the truncated pipeline, symmetry purity and the count's dependence on n_v."""
    P = setup('ccpvdz')
    nocc = NELEC // 2
    nv = P['C'].shape[1] - nocc
    for n_v in range(nv, 0, -1):
        Cs, es = fno_space(P['C'], P['eps'], P['U'], nocc, n_v)
        r = evaluate(P['S'], P['h'], P['g'], P['enuc'], P['Rs'], P['Ehf'], Cs, es)
        write('fno_baseline_controls.jsonl', {'mode': 'sweep_dz', 'parent': 'ccpvdz', 'n_v': n_v, **r})


def mode_score(name, registration_commit=None):
    """SCORED: n_v = 1 .. all, every value. Gated: pass the registration commit hash as the third argument."""
    if not registration_commit:
        raise SystemExit('scoring is gated on the registration commit of docs/predictions/2026-11-28_fno_baseline.md;'
                         ' pass its hash: python debug/fno_baseline_driver.py score ccpvtz <hash>')
    P = setup(name)
    nocc = NELEC // 2
    nv = P['C'].shape[1] - nocc
    for n_v in range(1, nv + 1):
        Cs, es = fno_space(P['C'], P['eps'], P['U'], nocc, n_v)
        r = evaluate(P['S'], P['h'], P['g'], P['enuc'], P['Rs'], P['Ehf'], Cs, es)
        write('fno_baseline_scored.jsonl', {'mode': 'score', 'parent': name, 'n_v': n_v,
                                             'registration': registration_commit,
                                             'below_dzp_mha': 1000 * (SLATER_DZP_FC - r['CCSD(T)']), **r})


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'control':
        mode_control(sys.argv[2])
    elif cmd == 'sweep_dz':
        mode_sweep_dz()
    elif cmd == 'score':
        mode_score(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
