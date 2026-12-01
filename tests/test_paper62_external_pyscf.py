"""Paper 62, sec:solver: external check of the project's own RHF + CCSD(T) on every published Gaussian rung.

PySCF (an independent integral, SCF and coupled-cluster code) computes frozen-core CCSD(T) from the SAME stored basis
files the paper uses (tests/data/paper62_*; Basis Set Exchange copies, spherical d) at the paper's geometries, and the
total energies are compared with the registered values the in-house solver produced:

    water (R_OH 1.809 bohr, 104.5 deg, O 1s frozen): cc-pVDZ, aug-cc-pVDZ, ANO-R1, pcseg-1, def2-SVP, and the
    35-function ANO-R2 truncation O[3s2p2d]/H[2s2p] (record AM's rule: the first n contracted functions per shell);
    hydrogen fluoride (r_e 1.7325 bohr, F 1s frozen): cc-pVDZ, aug-cc-pVDZ.

What it backs: the paper's statement that the solver reproduces an external code's total energies on the Gaussian
bases it uses. What it does NOT cover: the Slater bases (built by the in-house Gaussian-fit builder, which PySCF does
not see) and the cc-pVDZ+TZpol / cc-pVTZ rungs.

Wrong answers rejected (fire-tested): a registered energy moved by 5e-6 Ha; the all-electron energy in place of the
frozen-core one; a basis file that is not the one the paper used (cartesian d, or a different truncation).
"""
import json
import math
import os

import pytest

pyscf = pytest.importorskip('pyscf')
from pyscf import cc, gto, scf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')
R_OH, ANGLE, R_HF = 1.809, 104.5, 1.7325
TOL = 2e-6                       # Ha; observed agreement <= 5e-7 (record SA run, 2026-12-01)

# Registered fc-CCSD(T) totals (numeric registry / the paper's tables), produced by the in-house solver.
WATER = {
    'cc-pVDZ':     ('paper62_cc_pvdz_H_O_Ne_2026_10_31.json', None, -76.241025),
    'aug-cc-pVDZ': ('paper62_aug_cc_pvdz_H_O_Ne_2026_10_31.json', None, -76.273743),
    'ANO-R1':      ('paper62_ano_r1_H_O_Ne_2026_11_11.json', None, -76.264667),
    'pcseg-1':     ('paper62_pcseg_1_H_O_Ne_2026_11_11.json', None, -76.217263),
    'def2-SVP':    ('paper62_def2_svp_H_O_Ne_2026_11_11.json', None, -76.174699),
    'ANO-R2[35]':  ('paper62_ano_r2_H_O_Ne_2026_11_11.json', {'1': (2, 2), '8': (3, 2, 2)}, -76.287896),
}
HF = {
    'cc-pVDZ':     ('paper62_hf_cc_pvdz_H_F_2026_10_31.json', -100.228146),
    'aug-cc-pVDZ': ('paper62_hf_aug_cc_pvdz_H_F_2026_10_31.json', -100.263583),
}
NBF = {'cc-pVDZ': 24, 'aug-cc-pVDZ': 41, 'ANO-R1': 24, 'pcseg-1': 24, 'def2-SVP': 24, 'ANO-R2[35]': 35}
SYMBOL = {'1': 'H', '8': 'O', '9': 'F'}


def to_pyscf(data, keep=None):
    """BSE-json shells -> PySCF basis dict. keep: first n contracted functions per l (record AM's truncation)."""
    out = {}
    for z, el in data['elements'].items():
        if z not in SYMBOL:
            continue
        shells = []
        for sh in el['electron_shells']:
            am = [int(a) for a in sh['angular_momentum']]
            exps = [float(x) for x in sh['exponents']]
            cols = [[float(c) for c in col] for col in sh['coefficients']]
            if len(am) == 1:
                l = am[0]
                if keep is not None:
                    n = keep[z][l] if l < len(keep[z]) else 0
                    cols = cols[:n]
                if cols:
                    shells.append([l] + [[e] + [col[i] for col in cols] for i, e in enumerate(exps)])
            else:                                  # SP-type shell: one column per l
                for l, col in zip(am, cols):
                    shells.append([l] + [[e, col[i]] for i, e in enumerate(exps)])
        out[SYMBOL[z]] = shells
    return out


def fc_ccsd_t(atoms, basis, nfc=1):
    mol = gto.M(atom=atoms, unit='Bohr', basis=basis, cart=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.kernel()
    assert mf.converged
    mc = cc.CCSD(mf, frozen=nfc)
    mc.conv_tol = 1e-10
    mc.kernel()
    assert mc.converged
    return mol.nao_nr(), float(mf.e_tot + mc.e_corr + mc.ccsd_t())


def water_atoms():
    th = math.radians(ANGLE / 2)
    return [('O', (0.0, 0.0, 0.0)), ('H', (R_OH * math.sin(th), 0.0, R_OH * math.cos(th))),
            ('H', (-R_OH * math.sin(th), 0.0, R_OH * math.cos(th)))]


@pytest.mark.parametrize('name', list(WATER))
def test_water_gaussian_rung_matches_pyscf(name):
    fname, keep, registered = WATER[name]
    data = json.load(open(os.path.join(DATA, fname)))
    nbf, e = fc_ccsd_t(water_atoms(), to_pyscf(data, keep))
    assert nbf == NBF[name], (name, nbf)
    assert abs(e - registered) < TOL, (name, e, registered, e - registered)


@pytest.mark.parametrize('name', list(HF))
def test_hf_gaussian_rung_matches_pyscf(name):
    fname, registered = HF[name]
    data = json.load(open(os.path.join(DATA, fname)))
    _, e = fc_ccsd_t([('F', (0.0, 0.0, 0.0)), ('H', (0.0, 0.0, R_HF))], to_pyscf(data))
    assert abs(e - registered) < TOL, (name, e, registered, e - registered)
