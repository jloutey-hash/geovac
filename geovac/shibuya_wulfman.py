"""
Shibuya-Wulfman Two-Center Nuclear Attraction Integrals
=======================================================

Computes cross-center nuclear attraction matrix elements:

    I^{AB}_{nlm,n'l'm'} = <psi_{nlm}^A | (-Z_B / |r - R_B|) | psi_{n'l'm'}^A>

where psi_{nlm}^A are hydrogenic orbitals centered on nucleus A, and the
potential is from nucleus B located at distance R_AB along the z-axis.

The cross-center potential is expanded in a multipole series:

    1/|r - R_B| = sum_L (r_<^L / r_>^{L+1}) * P_L(cos theta)

For R_B along z-axis, the angular integral simplifies:
    - m = m' (diagonal in magnetic quantum number)
    - Selection rules: |l-l'| <= L <= l+l', l+L+l' even

Author: GeoVac Development Team (Track CD, Phase 1A)
Date: April 2026

Backs: Paper 19 (W1c-residual orthogonality wall); Paper 60 (molecular frontier, Shibuya-Wulfman section); Paper 23; Paper 34 (multipole / Gaunt termination).
"""

from math import factorial
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import gammainc, gammaincc, genlaguerre

from geovac.composed_qubit import (
    _enumerate_states,
    _radial_wf_grid,
    _wigner3j,
)


# ---------------------------------------------------------------------------
# Rotation helpers for non-collinear nuclei
# ---------------------------------------------------------------------------


def _small_wigner_d_element(l: int, m1: int, m2: int, beta: float) -> float:
    """Complex small Wigner d-matrix element d^l_{m1,m2}(beta).

    Uses the standard sum formula (Varshalovich et al., Eq. 4.3.1).
    Exact for integer l; numerically stable for l <= ~10.

    Parameters
    ----------
    l : int
        Angular momentum quantum number (>= 0).
    m1, m2 : int
        Magnetic quantum numbers (-l <= m1, m2 <= l).
    beta : float
        Euler angle (radians).

    Returns
    -------
    float
        d^l_{m1,m2}(beta).
    """
    cb = np.cos(beta / 2.0)
    sb = np.sin(beta / 2.0)

    s_min = max(0, m2 - m1)
    s_max = min(l + m2, l - m1)

    result = 0.0
    for s in range(s_min, s_max + 1):
        num = np.sqrt(
            float(
                factorial(l + m1) * factorial(l - m1)
                * factorial(l + m2) * factorial(l - m2)
            )
        )
        denom = float(
            factorial(l + m2 - s)
            * factorial(s)
            * factorial(m1 - m2 + s)
            * factorial(l - m1 - s)
        )
        power_c = 2 * l + m2 - m1 - 2 * s
        power_s = m1 - m2 + 2 * s
        sign = (-1) ** (m1 - m2 + s)
        result += sign * (num / denom) * cb ** power_c * sb ** power_s

    return result


def _real_from_complex_sh_unitary(l: int) -> np.ndarray:
    """Unitary U with Y^real_{l,m_r} = sum_m U[m_r, m] Y_{l,m} (Condon-Shortley).

    Rows and columns are ordered m = -l, ..., l.
        m > 0 (cosine-like):  U[m_r, -|m|] = 1/sqrt(2),  U[m_r, +|m|] = (-1)^m / sqrt(2)
        m = 0:                U[0, 0] = 1
        m < 0 (sine-like):    U[m_r, -|m|] = i/sqrt(2),  U[m_r, +|m|] = -i*(-1)^|m| / sqrt(2)
    """
    dim = 2 * l + 1
    U = np.zeros((dim, dim), dtype=complex)
    for idx, m_r in enumerate(range(-l, l + 1)):
        if m_r > 0:
            idx_neg = l - m_r   # column for complex m = -|m_r|
            idx_pos = l + m_r   # column for complex m = +|m_r|
            U[idx, idx_neg] = 1.0 / np.sqrt(2)
            U[idx, idx_pos] = (-1) ** m_r / np.sqrt(2)
        elif m_r == 0:
            U[idx, l] = 1.0
        else:
            M = abs(m_r)
            idx_neg = l - M
            idx_pos = l + M
            U[idx, idx_neg] = 1j / np.sqrt(2)
            U[idx, idx_pos] = -1j * (-1) ** M / np.sqrt(2)
    return U


def real_sh_matrix_to_complex(
    mat_real: np.ndarray,
    states: List[Tuple[int, int, int]],
) -> np.ndarray:
    """Convert a one-body matrix from the real-SH basis to the complex-m basis.

    The direction path of :func:`compute_cross_center_vne` (and of the
    screened and PK cross-centre kernels, which share
    :func:`_build_block_rotation_matrix`) returns its matrix in REAL
    spherical harmonics.  The composed/balanced ERIs
    (``composed_qubit._build_eri_block``) are in the COMPLEX-m basis
    (selection m_a + m_b = m_c + m_d), and the ERIs are not invariant
    under the real <-> complex change of basis, so a real-basis one-body
    block must be converted before it is added to a complex-basis h1.

    With |real_a> = sum_p U_ap |complex_p>, the conversion is
    V_c = U^T V_r U^*, block-diagonal over (n, l) shells.  The result is
    Hermitian; it is real when every off-centre point lies in the xz
    plane, and complex otherwise.  A matrix that is m-diagonal with
    V(m) = V(-m) (the z-axis case) is returned unchanged up to round-off.
    """
    N = len(states)
    # Exact short-circuit: a matrix that couples only equal m and is
    # symmetric under m -> -m (every collinear z-axis build) is invariant
    # under the change of basis; return it untouched so those builds stay
    # bit-identical instead of picking up V/2 + V/2 round-off.
    ms_arr = np.array([m for _, _, m in states])
    if not np.any(mat_real[ms_arr[:, None] != ms_arr[None, :]]):
        idx = {st: k for k, st in enumerate(states)}
        flip = np.array([idx[(n, l, -m)] for (n, l, m) in states])
        if np.array_equal(mat_real, mat_real[np.ix_(flip, flip)]):
            return np.array(mat_real, dtype=complex)
    Ufull = np.zeros((N, N), dtype=complex)
    i = 0
    while i < N:
        _, l, _ = states[i]
        dim = 2 * l + 1
        actual_ms = [states[i + k][2] for k in range(dim)]
        assert actual_ms == list(range(-l, l + 1)), (
            f"Expected m={list(range(-l, l + 1))} at index {i}, got {actual_ms}"
        )
        Ufull[i:i + dim, i:i + dim] = _real_from_complex_sh_unitary(l)
        i += dim
    return Ufull.T @ mat_real @ Ufull.conj()


def _build_rotation_matrix_real_sh(
    l: int, theta: float, phi: float,
) -> np.ndarray:
    """Build (2l+1)x(2l+1) rotation matrix for real spherical harmonics.

    The rotation maps the z-axis to the direction (theta, phi).
    Real spherical harmonics ordered: m = -l, -l+1, ..., 0, ..., l.

    Algorithm:
    1. Compute complex Wigner D-matrix via small d-matrix
    2. Convert to real SH basis via unitary transformation U
    3. R_real = U @ D_complex @ U^dagger

    Parameters
    ----------
    l : int
        Angular momentum quantum number (>= 0).
    theta : float
        Polar angle (radians), 0 <= theta <= pi.
    phi : float
        Azimuthal angle (radians).

    Returns
    -------
    np.ndarray
        (2l+1) x (2l+1) real orthogonal rotation matrix.
    """
    dim = 2 * l + 1

    if l == 0:
        return np.array([[1.0]])

    # 1. Complex Wigner D-matrix: D^l_{m1,m2} = e^{-i*m1*phi} * d^l_{m1,m2}(theta)
    D_cplx = np.zeros((dim, dim), dtype=complex)
    for i, m1 in enumerate(range(-l, l + 1)):
        phase = np.exp(1j * m1 * phi)  # sign fixed 2026-11-27: -1j put the nucleus at (n_x, -n_y, n_z)
        for j, m2 in enumerate(range(-l, l + 1)):
            D_cplx[i, j] = phase * _small_wigner_d_element(l, m1, m2, theta)

    # 2. Unitary transformation U: Y^real = U @ Y^complex
    U = _real_from_complex_sh_unitary(l)

    # 3. R_real = U @ D_complex @ U^dagger
    R_real = U @ D_cplx @ U.conj().T

    # Result must be real-valued (imaginary parts are numerical noise)
    max_imag = np.max(np.abs(R_real.imag))
    if max_imag > 1e-10:
        raise RuntimeError(
            f"Rotation matrix for l={l} has imaginary parts: "
            f"max |imag| = {max_imag:.2e}"
        )

    return R_real.real


def _build_rotation_matrix_l1(
    direction: Tuple[float, float, float],
) -> np.ndarray:
    """
    Build 3x3 real rotation matrix for l=1 real spherical harmonics.

    The real harmonics are ordered (m=-1, m=0, m=+1) = (y, z, x).
    The rotation maps the z-axis onto the given direction unit vector.

    Parameters
    ----------
    direction : (nx, ny, nz)
        Unit vector specifying nucleus direction from orbital center.

    Returns
    -------
    np.ndarray
        3x3 rotation matrix D^1 in the (y, z, x) basis.
    """
    nx, ny, nz = direction
    theta = np.arccos(np.clip(nz, -1.0, 1.0))
    phi = np.arctan2(ny, nx)
    return _build_rotation_matrix_real_sh(1, theta, phi)


def _build_block_rotation_matrix(
    states: List[Tuple[int, int, int]],
    direction: Tuple[float, float, float],
) -> np.ndarray:
    """
    Build block-diagonal rotation matrix for a set of orbitals.

    For each group of orbitals with the same (n, l), the block is the
    (2l+1) x (2l+1) real spherical harmonic rotation matrix.  l=0 blocks
    are 1x1 identity.  General l is supported via the Wigner D-matrix
    converted to the real SH basis.

    Parameters
    ----------
    states : list of (n, l, m)
        Orbital quantum numbers in canonical order.
    direction : (nx, ny, nz)
        Unit vector for the nucleus direction.

    Returns
    -------
    np.ndarray
        Block-diagonal rotation matrix of shape (N, N).
    """
    N = len(states)
    D = np.eye(N)

    if N == 0:
        return D

    nx, ny, nz = direction
    theta = np.arccos(np.clip(nz, -1.0, 1.0))
    phi = np.arctan2(ny, nx)

    # Pre-compute rotation matrices for each unique l value
    max_l = max(l_val for _, l_val, _ in states)
    D_l: Dict[int, np.ndarray] = {}
    for l_val in range(1, max_l + 1):
        D_l[l_val] = _build_rotation_matrix_real_sh(l_val, theta, phi)

    i = 0
    while i < N:
        _, l, m = states[i]
        if l == 0:
            i += 1
            continue

        dim = 2 * l + 1
        assert i + dim - 1 < N, f"Incomplete l={l} block at index {i}"

        # Verify m ordering: -l, -l+1, ..., l
        expected_ms = list(range(-l, l + 1))
        actual_ms = [states[i + k][2] for k in range(dim)]
        assert actual_ms == expected_ms, (
            f"Expected m={expected_ms} at index {i}, got {actual_ms}"
        )

        D[i : i + dim, i : i + dim] = D_l[l]
        i += dim

    return D


def _angular_coefficient(l1: int, m1: int, l2: int, m2: int, L: int) -> float:
    """
    Angular coefficient for multipole expansion of cross-center V_ne
    with the second nucleus along the z-axis.

    The multipole expansion uses Legendre polynomials P_L(cos θ).
    Converting P_L = sqrt(4π/(2L+1)) Y_{L,0} and using the Gaunt
    integral for ∫ Y_{l1,m1}* Y_{L,0} Y_{l2,m2} dΩ gives:

        A_L = (-1)^m * sqrt((2l1+1)(2l2+1)) * (l1 L l2; 0 0 0) * (l1 L l2; -m 0 m)

    Returns 0 if m1 != m2 (M=0 selection rule for z-axis potential).
    """
    if m1 != m2:
        return 0.0

    # Triangle inequality
    if abs(l1 - l2) > L or L > l1 + l2:
        return 0.0

    # Parity: l1 + L + l2 must be even
    if (l1 + L + l2) % 2 != 0:
        return 0.0

    m = m1  # m1 == m2

    w1 = _wigner3j(l1, L, l2, 0, 0, 0)
    if abs(w1) < 1e-15:
        return 0.0

    w2 = _wigner3j(l1, L, l2, -m, 0, m)
    if abs(w2) < 1e-15:
        return 0.0

    prefactor = (-1) ** m * np.sqrt((2 * l1 + 1) * (2 * l2 + 1))
    return prefactor * w1 * w2


def _hydrogenic_poly_coeffs(Z: float, n: int, l: int) -> Tuple[np.ndarray, float]:
    """
    Decompose R_nl(r) = exp(-alpha*r) * sum_k c_k * r^k.

    Returns (coeffs, alpha) where coeffs[k] is the coefficient of r^k
    and alpha = Z/n is the exponential decay rate.

    Uses the same wavefunction as ``_radial_wf_grid`` but computes the
    exact normalization analytically via ∫₀^∞ r^j e^{-βr} dr = j!/β^{j+1}.
    """
    alpha = Z / n
    rho_scale = 2.0 * Z / n  # rho = rho_scale * r

    # Get Laguerre polynomial coefficients: L_{n-l-1}^{2l+1}(x)
    lag = genlaguerre(n - l - 1, 2 * l + 1)
    lag_coeffs = lag.coef[::-1]  # lag_coeffs[k] is coeff of x^k

    # Un-normalized wavefunction: rho^l * exp(-rho/2) * L(rho)
    # = (rho_scale*r)^l * exp(-alpha*r) * sum_k lag_coeffs[k] * (rho_scale*r)^k
    # = exp(-alpha*r) * sum_k [rho_scale^{l+k} * lag_coeffs[k]] * r^{l+k}

    degree = n - l - 1
    max_power = l + degree
    raw_coeffs = np.zeros(max_power + 1)
    for k in range(degree + 1):
        power = l + k
        raw_coeffs[power] += rho_scale ** (l + k) * lag_coeffs[k]

    # Compute exact normalization: ∫₀^∞ |R|² r² dr = 1
    # |R|² r² = [sum c_i r^i]² * e^{-2αr} * r²
    # = sum_{i,j} c_i c_j r^{i+j+2} e^{-2αr}
    beta = 2.0 * alpha
    norm_sq = 0.0
    for i in range(len(raw_coeffs)):
        if abs(raw_coeffs[i]) < 1e-30:
            continue
        for j in range(len(raw_coeffs)):
            if abs(raw_coeffs[j]) < 1e-30:
                continue
            p = i + j + 2
            norm_sq += raw_coeffs[i] * raw_coeffs[j] * factorial(p) / beta ** (p + 1)

    N = 1.0 / np.sqrt(norm_sq)
    return raw_coeffs * N, alpha


def _hydrogenic_poly_coeffs_lam(
    lam: float, n: int, l: int,
) -> Tuple[np.ndarray, float]:
    """
    Multi-lambda decomposition R_nl(r; lam) = exp(-lam*r) * sum_k c_k * r^k.

    The "Coulomb-Sturmian" / hydrogenic radial function at independent
    exponent ``lam`` (rather than the constrained ``Z/n``):

        R_{nl}^{lam}(r) = N_{nl}^{lam} * (2 lam r)^l * exp(-lam r) *
                          L_{n-l-1}^{2l+1}(2 lam r),

    with N_{nl}^{lam} chosen such that
        ∫_0^∞ |R_{nl}^{lam}|² r² dr = 1.

    For the matched case ``lam = Z/n`` this reduces to the standard hydrogenic
    radial function and the result is bit-identical to
    ``_hydrogenic_poly_coeffs(Z=lam*n, n, l)``.

    This is the multi-lambda Shibuya-Wulfman extension (Phase B-W1a-diag Q-A):
    bra and ket can sit at distinct ``lam_a`` and ``lam_b``, and the radial
    product is polynomial-times-single-exponential at decay rate
    ``alpha_total = lam_a + lam_b``. The split-region incomplete-gamma
    machinery extends directly via ``_split_integral_analytical``.

    Parameters
    ----------
    lam : float
        Sturmian exponent (positive).
    n : int
        Principal quantum number (n >= 1).
    l : int
        Angular momentum (0 <= l < n).

    Returns
    -------
    coeffs : np.ndarray
        Polynomial coefficients of r in R_nl(r) - i.e. R = e^{-lam*r} * sum_k coeffs[k] r^k.
    alpha : float
        Equal to ``lam`` (the exponential decay rate).
    """
    alpha = float(lam)
    rho_scale = 2.0 * alpha  # rho = 2 lam r

    # Laguerre polynomial coefficients L_{n-l-1}^{2l+1}(x)
    lag = genlaguerre(n - l - 1, 2 * l + 1)
    lag_coeffs = lag.coef[::-1]  # lag_coeffs[k] is coeff of x^k

    degree = n - l - 1
    max_power = l + degree
    raw_coeffs = np.zeros(max_power + 1)
    for k in range(degree + 1):
        power = l + k
        raw_coeffs[power] += rho_scale ** (l + k) * lag_coeffs[k]

    # Compute exact normalization: ∫_0^∞ |R|² r² dr = 1
    beta = 2.0 * alpha
    norm_sq = 0.0
    for i in range(len(raw_coeffs)):
        if abs(raw_coeffs[i]) < 1e-30:
            continue
        for j in range(len(raw_coeffs)):
            if abs(raw_coeffs[j]) < 1e-30:
                continue
            p = i + j + 2
            norm_sq += raw_coeffs[i] * raw_coeffs[j] * factorial(p) / beta ** (p + 1)

    N = 1.0 / np.sqrt(norm_sq)
    return raw_coeffs * N, alpha


def _poly_product(c1: np.ndarray, c2: np.ndarray) -> np.ndarray:
    """Multiply two polynomial coefficient arrays (convolution)."""
    return np.convolve(c1, c2)


def _split_integral_analytical(
    coeffs: np.ndarray,
    alpha: float,
    p_inner: int,
    p_outer: int,
    L: int,
    R_AB: float,
) -> float:
    """
    Evaluate the split-region integral analytically:

    R_L = (1/R^{L+1}) * int_0^R [sum c_k r^k] * e^{-alpha*r} * r^{p_inner} dr
        + R^L * int_R^inf [sum c_k r^k] * e^{-alpha*r} * r^{p_outer} dr

    Uses the incomplete gamma function:
        int_0^R r^j e^{-alpha*r} dr = j! / alpha^{j+1} * gammainc(j+1, alpha*R)
        int_R^inf r^j e^{-alpha*r} dr = j! / alpha^{j+1} * gammaincc(j+1, alpha*R)

    where gammainc/gammaincc are REGULARIZED (divided by Gamma(j+1) = j!),
    so the actual formula is:
        int_0^R r^j e^{-alpha*r} dr = Gamma(j+1) / alpha^{j+1} * gammainc(j+1, alpha*R)
    """
    x = alpha * R_AB  # argument for incomplete gamma

    I_inner = 0.0
    I_outer = 0.0

    for k in range(len(coeffs)):
        if abs(coeffs[k]) < 1e-30:
            continue

        # Inner integral: power is k + p_inner
        j_in = k + p_inner
        # Gamma(j+1)/alpha^{j+1} * gammainc(j+1, x)
        # = j!/alpha^{j+1} * gammainc(j+1, x)  [since j is integer]
        scale_in = factorial(j_in) / alpha ** (j_in + 1)
        I_inner += coeffs[k] * scale_in * float(gammainc(j_in + 1, x))

        # Outer integral: power is k + p_outer
        j_out = k + p_outer
        scale_out = factorial(j_out) / alpha ** (j_out + 1)
        I_outer += coeffs[k] * scale_out * float(gammaincc(j_out + 1, x))

    return I_inner / R_AB ** (L + 1) + R_AB ** L * I_outer


def _radial_split_integral(
    Z_orb: float,
    n1: int, l1: int,
    n2: int, l2: int,
    L: int,
    R_AB: float,
    n_grid: int = 4000,
) -> float:
    """
    Compute the split-region radial integral analytically:

    R_L = (1/R^{L+1}) int_0^R R_nl(r) R_n'l'(r) r^{L+2} dr
        + R^L int_R^inf R_nl(r) R_n'l'(r) r^{1-L} dr

    Uses incomplete gamma functions for machine-precision evaluation.
    The n_grid parameter is ignored (kept for API compatibility).
    """
    c1, alpha1 = _hydrogenic_poly_coeffs(Z_orb, n1, l1)
    c2, alpha2 = _hydrogenic_poly_coeffs(Z_orb, n2, l2)

    # Product polynomial: R1*R2 = exp(-(alpha1+alpha2)*r) * sum c_k r^k
    prod_coeffs = _poly_product(c1, c2)
    alpha_total = alpha1 + alpha2

    # Inner integral has extra r^{L+2}, outer has r^{1-L}
    return _split_integral_analytical(
        prod_coeffs, alpha_total, L + 2, 1 - L, L, R_AB,
    )


def _radial_split_integral_lam(
    lam_a: float, n1: int, l1: int,
    lam_b: float, n2: int, l2: int,
    L: int,
    R_AB: float,
) -> float:
    """
    Mismatched-exponent split-region radial integral (Phase B-W1a-diag Q-A).

    R_L = (1/R^{L+1}) ∫_0^R R_a(r) R_b(r) r^{L+2} dr
        + R^L ∫_R^∞ R_a(r) R_b(r) r^{1-L} dr,

    where R_a is the radial Sturmian at exponent ``lam_a`` and R_b at
    ``lam_b`` (potentially distinct). The product is polynomial-times-single-
    exponential at decay rate ``lam_a + lam_b``, so the standard incomplete-
    gamma machinery extends directly.

    For the matched case ``lam_a = lam_b = Z/n`` this returns bit-identical
    output to ``_radial_split_integral`` (modulo float roundoff).
    """
    c1, alpha1 = _hydrogenic_poly_coeffs_lam(lam_a, n1, l1)
    c2, alpha2 = _hydrogenic_poly_coeffs_lam(lam_b, n2, l2)

    prod_coeffs = _poly_product(c1, c2)
    alpha_total = alpha1 + alpha2  # = lam_a + lam_b

    return _split_integral_analytical(
        prod_coeffs, alpha_total, L + 2, 1 - L, L, R_AB,
    )


def compute_cross_center_vne_element_lam(
    lam_orb_bra: float,
    lam_orb_ket: float,
    n1: int, l1: int, m1: int,
    n2: int, l2: int, m2: int,
    Z_nuc: float,
    R_AB: float,
    L_max: int,
    nuc_parity: int = 1,
) -> float:
    """
    Mismatched-exponent single matrix element of cross-center nuclear
    attraction (Phase B-W1a-diag Q-A + Q-B):

    <psi_{n1,l1,m1}^{lam_orb_bra} | (-Z_B / |r - R_B|) | psi_{n2,l2,m2}^{lam_orb_ket}>

    The orbital wavefunctions on the bra and ket sides may sit at distinct
    Sturmian exponents (lam_orb_bra != lam_orb_ket). Multipole termination
    at L_max = l1 + l2 is preserved (Q-B verified).

    For ``lam_orb_bra = lam_orb_ket = Z_orb / n``, this is bit-identical to
    ``compute_cross_center_vne_element`` (modulo float roundoff).
    """
    if m1 != m2:
        return 0.0

    total = 0.0
    for L in range(0, L_max + 1):
        ang = _angular_coefficient(l1, m1, l2, m2, L)
        if abs(ang) < 1e-15:
            continue
        rad = _radial_split_integral_lam(
            lam_orb_bra, n1, l1, lam_orb_ket, n2, l2, L, R_AB,
        )
        total += nuc_parity ** L * ang * rad

    return -Z_nuc * total


def _multizeta_to_poly_components(orbital) -> List[Tuple[np.ndarray, float]]:
    """
    Decompose a MultiZetaOrbital into a list of (poly_coeffs, alpha) pairs.

    Each STO primitive chi_i(r) = N_i * r^{n_i - 1} * exp(-zeta_i r) is a
    single polynomial-times-exponential.  The orbital is
        R(r) = sum_i c_i * chi_i(r)
    which is a SUM of K single-exponential terms at K decay rates zeta_i.
    We return one (poly_coeffs, alpha) pair per primitive, with the
    c_i * N_i factor absorbed into poly_coeffs.

    Used by ``_radial_split_integral_multizeta`` (Sprint alpha-PES Step 2,
    2026-05-23) to wire the physical-fit Na 3s / 3p multi-zeta basis into
    the cross-V_ne split-region kernel.  The algebraic content of the
    split-region integral (polynomial-times-exponential with incomplete-
    gamma machinery in ``_split_integral_analytical``) is unchanged; the
    multi-zeta extension is a sum of K_bra x K_ket pair-integrals.

    Parameters
    ----------
    orbital : MultiZetaOrbital
        A multi-zeta orbital from ``geovac.multi_zeta_orbitals``.

    Returns
    -------
    components : list of (poly_coeffs, alpha)
        Each pair represents one term exp(-alpha*r) * sum_k poly_coeffs[k] * r^k.
        For a single STO primitive of Slater principal n, poly_coeffs has
        nonzero entry only at index (n - 1).
    """
    components = []
    for c, prim in zip(orbital.coefficients, orbital.primitives):
        N = prim.normalization()
        # chi(r) = N * r^{n-1} * exp(-zeta*r) so coefficient at r^{n-1} is N.
        # The MultiZeta combination contributes c * chi(r), so coeff = c * N.
        poly = np.zeros(prim.n)  # length n: poly_coeffs[k] for k = 0..n-1
        poly[prim.n - 1] = c * N
        components.append((poly, float(prim.zeta)))
    return components


def _radial_split_integral_multizeta(
    orbital_bra,
    orbital_ket,
    L: int,
    R_AB: float,
) -> float:
    """
    Multi-zeta split-region radial integral (Sprint alpha-PES Step 2,
    2026-05-23).

    R_L = (1/R^{L+1}) int_0^R R_bra(r) R_ket(r) r^{L+2} dr
        + R^L int_R^inf R_bra(r) R_ket(r) r^{1-L} dr,

    where each R is a multi-zeta expansion sum_i c_i N_i r^{n_i - 1} e^{-zeta_i r}.
    The product is a sum over (i, j) STO pairs, each polynomial-times-
    single-exponential at decay rate zeta_i + zeta_j; the incomplete-gamma
    machinery in ``_split_integral_analytical`` handles each one bit-exactly.

    Parameters
    ----------
    orbital_bra, orbital_ket : MultiZetaOrbital
        Multi-zeta orbitals from ``geovac.multi_zeta_orbitals``.
    L : int
        Multipole order.
    R_AB : float
        Internuclear distance (bohr).

    Returns
    -------
    float
        Radial split integral.
    """
    components_bra = _multizeta_to_poly_components(orbital_bra)
    components_ket = _multizeta_to_poly_components(orbital_ket)

    total = 0.0
    for poly_i, alpha_i in components_bra:
        for poly_j, alpha_j in components_ket:
            prod_coeffs = _poly_product(poly_i, poly_j)
            alpha_total = alpha_i + alpha_j
            total += _split_integral_analytical(
                prod_coeffs, alpha_total, L + 2, 1 - L, L, R_AB,
            )
    return total


def _radial_split_integral_grid(
    Z_orb: float,
    n1: int, l1: int,
    n2: int, l2: int,
    L: int,
    R_AB: float,
    n_grid: int = 4000,
) -> float:
    """
    Grid-based split-region radial integral (legacy, for cross-validation).

    Uses np.trapezoid on a uniform grid. O(1/n_grid) convergence.
    """
    r_max = max(80.0 / max(Z_orb, 0.5), 4.0 * R_AB)
    r_full = np.linspace(0, r_max, n_grid + 1)[1:]
    R1_full = _radial_wf_grid(Z_orb, n1, l1, r_full)
    R2_full = _radial_wf_grid(Z_orb, n2, l2, r_full)

    mask_inner = r_full <= R_AB
    mask_outer = r_full > R_AB

    r_in = r_full[mask_inner]
    if len(r_in) > 1:
        integrand_in = R1_full[mask_inner] * R2_full[mask_inner] * r_in ** (L + 2)
        I_inner = np.trapezoid(integrand_in, r_in)
    else:
        I_inner = 0.0

    r_out = r_full[mask_outer]
    if len(r_out) > 1:
        integrand_out = R1_full[mask_outer] * R2_full[mask_outer] * r_out ** (1 - L)
        I_outer = np.trapezoid(integrand_out, r_out)
    else:
        I_outer = 0.0

    return I_inner / R_AB ** (L + 1) + R_AB ** L * I_outer


def compute_cross_center_vne_element(
    Z_orb: float,
    n1: int, l1: int, m1: int,
    n2: int, l2: int, m2: int,
    Z_nuc: float,
    R_AB: float,
    L_max: int,
    n_grid: int = 4000,
    nuc_parity: int = 1,
) -> float:
    """
    Single matrix element of cross-center nuclear attraction:

    <psi_{n1,l1,m1}^A | (-Z_B / |r - R_B|) | psi_{n2,l2,m2}^A>

    Parameters
    ----------
    Z_orb : float
        Nuclear charge for the orbital wavefunctions.
    n1, l1, m1 : int
        Quantum numbers for the bra orbital.
    n2, l2, m2 : int
        Quantum numbers for the ket orbital.
    Z_nuc : float
        Charge of the off-center nucleus.
    R_AB : float
        Internuclear distance (bohr).
    L_max : int
        Maximum multipole order in the expansion.
    n_grid : int
        Number of radial grid points (ignored for analytical integrals).
    nuc_parity : int
        +1 if nucleus is in the +z direction from the orbital center,
        -1 if in the -z direction. Applies (-1)^L factor to each
        multipole term for nuclei at theta_B = pi. Default +1.

    Returns
    -------
    float
        Matrix element value in Hartree.
    """
    # m-diagonal selection rule
    if m1 != m2:
        return 0.0

    total = 0.0
    for L in range(0, L_max + 1):
        ang = _angular_coefficient(l1, m1, l2, m2, L)
        if abs(ang) < 1e-15:
            continue
        rad = _radial_split_integral(Z_orb, n1, l1, n2, l2, L, R_AB, n_grid)
        total += nuc_parity ** L * ang * rad

    return -Z_nuc * total


def compute_cross_center_vne(
    Z_orb: float,
    states: List[Tuple[int, int, int]],
    Z_nuc: float,
    R_AB: float,
    L_max: int,
    n_grid: int = 4000,
    nuc_parity: int = 1,
    direction: Optional[Tuple[float, float, float]] = None,
    multi_zeta_basis: Optional[Dict[Tuple[int, int], object]] = None,
) -> np.ndarray:
    """
    Compute the full cross-center V_ne matrix for a set of orbitals.

    Parameters
    ----------
    Z_orb : float
        Nuclear charge for the orbital wavefunctions (hydrogenic baseline).
    states : list of (n, l, m) tuples
        Orbital quantum numbers.
    Z_nuc : float
        Charge of the off-center nucleus.
    R_AB : float
        Internuclear distance (bohr).
    L_max : int
        Maximum multipole order.
    n_grid : int
        Number of radial grid points (ignored for analytical integrals).
    nuc_parity : int
        +1 if nucleus is in +z direction, -1 for -z. Default +1.
        Ignored when ``direction`` is provided.
    direction : tuple of (nx, ny, nz), optional
        Unit vector from orbital center to off-center nucleus.
        When provided, takes precedence over ``nuc_parity``.
        The matrix is computed in the z-frame (nuc_parity=+1) and then
        rotated via a block-diagonal real spherical harmonic rotation
        D @ V_z @ D^T.
    multi_zeta_basis : dict, optional
        Optional override of the hydrogenic Z_orb radial wavefunctions
        with multi-zeta orbital expansions.  Keyed by (n, l), valued by
        ``MultiZetaOrbital`` instances (see ``geovac.multi_zeta_orbitals``).
        When provided and the key (n1, l1) AND (n2, l2) are both present,
        the radial split integral is computed via
        ``_radial_split_integral_multizeta`` (sum of K_bra x K_ket
        polynomial-times-exponential pair integrals) instead of the
        single-exponential hydrogenic ``_radial_split_integral``.  Pairs
        where only one of (n, l) has a multi-zeta override are computed
        with the hydrogenic baseline (no mixed dispatch).  Default None
        preserves the bit-exact hydrogenic path.

        Sprint alpha-PES Step 2 (2026-05-23) named target: replace the
        Z_orb=1 hydrogenic Na valence basis with the physical-fit
        multi-zeta expansion from ``get_physical_valence_orbitals(11)``.
        See ``debug/sprint_alpha_3_pes_test_memo.md`` (debug/ snapshot, pruned over time) for the M-Y
        bimodule diagnostic motivation.

    Returns
    -------
    np.ndarray
        V_ne matrix of shape (N_orb, N_orb).
    """
    # --- Direction-based rotation approach ---
    if direction is not None:
        # Compute V_ne as if the nucleus is along +z
        vne_z = compute_cross_center_vne(
            Z_orb, states, Z_nuc, R_AB, L_max,
            n_grid=n_grid, nuc_parity=1, direction=None,
            multi_zeta_basis=multi_zeta_basis,
        )
        # Build block-diagonal rotation matrix and rotate
        D = _build_block_rotation_matrix(states, direction)
        return D @ vne_z @ D.T

    # --- Original z-axis code (nuc_parity path) ---
    N = len(states)
    vne = np.zeros((N, N))

    # Pre-compute unique (n,l) pairs
    unique_nl = sorted(set((n, l) for n, l, m in states))

    # Cache radial split integrals keyed by (n1,l1,n2,l2,L)
    radial_cache: Dict[Tuple[int, int, int, int, int], float] = {}
    for n1, l1 in unique_nl:
        for n2, l2 in unique_nl:
            for L in range(0, L_max + 1):
                if (l1 + L + l2) % 2 != 0:
                    continue
                if abs(l1 - l2) > L or L > l1 + l2:
                    continue
                key = (n1, l1, n2, l2, L)
                if key not in radial_cache:
                    # Multi-zeta override: both (n1, l1) and (n2, l2) must
                    # be present in multi_zeta_basis to use the multi-zeta
                    # path.  This is conservative (no mixed dispatch).
                    use_mz = (
                        multi_zeta_basis is not None
                        and (n1, l1) in multi_zeta_basis
                        and (n2, l2) in multi_zeta_basis
                    )
                    if use_mz:
                        radial_cache[key] = _radial_split_integral_multizeta(
                            multi_zeta_basis[(n1, l1)],
                            multi_zeta_basis[(n2, l2)],
                            L, R_AB,
                        )
                    else:
                        radial_cache[key] = _radial_split_integral(
                            Z_orb, n1, l1, n2, l2, L, R_AB, n_grid
                        )

    # Build matrix
    for i, (n1, l1, m1) in enumerate(states):
        for j, (n2, l2, m2) in enumerate(states):
            if m1 != m2:
                continue

            val = 0.0
            for L in range(0, L_max + 1):
                if (l1 + L + l2) % 2 != 0:
                    continue
                if abs(l1 - l2) > L or L > l1 + l2:
                    continue
                ang = _angular_coefficient(l1, m1, l2, m2, L)
                if abs(ang) < 1e-15:
                    continue
                key = (n1, l1, n2, l2, L)
                rad = radial_cache.get(key, 0.0)
                val += nuc_parity ** L * ang * rad

            vne[i, j] = -Z_nuc * val

    return vne


def convergence_study(
    Z_orb: float,
    n1: int, l1: int, m1: int,
    n2: int, l2: int, m2: int,
    Z_nuc: float,
    R_AB: float,
    L_max_range: range,
    n_grid: int = 4000,
) -> Dict[int, float]:
    """
    Convergence study: compute cross-center V_ne element vs L_max.

    Parameters
    ----------
    Z_orb : float
        Nuclear charge for the orbital wavefunctions.
    n1, l1, m1 : int
        Bra orbital quantum numbers.
    n2, l2, m2 : int
        Ket orbital quantum numbers.
    Z_nuc : float
        Off-center nuclear charge.
    R_AB : float
        Internuclear distance (bohr).
    L_max_range : range
        Range of L_max values to test.
    n_grid : int
        Radial grid points.

    Returns
    -------
    dict
        Mapping L_max -> integral value.
    """
    results: Dict[int, float] = {}
    for L_max in L_max_range:
        val = compute_cross_center_vne_element(
            Z_orb, n1, l1, m1, n2, l2, m2, Z_nuc, R_AB, L_max, n_grid
        )
        results[L_max] = val
    return results
