"""Four-centre 1s integral (XY|ZW) on the matched-exponent slice: exact engine and controls (record FX).

Backs Paper 63 sec:four_centre ("On one slice of that family the coefficients are exact, and they carry iterated
exponential integrals of depth two that the known identities do not remove"), through
tests/test_paper63_four_centre_matched.py.  Submodules (promoted verbatim from the debug/ sprint engines):

    _field        na_exact.py      exact field + Bessel tables
    _density      aabc_exact.py    two-centre density multipole
    reducer       fx_reducer.py    depth-2 IBP reducer
    exact         fx_exact.py      Engine: exact G_L
    canonical     fx_indep.py      canonical depth-2 basis
    matched_rho2  fx_engine.py     closed-form rho2_L on the slice
    quadrature    fc_engine.py     independent arb quadrature of rho2_L
"""
