"""rkdp45: the Dormand-Prince 5(4) evolver of CLASS v3.4, as an opt-in perturbation evolver ('evolver = 2').
Run after building classy:  python notebooks_test/test_rkdp45.py
"""
import sys

import numpy as np
from classy import Class

from test_accdm_input_checks import accdm_params, expect_error

CL = dict(output="tCl,pCl,lCl,mPk", lensing="yes", l_max_scalars=2500, **{"P_k_max_1/Mpc": 1.0})


def run(params):
    """Lensed TT, EE, phiphi (l = 2..2500) and sigma8."""
    cosmo = Class()
    cosmo.set(params)
    try:
        cosmo.compute()
        cl = cosmo.lensed_cl(2500)
        return {s: cl[s][2:] for s in ("tt", "ee", "pp")}, cosmo.sigma8()
    finally:
        cosmo.struct_cleanup()
        cosmo.empty()


def test_ndf15_is_rejected():
    expect_error(accdm_params(output="mPk", evolver=1), "accDM requires an explicit evolver", level=("perturbations",))


def test_smooth_births_need_rk():
    expect_error(accdm_params(output="mPk", evolver=2, accdm_smooth_births=1, accdm_q_log_share=1.0),
                 "'accdm_smooth_births' needs 'evolver = 0'", level=("perturbations",))


def test_rkdp45_agrees_with_rk():
    # Cold daughter (1e16 GeV), against rk at tol 1e-6. Measured 2026-12-02: rkdp45 at 1e-5 and 1e-4
    # within 3.1e-5 (EE) and 2.1e-7 (sigma8); rk at 1e-5 within 1.0e-5. Not covered: warm daughters,
    # where rkdp45 at 1e-5 leaves P(k) noise of 4e-2 at 1e11 GeV, f_tilde = 0.5 (rk: 7e-4).
    ref, s8_ref = run(accdm_params(**CL, tol_perturbations_integration=1e-6))
    for tol in (1e-5, 1e-4):
        cl, s8 = run(accdm_params(**CL, evolver=2, tol_perturbations_integration=tol))
        for s in ("tt", "ee", "pp"):
            err = np.max(np.abs(cl[s]/ref[s] - 1))
            assert err < 2e-4, (tol, s, err)
        assert abs(s8/s8_ref - 1) < 1e-5, (tol, s8/s8_ref - 1)


def test_rkdp45_lcdm_runs():
    p = {"omega_b": 0.022383, "omega_cdm": 0.12011, "H0": 67.32, "evolver": 2, **CL}
    cl, s8 = run(p)
    assert all(np.all(np.isfinite(cl[s])) for s in cl) and np.isfinite(s8)


if __name__ == "__main__":
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    failed = 0
    for test in tests:
        try:
            test()
            print("PASS", test.__name__)
        except AssertionError as error:
            failed += 1
            print("FAIL", test.__name__, "--", error)
        except Exception as error:
            failed += 1
            print("ERROR", test.__name__, "--", type(error).__name__, error)
    sys.exit(1 if failed else 0)
