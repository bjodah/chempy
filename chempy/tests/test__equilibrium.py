# -*- coding: utf-8 -*-

from ..util.testing import requires

try:
    import numpy as np
except ImportError:
    np, NumSysLin, NumSysLog = [None] * 3
else:
    from scipy.optimize import fsolve

from .._equilibrium import equilibrium_residual, solve_equilibrium, _get_rc_interval
from .._util import prodpow


@requires("numpy")
def test_equilibrium_residual():
    c0 = np.array((13.0, 11, 17))
    stoich = np.array((-2, 3, -4))
    K = 3.14
    assert (
        abs(
            equilibrium_residual(0.1, c0, stoich, K)
            - (K - (13 - 0.2) ** -2 * (11 + 0.3) ** 3 * (17 - 0.4) ** -4)
        )
        < 1e-14
    )


@requires("numpy")
def test_get__rc_interval():
    c = np.array((13.0, 11, 17))
    stoich = np.array((-2, 3, -4))
    limits = _get_rc_interval(stoich, c)
    lower = -11 / 3.0
    upper = 17.0 / 4
    assert abs(limits[0] - lower) < 1e-14
    assert abs(limits[1] - upper) < 1e-14


@requires("numpy")
def test_solve_equilibrium_1():
    c = np.array((13.0, 11, 17))
    stoich = np.array((-2, 3, -4))
    K = 3.14

    def f(x):
        return (13 - 2 * x) ** -2 * (11 + 3 * x) ** 3 * (17 - 4 * x) ** -4 - K

    assert np.allclose(solve_equilibrium(c, stoich, K), c + stoich * fsolve(f, 3.48))


@requires("numpy")
def test_solve_equilibrium_2():
    c = np.array([1.7e-03, 3.0e06, 3.0e06, 9.7e07, 5.55e09])
    stoich = (1, 1, 0, 0, -1)
    K = 55 * 1e-6

    def f(x):
        return prodpow(c + x * stoich, stoich) - K

    solution = solve_equilibrium(c, stoich, K)
    assert np.allclose(solution, c + stoich * fsolve(f, 0.1))


@requires("numpy")
def test_solve_equilibrium__absent_species():
    # 2 NO2 = 2 NO + O2, N2 + 3 H2 = 2 NH3
    for c, stoich, K in [
        ((1.0, 0.0, 2.0), (-2, 2, 1), 1e-2),
        ((1.0, 0.0, 1.0), (-1, -3, 2), 0.5),
    ]:
        x = solve_equilibrium(c, stoich, K)
        assert np.all(x > 0)
        assert abs(prodpow(x, stoich) / K - 1) < 1e-8
