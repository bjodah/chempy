# -*- coding: utf-8 -*-

try:
    import numpy
except ImportError:
    numpy = None
else:
    from ..sulfuric_acid_density_myhre_1998 import (
        sulfuric_acid_density,
        density_from_concentration,
    )

from chempy.util.testing import requires
from chempy.units import units_library


@requires("numpy")
def test_sulfuric_acid_density():
    rho = sulfuric_acid_density(0.1, 298)
    assert abs(1063.8 - rho) < 0.1

    # Measured at 323.15 K: doi:10.1021/acs.jced.8b00466 (data hosted by NIST TRC)
    for w, ref in [(0.1728, 1101.934), (0.288, 1189.756), (0.4, 1282.405)]:
        assert abs(ref - sulfuric_acid_density(w, 323.15)) < 3


@requires("numpy")
def test_density_from_concentration():
    rho = density_from_concentration(1000)
    assert abs(1058.5 - rho) < 0.1


@requires(units_library)
def test_density_from_concentration__units():
    from chempy.units import default_units as units

    rho = density_from_concentration(0.4 * units.molar, units=units)
    assert abs(1.024 * units.kg / units.decimetre ** 3 / rho - 1) < 1e-3
