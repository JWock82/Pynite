"""Torsional vibration of a uniform bar with self-weight mass."""

from math import sqrt

import pytest

from Pynite import FEModel3D


@pytest.mark.parametrize("fixed_tip", [False, True], ids=["fixed-free", "fixed-fixed"])
def test_torsional_period(fixed_tip):
    """Compare the fundamental period with the uniform torsional wave solution."""
    model = FEModel3D()

    # Use kN, m and s. Pynite takes unit weight, so mass density is gamma / g.
    E, nu, gamma, g = 25e6, 0.2, 25, 9.81
    G = E / (2 * (1 + nu))
    model.add_material("Concrete", E, G, nu, gamma)

    # A rectangle has distinct polar moment Iy + Iz and torsion constant J.
    b, h = 0.2, 0.5
    Iy, Iz = h * b**3 / 12, b * h**3 / 12
    J = h * b**3 * (1 / 3 - 0.21 * b / h * (1 - (b / h) ** 4 / 12))
    model.add_section("Rectangle", b * h, Iy, Iz, J)

    # Intermediate nodes divide the bar into 20 elements. Only twist about X is free.
    L, n = 10, 20
    for i in range(n + 1):
        model.add_node(f"N{i}", L * i / n, 0, 0)
        fix_rx = i == 0 or (fixed_tip and i == n)
        model.def_support(f"N{i}", True, True, True, fix_rx, True, True)

    model.add_member("Bar", "N0", f"N{n}", "Concrete", "Rectangle")
    model.add_member_self_weight("FY", -1)
    model.analyze_modal(num_modes=1, gravity=g)

    # The fundamental wavelength is 4L for a free tip and 2L for a fixed tip.
    wavelength = 2 * L if fixed_tip else 4 * L
    period = wavelength * sqrt((gamma / g) * (Iy + Iz) / (G * J))

    # Allow 0.2% for the linear interpolation of twist over each element.
    assert 1 / model.frequencies[0] == pytest.approx(period, rel=0.002)
