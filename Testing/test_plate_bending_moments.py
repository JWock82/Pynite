import pytest

from Pynite import FEModel3D


def test_plate_moments_match_statics():
    """
    A 2 x 3 plate with edge moments (load case M) and with corner forces (load case T). By
    statics Mx = 5 and My = 0 in the first case, and Mxy = P/2 in the second. The in-plane
    modifiers must not change either of them.
    """

    # Edge moment per unit length, corner force, plate width and height
    m, P, b, h = 5, 6, 2, 3

    # `kx_mod` and `ky_mod` are for in-plane stiffness only
    model = FEModel3D()
    model.add_material('Concrete', 2e7, 2e7/2.6, 0.3, 24)
    for name, X, Y in [('A', 0, 0), ('B', b, 0), ('C', b, h), ('D', 0, h)]:
        model.add_node(name, X, Y, 0)
    model.add_plate('P1', 'A', 'B', 'C', 'D', 0.25, 'Concrete', kx_mod=0.35, ky_mod=0.5)

    # Equal and opposite moments on the edges X = 0 and X = b, half of each at either node
    for name, sign in [('A', -1), ('D', -1), ('B', 1), ('C', 1)]:
        model.add_node_load(name, 'MY', sign*m*h/2, case='M')

    # Forces at the corners that twist the plate. The other three corners react with +/-P.
    model.add_node_load('C', 'FZ', P, case='T')

    # Statically determinate supports
    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', False, True, True, False, False, False)
    model.def_support('D', False, False, True, False, False, False)

    model.add_load_combo('Bending', {'M': 1.0})
    model.add_load_combo('Twist', {'T': 1.0})
    model.analyze_linear()

    # Magnitudes at the center of the plate
    plate = model.plates['P1']
    bending = abs(plate.moment(b/2, h/2, combo_name='Bending')).flatten()
    twist = abs(plate.moment(b/2, h/2, combo_name='Twist')).flatten()
    assert bending == pytest.approx([m, 0, 0], abs=1e-6)
    assert twist == pytest.approx([0, 0, P/2], abs=1e-6)
