import pytest

from Pynite import FEModel3D


def test_wall_global_results():
    """
    A 2 x 3 wall in the global YZ plane. Its local x-axis is the global Y-axis, and its local
    y-axis is the global Z-axis. By statics it carries SY = 40 when pulled along Y, and MY = 5
    under edge moments. SX and MX are zero, because global X is normal to the wall.
    """

    # Edge moment per unit length, membrane stress, wall length, height and thickness
    m, S, b, h, t = 5, 40, 2, 3, 0.25

    # Build the wall from one quad
    model = FEModel3D()
    model.add_material('Concrete', 2e7, 2e7/2.6, 0.3, 24)
    for name, Y, Z in [('A', 0, 0), ('B', b, 0), ('C', b, h), ('D', 0, h)]:
        model.add_node(name, 0, Y, Z)
    model.add_quad('Q1', 'A', 'B', 'C', 'D', t, 'Concrete')

    # Pull on the edges Y = 0 and Y = b, half of the force at either node
    for name, sign in [('A', -1), ('D', -1), ('B', 1), ('C', 1)]:
        model.add_node_load(name, 'FY', sign*S*t*h/2, case='P')

    # Equal and opposite moments on the edges Y = 0 and Y = b
    for name, sign in [('A', -1), ('D', -1), ('B', 1), ('C', 1)]:
        model.add_node_load(name, 'MZ', sign*m*h/2, case='M')

    # A moment on the edge Y = b only, which the supports balance with shear in the wall
    for name in ['B', 'C']:
        model.add_node_load(name, 'MZ', m*h/2, case='V')

    # Statically determinate supports
    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', True, False, True, False, False, False)
    model.def_support('D', True, False, False, False, False, False)

    model.add_load_combo('Pull', {'P': 1.0})
    model.add_load_combo('Bending', {'M': 1.0})
    model.add_load_combo('Shear', {'V': 1.0})
    model.analyze_linear()

    # The membrane stress and the moment follow from statics
    quad = model.quads['Q1']
    membrane = quad.membrane(local=False, combo_name='Pull').flatten()
    moment = quad.moment(local=False, combo_name='Bending').flatten()
    assert membrane == pytest.approx([0, S, 0], abs=1e-3)
    assert moment == pytest.approx([0, m, 0], abs=1e-3)

    # Qx and Qy both act out of plane, along global X for this wall. Global shears are named for
    # the face normal: Qx acts on the face normal to global Y, so it is reported as QY. Qy acts on
    # the face normal to global Z, so it is reported as QZ.
    Qx, Qy = quad.shear(combo_name='Shear').flatten()
    assert abs(Qx) > 0.1
    assert quad.shear(local=False, combo_name='Shear').flatten() == pytest.approx([0, Qx, Qy])


def test_flat_quad_global_moment():
    """
    A 2 x 3 plate in the global XY plane, with its local axes along the global axes. By statics
    MY = 5 under edge moments, so the global results must equal the local ones, sign included.
    """

    # Edge moment per unit length, plate width and height
    m, b, h = 5, 2, 3

    # Build the plate from one quad
    model = FEModel3D()
    model.add_material('Concrete', 2e7, 2e7/2.6, 0.3, 24)
    for name, X, Y in [('A', 0, 0), ('B', b, 0), ('C', b, h), ('D', 0, h)]:
        model.add_node(name, X, Y, 0)
    model.add_quad('Q1', 'A', 'B', 'C', 'D', 0.25, 'Concrete')

    # Equal and opposite moments on the edges Y = 0 and Y = h, half of each at either node
    for name, sign in [('A', 1), ('B', 1), ('C', -1), ('D', -1)]:
        model.add_node_load(name, 'MX', sign*m*b/2)

    # Statically determinate supports
    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', False, True, True, False, False, False)
    model.def_support('D', False, False, True, False, False, False)
    model.analyze_linear()

    # Local and global results are the same for this plate
    quad = model.quads['Q1']
    assert quad.moment().flatten() == pytest.approx([0, m, 0], abs=1e-3)
    assert quad.moment(local=False).flatten() == pytest.approx([0, m, 0], abs=1e-3)


def test_rotated_quad_global_results():
    """
    A 2 x 3 plate in the global XY plane, turned by 45 degrees about Z. Its local x-axis points
    to (1, 1, 0) and its local y-axis to (-1, 1, 0). A stress of 40 along the local x-axis gives
    SX = SY = SXY = 20, and a moment Mx = 5 gives MX = MY = MXY = 2.5.
    """

    # Edge moment per unit length, membrane stress, plate width, height and thickness
    m, S, b, h, t = 5, 40, 2, 3, 0.25
    c = 0.5**0.5

    # Build the plate from one quad
    model = FEModel3D()
    model.add_material('Concrete', 2e7, 2e7/2.6, 0.3, 24)
    for name, x, y in [('A', 0, 0), ('B', b, 0), ('C', b, h), ('D', 0, h)]:
        model.add_node(name, c*(x - y), c*(x + y), 0)
    model.add_quad('Q1', 'A', 'B', 'C', 'D', t, 'Concrete')

    # Pull along the local x-axis, and equal and opposite edge moments about the local y-axis
    for name, sign in [('A', -1), ('D', -1), ('B', 1), ('C', 1)]:
        for direction in ['FX', 'FY']:
            model.add_node_load(name, direction, sign*c*S*t*h/2, case='P')
        model.add_node_load(name, 'MX', -sign*c*m*h/2, case='M')
        model.add_node_load(name, 'MY', sign*c*m*h/2, case='M')

    # A moment on one edge only, which the supports balance with shear in the plate
    for name in ['B', 'C']:
        model.add_node_load(name, 'MX', -c*m*h/2, case='V')
        model.add_node_load(name, 'MY', c*m*h/2, case='V')

    # Statically determinate supports
    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', False, True, True, False, False, False)
    model.def_support('D', False, False, True, False, False, False)

    model.add_load_combo('Pull', {'P': 1.0})
    model.add_load_combo('Bending', {'M': 1.0})
    model.add_load_combo('Shear', {'V': 1.0})
    model.analyze_linear()

    # The membrane stress and the moment follow from statics
    quad = model.quads['Q1']
    membrane = quad.membrane(local=False, combo_name='Pull').flatten()
    moment = quad.moment(local=False, combo_name='Bending').flatten()
    assert membrane == pytest.approx([S/2, S/2, S/2], abs=1e-3)
    assert moment == pytest.approx([m/2, m/2, m/2], abs=1e-3)

    # The shear turns like a vector
    Qx, Qy = quad.shear(combo_name='Shear').flatten()
    assert abs(Qx) > 0.1
    shear = quad.shear(local=False, combo_name='Shear').flatten()
    assert shear == pytest.approx([c*(Qx - Qy), c*(Qx + Qy), 0])


def test_wall_global_shear_along_z():
    """
    The same wall with its local x-axis along global Z and its local y-axis along global -Y.
    The local shear Qx must appear as QZ.
    """

    # Edge moment per unit length, wall length and height
    m, b, h = 5, 2, 3

    # Build the wall from one quad that starts at node B
    model = FEModel3D()
    model.add_material('Concrete', 2e7, 2e7/2.6, 0.3, 24)
    for name, Y, Z in [('A', 0, 0), ('B', b, 0), ('C', b, h), ('D', 0, h)]:
        model.add_node(name, 0, Y, Z)
    model.add_quad('Q1', 'B', 'C', 'D', 'A', 0.25, 'Concrete')

    # A moment on the top edge only, which the supports balance with shear in the wall
    for name in ['C', 'D']:
        model.add_node_load(name, 'MY', m*b/2)

    # Statically determinate supports
    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', True, False, True, False, False, False)
    model.def_support('D', True, False, False, False, False, False)
    model.analyze_linear()

    quad = model.quads['Q1']
    Qx, Qy = quad.shear().flatten()
    assert abs(Qx) > 0.1
    assert quad.shear(local=False).flatten() == pytest.approx([0, -Qy, Qx])
