import numpy as np
import pytest

from Pynite import FEModel3D
from Pynite.Rendering import _PrepContour

c30, s30 = 3**0.5/2, 0.5
c45 = 0.5**0.5

# Local x and y axes of the plates, in global coordinates
ORIENTATIONS = {
    'wall, local x along Z': ([0, 0, 1], [0, 1, 0]),
    'wall, local x along Y': ([0, 1, 0], [0, 0, 1]),
    'flat, turned 30 degrees': ([c30, s30, 0], [-s30, c30, 0]),
    'sloped': ([2/3, 2/3, 1/3], [-2/3, 1/3, 2/3]),
}


def _add_element(model, element_type, name, *nodes):
    add = model.add_plate if element_type == 'Rect' else model.add_quad
    add(name, *nodes, 0.2, 'Steel')
    return (model.plates if element_type == 'Rect' else model.quads)[name]


@pytest.mark.parametrize('element_type', ['Rect', 'Quad'])
@pytest.mark.parametrize('orientation', ORIENTATIONS)
def test_cantilever_global_results(orientation, element_type):
    """
    A cantilever strip, 4 long and 1 wide, fixed at one end. Its free end carries a load of 10
    normal to the strip and a pull of 8 along it. The results follow from statics.
    """

    L, V, N, t = 4, 10, 8, 0.2
    x, y = np.array(ORIENTATIONS[orientation], dtype=float)
    z = np.cross(x, y)

    model = FEModel3D()
    model.add_material('Steel', 2e7, 1e7, 0.0, 0)
    for i in range(L + 1):
        model.add_node(f'A{i}', *(i*x))
        model.add_node(f'B{i}', *(i*x + y))
    elements = [_add_element(model, element_type, f'P{i}', f'A{i}', f'A{i+1}', f'B{i+1}', f'B{i}') for i in range(L)]

    for name in ['A0', 'B0']:
        model.def_support(name, True, True, True, True, True, True)
    for name in [f'A{L}', f'B{L}']:
        for direction, load in zip(['FX', 'FY', 'FZ'], (V*z + N*x)/2):
            model.add_node_load(name, direction, load)
    model.add_load_combo('Combo 1', {'Case 1': 1.0})
    model.analyze_linear()

    # Look at the center of the second element, 1.5 from the fixed end
    center = (0.5, 0.5) if element_type == 'Rect' else (0, 0)
    moment = elements[1].moment(*center, local=False).flatten()
    shear = elements[1].shear(*center, local=False).flatten()
    membrane = elements[1].membrane(*center, local=False).flatten()

    # The load pushes toward +z, which compresses the +z face, so the moment is negative
    xx = np.outer(x, x)
    assert moment == pytest.approx(-V*(L - 1.5)*np.diag(xx), abs=1e-6)
    assert shear == pytest.approx(V*x, abs=1e-6)
    assert membrane == pytest.approx(N/t*np.diag(xx), abs=1e-6)


@pytest.mark.parametrize('element_type', ['Rect', 'Quad'])
def test_twist_global_moment(element_type):
    """
    A flat square plate turned by 45 degrees, supported at three corners and lifted by 10 at the
    fourth. This is pure twist, with a local Mxy of -10/2. The loaded diagonal is along global Y
    and has tension on its bottom face, so MY = -5 and MX = 5.
    """

    P = 10
    model = FEModel3D()
    model.add_material('Steel', 2e7, 2e7/2.6, 0.3, 0)
    for name, x, y in [('A', 0, 0), ('B', 2, 0), ('C', 2, 2), ('D', 0, 2)]:
        model.add_node(name, c45*(x - y), c45*(x + y), 0)
    element = _add_element(model, element_type, 'P1', 'A', 'B', 'C', 'D')

    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', True, True, True, False, False, False)
    model.def_support('D', False, False, True, False, False, False)
    model.add_node_load('C', 'FZ', P)
    model.add_load_combo('Combo 1', {'Case 1': 1.0})
    model.analyze_linear()

    center = (1, 1) if element_type == 'Rect' else (0, 0)
    assert element.moment(*center).flatten() == pytest.approx([0, 0, -P/2], abs=1e-6)
    assert element.moment(*center, local=False).flatten() == pytest.approx([P/2, -P/2, 0], abs=1e-6)


@pytest.mark.parametrize('element_type', ['Rect', 'Quad'])
def test_in_plane_shear_global_membrane(element_type):
    """
    A flat square plate turned by 45 degrees, in pure in-plane shear with a local Txy of 40. The
    plate is stretched along its A-C diagonal, which is along global Y, so SY = 40 and SX = -40.
    """

    S, t = 40, 0.2
    model = FEModel3D()
    model.add_material('Steel', 2e7, 2e7/2.6, 0.3, 0)
    for name, x, y in [('A', 0, 0), ('B', 2, 0), ('C', 2, 2), ('D', 0, 2)]:
        model.add_node(name, c45*(x - y), c45*(x + y), 0)
    element = _add_element(model, element_type, 'P1', 'A', 'B', 'C', 'D')

    # Each edge is 2 long, and half of its shear goes to either node. Fx and Fy are local.
    for name, Fx, Fy in [('A', -S*t, -S*t), ('B', -S*t, S*t), ('C', S*t, S*t), ('D', S*t, -S*t)]:
        model.add_node_load(name, 'FX', c45*(Fx - Fy))
        model.add_node_load(name, 'FY', c45*(Fx + Fy))

    model.def_support('A', True, True, True, False, False, False)
    model.def_support('B', True, False, True, False, False, False)
    model.def_support('D', False, False, True, False, False, False)
    model.add_load_combo('Combo 1', {'Case 1': 1.0})
    model.analyze_linear()

    center = (1, 1) if element_type == 'Rect' else (0, 0)
    assert element.membrane(*center).flatten() == pytest.approx([0, 0, S], abs=1e-6)
    assert element.membrane(*center, local=False).flatten() == pytest.approx([-S, S, 0], abs=1e-6)


@pytest.mark.parametrize('element_type', ['Rect', 'Quad'])
def test_mesh_global_sz(element_type):
    """
    A wall in the global YZ plane, 2 tall (Z) by 3 long (Y), fixed at its base and pulled up by 5
    per unit length along its top edge. By statics SZ = 5/0.25 = 20 everywhere.
    """

    model = FEModel3D()
    model.add_material('Concrete', 2e7, 1e7, 0.0, 24)
    model.add_rectangle_mesh('Wall', 1, 2, 3, 0.25, 'Concrete', plane='YZ', element_type=element_type)
    wall = model.meshes['Wall']
    wall.generate()

    for node in model.nodes.values():
        if node.Z == pytest.approx(0):
            model.def_support(node.name, True, True, True, True, True, True)
        elif node.Z == pytest.approx(2):
            # End nodes take half the tributary length of interior nodes
            end = node.Y == pytest.approx(0) or node.Y == pytest.approx(3)
            model.add_node_load(node.name, 'FZ', 5*(0.5 if end else 1.0))

    model.add_load_combo('Combo 1', {'Case 1': 1.0})
    model.analyze_linear()

    assert wall.max_membrane('SZ') == pytest.approx(20, rel=1e-6)
    assert wall.min_membrane('SZ') == pytest.approx(20, rel=1e-6)
    assert wall.max_membrane('SX') == pytest.approx(0, abs=1e-6)
    assert wall.max_membrane('SY') == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize('element_type', ['Rect', 'Quad'])
def test_wall_z_contours_and_shear(element_type):
    """
    A wall in the global YZ plane, 2 tall (Z) by 3 long (Y), fixed at its base. Along its top edge
    it carries a moment of 5, a pull of 5, and in a second combination a push of 5 toward +X, all
    per unit length. By statics MZ = 5 and SZ = 5/0.25 = 20 everywhere, and QZ = -5 for the push,
    because local z points toward -X.
    """

    model = FEModel3D()
    model.add_material('Concrete', 2e7, 1e7, 0.0, 24)
    model.add_rectangle_mesh('Wall', 1, 2, 3, 0.25, 'Concrete', plane='YZ', element_type=element_type)
    wall = model.meshes['Wall']
    wall.generate()

    for node in model.nodes.values():
        if node.Z == pytest.approx(0):
            model.def_support(node.name, True, True, True, True, True, True)
        elif node.Z == pytest.approx(2):
            # End nodes take half the tributary length of interior nodes
            end = node.Y == pytest.approx(0) or node.Y == pytest.approx(3)
            load = 5*(0.5 if end else 1.0)
            model.add_node_load(node.name, 'MY', load, case='Edge')
            model.add_node_load(node.name, 'FZ', load, case='Edge')
            model.add_node_load(node.name, 'FX', load, case='Push')

    model.add_load_combo('Edge', {'Edge': 1.0})
    model.add_load_combo('Push', {'Push': 1.0})
    model.analyze_linear()

    for stress_type, combo_name, expected in [('MZ', 'Edge', 5), ('SZ', 'Edge', 20), ('QZ', 'Push', -5)]:
        _PrepContour(model, stress_type, combo_name)
        for node in model.nodes.values():
            assert node.contour == pytest.approx(expected, rel=1e-6)

    assert wall.max_shear('QZ', 'Push') == pytest.approx(-5, rel=1e-6)
    assert wall.min_shear('QZ', 'Push') == pytest.approx(-5, rel=1e-6)
