import numpy as np
import pytest

from Pynite import FEModel3D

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
    assert membrane == pytest.approx(N/t*np.array([xx[0, 0], xx[1, 1], xx[0, 1]]), abs=1e-6)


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
