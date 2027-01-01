import pytest

from Pynite import FEModel3D


def _wall(element_type, sign=1):
    """
    A wall in the global YZ plane, 2 tall (Z) by 3 long (Y), fixed at its base with a uniform
    moment of 5 per unit length along its top edge. By statics MZ = 5*sign everywhere.
    """

    model = FEModel3D()
    model.add_material('Concrete', 2e7, 1e7, 0.0, 24)
    model.add_rectangle_mesh('Wall', 1, 2, 3, 0.25, 'Concrete', plane='YZ', element_type=element_type)
    model.meshes['Wall'].generate()

    for node in model.nodes.values():
        if node.Z == pytest.approx(0):
            model.def_support(node.name, True, True, True, True, True, True)
        elif node.Z == pytest.approx(2):
            # End nodes take half the tributary length of interior nodes
            end = node.Y == pytest.approx(0) or node.Y == pytest.approx(3)
            model.add_node_load(node.name, 'MY', sign*5*(0.5 if end else 1.0))

    model.add_load_combo('Combo 1', {'Case 1': 1.0})
    model.analyze_linear()
    return model.meshes['Wall']


@pytest.mark.parametrize('sign', [1, -1])
def test_quad_mesh_global_mz(sign):
    wall = _wall('Quad', sign)
    assert wall.max_moment('MZ') == pytest.approx(5*sign, rel=1e-6)
    assert wall.min_moment('MZ') == pytest.approx(5*sign, rel=1e-6)
    assert wall.max_moment('MX') == pytest.approx(0, abs=1e-6)
    assert wall.max_moment('MY') == pytest.approx(0, abs=1e-6)


def test_rect_mesh_global_mz_is_rejected():
    wall = _wall('Rect')
    with pytest.raises(NotImplementedError):
        wall.max_moment('MZ')
    with pytest.raises(NotImplementedError):
        wall.min_moment('MZ')
