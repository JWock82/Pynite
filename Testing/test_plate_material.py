"""Plates and quads must always analyze with their material's current properties.

Like `Member3D`, plates and quads hold a reference to their material rather than copies of its
properties. In a linear elastic model with Poisson's ratio held constant, displacement is inversely
proportional to E, so doubling E after the model is built must halve the displacements.
"""

import pytest

from Pynite import FEModel3D


def _cantilever_wall(element_type):
    """Build a 10 ft wide x 20 ft tall cantilevered wall with a 1000 kip shear at the top."""

    model = FEModel3D()

    # 4 ksi concrete (units: kip, ft)
    E = 57000*(4000)**0.5/1000*12**2
    nu = 0.17
    model.add_material('Concrete', E, E/(2*(1 + nu)), nu, 0.150)

    # Mesh the wall, fix its base, and spread the shear over the 11 nodes at the top
    model.add_rectangle_mesh('MSH1', 1, 10, 20, 1, 'Concrete', element_type=element_type)
    model.meshes['MSH1'].generate()
    for node in model.nodes.values():
        if node.Y == 0:
            model.def_support(node.name, True, True, True, True, True, True)
        elif node.Y == 20:
            model.add_node_load(node.name, 'FX', 1000/11)

    return model


def _max_DX(model):
    return max(node.DX['Combo 1'] for node in model.nodes.values())


@pytest.mark.parametrize('element_type', ['Quad', 'Rect'])
def test_material_change_after_meshing_is_used(element_type):
    """Editing a material after the elements exist changes the analysis results."""

    model = _cantilever_wall(element_type)
    model.analyze_linear()
    delta_1 = _max_DX(model)

    # Double the stiffness of the material the elements were created with
    model.materials['Concrete'].E *= 2
    model.analyze_linear()
    delta_2 = _max_DX(model)

    assert delta_2 == pytest.approx(delta_1/2, rel=1e-9)


@pytest.mark.parametrize('element_type', ['Quad', 'Rect'])
def test_material_reassignment_is_used(element_type):
    """Assigning a different material to the elements changes the analysis results."""

    model = _cantilever_wall(element_type)
    model.analyze_linear()
    delta_1 = _max_DX(model)

    # Reassign every element to a material twice as stiff, with the same Poisson's ratio
    E = 2*model.materials['Concrete'].E
    nu = model.materials['Concrete'].nu
    model.add_material('Stiff Concrete', E, E/(2*(1 + nu)), nu, 0.150)
    for element in model.meshes['MSH1'].elements.values():
        element.material = model.materials['Stiff Concrete']
    model.analyze_linear()
    delta_2 = _max_DX(model)

    assert delta_2 == pytest.approx(delta_1/2, rel=1e-9)


def test_shear_wall_region_material_change_is_used():
    """A material assigned to a shear wall region is used live, not copied at generation."""

    model = FEModel3D()
    E = 57000*(4000)**0.5/1000*12**2
    nu = 0.17
    model.add_material('Concrete', E, E/(2*(1 + nu)), nu, 0.150)
    model.add_material('Region', E, E/(2*(1 + nu)), nu, 0.150)

    # A solid wall whose full extents are reassigned to the 'Region' material
    model.add_shear_wall('W1', mesh_size=1, length=10, height=20, thickness=1,
                         material_name='Concrete', ky_mod=1, plane='XY')
    wall = model.shear_walls['W1']
    wall.asign_material('Region', 1)
    wall.add_support()
    wall.add_story('Roof', elevation=20)
    model.analyze_linear()
    k_1 = wall.stiffness('Roof')

    # Doubling E of the region's material must double the wall's stiffness
    model.materials['Region'].E *= 2
    model.analyze_linear()
    k_2 = wall.stiffness('Roof')

    assert k_2 == pytest.approx(2*k_1, rel=1e-9)
