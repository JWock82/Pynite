"""Tests for renaming model objects without overwriting existing names."""

import pytest

from Pynite import FEModel3D


@pytest.mark.parametrize('kind, prefix', [
    ('nodes', 'N'), ('springs', 'S'), ('members', 'M'),
    ('plates', 'P'), ('quads', 'Q'),
])
def test_rename_preserves_objects_with_overlapping_names(kind, prefix):
    model = FEModel3D()
    model.add_material('Material', 1000, 400, 0.25, 1)
    model.add_section('Section', 1, 1, 1, 1)
    if kind == 'nodes':
        model.add_node('N2', 0, 0, 0)
        model.add_node('N1', 1, 0, 0)
    else:
        for name, x, y in [('A', 0, 0), ('B', 1, 0), ('C', 1, 1), ('D', 0, 1)]:
            model.add_node(name, x, y, 0)
        for name in (prefix + '2', prefix + '1'):
            if kind == 'springs':
                model.add_spring(name, 'A', 'B', 100)
            elif kind == 'members':
                model.add_member(name, 'A', 'B', 'Material', 'Section')
            elif kind == 'plates':
                model.add_plate(name, 'A', 'B', 'C', 'D', 0.1, 'Material')
            else:
                model.add_quad(name, 'A', 'B', 'C', 'D', 0.1, 'Material')
    objects = getattr(model, kind)
    originals = list(objects.values())

    model.rename()
    assert list(objects) == [prefix + '1', prefix + '2']
    assert list(objects.values()) == originals
    assert [obj.name for obj in originals] == list(objects)
    model.rename()
    assert list(objects.values()) == originals
    assert [obj.name for obj in originals] == list(objects)


def test_renamed_spring_model_still_solves():
    model = FEModel3D()
    model.add_node('N2', 0, 0, 0)
    model.add_node('N1', 1, 0, 0)
    model.add_spring('S2', 'N2', 'N1', 100)
    model.def_support('N2', True, True, True, True, True, True)
    model.def_support('N1', False, True, True, True, True, True)
    model.add_node_load('N1', 'FX', 10)

    model.rename()
    model.analyze_linear()
    assert model.nodes['N2'].DX['Combo 1'] == pytest.approx(0.1)
    assert model.nodes['N1'].RxnFX['Combo 1'] == pytest.approx(-10)


def test_delete_mesh_after_rename_removes_the_whole_mesh():
    # Two separate 1 x 2 meshes of two quads each. Deleting the first leaves a gap in the quad
    # numbering, which `rename` closes, so the second mesh's quads all change name.
    model = FEModel3D()
    model.add_material("Concrete", 518400.0, 216000.0, 0.17, 0.15)
    for name, x in (("MSH1", 0.0), ("MSH2", 10.0)):
        model.add_rectangle_mesh(name, 1.0, 1.0, 2.0, 1.0, "Concrete", origin=[x, 0.0, 0.0])
        model.meshes[name].generate()
    model.delete_mesh("MSH1")

    model.rename()
    model.delete_mesh("MSH2")

    # Nothing was built outside the two meshes, so the model must be empty
    assert len(model.quads) == 0
    assert len(model.nodes) == 0


def test_rename_drops_deleted_mesh_objects_before_their_names_are_reused():
    # Three separate 1 x 2 meshes of two quads each. Deleting the last node of MSH1 removes its
    # second quad from the model, and `rename` then hands that quad's name to one of MSH2's.
    model = FEModel3D()
    model.add_material("Concrete", 518400.0, 216000.0, 0.17, 0.15)
    for name, x in (("MSH1", 0.0), ("MSH2", 10.0)):
        model.add_rectangle_mesh(name, 1.0, 1.0, 2.0, 1.0, "Concrete", origin=[x, 0.0, 0.0])
        model.meshes[name].generate()
    model.delete_node(list(model.meshes["MSH1"].nodes)[-1])

    model.rename()
    model.delete_mesh("MSH1")

    # Only MSH2 is left, with both of its quads and all six of its nodes
    assert len(model.quads) == 2
    assert len(model.nodes) == 6
