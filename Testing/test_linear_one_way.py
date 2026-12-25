import pytest
from Pynite import FEModel3D


def build_model():
    """A cantilever with springs at its tip that all resist movement both ways."""

    model = FEModel3D()
    model.add_material('Steel', 29000, 11200, 0.3, 0.001)
    model.add_section('Section', 10, 100, 100, 100)
    model.add_node('N1', 0, 0, 0)
    model.add_node('N2', 100, 0, 0)
    model.add_node('N3', 200, 0, 0)
    model.def_support('N1', True, True, True, True, True, True)
    model.def_support('N3', True, True, True, True, True, True)
    model.add_member('M1', 'N1', 'N2', 'Steel', 'Section')
    model.add_spring('S1', 'N2', 'N3', 10)
    model.def_support_spring('N2', 'DY', 10)
    model.add_node_load('N2', 'FY', -1)
    return model


def test_two_way_allowed():
    model = build_model()
    model.analyze_linear()
    assert model.nodes['N2'].DY['Combo 1'] < 0
    model.analyze_modal(num_modes=1)
    assert model.frequencies[0] > 0


@pytest.mark.parametrize('analysis', ['analyze_linear', 'analyze_modal'])
@pytest.mark.parametrize('add_one_way', [
    lambda model: model.add_member('M2', 'N2', 'N3', 'Steel', 'Section', tension_only=True),
    lambda model: model.add_member('M2', 'N2', 'N3', 'Steel', 'Section', comp_only=True),
    lambda model: model.add_spring('S2', 'N1', 'N2', 10, tension_only=True),
    lambda model: model.add_spring('S2', 'N1', 'N2', 10, comp_only=True),
    lambda model: model.def_support_spring('N2', 'DY', 10, '-'),
    lambda model: model.def_support_spring('N2', 'RZ', 10, '+'),
    lambda model: model.add_mat_foundation('MAT1', 10, 20, 20, 1, 'Steel', 1, origin=[0, -50, 0]),
], ids=['tension-only member', 'compression-only member', 'tension-only spring', 'compression-only spring', "'-' support spring", "'+' support spring", 'mat foundation'])
def test_one_way_rejected(add_one_way, analysis):
    model = build_model()
    add_one_way(model)
    with pytest.raises(ValueError, match=f'`{analysis}` cannot be used'):
        getattr(model, analysis)()
