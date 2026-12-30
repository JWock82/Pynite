"""
Pushover analysis tests.

Most of these reproduce published examples from McGuire, Gallagher & Ziemian, `Matrix Structural
Analysis, 2nd Edition` (Chapters 8, 10 and 12). Units are kips and inches. The frames are planar,
so each model restrains its out-of-plane degrees of freedom.

The text uses "first-order" for analyses on the undeformed geometry and "second-order" for
analyses that account for the deformed geometry (P-Delta effects). Second-order examples are run
with `P_Delta=True`.
"""

from math import isclose

import numpy as np
import pytest

from Pynite import Analysis
from Pynite.Analysis import _load_step_ratio, _yield_fraction
from Pynite.FEModel3D import FEModel3D
from Pynite.Section import PLASTIC_TOL
from Pynite.Section import Section, SteelSection

E = 29000  # ksi
G = 11200  # ksi


def _planar(model):
    """Restrains the out-of-plane degrees of freedom (DZ, RX, RY) at every node."""
    for node in model.nodes.values():
        model.def_support(node.name, node.support_DX, node.support_DY, True, True, True, node.support_RZ)


def _formed(results):
    """Returns the `(sub-member, end)` locations of the plastic hinges in the order they formed."""
    return [(e['member'], e['end']) for e in results['hinge_events'] if e['event'] == 'formed']


def _first_hinge_load_factor(results):
    return next(e['load_factor'] for e in results['hinge_events'] if e['event'] == 'formed')


def test_yield_fraction_example_12_5():
    """Example 12.5: fraction of a load step at which a force point reaches the yield surface."""

    def Phi(p, my, m):
        return p**2 + m**2 + 3.5*p**2*m**2

    tau = _yield_fraction(Phi, np.array([0.3, 0, 0.8]), np.array([0.05, 0, 0.1]))

    # The text stops iterating at four decimal places (Phi = 0.9999)
    assert abs(tau - 0.2163) < 5e-4


def _beam_column(section_class=SteelSection, P_Delta=False, P=350.0, factor=0.0025):
    """The beam-column of Examples 8.6 and 10.4: a W12x65 fixed at `a` and roller-supported at `c`,
    with a transverse load of 0.3P at `b` and an axial load P at `c`."""

    model = FEModel3D()
    model.add_material('A992', E, G, 0.3, 0, 50)
    model.sections['W12x65'] = section_class(model, 'W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'A992')
    model.add_node('a', 0, 0, 0)
    model.add_node('b', 96, 0, 0)
    model.add_node('c', 288, 0, 0)
    model.def_support('a', True, True, False, False, False, True)
    model.def_support('c', False, True, False, False, False, False)
    _planar(model)
    model.add_member('ab', 'a', 'b', 'A992', 'W12x65')
    model.add_member('bc', 'b', 'c', 'A992', 'W12x65')
    model.add_node_load('b', 'FY', -0.3*P, 'Push')
    model.add_node_load('c', 'FX', -P, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': factor})
    model.analyze_pushover(push_combo='Pushover', P_Delta=P_Delta, check_stability=False, log=False)
    return model, model.pushover_results('Primary')


class Eq10_5Section(SteelSection):
    """The yield surface used in Example 8.6, Equation 10.5: P/Py + 0.85M/Mp = 1, with M <= Mp.

    It uses the base class's numerical gradient, so this also tests `Section.G`.
    """

    def Phi(self, fx=0, my=0, mz=0):
        Py = self.material.fy*self.A
        Mp = self.material.fy*self.Zz
        return max(abs(fx)/Py + 0.85*abs(mz)/Mp, abs(mz)/Mp)

    def G(self, fx, my, mz):
        return Section.G(self, fx, my, mz)


def test_example_8_6():
    """Example 8.6: first-order inelastic analysis of a beam-column with the Equation 10.5 yield surface."""

    model, results = _beam_column(Eq10_5Section)

    assert results['status'] == 'mechanism'
    assert isclose(350*_first_hinge_load_factor(results), 259.3, rel_tol=0.001)
    assert isclose(350*results['load_factor'], 325.7, rel_tol=0.001)
    assert _formed(results)[0] == ('aba', 'i')

    # Moments at the hinges at `a` and `b` when the mechanism forms
    f_ab = model.members['ab'].sub_members['aba'].f_nonlin['Primary']
    f_bc = model.members['bc'].sub_members['bca'].f_nonlin['Primary']
    for M in (f_ab[5], f_ab[11], f_bc[5]):
        assert isclose(abs(M), 3752, rel_tol=0.001)

    # model.members['ab'].plot_moment('Mz', 'Primary')
    # model.members['bc'].plot_moment('Mz', 'Primary')


def test_example_10_4():
    """Example 10.4: first-order inelastic analysis of the Example 8.6 beam-column, using the
    yield surface of Equation 10.18."""

    model, results = _beam_column(SteelSection)

    assert results['status'] == 'mechanism'
    assert isclose(350*_first_hinge_load_factor(results), 259.7, rel_tol=0.002)
    assert isclose(350*results['load_factor'], 331, rel_tol=0.002)
    assert _formed(results)[0] == ('aba', 'i')


def test_example_10_4_second_order():
    """Example 10.4: second-order inelastic analysis of the Example 8.6 beam-column."""

    model, results = _beam_column(SteelSection, P_Delta=True)

    assert results['status'] == 'limit_point'
    assert isclose(350*results['load_factor'], 316, rel_tol=0.002)
    assert _formed(results)[0] == ('aba', 'i')


def _portal_frame():
    """The pinned-base portal frame of Examples 9.6 and 10.5."""

    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 36)
    model.add_steel_section('W10x45', 13.3, 53.4, 248, 1.51, 20.3, 54.9, 'Steel')
    model.add_steel_section('W27x84', 24.8, 106, 2850, 2.81, 33.2, 244, 'Steel')
    for name, x, y in (('a', 0, 0), ('f', 0, 144), ('b', 0, 288), ('c', 240, 288),
                       ('d', 720, 288), ('g', 720, 144), ('e', 720, 0)):
        model.add_node(name, x, y, 0)
    model.def_support('a', True, True, False, False, False, False)
    model.def_support('e', True, True, False, False, False, False)
    _planar(model)
    model.add_member('ab', 'a', 'b', 'Steel', 'W10x45')
    model.add_member('ed', 'e', 'd', 'Steel', 'W10x45')
    model.add_member('bc', 'b', 'c', 'Steel', 'W27x84')
    model.add_member('cd', 'c', 'd', 'Steel', 'W27x84')
    return model


def _example_10_5(P_Delta, **control):
    """The portal frame of Example 10.5 with its loads, analyzed by pushover. Any `control`
    keyword arguments are passed on to `analyze_pushover`."""

    model = _portal_frame()
    model.add_node_load('b', 'FX', 6, 'Push')
    model.add_node_load('c', 'FY', -60, 'Push')
    model.add_node_load('d', 'FY', -120, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': 0.005})
    model.analyze_pushover(push_combo='Pushover', P_Delta=P_Delta, check_stability=False, log=False, **control)
    return model, model.pushover_results('Primary')


def test_example_10_5():
    """Example 10.5: first-order inelastic analysis of a portal frame."""

    model, results = _example_10_5(P_Delta=False)

    assert results['status'] == 'mechanism'
    assert isclose(results['load_factor'], 0.972, abs_tol=0.002)

    # Hinges form first at `d` (top of the right column), then at `c` (under the load)
    assert _formed(results)[0] == ('edb', 'j')
    assert ('bca', 'j') in _formed(results)[1:]

    # Moments when the mechanism forms
    f_bc = model.members['bc'].sub_members['bca'].f_nonlin['Primary']
    f_cd = model.members['cd'].sub_members['cda'].f_nonlin['Primary']
    assert abs(f_bc[5]) < 30                         # at b: 14 in the text
    assert isclose(abs(f_bc[11]), 8783, rel_tol=0.002)  # at c
    assert isclose(abs(f_cd[11]), 1665, rel_tol=0.002)  # at d


def test_example_10_5_second_order():
    """Example 10.5: second-order inelastic analysis of a portal frame. The text notes that the
    hinges form at the same locations as in the first-order analysis, and that the P-Delta effect
    reduces the load carrying capacity by 12%."""

    model, results = _example_10_5(P_Delta=True)

    assert results['status'] == 'limit_point'
    assert isclose(results['load_factor'], 0.848, abs_tol=0.002)

    # Hinges form first at `d` (top of the right column), then at `c` (under the load)
    assert _formed(results)[0] == ('edb', 'j')
    assert ('bca', 'j') in _formed(results)[1:]

    # Moments at the limit load
    f_bc = model.members['bc'].sub_members['bca'].f_nonlin['Primary']
    f_cd = model.members['cd'].sub_members['cda'].f_nonlin['Primary']
    assert isclose(abs(f_bc[5]), 1831, rel_tol=0.01)    # at b
    assert isclose(abs(f_bc[11]), 8783, rel_tol=0.002)  # at c
    assert isclose(abs(f_cd[11]), 1720, rel_tol=0.002)  # at d


def test_example_10_5_displacement_control():
    """Example 10.5 under displacement control (pushing the top of the left column) must give
    the same collapse loads and hinge sequence as load control, first- and second-order."""

    for P_Delta, status, load_factor in ((False, 'mechanism', 0.972), (True, 'limit_point', 0.848)):
        model, results = _example_10_5(P_Delta, control='displacement', control_node='b',
                                       control_direction='DX', control_limit=20.0, control_increment=0.02)
        assert results['status'] == status, f'P_Delta={P_Delta}'
        assert isclose(results['load_factor'], load_factor, abs_tol=0.002), f'P_Delta={P_Delta}'
        assert _formed(results)[0] == ('edb', 'j'), f'P_Delta={P_Delta}'
        assert ('bca', 'j') in _formed(results)[1:], f'P_Delta={P_Delta}'


def _two_bay_frame(P_Delta, P=350.0):
    """The fixed-base, two-bay frame of Example 10.6 with its loads, analyzed by pushover."""

    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 36)
    model.add_steel_section('W10x45', 13.3, 53.4, 248, 1.51, 20.3, 54.9, 'Steel')
    model.add_steel_section('W27x84', 24.8, 106, 2850, 2.81, 33.2, 244, 'Steel')
    for name, x in (('a', 0), ('c', 240), ('e', 720)):
        model.add_node(name, x, 0, 0)
        model.add_node(name + 'm', x, 144, 0)
    model.add_node('b', 0, 288, 0)
    model.add_node('d', 240, 288, 0)
    model.add_node('f', 720, 288, 0)
    for name in 'ace':
        model.def_support(name, True, True, False, False, False, True)
    _planar(model)
    model.add_member('ab', 'a', 'b', 'Steel', 'W10x45')
    model.add_member('cd', 'c', 'd', 'Steel', 'W10x45')
    model.add_member('ef', 'e', 'f', 'Steel', 'W10x45')
    model.add_member('bd', 'b', 'd', 'Steel', 'W27x84')
    model.add_member('df', 'd', 'f', 'Steel', 'W27x84')
    model.add_node_load('b', 'FX', 0.1*P, 'Push')
    model.add_node_load('d', 'FY', -P, 'Push')
    model.add_node_load('f', 'FY', -0.5*P, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': 0.0025})
    model.analyze_pushover(push_combo='Pushover', P_Delta=P_Delta, check_stability=False, log=False)
    return model, model.pushover_results('Primary')


def test_example_10_6():
    """Example 10.6: first-order inelastic analysis of a fixed-base, two-bay frame."""

    model, results = _two_bay_frame(P_Delta=False)

    assert results['status'] == 'mechanism'
    assert isclose(350*results['load_factor'], 312, rel_tol=0.002)


def test_example_10_6_second_order():
    """Example 10.6: second-order inelastic analysis of a fixed-base, two-bay frame."""

    model, results = _two_bay_frame(P_Delta=True)

    assert results['status'] == 'limit_point'
    assert isclose(350*results['load_factor'], 270, rel_tol=0.01)


def test_example_10_7():
    """Example 10.7: second-order inelastic analysis of a frame with a gravity preload, pushed
    laterally by a load H."""

    H = 20.0
    model = FEModel3D()
    model.add_material('Col', E, G, 0.3, 0, 56.2)
    model.add_material('Bm', E, G, 0.3, 0, 38.6)
    model.add_steel_section('W5x18.5', 5.45, 9.32, 25.4, 0.3, 5.0, 11.4, 'Col')
    model.add_steel_section('S10x25.4', 7.38, 6.79, 122.1, 0.6, 2.5, 28.0, 'Bm')
    for name, x, y in (('a', 0, 0), ('am', 0, 52.5), ('b', 0, 105), ('e', 49, 105),
                       ('f', 130, 105), ('c', 179, 105), ('dm', 179, 52.5), ('d', 179, 0)):
        model.add_node(name, x, y, 0)
    model.def_support('a', True, True, False, False, False, True)
    model.def_support('d', True, True, False, False, False, True)
    _planar(model)
    model.add_member('ab', 'a', 'b', 'Col', 'W5x18.5')
    model.add_member('dc', 'd', 'c', 'Col', 'W5x18.5')
    model.add_member('be', 'b', 'e', 'Bm', 'S10x25.4')
    model.add_member('ef', 'e', 'f', 'Bm', 'S10x25.4')
    model.add_member('fc', 'f', 'c', 'Bm', 'S10x25.4')
    for name in 'ef':
        model.add_node_load(name, 'FY', -20, 'Grav')
    for name in 'bc':
        model.add_node_load(name, 'FY', -60, 'Grav')
    model.add_node_load('c', 'FX', H, 'Push')
    model.add_load_combo('Primary', {'Grav': 1})
    model.add_load_combo('Pushover', {'Push': 0.0025})
    model.analyze_pushover(push_combo='Pushover', P_Delta=True, check_stability=False, log=False)
    results = model.pushover_results('Primary')

    assert results['status'] == 'limit_point'
    assert isclose(H*results['load_factor'], 15.7, rel_tol=0.01)

    # Hinges form at `c`, then the base of column `dc`, then the base of column `ab`
    assert _formed(results)[:3] == [('dcb', 'j'), ('dca', 'i'), ('aba', 'i')]

    # Moments at the limit load
    f = {name: model.members[name].sub_members[name + 'a'].f_nonlin['Primary'] for name in ('ab', 'dc', 'be', 'ef', 'fc')}
    assert isclose(abs(f['fc'][11]), 546, rel_tol=0.02)   # c
    assert isclose(abs(f['be'][11]), 1078, rel_tol=0.02)  # e
    assert isclose(abs(f['ef'][11]), 674, rel_tol=0.02)   # f
    assert isclose(abs(f['ab'][5]), 564, rel_tol=0.02)    # a
    assert isclose(abs(f['dc'][5]), 546, rel_tol=0.02)    # d


def _gable_frame(P_Delta, LF=2.5):
    """The gable frame of Example 10.8 with its loads, analyzed by pushover.

    The text's results correspond to four elements per rafter, so each rafter has three
    intermediate nodes.
    """

    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 50)
    model.add_steel_section('W30x108', 31.7, 146, 4470, 4.99, 43.9, 346, 'Steel')
    for name, x, y in (('a', 0, 0), ('am', 0, 120), ('b', 0, 240), ('c', 600, 420),
                       ('d', 1200, 240), ('em', 1200, 120), ('e', 1200, 0)):
        model.add_node(name, x, y, 0)
    for k, x in enumerate((150, 300, 450)):
        model.add_node(f'bc{k}', x, 240 + 0.3*x, 0)
        model.add_node(f'cd{k}', 1200 - x, 240 + 0.3*x, 0)
    model.def_support('a', True, True, False, False, False, False)
    model.def_support('e', True, True, False, False, False, False)
    _planar(model)
    model.add_member('ab', 'a', 'b', 'Steel', 'W30x108')
    model.add_member('ed', 'e', 'd', 'Steel', 'W30x108')
    model.add_member('bc', 'b', 'c', 'Steel', 'W30x108')
    model.add_member('cd', 'c', 'd', 'Steel', 'W30x108')

    # 1.2 k/ft (0.1 k/in) on the horizontal projection is 0.1*cos(slope) per inch of rafter
    w = -0.1*np.cos(np.arctan(0.3))*LF
    for name in ('bc', 'cd'):
        model.add_member_dist_load(name, 'FY', w, w, case='Push')
    model.add_node_load('b', 'FX', 25*LF, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': 0.004})
    model.analyze_pushover(push_combo='Pushover', P_Delta=P_Delta, check_stability=False, log=False)
    return model, model.pushover_results('Primary')


def test_example_10_8():
    """Example 10.8: first-order inelastic analysis of a gable frame with distributed rafter loads."""

    model, results = _gable_frame(P_Delta=False)

    assert results['status'] == 'mechanism'
    assert isclose(2.5*results['load_factor'], 2.13, rel_tol=0.01)


def test_example_10_8_second_order():
    """Example 10.8: second-order inelastic analysis of a gable frame with distributed rafter loads."""

    model, results = _gable_frame(P_Delta=True)

    assert results['status'] == 'limit_point'
    assert isclose(2.5*results['load_factor'], 1.86, rel_tol=0.01)


def test_second_order_pushover_restores_node_coordinates():
    """A second-order pushover moves the nodes while it runs, but must leave the user's model
    geometry exactly as it was built."""

    model, results = _example_10_5(P_Delta=True)

    expected = {'a': (0, 0), 'f': (0, 144), 'b': (0, 288), 'c': (240, 288),
                'd': (720, 288), 'g': (720, 144), 'e': (720, 0)}
    for name, (X, Y) in expected.items():
        node = model.nodes[name]
        assert (node.X, node.Y, node.Z) == (X, Y, 0), name


def test_second_order_traces_use_original_geometry():
    """Traces are evaluated on the user's original geometry, so a trace taken at a member's full
    length still works while a second-order pushover has the nodes at their deformed positions."""

    model = _portal_frame()
    model.add_node_load('b', 'FX', 6, 'Push')
    model.add_node_load('c', 'FY', -60, 'Push')
    model.add_node_load('d', 'FY', -120, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': 0.005})

    # Member `cd` runs from x = 240 to x = 720, so it is 480 long
    traces = {'M_d': lambda combo_name: model.members['cd'].moment('Mz', x=480.0, combo_name=combo_name)}
    model.analyze_pushover(push_combo='Pushover', P_Delta=True, check_stability=False, log=False, traces=traces)

    assert model.pushover_results('Primary')['status'] == 'limit_point'
    trace = model._pushover_traces['Primary']['M_d']
    assert isclose(trace[-1], model.members['cd'].moment('Mz', x=480.0, combo_name='Primary'), rel_tol=1e-9)


def _cantilever(sign):
    """A W12x65 cantilever with a tip load of 1.5 times its plastic collapse load, Mp/L."""

    L = 120.0
    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 50)
    model.add_steel_section('W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Steel')
    model.add_node('A', 0, 0, 0)
    model.add_node('B', L, 0, 0)
    model.def_support('A', True, True, True, True, True, True)
    model.def_support('B', False, False, True, True, True, False)
    model.add_member('M', 'A', 'B', 'Steel', 'W12x65')
    Mp = 50*96.8
    model.add_node_load('B', 'FY', sign*1.5*Mp/L, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': 0.01})
    model.analyze_pushover(push_combo='Pushover', check_stability=False, log=False)
    return model, model.pushover_results('Primary'), Mp


def test_cantilever_mechanism_in_both_directions():
    """A single hinge at the fixed end is a mechanism, whichever way the moment acts."""

    for sign in (1, -1):
        model, results, Mp = _cantilever(sign)
        assert results['status'] == 'mechanism', f'sign {sign}'
        assert isclose(results['load_factor'], 1/1.5, rel_tol=0.001), f'sign {sign}'
        M = model.members['M'].sub_members['Ma'].f_nonlin['Primary'][5]
        assert isclose(abs(M), Mp, rel_tol=0.001), f'sign {sign}'


def test_hinge_unloads_elastically():
    """A cantilever is preloaded to its plastic moment, then pushed back the other way. The hinge at
    its base must unload elastically: the solver sees that the hinge would otherwise deform
    plastically backward (a negative `lambda`) and treats it as elastic, so the base moment and tip
    deflection follow the elastic solution."""

    L, Iz, Mp = 120.0, 533, 50*96.8
    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 50)
    model.add_steel_section('W12x65', 19.1, 174, Iz, 2.18, 44.1, 96.8, 'Steel')
    model.add_node('A', 0, 0, 0)
    model.add_node('B', L, 0, 0)
    model.def_support('A', True, True, True, True, True, True)
    model.def_support('B', False, False, True, True, True, False)
    model.add_member('M', 'A', 'B', 'Steel', 'W12x65')
    model.add_node_load('B', 'FY', 0.9995*Mp/L, 'D')  # Phi = 0.999 at the base: a hinge from the start
    model.add_node_load('B', 'FY', -0.5*Mp/L, 'Push')
    model.add_load_combo('Primary', {'D': 1})
    model.add_load_combo('Pushover', {'Push': 0.1})
    with pytest.warns(UserWarning, match='yields'):
        model.analyze_pushover(push_combo='Pushover', check_stability=False, log=False)
    results = model.pushover_results('Primary')

    assert results['status'] == 'completed'
    assert [e['event'] for e in results['hinge_events']] == ['unloaded']
    M = model.members['M'].sub_members['Ma'].f_nonlin['Primary'][5]
    assert isclose(abs(M), (0.9995 - 0.5)*Mp, rel_tol=1e-6)
    assert isclose(model.nodes['B'].DY['Primary'], (0.9995 - 0.5)*Mp/L*L**3/(3*E*Iz), rel_tol=1e-6)


def test_unloading_hinge_stays_inside_yield_surface():
    """A hinge treated as unloading (elastic) must not be pushed back out through its yield surface.

    With several hinges, treating one as elastic changes how load redistributes, and the re-solved
    step can push that end outward instead of unloading it. A fixed-base portal frame is pushed
    until three hinges form, then loaded in a different pattern for one step (pushover analysis
    itself only loads proportionally, so the second stage drives the solver's step directly)."""

    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 36)
    model.add_steel_section('W10x45', 13.3, 53.4, 248, 1.51, 20.3, 54.9, 'Steel')
    model.add_steel_section('W27x84', 24.8, 106, 2850, 2.81, 33.2, 244, 'Steel')
    for name, x, y in (('a', 0, 0), ('am', 0, 72), ('b', 0, 144), ('m', 240, 144),
                       ('d', 480, 144), ('cm', 480, 72), ('c', 480, 0)):
        model.add_node(name, x, y, 0)
    model.def_support('a', True, True, False, False, False, True)
    model.def_support('c', True, True, False, False, False, True)
    _planar(model)
    model.add_member('ab', 'a', 'b', 'Steel', 'W10x45')
    model.add_member('cd', 'c', 'd', 'Steel', 'W10x45')
    model.add_member('bd', 'b', 'd', 'Steel', 'W27x84')

    # Stage 1: push until hinges form at the right column's base and top and at midspan
    model.add_node_load('b', 'FX', 40, 'PushA')
    model.add_node_load('m', 'FY', -200, 'PushA')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'PushA': 0.01})
    model.analyze_pushover(push_combo='Pushover', check_stability=False, log=False,
                           control_node='b', control_direction='DX', control_limit=1.0)
    assert len(Analysis._plastic_hinges(model, 'Primary')) == 4  # 3 locations; midspan counts twice

    # Stage 2: one step of a different load pattern
    for node, direction, P in (('b', 'FX', 33), ('d', 'FX', 5), ('m', 'FY', 16), ('b', 'FY', -32),
                               ('d', 'FY', 55), ('am', 'FX', 61), ('cm', 'FX', -32)):
        model.add_node_load(node, direction, P, 'PushB')
    model.add_load_combo('StepB', {'PushB': 0.05})
    for member in model.members.values():
        member.active['StepB'] = True
    model.solution = 'Pushover'  # adding loads clears the solution type
    D1_indices, D2_indices, D2 = Analysis._partition_D(model)
    P1 = Analysis._partition(model, model.P('StepB'), D1_indices, D2_indices)[0]
    FER1 = Analysis._partition(model, model.FER('StepB'), D1_indices, D2_indices)[0]
    Analysis._pushover_step(model, 'Primary', 'StepB', 1, P1, FER1, D1_indices, D2_indices, D2,
                            log=False, check_stability=False, tol=0.01)

    for sub_member in Analysis._sub_members(model):
        for end in ('i', 'j'):
            Phi = sub_member.section.Phi(*sub_member._end_forces_nonlin('Primary', end))
            assert Phi <= 1 + PLASTIC_TOL, f'{sub_member.name} {end}-end: Phi = {Phi:.4f}'


def _elastic_cantilever():
    """An elastic cantilever (very high yield stress) with a tip load of 10 kips to push."""

    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 1e9)
    model.add_steel_section('W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Steel')
    model.add_node('A', 0, 0, 0)
    model.add_node('B', 120, 0, 0)
    model.def_support('A', True, True, True, True, True, True)
    model.def_support('B', False, False, True, True, True, False)
    model.add_member('M', 'A', 'B', 'Steel', 'W12x65')
    model.add_node_load('B', 'FY', 10, 'Push')
    model.add_load_combo('Primary', {})
    model.add_load_combo('Pushover', {'Push': 0.1})
    return model


def test_displacement_control_elastic_cantilever():
    """Displacement control drives the tip of an elastic cantilever to its target, and the load
    factor is the one that produces that deflection: Delta = (load factor)(10)L^3/(3EI)."""

    model = _elastic_cantilever()
    model.analyze_pushover(push_combo='Pushover', check_stability=False, log=False, control='displacement',
                           control_node='B', control_direction='DY', control_limit=0.5, control_increment=0.1)
    results = model.pushover_results('Primary')

    assert results['status'] == 'target_displacement_reached'
    assert isclose(model.nodes['B'].DY['Primary'], 0.5, rel_tol=1e-9)
    assert isclose(results['load_factor'], 3*E*533*0.5/(10*120**3), rel_tol=1e-6)


def test_displacement_control_input_checks():
    """Displacement control needs a positive increment, and a control degree of freedom that is
    free to move."""

    with pytest.raises(ValueError, match='control_increment'):
        _elastic_cantilever().analyze_pushover(push_combo='Pushover', control='displacement', control_node='B',
                                               control_direction='DY', control_limit=0.5)
    with pytest.raises(ValueError, match='supported'):
        _elastic_cantilever().analyze_pushover(push_combo='Pushover', control='displacement', control_node='B',
                                               control_direction='DZ', control_limit=0.5, control_increment=0.1)


def test_enforced_displacement_is_not_reapplied():
    """An enforced support displacement in the primary combination is applied once, not once per
    pushover step."""

    model = FEModel3D()
    model.add_material('Steel', E, G, 0.3, 0, 50)
    model.add_steel_section('W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Steel')
    model.add_node('A', 0, 0, 0)
    model.add_node('B', 240, 0, 0)
    model.def_support('A', True, True, True, True, True, True)
    model.def_support('B', False, True, True, True, False, False)
    model.add_member('M', 'A', 'B', 'Steel', 'W12x65')
    model.def_node_disp('B', 'DY', -0.05)
    model.add_node_load('B', 'FX', 1, 'Push')
    model.add_load_combo('Primary', {'D': 1})
    model.add_load_combo('Pushover', {'Push': 0.1})
    model.analyze_pushover(push_combo='Pushover', check_stability=False, log=False)

    assert isclose(model.nodes['B'].DY['Primary'], -0.05, rel_tol=1e-6)


def test_elastic_P_Delta_pushover_matches_P_Delta_analysis():
    """With a gravity preload and an elastic column, a P-Delta pushover should give the same sway
    as Pynite's static P-Delta analysis."""

    def column():
        model = FEModel3D()
        model.add_material('Steel', E, G, 0.3, 0, 1e9)  # High yield stress to stay elastic
        model.add_steel_section('W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Steel')
        model.add_node('A', 0, 0, 0)
        model.add_node('B', 0, 240, 0)
        model.def_support('A', True, True, True, True, True, True)
        model.def_support('B', False, False, True, True, True, False)
        model.add_member('C', 'A', 'B', 'Steel', 'W12x65')
        model.add_node_load('B', 'FY', -400, 'D')
        return model

    pushover = column()
    pushover.add_node_load('B', 'FX', 5, 'Push')
    pushover.add_load_combo('Primary', {'D': 1})
    pushover.add_load_combo('Pushover', {'Push': 0.1})
    pushover.analyze_pushover(push_combo='Pushover', P_Delta=True, check_stability=False, log=False)

    static = column()
    static.add_node_load('B', 'FX', 5, 'D')
    static.add_load_combo('Combo 1', {'D': 1})
    static.analyze_PDelta(check_stability=False)

    assert isclose(pushover.nodes['B'].DX['Primary'], static.nodes['B'].DX['Combo 1'], rel_tol=0.001)


def test_model_can_be_reanalyzed_after_pushover():
    """A pushover leaves the model flagged with a 'Pushover' solution. Later analyses of the same
    model must not read the pushover's member force history: a P-Delta analysis, and a second
    P-Delta pushover, should both run, and the second pushover should repeat the first."""

    model, first = _beam_column(SteelSection, P_Delta=True)
    first = dict(first)

    model.analyze_PDelta(check_stability=False)
    assert model.solution == 'P-Delta'

    model.analyze_pushover(push_combo='Pushover', P_Delta=True, check_stability=False, log=False)
    second = model.pushover_results('Primary')

    assert second['status'] == first['status']
    assert isclose(second['load_factor'], first['load_factor'], rel_tol=1e-9)


def test_load_step_ratio_detects_yield_overshoot():
    """A step that starts below yield but crosses the surface should cut back before it is accepted."""

    class DummySubMember:
        def __init__(self, section, force, delta_force):
            self.name = 'M1a'
            self.section = section
            self.f_nonlin = {'Primary': np.zeros((12, 1), dtype=float)}
            self.df_nonlin = {'Primary': np.zeros((12, 1), dtype=float)}
            self.f_nonlin['Primary'][0, 0] = force
            self.df_nonlin['Primary'][0, 0] = delta_force

    class DummyMember:
        def __init__(self, sub_member):
            self.sub_members = {'M1a': sub_member}

    model = FEModel3D()
    model.add_material('Steel', 29000, 11200, 0.3, 0.490/12**3, 50)
    section = SteelSection(model, 'S1', 10.0, 200.0, 300.0, 1.0, 100.0, 150.0, 'Steel')

    Py = section.material.fy * section.A
    force = 0.5 * Py
    delta_force = 0.75 * Py
    model.members = {'M1': DummyMember(DummySubMember(section, force, delta_force))}

    tau = _load_step_ratio(model, 'Primary')

    assert 0.0 < tau < 1.0
    assert 0.60 < tau < 0.75

if __name__ == '__main__':
    test_example_8_6()