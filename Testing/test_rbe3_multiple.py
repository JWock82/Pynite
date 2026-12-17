# -*- coding: utf-8 -*-

import unittest

import numpy as np

from Pynite import FEModel3D

# Shared model properties, same as in test_rbe3.py
E = 2.0e9
A = 0.1*0.1
I = 1/12 * 0.1 * 0.1**3
TIP_STIFFNESS = 3 * E * I  # Cantilever tip stiffness 3EI/L³ with L=1


def add_three_cantilevers(model, offset=(0, 0, 0), prefix=''):
    """
    Adds the model from test_rbe3_distributes_equal_on_three_cantilevers_centered to `model`:
    Three unit-length cantilevers with tips N2, N3, N6, tied together by an RBE3 to the node 'mid' at their centroid.
    A vertical load of 3P on 'mid' puts P on each tip. Node and element names get `prefix` so the model can be added twice.
    """
    ox, oy, oz = offset
    p = prefix

    if 'Steel' not in model.materials:
        model.add_material('Steel', E, 8e7, 0.3, 0.0)
        model.add_section('Sec', A, I, I, I)

    model.add_node(p + 'N1', 0 + ox,  0 + oy, oz)
    model.add_node(p + 'N2', 1 + ox,  0 + oy, oz)
    model.add_node(p + 'N3', 3 + ox,  0 + oy, oz)
    model.add_node(p + 'N4', 4 + ox,  0 + oy, oz)
    model.add_node(p + 'N5', 2 + ox, -2 + oy, oz)
    model.add_node(p + 'N6', 2 + ox, -1 + oy, oz)
    model.add_node(p + 'mid', 2 + ox, -1/3 + oy, oz)  # Centroid of N2, N3, N6

    for n in ('N1', 'N4', 'N5'):
        model.def_support(p + n, *([True]*6))

    model.add_member(p + 'M1', p + 'N1', p + 'N2', 'Steel', 'Sec')
    model.add_member(p + 'M2', p + 'N4', p + 'N3', 'Steel', 'Sec')
    model.add_member(p + 'M3', p + 'N5', p + 'N6', 'Steel', 'Sec')

    model.add_rbe3(p + 'RBE3', p + 'mid', [p + 'N2', p + 'N3', p + 'N6'])


class Test_RBE3_Multiple(unittest.TestCase):
    """
    A single RBE3 distributes load exactly (to ~1e-8), independent of stiffness, member length, distance from
    the origin and solver. These tests cover models with more than one RBE3, where that stops being true.
    """

    def _assert_tips_carry(self, model, expected_tip_load, prefix=''):
        """Each cantilever tip must deflect P/k, i.e. carry exactly its share of the load."""
        tip_dz = np.array([model.nodes[prefix + n].DZ['Combo 1'] for n in ('N2', 'N3', 'N6')])
        np.testing.assert_allclose(tip_dz, expected_tip_load / TIP_STIFFNESS, rtol=1e-6,
                                   err_msg=f'Tip deflections of cluster "{prefix}" relative to P/k: '
                                           f'{tip_dz / (expected_tip_load / TIP_STIFFNESS)}')

    def _assert_vertical_equilibrium(self, model, applied_fz):
        """The vertical reactions must balance the applied vertical load."""
        reaction_fz = sum(node.RxnFZ['Combo 1'] for node in model.nodes.values())
        self.assertAlmostEqual(1.0, -reaction_fz / applied_fz, places=6,
                               msg=f'Sum of FZ reactions {reaction_fz} does not balance applied FZ {applied_fz}')

    def test_passive_rbe3_on_shared_nodes_does_not_change_distribution(self):
        """
        Two RBE3s on the same three cantilever tips, with reference nodes 'mid' and 'mid2' at the same centroid.
        Only 'mid' is loaded. An RBE3 adds no stiffness, so the unloaded second RBE3 must not change anything:
        each tip still carries exactly P and the supports react exactly 3P.

        Currently the tips get unequal loads, the result changes between the sparse and dense solvers and
        with E, and the reactions don't balance the applied load (off by up to ~5e-4).
        """
        for sparse in (True, False):
            with self.subTest(sparse=sparse):
                model = FEModel3D()
                add_three_cantilevers(model)

                # Second, passive RBE3 on the same independent nodes
                model.add_node('mid2', 2, -1/3, 0)
                model.add_rbe3('RBE3b', 'mid2', ['N2', 'N3', 'N6'])

                P = -1000
                model.add_node_load('mid', 'FZ', 3*P)

                model.analyze(sparse=sparse)

                self._assert_vertical_equilibrium(model, 3*P)
                self._assert_tips_carry(model, P)

    def test_chained_rbe3_reference_node_as_independent_node(self):
        """
        Two copies of the three-cantilever model, 10 apart in X, each with its own RBE3 to 'a_mid' / 'b_mid'.
        A third RBE3 ties 'a_mid' and 'b_mid' (reference nodes of the first two) to 'top', midway between them.
        A load of 6P on 'top' splits 3P / 3P to the two clusters, then P to each of the six tips.

        Currently one cluster gets a different load than the other with the sparse solver, the result changes
        with the dense solver, and the reactions don't balance the applied load.
        """
        for sparse in (True, False):
            with self.subTest(sparse=sparse):
                model = FEModel3D()
                add_three_cantilevers(model, prefix='a_')
                add_three_cantilevers(model, offset=(10, 0, 0), prefix='b_')

                # Chain RBE3: two collinear independent nodes, so don't couple rotations and hold the rotations
                # at 'top', like test_rbe3_distributes_equal_on_two_cantilevers_rot_false does
                model.add_node('top', 7, -1/3, 0)
                model.def_support('top', False, False, False, True, True, True)
                model.add_rbe3('chain', 'top', ['a_mid', 'b_mid'], False)

                P = -1000
                model.add_node_load('top', 'FZ', 6*P)

                model.analyze(sparse=sparse)

                self._assert_vertical_equilibrium(model, 6*P)
                self._assert_tips_carry(model, P, prefix='a_')
                self._assert_tips_carry(model, P, prefix='b_')


if __name__ == '__main__':
    unittest.main()
