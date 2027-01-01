# Tests for detection of global instability (a singular stiffness matrix).
#
# These cover GitHub issues #255 ("No error is thrown on unstable model in some scenarios") and
# #275 ("Model produces results when unstable with a hinge"), where a globally unstable model
# (a mechanism or a structure with insufficient supports) was silently solved and returned
# erroneous reactions/displacements instead of raising. The nodal stability check only catches
# degrees of freedom with zero diagonal stiffness; these models are globally rank-deficient while
# every diagonal term is non-zero.

from contextlib import redirect_stdout
from io import StringIO
import time
import unittest
from unittest.mock import patch

import numpy as np
from Pynite import FEModel3D
from Pynite import Analysis


class TestInstabilityDetection(unittest.TestCase):
    """Globally unstable models must raise, while stable models must still solve."""

    def test_hinge_mechanism_raises_sparse(self):
        # Issue #275: a two-span beam joined by an internal hinge with no support at the hinge is a
        # mechanism. Both the dense and sparse solvers previously returned erroneous finite results.
        model = self._hinge_mechanism()
        with self.assertRaises(Exception):
            model.analyze(sparse=True, check_statics=False)

    def test_hinge_mechanism_raises_dense(self):
        model = self._hinge_mechanism()
        with self.assertRaises(Exception):
            model.analyze(sparse=False, check_statics=False)

    def test_hinge_mechanism_raises_linear(self):
        # `analyze_linear` factorizes K11 once and reuses it for every load combination (#364);
        # a mechanism must still raise on both solver paths.
        for sparse in (True, False):
            with self.subTest(sparse=sparse):
                model = self._hinge_mechanism()
                with self.assertRaises(Exception):
                    model.analyze_linear(sparse=sparse, check_statics=False)

    def test_unsupported_member_raises(self):
        # Issue #255, scenario 1: a single member with no supports (six rigid body modes).
        for sparse in (True, False):
            model = FEModel3D()
            model.add_node('N1', 0, 0, 0)
            model.add_node('N2', 0, 1, 0)
            model.add_material('Steel', 29000, 11400, 0.5, 490 / 1000 / 12**3)
            model.add_section('Section', 10, 100, 150, 250)
            model.add_member('M1', 'N1', 'N2', 'Steel', 'Section')
            with self.assertRaises(Exception):
                model.analyze(sparse=sparse, check_statics=False)

    def test_unsupported_frame_raises(self):
        # Issue #255, scenario 2: an unsupported frame loaded in-plane. The sparse solver previously
        # returned finite-but-meaningless displacements with no warning at all.
        for sparse in (True, False):
            model = FEModel3D()
            model.add_node('N1', 0, 0, 0)
            model.add_node('N2', 0, 144, 0)
            model.add_node('N3', 180, 144, 0)
            model.add_node('N4', 180, 0, 0)
            model.add_material('Steel', 29000, 11400, 0.5, 490 / 1000 / 12**3)
            model.add_section('Section', 10, 100, 150, 250)
            model.add_section('Section2', 15, 100, 250, 250)
            model.add_member('M1', 'N1', 'N2', 'Steel', 'Section')
            model.add_member('M2', 'N4', 'N3', 'Steel', 'Section')
            model.add_member('M3', 'N2', 'N3', 'Steel', 'Section2')
            model.add_node_load('N2', 'FX', 50)
            with self.assertRaises(Exception):
                model.analyze(sparse=sparse, check_statics=False)

    def test_stable_model_still_solves(self):
        # A stable propped cantilever must analyze normally and give the correct reaction (the fixed
        # end of a propped cantilever under a uniform load w over length L carries 5*w*L/8).
        for sparse in (True, False):
            model = self._propped_cantilever()
            model.analyze(sparse=sparse, check_statics=False)
            self.assertAlmostEqual(model.nodes['n1'].RxnFY['Combo 1'], 6.25, places=4)

    def test_check_stability_false_skips_check(self):
        # With ``check_stability=False`` the stability check is bypassed (the historical fast path),
        # so an unstable model does not raise from the stability check.
        model = self._hinge_mechanism()
        try:
            model.analyze(sparse=True, check_stability=False, check_statics=False)
        except Exception:
            # It is acceptable for the bare solver to fail on its own, but it must NOT be blocked by
            # our stability check. Re-running the stable model with the flag off must succeed.
            pass
        stable = self._propped_cantilever()
        stable.analyze(sparse=True, check_stability=False, check_statics=False)
        self.assertAlmostEqual(stable.nodes['n1'].RxnFY['Combo 1'], 6.25, places=4)

    def test_zero_rhs_nonzero_solution_is_unstable(self):
        # In the homogeneous-load case the stable solution is uniquely zero. A nonzero solution from
        # the solver indicates a singular system and should be treated as unstable.
        K11 = np.eye(2)
        rhs = np.zeros((2, 1))
        with patch('Pynite.Analysis.solve', return_value=np.array([[1.0], [0.0]])):
            with self.assertRaises(Exception):
                Analysis._solve_unknown_disp(K11, rhs, sparse=False, check_stability=True)

    @staticmethod
    def _hinge_mechanism():
        model = FEModel3D()
        model.add_section('W10x33', 0.006264504, 0.000015234, 0.0000712, 0.000000241)
        model.add_material('steel', 200000000, 77000000, 0.3, 77)
        model.add_node('n1', 0, 0, 0)
        model.add_node('n2', 1, 0, 0)
        model.add_node('n3', 2, 0, 0)
        model.add_member('m1', 'n1', 'n2', 'steel', 'W10x33')
        model.add_member('m2', 'n2', 'n3', 'steel', 'W10x33')
        model.def_support('n1', 1, 1, 1, 1, 1, 0)
        model.def_support('n3', 0, 1, 1, 1, 1, 0)
        model.add_member_dist_load('m1', 'Fy', 10, 10)
        model.add_member_dist_load('m2', 'Fy', 10, 10)
        model.def_releases('m2', Rzi=True)
        return model

    @staticmethod
    def _propped_cantilever():
        model = FEModel3D()
        model.add_node('n1', 0, 0, 0)
        model.add_node('n2', 10, 0, 0)
        model.add_material('steel', 29000, 11200, 0.3, 0.284)
        model.add_section('S', 10, 100, 150, 250)
        model.add_member('m', 'n1', 'n2', 'steel', 'S')
        model.def_support('n1', 1, 1, 1, 1, 1, 1)
        model.def_support('n2', 0, 1, 1, 0, 0, 0)
        model.add_member_dist_load('m', 'Fy', -1, -1)
        return model


class TestNodalStability(unittest.TestCase):
    """Nodal stability checks must report unsupported zero-stiffness DOFs and scale linearly."""

    def test_reports_only_unsupported_zero_diagonal_dofs(self):
        # A real cantilever paired with an isolated node supported in DX, DZ, and RY leaves only
        # DY, RX, and RZ unsupported with zero diagonal stiffness.
        for sparse in (True, False):
            with self.subTest(sparse=sparse):
                # Build the model through the public API
                model = FEModel3D()
                model.add_node('n1', 0, 0, 0)
                model.add_node('n2', 10, 0, 0)
                model.add_node('free', 20, 0, 0)
                model.add_material('steel', 29000, 11200, 0.3, 0.284)
                model.add_section('S', 10, 100, 150, 250)
                model.add_member('m', 'n1', 'n2', 'steel', 'S')
                model.def_support('n1', True, True, True, True, True, True)
                model.def_support('free', True, False, True, False, True, False)
                model.add_load_combo('Combo 1', {'Case 1': 1.0})

                # Number nodes and assemble Ke without running the check during assembly
                Analysis._prepare_model(model)
                K = model.Ke('Combo 1', log=False, check_stability=False, sparse=sparse)
                if sparse:
                    K = K.tocsr()

                # Capture console output while running `_check_stability`
                buffer = StringIO()
                with redirect_stdout(buffer):
                    with self.assertRaisesRegex(Exception, r'Unstable node\(s\)\.'):
                        Analysis._check_stability(model, K)

                # Confirm only the three unsupported DOFs are reported, in DOF order
                expected = (
                    '* Nodal instability detected: node free is unstable for translation in the global Y direction.\n'
                    '* Nodal instability detected: node free is unstable for rotation about the global X axis.\n'
                    '* Nodal instability detected: node free is unstable for rotation about the global Z axis.\n'
                )
                self.assertEqual(buffer.getvalue(), expected)

    def test_unsupported_node_reports_all_six_dofs(self):
        # A single unsupported node has zero diagonal stiffness in all six degrees of freedom.
        for sparse in (True, False):
            with self.subTest(sparse=sparse):
                # Build a one-node unsupported model through the public API
                model = FEModel3D()
                model.add_node('free', 0, 0, 0)
                model.add_load_combo('Combo 1', {'Case 1': 1.0})

                # Number the node and assemble the 6x6 zero stiffness matrix
                Analysis._prepare_model(model)
                K = model.Ke('Combo 1', log=False, check_stability=False, sparse=sparse)
                if sparse:
                    K = K.tocsr()

                # Capture console output while running `_check_stability`
                buffer = StringIO()
                with redirect_stdout(buffer):
                    with self.assertRaisesRegex(Exception, r'Unstable node\(s\)\.'):
                        Analysis._check_stability(model, K)

                # Confirm all six DOFs are reported in global DOF order
                expected = (
                    '* Nodal instability detected: node free is unstable for translation in the global X direction.\n'
                    '* Nodal instability detected: node free is unstable for translation in the global Y direction.\n'
                    '* Nodal instability detected: node free is unstable for translation in the global Z direction.\n'
                    '* Nodal instability detected: node free is unstable for rotation about the global X axis.\n'
                    '* Nodal instability detected: node free is unstable for rotation about the global Y axis.\n'
                    '* Nodal instability detected: node free is unstable for rotation about the global Z axis.\n'
                )
                self.assertEqual(buffer.getvalue(), expected)

    def test_check_stability_scales_subquadratically(self):
        # Scaling nodes by 8x (200 to 1600) multiplies runtime by ~8x for O(n) lookup and ~64x
        # for an O(n^2) node scan.
        def build_chain(num_nodes):
            # Build a fixed-base chain of frame members so every diagonal entry is nonzero
            model = FEModel3D()
            model.add_material('steel', 29000, 11200, 0.3, 0.000284)
            model.add_section('S', 10, 100, 150, 250)
            for i in range(num_nodes):
                model.add_node(f'N{i}', i*10.0, 0.0, 0.0)
            for i in range(num_nodes - 1):
                model.add_member(f'M{i}', f'N{i}', f'N{i + 1}', 'steel', 'S')
            model.def_support('N0', True, True, True, True, True, True)
            model.add_load_combo('Combo 1', {'Case 1': 1.0})
            Analysis._prepare_model(model)
            K = model.Ke('Combo 1', log=False, check_stability=False, sparse=True).tocsr()
            return model, K

        def best_time(model, K, repeats=3):
            # Take the shortest of several runs to filter out transient OS or GC pauses
            best = float('inf')
            for _ in range(repeats):
                start = time.perf_counter()
                Analysis._check_stability(model, K)
                best = min(best, time.perf_counter() - start)
            return best

        # Assemble both models before timing so assembly cost is excluded
        small_model, small_K = build_chain(200)
        large_model, large_K = build_chain(1600)
        t_small = best_time(small_model, small_K)
        t_large = best_time(large_model, large_K)

        # Require less than 20x growth for an 8x increase in node count (linear is ~8x)
        self.assertLess(
            t_large,
            20*t_small,
            f'Expected sub-quadratic scaling for 8x nodes, got {t_large/t_small:.1f}x '
            f'({t_small:.4f}s vs {t_large:.4f}s)',
        )


if __name__ == '__main__':
    unittest.main()
