# -*- coding: utf-8 -*-

import unittest 

import numpy as np 

from Pynite import FEModel3D
from Pynite.Node3D import Node3D
from Pynite.RBE3 import RBE3

class Test_RBE3(unittest.TestCase):
    def setUp(self):
        pass

    def tearDown(self):
        pass

    def test_rbe3_distributes_equal_on_two_cantilevers_rot_true(self):
        return self._test_rbe3_distributes_equal_on_two_cantilevers(True)

    def test_rbe3_distributes_equal_on_two_cantilevers_rot_false(self):
        return self._test_rbe3_distributes_equal_on_two_cantilevers(False)

    def _test_rbe3_distributes_equal_on_two_cantilevers(self, do_couple_rotations):
        """
        Symmetric model
        Two cantilevers from (0,0,0) -> (1,0,0) and (2,0,0)->(3,0,0) fixed at (0,0,0) and (3,0,0) 
        In the middle of their tips at (1.5,0,0), an RBE3 element connected to their tips
        The RBE3 element distributes a point load equally to the two cantilevers without adding any stiffness
        
        If the RBE3 couples rotations, a third node must be added so there is rotatinal inertia about all axes 
        If not, the third node is not needed and the reference node must be fixed against rotation (the RBE3 provides no stiffness)
        """
        model = FEModel3D()


        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)
        model.add_node('mid', 1.5, 0, 0)
        model.add_node('N3', 2, 0, 0)
        model.add_node('N4', 3, 0, 0)

        # If coupling rotations, we need to create a third node becauase we can't have colinear nodes as independent. 
        # Putting it on the load axis makes it not affect the distribution
        # This node will be constrained so it's not singular
        if do_couple_rotations:
            model.add_node('mid_off', 1.5, 0, -1.0) 

        # Fixed at the ends 
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        if do_couple_rotations:
            model.def_support('mid_off', *([True]*6)) # This has no non-RBE elements so has no stiffness so must be constrained
        else:
            model.def_support('mid', False, False, False, True, True, True) # Mid must be constrained against rotation in this case

        # Define material and section 
        E = 2.0e9 
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')

        # Create RBE3
        if do_couple_rotations:
            model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'mid_off'], do_couple_rotations)
        else:
            model.add_rbe3('RBE3', 'mid', ['N2', 'N3'], do_couple_rotations)

        # Add loads
        P = -1000
        if do_couple_rotations:
            model.add_node_load('mid', 'FZ', 3*P) # 3*P cause it'll split it in three and distribute 1*P to each node
        else:
            model.add_node_load('mid', 'FZ', 2*P) # 2*P cause it'll split it in two and distribute 1*P to each node

        model.analyze(sparse=False)

        # Assert that the reference node gets the average displacement of the outer nodes
        n2 = model.nodes['N2']
        n3 = model.nodes['N3']
        
        ref_node = model.nodes['mid']

        ref_disp = self._get_displacement(ref_node)
        n2_disp = self._get_displacement(n2)
        n3_disp = self._get_displacement(n3)

        self.assertTrue(np.allclose(ref_disp, (n2_disp + n3_disp) / len(model.rbe3s['RBE3'].independent_nodes)))


        # Assert that the beams get PL³/3EI as tip displacement
        cantilever_displacement =  P / (3 * E * I) # Cantilever displacement: P*L³ / (3*E*I) and L=1

        self.assertAlmostEqual(cantilever_displacement, n2.DZ['Combo 1'])
        self.assertAlmostEqual(cantilever_displacement, n3.DZ['Combo 1'])

        # Assert forces on the element are P for the independent nodes and 2*P or 3*P for the reference node
        F = model.rbe3s['RBE3'].F()

        if do_couple_rotations:
            expected = np.array([0, 0, -P, 0, 0, 0,   0, 0, -P, 0, 0, 0,   0, 0, -P, 0, 0, 0,   0, 0, 3*P, 0, 0, 0])
        else:
            expected = np.array([0, 0, -P, 0, 0, 0,   0, 0, -P, 0, 0, 0,   0, 0, 2*P, 0, 0, 0])
        self.assertTrue(np.allclose(expected, F, atol=1e-6), f'Expected {expected}, got {F}')

        # If coupling rotations and we have the mid_off node, assert that the remaining reaction of P goes into that
        if do_couple_rotations:
            nmid = model.nodes['mid_off']
            self.assertAlmostEqual(-P, nmid.RxnFZ['Combo 1'], places=4)

    def test_rbe3_distributes_moment_to_force_pair_on_two_cantilevers(self):
        """
        Symmetric model
        Two cantilevers from (0,0,0) -> (1,0,0) and (2,0,0)->(3,0,0) fixed at (0,0,0) and (3,0,0) 
        In the middle of their tips at (1.5,0,0), an RBE3 element connected to their tips
        The RBE3 element turns an applied moment at the reference node into a force pair on the beam tips
        
        """
        model = FEModel3D()


        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)
        model.add_node('mid', 1.5, 0, 0)
        model.add_node('N3', 2, 0, 0)
        model.add_node('N4', 3, 0, 0)

        # Create a third node becauase we can't have colinear nodes as independent. However it's on the moment axis so doesn't affect equal distribution
        # This node will be fixed so it's not singular
        model.add_node('mid_off', 1.5, 2, 0) 

        # Fixed at the ends 
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        model.def_support('mid_off', *([True]*6))

        # Define material and section 
        E = 2.0e9 
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')

        # Create RBE3
        model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'mid_off'], True)

        # Add loads
        M = 1000
        model.add_node_load('mid', 'MY', M)

        model.analyze(sparse=False)

        P = 0.5 * M / 0.5 # 0.5 because there are two beams, then 0.5 again because it's the moment arm from the mid node to the beam tips
        cantilever_displacement =  P / (3 * E * I) # Cantilever displacement: P*L³ / (3*E*I) and L=1

        # Assert that the beams get PL³/3EI as tip displacement
        n2 = model.nodes['N2']
        n3 = model.nodes['N3']

        self.assertAlmostEqual(cantilever_displacement, n2.DZ['Combo 1'])
        self.assertAlmostEqual(-cantilever_displacement, n3.DZ['Combo 1'])

        # Assert that the RBE3 gets zero displacement but nonzero rotation
        ref_node = model.nodes['mid']
        self.assertTrue(np.allclose(0.0, self._get_displacement(ref_node)), f'Expected zeros, got {self._get_displacement(ref_node)}')

        # Expected rotation contributions are 0.5*DZ/0.5 (weight 0.5, arm 0.5) = DZ per node, right node N3 contributes negatively, left node N2 positively
        expected_rotation = n2.DZ['Combo 1'] - n3.DZ['Combo 1']
        self.assertAlmostEqual(expected_rotation, ref_node.RY['Combo 1'])

    def test_rbe3_distributes_moment_to_force_pair_on_two_cantilevers_offaxis(self):
        """
        Two cantilevers from (0,0,0) -> (2,0,0) and (3,0,0)->(5,0,0) fixed at (0,0,0) and (5,0,0) 
        Between their tips but not centered, at (2.33,0,0), an RBE3 element connected to their tips
        The RBE3 element turns an applied moment at the reference node into a force pair on the beam tips

        Like the one above but not symmetric and beam lengths aren't 1 and so on
        
        """
        model = FEModel3D()


        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 2, 0, 0)
        model.add_node('mid', 2.33, 0, 0)
        model.add_node('N3', 3, 0, 0)
        model.add_node('N4', 5, 0, 0)

        # Create a third node becauase we can't have colinear nodes as independent. However it's on the moment axis so doesn't affect equal distribution
        # This node will be fixed so it's not singular
        model.add_node('mid_off', 2.33, 2, 0) 

        # Fixed at the ends 
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        model.def_support('mid_off', *([True]*6))

        # Define material and section 
        E = 2.0e9 
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')

        # Create RBE3
        model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'mid_off'], True)

        # Add loads
        M = 1100
        model.add_node_load('mid', 'MY', M)

        model.analyze(sparse=False)

        # Use vertical reactions at n1, n4 to determine tip loads on the beams
        n1 = model.nodes['N1']
        n4 = model.nodes['N4']

        tip_load_left = - n1.RxnFZ['Combo 1'] # Tip loads are negative of reaction forces
        tip_load_right = - n4.RxnFZ['Combo 1']

        # Tip loads should be equal and opposite since there is no net force in z 
        self.assertAlmostEqual(1.0, tip_load_left/-tip_load_right, places=6) # compare 1.0 to a/b since "places" is a better measurement near 1.0

        # Tip moments about reference node should add up to M=1100
        moment_arm_left = 0.33
        moment_arm_right = 1.0 - 0.33 

        resultant_moment = moment_arm_left * tip_load_left - moment_arm_right * tip_load_right
        self.assertAlmostEqual(1.0, M/resultant_moment, places=6) # compare 1.0 to a/b since "places" is a better measurement near 1.0
       
    def test_rbe3_distributes_equal_on_three_cantilevers_centered(self):
        """
        Three cantilevers from (0,0,0) -> (1,0,0) and 
                               (3,0,0)->  (4,0,0) and 
                               (2,-2,0)-> (2,-1,0)   (fixed at (0,0,0) and (3,0,0) and (2,-2,0)
        At (2,0,0), an RBE3 element connected to their tips
        The RBE3 element distributes a point load equally to the cantilevers without adding any stiffness
        
        """
        model = FEModel3D()


        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)

        model.add_node('N3', 3, 0, 0)
        model.add_node('N4', 4, 0, 0)

        model.add_node('N5', 2, -2, 0)
        model.add_node('N6', 2, -1, 0)

        model.add_node('mid', 2, -1/3, 0) # Midpoint of N2, N3, N6

        # Fixed at the ends 
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        model.def_support('N5', *([True]*6))

        # Define material and section 
        E = 2.0e9 
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')
        model.add_member('M3', 'N5', 'N6', 'Steel', 'Sec')

        # Create RBE3
        model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'N6'])

        # Add loads
        P = -1000
        model.add_node_load('mid', 'FZ', 3*P) # 3*P cause it'll split it in three and distribute 1*P to each node

        model.analyze()

        cantilever_displacement =  P / (3 * E * I) # Cantilever displacement: P*L³ / (3*E*I) and L=1

        n2 = model.nodes['N2']
        n3 = model.nodes['N3']
        n6 = model.nodes['N6']

        self.assertAlmostEqual(cantilever_displacement, n2.DZ['Combo 1'])
        self.assertAlmostEqual(cantilever_displacement, n3.DZ['Combo 1'])
        self.assertAlmostEqual(cantilever_displacement, n6.DZ['Combo 1'])

        # Assert forces on the element are P for the independent nodes and 3*P for the reference node
        F = model.rbe3s['RBE3'].F()

        expected = np.array([0, 0, -P, 0, 0, 0,   0, 0, -P, 0, 0, 0,   0, 0, -P, 0, 0, 0,   0, 0, 3*P, 0, 0, 0])
        self.assertTrue(np.allclose(expected, F, atol=1e-4), f'Expected {expected}, got {F}')

    def test_rbe3_distributes_weighted_on_three_cantilevers_centered(self):
        """
        Three cantilevers from (0,0,0) -> (1,0,0) and 
                               (3,0,0)->  (4,0,0) and 
                               (2,-2,0)-> (2,-1,0)   (fixed at (0,0,0) and (3,0,0) and (2,-2,0)
        At (2,0,0), an RBE3 element connected to their tips
        The RBE3 element distributes a point load weighted to the cantilevers without adding any stiffness
        
        """
        model = FEModel3D()

        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)

        model.add_node('N3', 3, 0, 0)
        model.add_node('N4', 4, 0, 0)

        model.add_node('N5', 2, -2, 0)
        model.add_node('N6', 2, -1, 0)

        # Weighted midpoint of N2, N3, N6
        model.add_node('mid', 2, -2/4, 0) # Weighted midpoint of N2, N3, N6
        #model.add_node('mid', 2, -1/3, 0) # Midpoint of N2, N3, N6

        # Fixed at the ends 
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        model.def_support('N5', *([True]*6))

        # Define material and section 
        E = 2.0e11
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')
        model.add_member('M3', 'N5', 'N6', 'Steel', 'Sec')

        # Create RBE3
        model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'N6'], True, [1.0, 1.0, 2.0])

        # Add loads
        P = -1000
        model.add_node_load('mid', 'FZ', P)

        model.analyze()

        n2 = model.nodes['N2']
        n3 = model.nodes['N3']
        n6 = model.nodes['N6']

        # N6 has twice the weight of N2,N3 so should have twice the displacement
        u2 = self._get_displacement(n2)
        u3 = self._get_displacement(n3)
        u6 = self._get_displacement(n6)

        # u2 == u3
        self.assertTrue(np.allclose(u2, u3), f'Expected {u2} == {u3}')
        # u6 == 2*u3
        self.assertTrue(np.allclose(u6, 2*u3), f'Got u6 = {u6} != 2*u3 = {2 * u3}')

    def test_rbe3_soft_boundary_condition_on_grid(self):
        """
        3x3 grid of nodes, beams fan out from center
        An extra node is placed at the center connected to the 3x3 by an RBE3 and fixed 
        Force applied to the center applied through a column 
        The grid does deform internally but does not translate as a rigid body
        
        """
        model = FEModel3D()

        # Define material and section 
        E = 2.0e9 
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Add nodes
        for x in (0, 1, 2):
            for y in (0, 1, 2):
                model.add_node(f'N{x}{y}', x, y, 0)

        # Add members, fan out from center
        for node in model.nodes.values():
            if node.name != 'N11':
                model.add_member(None, node.name, 'N11', 'Steel', 'Sec')

        # Add column
        model.add_node('N111', 1, 1, 1)
        model.add_member('col', 'N11', 'N111', 'Steel', 'Sec')

        # Reference node coincident with the center and fixed
        model.add_node('ref', 1, 1, -1)
        model.def_support('ref', *([True]*6))        

        # Create RBE3
        grid_node_names = [f'N{x}{y}' for x in [0,1,2] for y in [0,1,2]]
        model.add_rbe3('RBE3', 'ref', grid_node_names)

        # Add load to the top of the column
        P = -10000
        model.add_node_load('N111', 'FZ', P) 
        model.add_node_load('N111', 'FX', 0.1*P) # Some sideways too for good measure

        model.analyze()
        
        grid_nodes = [model.nodes[n] for n in grid_node_names]

        # Assert that average (sum) nodal displacements is zero
        sum_uz = sum(n.DZ['Combo 1'] for n in grid_nodes)

        self.assertAlmostEqual(0.0, sum_uz)

        # However, assert that no individual nodal displacement is zero
        for node in grid_nodes:
            self.assertNotAlmostEqual(0.0, node.DZ['Combo 1'])

        # Assert that reaction forces equal applied loads
        self.assertAlmostEqual(-0.1*P, model.nodes['ref'].RxnFX['Combo 1'], places=4) # 1000 vs 1000.000045776
        self.assertAlmostEqual(-P, model.nodes['ref'].RxnFZ['Combo 1'], places=3) # 10000 vs 9999.9998779

    def test_rbe3_displacement_is_average_inclined_model(self):
        """
        Check kinematics on a model in a non-axis-aligned orientation

        Asserts that u_i = u_ref + θ×r_i for all nodes i including the reference node
        """

        # Create randomcrap vectors
        xvec = np.array([1.2, 3.4, 5.6])
        yvec = np.array([2.5, 1.5, 1.5])

        # Normalize and reorient
        xvec = xvec / np.linalg.norm(xvec)
        yvec = yvec - (xvec * (xvec @ yvec))
        yvec = yvec / np.linalg.norm(yvec)
        zvec = np.cross(xvec, yvec)
        T = np.stack((xvec, yvec, zvec), axis=1)

        # Real quick double check that T.T@T is identity which is what it should be
        self.assertTrue(np.allclose(T.T @ T, np.eye(3)))

        # T is now a 3x3 transformation matrix with some orientation
        model = FEModel3D()

        # Define material and section 
        E = 2.0e11
        model.add_material('Steel', E, 8e10, 0.3, 0.0)

        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create a cantilever beam (transform all nodes by using T@)
        model.add_node('A',        0, 0, 0)
        model.add_node('B', *(T @ [2, 0, 0]))
        model.def_support('A', *(6*(True,)))
        model.add_member('beam', 'A', 'B', 'Steel', 'Sec')

        # Add random loads in all directions
        model.add_node_load('B', 'FX', 10000)
        model.add_node_load('B', 'FY', 1000)
        model.add_node_load('B', 'FZ', 1212)
        model.add_node_load('B', 'MX', 1000)
        model.add_node_load('B', 'MY', 499)
        model.add_node_load('B', 'MZ', 4991)

        # Make up some random coordinates for rbe3 connection
        model.add_node('C', *(T @ [3, 1, 0]))
        model.add_node('D', *(T @ [3, 0.5, 0.5]))
        model.add_node('E', *(T @ [4, -0.5, 0.25]))

        # Add some soft members to give some stiffness to the outer nodes
        model.add_member('a', 'A', 'C', 'Steel', 'Sec')
        model.add_member('b', 'A', 'D', 'Steel', 'Sec')
        model.add_member('c', 'A', 'E', 'Steel', 'Sec')

        model.add_rbe3('rbe3', 'B', ['C', 'D', 'E'], True)

        model.analyze()

        reference_node = model.nodes['B']
        independent_nodes = [model.nodes[x] for x in 'CDE']

        
        reference_xyz = self._get_node_xyz(reference_node)
        centroid_xyz = sum(self._get_node_xyz(node) for node in independent_nodes) / len(independent_nodes) # Average 

        # Since the reference node is not at the centroid, it does not exactly have the average displacement of 
        # the outer nodes, but if we subtract the rotation term it does 
        reference_displacement = self._get_displacement(reference_node)
        reference_rotation = np.array([reference_node.RX['Combo 1'], reference_node.RY['Combo 1'], reference_node.RZ['Combo 1']])

        # Centroid displacement is u_ref - θ x r_ref and this should equal the average independent displacement 
        centroid_displacement = reference_displacement - np.cross(reference_rotation, reference_xyz - centroid_xyz)
        independent_displacements = np.stack([self._get_displacement(node) for node in independent_nodes], axis=1)
        average_independent_displacement = np.average(independent_displacements, axis=1)        

        # Assert that the centroid displacement is the average of the independent displacements
        self.assertTrue(np.allclose(centroid_displacement, average_independent_displacement))

        # Assert the actual values so it's easy to see it's not all zeros or something
        self.assertTrue(np.allclose(reference_displacement, [ 0.00558237, -0.00166291, -0.00018366]), f'Got {reference_displacement}')
        self.assertTrue(np.allclose(average_independent_displacement, [ 0.00593578, -0.00071879, -0.00133918]))
        self.assertTrue(np.allclose(reference_rotation, [0.00291613, 0.00771747, 0.00719744]))

    def _create_test_model_validation(self):
        model = FEModel3D()
        
        model.add_node('A', 0, 0, 0)
        model.add_node('B', 1, 0, 0)
        model.add_node('C', 2, 0, 0)
        model.add_node('D', 3, 0, 0)
        model.add_node('E', 1, 1, 0)

        return model

    def test_rbe3_raises_on_colinear_rot_true(self):
        model = self._create_test_model_validation()
        # Should fail if coupling rotations A-BCD
        try:
            model.add_rbe3('rbe3', 'A', ['B', 'C', 'D'], True)
            self.fail() # If we get here it didn't throw
        except ValueError:
            pass

    def test_rbe3_raises_on_colinear_rot_false_but_off_center(self):
        model = self._create_test_model_validation()
        # Should fail if not coupling rotations A-BCD because A is off center
        try:
            model.add_rbe3('rbe3', 'A', ['B', 'C', 'D'], False)
            self.fail() # If we get here it didn't throw
        except ValueError:
            pass 

    def test_rbe3_succeeds_on_colinear_rot_false_and_on_center(self):
        model = self._create_test_model_validation()
        # Should succeed if not coupling rotations and B-AC because B is centered on AC 
        model.add_rbe3('rbe3', 'B', ['A', 'C'], False)

    def test_rbe3_fails_with_inappropriate_number_of_weights(self):
        model = self._create_test_model_validation()
        try:
            model.add_rbe3('rbe3', 'B', ['A', 'C'], False, [1.0, 2.0, 3.0])
            self.fail() # If we get here it didn't throw
        except ValueError:
            pass

    def test_rbe3_displacement_is_average_across_multiple_load_combs(self):
        """
        Asserts that u_i = u_ref + θ×r_i for all nodes i including the reference node on multiple load combinations
        """

        # Create randomcrap vectors
        xvec = np.array([1.2, -3.4, 5.6])
        yvec = np.array([2.5, 1.5, 1.2])

        # Normalize and reorient
        xvec = xvec / np.linalg.norm(xvec)
        yvec = yvec - (xvec * (xvec @ yvec))
        yvec = yvec / np.linalg.norm(yvec)
        zvec = np.cross(xvec, yvec)
        T = np.stack((xvec, yvec, zvec), axis=1)

        # Real quick double check that T.T@T is identity which is what it should be
        self.assertTrue(np.allclose(T.T @ T, np.eye(3)))

        # T is now a 3x3 transformation matrix with some orientation
        model = FEModel3D()

        # Define material and section 
        E = 2.0e11
        model.add_material('Steel', E, 8e10, 0.3, 0.0)

        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create a cantilever beam (transform all nodes by using T@)
        model.add_node('A',        0, 0, 0)
        model.add_node('B', *(T @ [2, 0, 0]))
        model.def_support('A', *(6*(True,)))
        model.add_member('beam', 'A', 'B', 'Steel', 'Sec')

        # Add random loads in all directions
        model.add_node_load('B', 'FX', 10000, 'Case 1')
        model.add_node_load('B', 'FY', 1000, 'Case 2')
        model.add_node_load('B', 'FZ', 1212, 'Case 1')
        model.add_node_load('B', 'MX', 1000, 'Case 2')
        model.add_node_load('B', 'MY', 499, 'Case 1')
        model.add_node_load('B', 'MZ', 4991, 'Case 2')

        model.add_load_combo('Combo 1', {'Case 1': 1.25})
        model.add_load_combo('Combo 2', {'Case 2': 1.0})
        model.add_load_combo('Combo 3', {'Case 2': 1.5})

        # Make up some random coordinates for rbe3 connection
        model.add_node('C', *(T @ [3, 1, 0]))
        model.add_node('D', *(T @ [3, 0.5, 0.5]))
        model.add_node('E', *(T @ [4, -0.5, 0.25]))

        # Add some soft members to give some stiffness to the outer nodes
        model.add_member('a', 'A', 'C', 'Steel', 'Sec')
        model.add_member('b', 'A', 'D', 'Steel', 'Sec')
        model.add_member('c', 'A', 'E', 'Steel', 'Sec')

        model.add_rbe3('rbe3', 'B', ['C', 'D', 'E'], True)

        model.analyze()

        reference_node = model.nodes['B']
        independent_nodes = [model.nodes[x] for x in 'CDE']

        
        reference_xyz = self._get_node_xyz(reference_node)
        centroid_xyz = sum(self._get_node_xyz(node) for node in independent_nodes) / len(independent_nodes) # Average 

        for lcomb in ('Combo 1', 'Combo 2', 'Combo 3'):
            # Since the reference node is not at the centroid, it does not exactly have the average displacement of 
            # the outer nodes, but if we subtract the rotation term it does 
            reference_displacement = self._get_displacement(reference_node, lcomb)
            reference_rotation = np.array([reference_node.RX[lcomb], reference_node.RY[lcomb], reference_node.RZ[lcomb]])

            # Centroid displacement is u_ref - θ x r_ref and this should equal the average independent displacement 
            centroid_displacement = reference_displacement - np.cross(reference_rotation, reference_xyz - centroid_xyz)
            independent_displacements = np.stack([self._get_displacement(node, lcomb) for node in independent_nodes], axis=1)
            average_independent_displacement = np.average(independent_displacements, axis=1)        

            # Assert that the centroid displacement is the average of the independent displacements
            self.assertTrue(np.allclose(centroid_displacement, average_independent_displacement))

        # Check that displacements are proportional to load factors between lcomb 2 and 3, which are the same case 1x and 1.5x
        ratios = self._get_displacement(reference_node, 'Combo 3') / self._get_displacement(reference_node, 'Combo 2')
        self.assertTrue(np.allclose(1.5, ratios), f'Expected 1.5, got {ratios}')

    def test_rbe3_distributes_weighted_on_two_cantilevers(self):
        """
        Symmetric model
        Two cantilevers from (0,0,0) -> (1,0,0) and (2,0,0)->(3,0,0) fixed at (0,0,0) and (3,0,0) 
        In the middle of their tips at (1.5,0,0), an RBE3 element connected to their tips
        The RBE3 element distributes a point load weighted to the two cantilevers without adding any stiffness
        """
        model = FEModel3D()

        do_couple_rotations = True
        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)
        model.add_node('mid', 1.5, 0, 0)
        model.add_node('N3', 2, 0, 0)
        model.add_node('N4', 3, 0, 0)

        # If coupling rotations, we need to create a third node becauase we can't have colinear nodes as independent. 
        # Putting it on the load axis makes it not affect the distribution
        # This node will be constrained so it's not singular
        if do_couple_rotations:
            model.add_node('mid_off', 1.5, 0, -1.0) 

        # Fixed at the ends 
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        if do_couple_rotations:
            model.def_support('mid_off', *([True]*6)) # This has no non-RBE elements so has no stiffness so must be constrained
        else:
            model.def_support('mid', False, False, False, True, True, True) # Mid must be constrained against rotation in this case

        # Define material and section 
        E = 2.0e9 
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')

        # Create RBE3
        if do_couple_rotations:
            weights = [1, 2, 1]
            model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'mid_off'], do_couple_rotations, weights)
        else:
            weights = [1, 2]
            model.add_rbe3('RBE3', 'mid', ['N2', 'N3'], do_couple_rotations, weights)
        rbe3 = model.rbe3s['RBE3']

        # Add loads
        P = -1000
        if do_couple_rotations:
            model.add_node_load('mid', 'FZ', 3*P) # 3*P cause it'll split it in three and distribute 1*P to each node
        else:
            model.add_node_load('mid', 'FZ', 2*P) # 2*P cause it'll split it in two and distribute 1*P to each node

        model.analyze(sparse=False)

        ref_node = model.nodes['mid']
        n2 = model.nodes['N2']
        n3 = model.nodes['N3']

        # Non-equal weights throw off the centroid so must calculate xyz_c using weights
        xyz_c = sum(self._get_node_xyz(node) * weights[i] for i,node in enumerate(rbe3.independent_nodes)) / sum(weights)
        r_ref = self._get_node_xyz(ref_node) - xyz_c  # Vector from centroid to ref node

        ref_disp = self._get_displacement(ref_node)
        ref_rot = np.array([ref_node.RX['Combo 1'], ref_node.RY['Combo 1'], ref_node.RZ['Combo 1']])
        center_disp = ref_disp - np.cross(ref_rot, r_ref)
        n2_disp = self._get_displacement(n2)
        n3_disp = self._get_displacement(n3)

        # Since the weights throw the centroid off, the reference node is not on the centroid like in 
        # the other test and it gets a different displacement and rotation

        w_avg_disp = (n2_disp + 2 * n3_disp) / sum(weights)
        self.assertTrue(np.allclose(center_disp, w_avg_disp, atol=1e-6), f'Expected {w_avg_disp=}, got {ref_disp=}')

    def test_rbe3_passive_rbe3_on_shared_nodes_does_not_change_distribution_sparse(self):
        return self._test_rbe3_passive_rbe3_on_shared_nodes_does_not_change_distribution(True)

    def test_rbe3_passive_rbe3_on_shared_nodes_does_not_change_distribution_dense(self):
        return self._test_rbe3_passive_rbe3_on_shared_nodes_does_not_change_distribution(False)

    def _test_rbe3_passive_rbe3_on_shared_nodes_does_not_change_distribution(self, sparse):
        """
        Same model as test_rbe3_distributes_equal_on_three_cantilevers_centered,
        but with a second RBE3 on the same three cantilever tips with its own reference node 'mid2' at the same centroid.
        Only 'mid' is loaded. An RBE3 adds no stiffness, so the unloaded second RBE3 must not change anything:
        each tip still carries exactly P and the supports react exactly 3*P.
        """
        model = FEModel3D()

        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)

        model.add_node('N3', 3, 0, 0)
        model.add_node('N4', 4, 0, 0)

        model.add_node('N5', 2, -2, 0)
        model.add_node('N6', 2, -1, 0)

        model.add_node('mid', 2, -1/3, 0) # Midpoint of N2, N3, N6
        model.add_node('mid2', 2, -1/3, 0) # Reference node of the passive RBE3, also at the midpoint

        # Fixed at the ends
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        model.def_support('N5', *([True]*6))

        # Define material and section
        E = 2.0e9
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')
        model.add_member('M3', 'N5', 'N6', 'Steel', 'Sec')

        # Create RBE3s. The second one is passive, nothing is attached to 'mid2'
        model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'N6'])
        model.add_rbe3('RBE3b', 'mid2', ['N2', 'N3', 'N6'])

        # Add loads
        P = -1000
        model.add_node_load('mid', 'FZ', 3*P) # 3*P cause it'll split it in three and distribute 1*P to each node

        model.analyze(sparse=sparse)

        # Assert the reactions balance the applied load
        reaction_fz = sum(node.RxnFZ['Combo 1'] for node in model.nodes.values())
        self.assertAlmostEqual(1.0, -reaction_fz/(3*P), places=6) # compare 1.0 to a/b since "places" is a better measurement near 1.0

        # Assert each cantilever carries exactly P
        cantilever_displacement =  P / (3 * E * I) # Cantilever displacement: P*L³ / (3*E*I) and L=1

        for node_name in ['N2', 'N3', 'N6']:
            tip_displacement = model.nodes[node_name].DZ['Combo 1']
            self.assertAlmostEqual(1.0, tip_displacement/cantilever_displacement, places=6, msg=f'{node_name}')

    def test_rbe3_chained_reference_node_as_independent_node_sparse(self):
        return self._test_rbe3_chained_reference_node_as_independent_node(True)

    def test_rbe3_chained_reference_node_as_independent_node_dense(self):
        return self._test_rbe3_chained_reference_node_as_independent_node(False)

    def _test_rbe3_chained_reference_node_as_independent_node(self, sparse):
        """
        Two copies 'a' and 'b' of the model in test_rbe3_distributes_equal_on_three_cantilevers_centered, 10 apart in X,
        each with its own RBE3 to 'a_mid' / 'b_mid'.
        A third RBE3 ties 'a_mid' and 'b_mid' (reference nodes of the first two) to 'top', midway between them.
        A load of 6*P on 'top' splits 3*P / 3*P to the two copies, then P to each of the six cantilever tips.
        """
        model = FEModel3D()

        # Define material and section
        E = 2.0e9
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create the two copies of the three cantilever model
        for p, x0 in [('a_', 0), ('b_', 10)]:
            # Add nodes
            model.add_node(p + 'N1', x0 + 0, 0, 0)
            model.add_node(p + 'N2', x0 + 1, 0, 0)

            model.add_node(p + 'N3', x0 + 3, 0, 0)
            model.add_node(p + 'N4', x0 + 4, 0, 0)

            model.add_node(p + 'N5', x0 + 2, -2, 0)
            model.add_node(p + 'N6', x0 + 2, -1, 0)

            model.add_node(p + 'mid', x0 + 2, -1/3, 0) # Midpoint of N2, N3, N6

            # Fixed at the ends
            model.def_support(p + 'N1', *([True]*6))
            model.def_support(p + 'N4', *([True]*6))
            model.def_support(p + 'N5', *([True]*6))

            # Create members
            model.add_member(p + 'M1', p + 'N1', p + 'N2', 'Steel', 'Sec')
            model.add_member(p + 'M2', p + 'N4', p + 'N3', 'Steel', 'Sec')
            model.add_member(p + 'M3', p + 'N5', p + 'N6', 'Steel', 'Sec')

            # Create RBE3
            model.add_rbe3(p + 'RBE3', p + 'mid', [p + 'N2', p + 'N3', p + 'N6'])

        # Chain RBE3: two colinear independent nodes, so don't couple rotations and hold the rotations
        # at 'top', like test_rbe3_distributes_equal_on_two_cantilevers_rot_false does
        model.add_node('top', 7, -1/3, 0) # Midpoint of a_mid and b_mid
        model.def_support('top', False, False, False, True, True, True)
        model.add_rbe3('chain', 'top', ['a_mid', 'b_mid'], False)

        # Add loads
        P = -1000
        model.add_node_load('top', 'FZ', 6*P) # 6*P cause it'll split in two and then three and distribute 1*P to each node

        model.analyze(sparse=sparse)

        # Assert the reactions balance the applied load
        reaction_fz = sum(node.RxnFZ['Combo 1'] for node in model.nodes.values())
        self.assertAlmostEqual(1.0, -reaction_fz/(6*P), places=6) # compare 1.0 to a/b since "places" is a better measurement near 1.0

        # Assert each cantilever carries exactly P
        cantilever_displacement =  P / (3 * E * I) # Cantilever displacement: P*L³ / (3*E*I) and L=1

        for node_name in ['a_N2', 'a_N3', 'a_N6', 'b_N2', 'b_N3', 'b_N6']:
            tip_displacement = model.nodes[node_name].DZ['Combo 1']
            self.assertAlmostEqual(1.0, tip_displacement/cantilever_displacement, places=6, msg=f'{node_name}')

    def test_rbe3_forces_correct_for_all_combos_with_tension_only_spring(self):
        """
        Same model as test_rbe3_distributes_equal_on_three_cantilevers_centered,
        but with a stiff tension-only spring from N2 down to a fixed node G.
        The load combo 'UP' lifts the tips so the spring is active, 'DOWN' pushes them down so the spring is inactive.
        The model stiffness around the RBE3 therefore differs between the combos.

        Regardless of that, the RBE3 force for each combo must be the load applied in that combo,
        split equally to the independent nodes, no matter which combo was analyzed last.
        """
        model = FEModel3D()

        # Add nodes
        model.add_node('N1', 0, 0, 0)
        model.add_node('N2', 1, 0, 0)

        model.add_node('N3', 3, 0, 0)
        model.add_node('N4', 4, 0, 0)

        model.add_node('N5', 2, -2, 0)
        model.add_node('N6', 2, -1, 0)

        model.add_node('mid', 2, -1/3, 0) # Midpoint of N2, N3, N6

        model.add_node('G', 1, 0, -1) # Below N2, for the spring

        # Fixed at the ends
        model.def_support('N1', *([True]*6))
        model.def_support('N4', *([True]*6))
        model.def_support('N5', *([True]*6))
        model.def_support('G', *([True]*6))

        # Define material and section
        E = 2.0e9
        model.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        model.add_section('Sec', A, I, I, I)

        # Create members
        model.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        model.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')
        model.add_member('M3', 'N5', 'N6', 'Steel', 'Sec')

        # Create a tension-only spring which is much stiffer than the members. It is active only when N2 moves up
        model.add_spring('S', 'G', 'N2', 1e9, tension_only=True)

        # Create RBE3
        model.add_rbe3('RBE3', 'mid', ['N2', 'N3', 'N6'])

        # Add loads
        P = 1000
        model.add_node_load('mid', 'FZ', 3*P, case='up')   # Upwards, spring active
        model.add_node_load('mid', 'FZ', -3*P, case='down')  # Downwards, spring inactive
        model.add_load_combo('UP', {'up': 1.0})
        model.add_load_combo('DOWN', {'down': 1.0})

        model.analyze()

        # Assert forces on the element are the applied load split equally to the independent nodes for both combos
        for combo_name, load in [('UP', 3*P), ('DOWN', -3*P)]:
            F = model.rbe3s['RBE3'].F(combo_name)

            expected = np.array([0, 0, -load/3, 0, 0, 0,   0, 0, -load/3, 0, 0, 0,   0, 0, -load/3, 0, 0, 0,   0, 0, load, 0, 0, 0])
            self.assertTrue(np.allclose(expected, F, atol=1e-3), f'Combo {combo_name}: Expected {expected}, got {F}')

    def _get_displacement(self, node:Node3D, lcomb='Combo 1'):
        return np.array([node.DX[lcomb], node.DY[lcomb], node.DZ[lcomb]])

    def _get_node_xyz(self, node:Node3D):
        return np.array([node.X, node.Y, node.Z])



