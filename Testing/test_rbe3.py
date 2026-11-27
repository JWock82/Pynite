# -*- coding: utf-8 -*-

import unittest 
from Pynite import FEModel3D

class Test_RBE2(unittest.TestCase):
    def setUp(self):
        pass

    def tearDown(self):
        pass

    def test_rbe3_distributes_equal_on_cantilevers(self):
        """
        Symmetric model
        Two cantilevers from (0,0,0) -> (1,0,0) and (2,0,0)->(3,0,0) fixed at (0,0,0) and (3,0,0) 
        In the middle of their tips at (1.5,0,0), an RBE3 element connected to their tips
        The RBE3 element distributes a point load equally to the two cantilevers without adding any stiffness
        
        """
        beams = FEModel3D()


        # Add nodes
        beams.add_node('N1', 0, 0, 0)
        beams.add_node('N2', 1, 0, 0)
        beams.add_node('mid', 1.5, 0, 0)
        beams.add_node('N3', 2, 0, 0)
        beams.add_node('N4', 3, 0, 0)

        beams.add_node('mid_off', 1.5, 1.0, 0) # Create an off-axis node because for now can't have colinear nodes as independent

        # Fixed at the ends 
        beams.def_support('N1', *([True]*6))
        beams.def_support('N4', *([True]*6))
        beams.def_support('mid', False, False, False, True, True, True)
        beams.def_support('mid_off', *([True]*6))

        # beams.def_support('mid', *([True]*6)) # For now

        # Define material and section 
        E = 2.0e9 
        beams.add_material('Steel', E, 8e7, 0.3, 0.0)

        # Define section, all ones for simplicity 
        A = 0.1*0.1
        I = 1/12 * 0.1 * 0.1**3
        beams.add_section('Sec', A, I, I, I)

        # Create members
        beams.add_member('M1', 'N1', 'N2', 'Steel', 'Sec')
        beams.add_member('M2', 'N4', 'N3', 'Steel', 'Sec')

        # Create RBE3
        beams.add_rbe3('RBE3', 'mid', ['N2', 'N3'])

        # Add loads
        P = -1000
        #beams.add_node_load('N2', 'FZ', P)
        #beams.add_node_load('N3', 'FZ', P)
        beams.add_node_load('mid', 'FZ', 2*P) # 2*P cause it'll split it in two and distribute 1*P to each node

        beams.analyze(sparse=False)

        cantilever_displacement =  P / (3 * E * I) # Cantilever displacement: P*L³ / (3*E*I) and L=1

        n2 = beams.nodes['N2']
        n3 = beams.nodes['N3']

        self.assertAlmostEqual(cantilever_displacement, n2.DZ['Combo 1'])
        self.assertAlmostEqual(cantilever_displacement, n3.DZ['Combo 1'])

