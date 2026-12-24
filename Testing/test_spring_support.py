"""
MIT License

Copyright (c) 2021 D. Craig Brinck, SE; tamalone1
"""

import unittest
from Pynite import FEModel3D
import sys
from io import StringIO

class Test_Spring_Supports(unittest.TestCase):
    ''' Tests of spring supports.'''

    def setUp(self):
        # Suppress printed output temporarily
        sys.stdout = StringIO()

    def tearDown(self):
        # Reset the print function to normal
        sys.stdout = sys.__stdout__
        
    def test_beam_on_elastic_foundation(self):
        '''        
        Matrix Structural Analysis, 2nd Edition
        William McGuire, Richard H. Gallagher, Ronald D. Ziemian
        Example 4.15
        Units for this model are kips and inches
        '''

        # Create a new model
        boef = FEModel3D()

        # Define nodes
        for i in range(17):

            # Add nodes spaced at 15"
            boef.add_node('N' + str(i + 1), i*15, 0, 0)

            # Add supports to the nodes
            if i == 0 or i == 16:
                boef.def_support('N' + str(i + 1), True, True, True, True, False, False)
            else:
                boef.def_support_spring('N' + str(i + 1), 'DY', 22.5, '-')

        # Define a material
        boef.add_material('Steel', 29000, 11200, 0.3, 490/1000/12**3)

        # Define section properties
        A = 10.3    # in^2
        Iz = 128.5  # in^4 (strong axis)
        Iy = 42.6   # in^4 (weak axis)
        J = 0.769   # in^4
        boef.add_section('Section', A, Iy, Iz, J)

        # Define members
        for i in range(16):

            # Add the members
            boef.add_member('M' + str(i + 1), 'N' + str(i + 1), 'N' + str(i + 2), 'Steel', 'Section')
        
        # Add a point load at midspan
        boef.add_node_load('N9', 'FY', -40)

        # Analyze the model
        boef.analyze(sparse=False)

        print(boef.members['M8'].min_moment('Mz'))
        print(boef.members['M8'].max_moment('Mz'))

        # Check that results are within 5% of the expected answer
        self.assertLess(boef.nodes['N9'].DY['Combo 1']/(-0.238) - 1, 0.05, 'Failed beam on elastic foundation test.')
        self.assertLess(-boef.members['M8'].min_moment('Mz')/547 - 1, 0.05, 'Failed beam on elastic foundation test.')

    def test_one_way_support_spring_reactions_per_combo(self):
        '''Regression test for issue #380.

        A beam over two spans rests on a middle spring support that only
        resists downward movement. A downward load engages the spring and
        an upward load lifts off it. Each load combination must give the
        same reactions whether it is solved alone, first, or last, and
        the reactions in each combination must balance the applied load.
        '''

        # Build the same model with the given load combinations, in order
        def build(combos):
            model = FEModel3D()
            model.add_material('Steel', 200e6, 77e6, 0.3, 0)
            model.add_section('Section', 0.01, 1e-4, 1e-4, 1e-4)
            for i, x in enumerate((0, 4, 8)):
                model.add_node(f'N{i}', x, 0, 0)
            model.add_member('M', 'N0', 'N2', 'Steel', 'Section')
            model.def_support('N0', True, True, True, True, False, False)
            model.def_support('N1', False, False, True, False, False, False)
            # The middle spring resists downward movement only
            model.def_support_spring('N1', 'DY', 1000, '-')
            model.def_support('N2', False, True, True, False, False, False)
            model.add_node_load('N1', 'FY', -10, 'down')
            model.add_node_load('N1', 'FY', 10, 'up')
            for combo in combos:
                model.add_load_combo(combo, {combo: 1.0})
            model.analyze()
            return model

        # Vertical reactions at the three supports for one combination
        def reactions(model, combo):
            return [float(model.nodes[name].RxnFY[combo]) for name in ('N0', 'N1', 'N2')]

        # Solve each combination on its own as the reference result
        alone = {combo: reactions(build([combo]), combo) for combo in ('down', 'up')}

        # The spring carries load downward and lifts off upward
        self.assertGreater(alone['down'][1], 0)
        self.assertEqual(alone['up'][1], 0.0)

        # Solving both combinations, in either order, must not change
        # either combination's reactions, and each must be in equilibrium
        for order in (['down', 'up'], ['up', 'down']):
            model = build(order)
            for combo in order:
                result = reactions(model, combo)
                for actual, expected in zip(result, alone[combo]):
                    self.assertAlmostEqual(actual, expected, places=9)
                self.assertAlmostEqual(sum(result), 10 if combo == 'down' else -10, places=9)
