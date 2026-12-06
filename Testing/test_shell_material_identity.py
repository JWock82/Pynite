"""Regression tests for material identity on shell elements."""

import unittest
from types import SimpleNamespace

from Pynite.Material import Material
from Pynite.Plate3D import Plate3D
from Pynite.Quad3D import Quad3D


class TestShellMaterialIdentity(unittest.TestCase):
    """Shells retain their assigned material without changing E/nu copies."""

    def setUp(self):
        # The constructors only need the material dictionary and node names.
        self.model = SimpleNamespace(materials={})
        self.material = Material(
            self.model,
            "Massless steel",
            E=29000,
            G=11200,
            nu=0.3,
            rho=0.0,
            fy=50,
        )
        self.model.materials[self.material.name] = self.material

        # Both shell constructors accept four nodes in counterclockwise order.
        self.nodes = [SimpleNamespace(name=f"N{index}") for index in range(4)]

    def assert_material_retained(self, element):
        # Consumers can recover the same material and its non-stiffness fields.
        self.assertIs(element.material, self.material)
        self.assertEqual(element.material.name, "Massless steel")
        self.assertEqual(element.material.rho, 0.0)
        self.assertEqual(element.material.fy, 50)

        # Existing stiffness code continues to use these scalar copies.
        self.assertEqual(element.E, 29000)
        self.assertEqual(element.nu, 0.3)

    def test_plate_retains_material(self):
        plate = Plate3D(
            "P1",
            *self.nodes,
            t=0.1,
            material_name=self.material.name,
            model=self.model,
        )
        self.assert_material_retained(plate)

    def test_quad_retains_material(self):
        quad = Quad3D(
            "Q1",
            *self.nodes,
            t=0.1,
            material_name=self.material.name,
            model=self.model,
        )
        self.assert_material_retained(quad)


if __name__ == "__main__":
    unittest.main()
