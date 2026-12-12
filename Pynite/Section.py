from __future__ import annotations # Allows more recent type hints features

import numpy as np
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from numpy import float64
    from numpy.typing import NDArray
    from Pynite.FEModel3D import FEModel3D

# A member end is treated as a plastic hinge once its yield function `Phi` reaches `1 - PLASTIC_TOL`.
# Hinges formed by the pushover solver land on the yield surface, but their force points can then
# drift slightly inside it. In a second-order analysis, for example, rotating a member's end forces
# into its new local axes mixes a little shear into the axial force. Without this tolerance, such a
# hinge would be counted as elastic, then form again on the next step, over and over. A tolerance
# of 0.001 on `Phi` corresponds to roughly 0.05% of the section's plastic strength, which is far
# below the precision of the yield surface itself.
PLASTIC_TOL = 1e-3

class Section:
    """
    A class representing a section assigned to a Member3D element in a finite element model.

    This class stores all properties related to the geometry of the member
    """
    def __init__(self, model: FEModel3D, name: str, A: float, Iy: float, Iz: float, J: float) -> None:
        """
        :param model: The finite element model to which this section belongs
        :type model: FEModel3D
        :param name: Name of the section
        :type name: str
        :param A: Cross-sectional area of the section
        :type A: float
        :param Iy: The second moment of area the section about the Y (minor) axis
        :type Iy: float
        :param Iz: The second moment of area the section about the Z (major) axis
        :type Iz: float
        :param J: The torsion constant of the section
        :type J: float
        """        
        self.model: FEModel3D = model
        self.name: str = name
        self.A: float = A
        self.Iy: float = Iy
        self.Iz: float = Iz
        self.J: float = J
    
    def __repr__(self) -> str:
        return f"Section(name={self.name!r}, A={self.A}, Iy={self.Iy}, Iz={self.Iz}, J={self.J})"

    def Phi(self, fx: float = 0, my: float = 0, mz: float = 0):
        """
        Method to be overridden by subclasses for determining whether the cross section is elastic or plastic.

        `Phi` describes the section's yield surface: the combinations of axial force and bending
        moments that fully plastify it. It must return 1.0 for force combinations on the
        surface, less than 1.0 inside it (elastic), and more than 1.0 outside it. The pushover
        solver assumes the surface is convex (bulging outward, with no dents), as yield surfaces
        for steel sections are.

        For example, the yield surface of Equation 10.5 in `Matrix Structural Analysis, 2nd
        Edition` (P/Py + 0.85M/Mp = 1 for strong axis bending, with M <= Mp) could be written:

            def Phi(self, fx=0, my=0, mz=0):
                Py = self.material.fy*self.A
                Mp = self.material.fy*self.Zz
                return max(abs(fx)/Py + 0.85*abs(mz)/Mp, abs(mz)/Mp)

        :param fx: Axial force
        :type fx: float
        :param my: y-axis (weak) moment
        :type my: float
        :param mz: z-axis (strong) moment
        :type mz: float
        :return: The stress ratio
        :rtype: float
        """
        raise NotImplementedError("Phi method must be implemented in subclasses.")

    def G(self, fx: float, my: float, mz: float) -> NDArray:
        """
        Returns the gradient to the yield surface at a given point using numerical differentiation. This is a default solution. For a better solution, overwrite this method with a more precise one in the material/shape specific child class that inherits from this class.

        The gradient is returned in member end-force order `[fx, fy, fz, mx, my, mz]`, with zeros
        for the shear and torsion terms, which do not participate in the yield surface.

        :param fx: Axial force at the cross-section
        :type fx: float
        :param my: y-axis (weak) moment at the cross-section
        :type my: float
        :param mz: z-axis (strong) moment at the cross-section
        :type mz: float
        :return: The gradient to the yield surface at the cross-section (6x1)
        :rtype: NDArray
        """

        # Use a step that is small relative to the force being differentiated, so the result is
        # accurate whether forces are in kips, newtons, or anything else
        def step(value):
            return 1e-6*max(abs(value), 1.0)

        # Estimate each slope of the yield surface by nudging one force up and down by a small
        # step h, and dividing the change in Phi by the change in force (2h). This is a "central
        # difference", and it's accurate as long as h is small compared to the force.
        h = step(fx)
        dPhi_dfx = (self.Phi(fx + h, my, mz) - self.Phi(fx - h, my, mz)) / (2*h)
        h = step(my)
        dPhi_dmy = (self.Phi(fx, my + h, mz) - self.Phi(fx, my - h, mz)) / (2*h)
        h = step(mz)
        dPhi_dmz = (self.Phi(fx, my, mz + h) - self.Phi(fx, my, mz - h)) / (2*h)

        # Return the gradient
        return np.array([[dPhi_dfx],
                         [0],
                         [0],
                         [0],
                         [dPhi_dmy],
                         [dPhi_dmz]])

class SteelSection(Section):

    def __init__(self, model: FEModel3D, name: str, A: float, Iy: float, Iz: float, J: float, 
                 Zy: float, Zz: float, material_name: str) -> None:
        """
        Initialize a steel section

        :param model: The finite element model to which this section belongs
        :type model: FEModel3D
        :param name: Name of the section
        :type name: str
        :param A: Cross-sectional area of the section
        :type A: float
        :param Iy: The second moment of area the section about the Y (minor) axis
        :type Iy: float
        :param Iz: The second moment of area the section about the Z (major) axis
        :type Iz: float
        :param J: The torsion constant of the section
        :type J: float
        :param Zy: Plastic section modulus about the Y (minor) axis
        :type Zy: float
        :param Zz: Plastic section modulus about the Z (major) axis
        :type Zz: float
        :param material_name: Name of the material used for this section
        :type material_name: str
        """

        # Basic section properties
        super().__init__(model, name, A, Iy, Iz, J)

        # Additional section properties for steel
        self.ry: float = (Iy/A)**0.5
        self.rz: float = (Iz/A)**0.5
        self.Zy: float = Zy
        self.Zz: float = Zz

        self.material = model.materials[material_name]

    def __repr__(self) -> str:
        return f"SteelSection(name={self.name!r}, A={self.A}, Iy={self.Iy}, Iz={self.Iz}, J={self.J})"

    def Phi(self, fx: float = 0, my: float = 0, mz: float = 0) -> float:
        """
        Determines the stress ratio for the cross section, and by implication, whether it is elastic or plastic. Values less than 1 indicate the section is elastic.

        :param fx: Axial force.
        :type fx: float
        :param my: Weak axis moment.
        :type my: float
        :param mz: Strong axis moment.
        :type mz: float
        :return: The total stress ratio for the cross section.
        :rtype: float
        """

        # Plastic strengths for material nonlinearity
        Py = self.material.fy*self.A
        Mpy = self.material.fy*self.Zy
        Mpz = self.material.fy*self.Zz

        # Values for p, my, and mz based on actual loads. The interaction equation is always in the positive quadrant, so absolute values are used.
        p = abs(fx/Py)
        m_y = abs(my/Mpy)
        m_z = abs(mz/Mpz)

        # "Matrix Structural Analysis, 2nd Edition", Equation 10.18
        # This equation approximates the yield surface of a doubly symmetric wide flange (I-shaped)
        # section (Section 10.2.2 of the text). It may not be appropriate for other shapes, such as
        # tubes, channels, or angles. Those can be modeled by writing a custom `Phi`.
        return p**2 + m_z**2 + m_y**4 + 3.5*p**2*m_z**2 + 3*p**6*m_y**2 + 4.5*m_z**4*m_y**2

    def G(self, fx: float, my: float, mz: float) -> NDArray[float64]:
        """
        Returns the gradient to the material's yield surface for the given load. Used to construct the plastic reduction matrix for nonlinear behavior.

        The gradient is returned whether or not the section has yielded. Deciding whether a
        member end is plastic is left to the member, which compares `Phi` against the yield
        surface.

        :param fx: Axial force at the cross-section.
        :type fx: float
        :param my: y-axis (weak) moment at the cross-section.
        :type my: float
        :param mz: z-axis (strong) moment at the cross-section.
        :type mz: float
        :return: The gradient to the material's yield surface at the cross-section (6x1).
        :rtype: NDArray
        """

        # Plastic strengths for material nonlinearity
        Py = self.material.fy*self.A
        Mpy = self.material.fy*self.Zy
        Mpz = self.material.fy*self.Zz

        # `Phi` is evaluated on the magnitudes of the forces, so its derivatives are found in the
        # positive quadrant and then given the sign of the force they are taken with respect to.
        # Without the sign, the gradient (the direction of plastic flow) would point the wrong way
        # for any negative force or moment.
        afx = abs(fx)
        amy = abs(my)
        amz = abs(mz)

        # Partial derivatives of Phi
        dPhi_dfx = 18*afx**5*amy**2/(Mpy**2*Py**6) + 2*afx/Py**2 + 7.0*afx*amz**2/(Mpz**2*Py**2)
        dPhi_dmy = 6*afx**6*amy/(Mpy**2*Py**6) + 4*amy**3/Mpy**4 + 9.0*amy*amz**4/(Mpy**2*Mpz**4)
        dPhi_dmz = 7.0*afx**2*amz/(Mpz**2*Py**2) + 2*amz/Mpz**2 + 18.0*amy**2*amz**3/(Mpy**2*Mpz**4)

        # Return the gradient
        return np.array([[np.sign(fx)*dPhi_dfx],
                         [0],
                         [0],
                         [0],
                         [np.sign(my)*dPhi_dmy],
                         [np.sign(mz)*dPhi_dmz]])

# test_section = SteelSection('W8x31', 9.13, 37.1, 110, 0.536, 14.1, 30.4, 50)
# print(test_section.G(15, 30, 50))
