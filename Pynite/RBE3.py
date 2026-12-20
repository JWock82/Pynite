from __future__ import annotations
from typing import TYPE_CHECKING, Iterable, List

import numpy as np

if TYPE_CHECKING:
    from Pynite.Node3D import Node3D
    from Pynite.FEModel3D import FEModel3D

RBE3_PENALTY_STIFFNESS_RATIO = 1e+5
"""
Factor for how stiff the RBE3 should be compared to other stiffness around it. 
A good factor balances solution accuracy with numerical performance. 
"""

class RBE3:
    """
    RBE3 element 

    This element couples the displacement and rotation of a reference node to the displacements of a set of 
    independent nodes without adding extra stiffness. 
    This is done using a penalty stiffness, so the constraint equation is enforced only approximately. 
    """
    
    def __init__(self, model:FEModel3D, name:str, reference_node:Node3D, independent_nodes:Iterable[Node3D], do_couple_rotations:bool, weights:Iterable[float]):

        self.name:str = name
        self.ID : int | None = None 
        self.reference_node: Node3D = reference_node
        self.independent_nodes:List[Node3D] = list(independent_nodes)
        self.weights:np.ndarray

        if weights is None:
            self.weights = np.repeat(1.0/len(self.independent_nodes), len(self.independent_nodes))
        else:
            # Use provided weights as long as they're legal. Must have n entries. We'll normalize so they sum to 1
            self.weights = np.fromiter(weights, dtype=float)
            if len(self.weights) != len(self.independent_nodes):
                raise ValueError(f'RBE3 must get same number of weights as independent nodes. Got {len(self.weights)}, expected {len(self.independent_nodes)}')
            self.weights = self.weights / sum(self.weights)

        self._do_couple_rotations = do_couple_rotations # If true, rotation of the reference node is coupled to displacements of the independent nodes. Otherwise, reference node acts as a moment hinge.
        self._stiffness:float = None

        # Validate
        xyzs = np.stack([[node.X, node.Y, node.Z] for node in self.independent_nodes], axis=0)
        xyz_c = np.average(xyzs, axis=0, weights=self.weights)

        on_centroid:bool = np.allclose(xyz_c, [reference_node.X, reference_node.Y, reference_node.Z], rtol=0)
        if on_centroid and not do_couple_rotations:
            return # In this case we're good without checking colinearity 

        # If we get here, inertia tensor must be nonsingular for the element to work
        J = self._accumulate_inertia_tensor(None)
        if np.linalg.matrix_rank(J) < 3:
            raise ValueError(f'Independent nodes are colinear on RBE3: {", ".join((x.name for x in independent_nodes))}')
        

    def set_penalty_stiffness(self, penalty_stiffness:float|None):
        """
        Sets the penalty stiffness to the provided value, or reset by passing None. 
        This method does nothing if a penalty stiffness is already set. 

        :param penalty_stiffness: A penalty stiffness for this element. For the element to work as intended, 
                                  this stiffness must be higher than surrounding stiffnesses. 
                                  A suggested value is 1e5 times the highest pre-existing stiffness in the model.
                                  This value must be positive. 
        :type penalty_stiffness: float|None
        """
        # Set the stiffness only if the current stiffness or the input is None
        if self._stiffness is None or penalty_stiffness is None:
            self._stiffness = penalty_stiffness

    def K(self):
        """
        Returns a stiffness matrix for this element. 

        The stiffness matrix enforces constraint equations using a penalty stiffness, 
        which must be set beforehand by set_penalty_stiffness. 
        """

        # Check penalty stiffness has been set
        if self._stiffness is None:
            raise ValueError('RBE3: Tried to build stiffness matrix without setting the penalty stiffness.')

        nnodes = len(self.independent_nodes)

        # Store positions of independent nodes
        xyzs = np.stack([[node.X, node.Y, node.Z] for node in self.independent_nodes], axis=0)

        # Weighted average position of independent nodes 
        xyz_c = np.average(xyzs, axis=0, weights=self.weights)

        # Position of reference node
        xyz_ref = np.array([self.reference_node.X, self.reference_node.Y, self.reference_node.Z])

        # Populate coefficient matrix. This has 6 columns per node including the reference node, 
        # 3 or 6 rows depending on whether we couple rotation or not
        if self._do_couple_rotations:
            coeffs = np.zeros((6, 6*(nnodes + 1)))
        else:
            coeffs = np.zeros((3, 6*(nnodes + 1)))

        I_3x3 = np.eye(3)

        # Populate coefficient matrix with translation-translation parts. These are
        # [w_1, 0, 0, 0, 0, 0,    w_2, 0, 0, 0, 0, 0, ...,  -1, 0, 0, 0, 0, 0], 
        # [0, w_1, 0, 0, 0, 0,    0, w_2, 0, 0, 0, 0, ...,  0, -1, 0, 0, 0, 0], 
        # [0, 0, w_1, 0, 0, 0,    0, 0, w_2, 0, 0, 0, ...,  0, 0, -1, 0, 0, 0]
        # Because (considering translations only) we have 
        # sum(w_i * u_i) = u_ref => sum(w_i * u_i) - u_ref = 0.0
        # These are all we need if (1) we are not coupling rotations and 
        # (2) reference node coincides with the centroid
        for i in range(nnodes):
            coeffs[0:3, 6*i:6*i+3] = self.weights[i] * I_3x3

        # Last block is a plain negative identity matrix (these are the coefficients for u_ref)
        coeffs[0:3, -6:-3] = -I_3x3

        # If the reference node coincides with the independent node centroid and we are not coupling 
        # rotations, we are actually finished. Stiffness is k * C.T @ C 
        if not self._do_couple_rotations and np.allclose(xyz_c, xyz_ref, rtol=0):
            K_el = self._stiffness * (coeffs.T @ coeffs)
            return K_el

        # Accumulate inertia tensor of the independent node arrangement
        J = self._accumulate_inertia_tensor(xyzs)

        # If the reference node is offset from the centroid, there are additional coupling terms 
        # on the (w_i * I_3x3) blocks because the reference node gets an extra displacement 
        # that is (centroid rotation x (xyz_ref - xyz_c)) 
        # Skew symmetric matrices [r×] are used do cross products with the coefficient matrix
        r_ref_x = self._skew_symmetric(xyz_ref - xyz_c)
        for i,xyz in enumerate(xyzs):
            ri_x = self._skew_symmetric(xyz - xyz_c)

            invJ_ri_x = np.linalg.solve(J, ri_x)

            coeffs[0:3, 6*i:6*i + 3] -= self.weights[i] * (r_ref_x @ invJ_ri_x)

            # In addition, if we are coupling rotation of the reference node to displacements 
            # of the independent nodes, the blocks on the lower three rows are w_i * inv(J) * [r_i x]
            if self._do_couple_rotations:
                coeffs[3:6, 6*i:6*i + 3] = self.weights[i] * invJ_ri_x

        # If we're coupling rotations, there is -I_3x3 on the entries for theta_ref
        if self._do_couple_rotations:
            coeffs[3:6, -3:] = -I_3x3
        
        # Scaling rows by a length scale makes it dimensionally consistent with the global K 
        # We'll use the average distance between outer node and reference nodes
        length_scale = np.average(np.linalg.norm(xyzs - xyz_ref, axis=1)) 
        coeffs[3:6, :] *= length_scale

        # This penalty stiffness (k * C.T @ C) can be assembled like the stiffness for other elements
        K_el = self._stiffness * (coeffs.T @ coeffs)

        return K_el

    def nodes(self) -> List[Node3D]:
        """
        Returns a list with the independent nodes as well as the reference node. 
        Reference node comes last. 
        """
        return [*self.independent_nodes, self.reference_node]

    def set_node(self, node:Node3D, i:int):
        """
        Replaces a node at the index i. Order is independent nodes, then reference node, like nodes(). 
        i=-1 means the reference node (which is also the last node in the ordering)
        """
        if i == -1 or i == len(self.independent_nodes):
            self.reference_node = node

        elif i >= 0 and i < len(self.independent_nodes):
            self.independent_nodes[i] = node

        else:
            raise IndexError(f'Index {i} out of range [-1, {len(self.independent_nodes)}]')

    def F(self, combo_name:str='Combo 1'):
        """
        Returns the forces on the element 
        """

        return self.K() @ self.D(combo_name)

    def D(self, combo_name:str='Combo 1') -> np.ndarray[np.float64]:
        """
        Returns the global displacement vector for the given load combination
        """

        # Populate displacement vector
        nodes = self.nodes()
        u = np.zeros(6 * len(nodes))

        for i,node in enumerate(nodes):
            u[6*i + 0] = node.DX[combo_name]
            u[6*i + 1] = node.DY[combo_name]
            u[6*i + 2] = node.DZ[combo_name]
            u[6*i + 3] = node.RX[combo_name]
            u[6*i + 4] = node.RY[combo_name]
            u[6*i + 5] = node.RZ[combo_name]

        return u

    def _accumulate_inertia_tensor(self, xyzs:np.ndarray|None) -> np.ndarray:
        if xyzs is None:
            xyzs = np.stack([[node.X, node.Y, node.Z] for node in self.independent_nodes], axis=0)

        xyz_c = np.average(xyzs, axis=0, weights=self.weights)
        I_3x3 = np.eye(3)

        J = np.zeros((3,3)) 
        for w_i, xyz in zip(self.weights, xyzs):
            r_i = xyz - xyz_c 
            J += w_i * (r_i@r_i * I_3x3 - np.outer(r_i, r_i))

        return J        
        
    @staticmethod
    def _skew_symmetric(xyz:np.ndarray) -> np.ndarray:
        # Returns a skew-symmetric matrix A such that A*v is the cross product xyz × v
        return np.array([[0.0, -xyz[2], xyz[1]], 
                        [xyz[2], 0.0, -xyz[0]],
                        [-xyz[1], xyz[0], 0.0]])