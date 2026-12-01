from typing import Iterable, List

import numpy as np

from Pynite import FEModel3D
from Pynite.Node3D import Node3D

class RBE3:
    def __init__(self, model:FEModel3D, name:str, reference_node:Node3D, independent_nodes:Iterable[Node3D]):
        """
        
        """

        self.name:str = name
        self.ID : int | None = None 
        self.reference_node: Node3D = reference_node
        self.independent_nodes:List[Node3D] = list(independent_nodes)
        #self.weights:np.ndarray[float] = np.array(weights) if weights else None

        self._stiffness:float = 0.0

    def set_penalty_stiffness_if_undefined(self, penalty_stiffness):
        """
        If a penalty stiffness is not yet defined for this element, sets it to the provided value. 
        Does nothing if the penalty stiffness has been set previously. 

        :param penalty_stiffness: A penalty stiffness for this element. For the element to work as intended, 
                                  this stiffness must be higher than surrounding stiffnesses. 
                                  A suggested value is 1e6 times the highest pre-existing stiffness in the model.
                                  This value must be positive. 
        :type penalty_stiffness: float 
        """
        if self._stiffness <= 0.0 and penalty_stiffness >= 0.0:
            self._stiffness = penalty_stiffness

    def K(self):
        """
        
        """


        # Translation u_c and small rotation θ that minimizes 
        # sum(w_i * |u_i - (u_c + θ × r_i)|² ) where r_i is a vector from xyz_c to node 

        # For displacement dofs: 
        # The constraint equation is, with w_i normalized such that sum(w_i) = 1.0 
        # u_c = sum(w_i * u_i), or 
        # sum(w_i * u_i) - u_c = 0.0, or 
        # [w_0 w_1 ... w_n, -1.0].T * [u_0, u_1, ..., u_n, u_c]
        # u_i is a scalar translation component, so there are three equations like the one above for translations, so we do 

        """
        [[w_0  0  0  0  0  0  w_1  0  0  ... w_n  0  0  0  0  0  -1.0  0  0  0  0  0]  [ u_0x ]     [ 0 ]
         [0  w_0  0  0  0  0  0  w_1  0  ... 0  w_n  0  0  0  0  0  -1.0  0  0  0  0]  [ u_0y ]     [ 0 ]
         [0  0  w_0  0  0  0  0  0  w_1  ... 0  0  w_n  0  0  0  0  0  -1.0  0  0  0]  [ u_0z ]  =  [ 0 ]
                                                                                       [ θ_0x ]     [ 0 ]
               - here goes rotation coefficients -                                     [ θ_0y ]     [ 0 ]
                                                                                    ]] [ θ_0z ]     [ 0 ]
                                                                                       [ u_1x ]
                                                                                        ...
                                                                                       [ u_cx ]
                                                                                       [ u_cy ]
                                                                                       [ u_cz ]
                                                                                       [ θ_cx ]
                                                                                       [ θ_cy ]
                                                                                       [ θ_cz ]
        """

        """
        I.e the contribution of u_i to u_c is w_i*u_i (all weights are w_i = 1/n)

        The contribution of u_i to θ_c is w_i inv(J) (r_i x u_i), or 
        w_i inv(J) [r_ix]  where r_ix is a cross product matrix of r_i and J = sum(|r_i|²*I - outer(r_i, r_i))

        Here u_i is the translation vector, meaning that w_i inv(J) [r_ix] is a 3x3 matrix that adds onto the coefficients for displacements 
        """

        include_rot = True

        # Weighted centroid 
        nnodes = len(self.independent_nodes)        

        # Weights, for now they're all 1/n (only relative scale matters, we normalize so the sum is 1)
        coeffs = np.zeros((6, 6*(nnodes + 1)))
        I_3x3 = np.eye(3)
        w_i = 1.0 / nnodes # Common weight for all nodes

        # Populate displacement part with 
        # [1/n, 0, 0, 0, 0, 0,   -1/n, 0, 0, 0, 0, 0, ...,  -1, 0, 0, 0, 0, 0], 
        # [0, 1/n, 0, 0, 0, 0,    0, 1/n, 0, 0, 0, 0, ...,  0, -1, 0, 0, 0, 0]
        for i in range(nnodes):
            coeffs[0:3, 6*i:6*i+3] = w_i * I_3x3

        # The last two blocks to the right gets a plain (negative) identity matrix
        coeffs[0:3, -6:-3] = -I_3x3
        if include_rot:
            coeffs[3:6, -3:]   = -I_3x3
            
        # Calculate weighted centroid of independent nodes        
        xyzs = np.empty((nnodes, 3))
        for i,node in enumerate(self.independent_nodes):
            xyzs[i, 0] = node.X
            xyzs[i, 1] = node.Y
            xyzs[i, 2] = node.Z 

        # Average position of independent nodes 
        xyz_c = np.sum(xyzs, axis=0) / nnodes

        #   Position of reference node
        xyz_ref = np.array([self.reference_node.X, self.reference_node.Y, self.reference_node.Z])

        # Accumulate inertia tensor 
        J = np.zeros((3,3)) # Inertia tensor 
        for xyz in xyzs:
            r_i = xyz - xyz_c 
            J += w_i * (r_i@r_i * np.eye(3) - np.outer(r_i, r_i))

        # Create cross product matrix for arm between xyz_c and xyc_dep 
        r_ref_x = self._skew_symmetric(xyz_ref - xyz_c)

        # Contribution from each independent node to the rotation of the dependent node is 
        # sum(w_i inv(J) (r_i x u)
        # Since we want coefficients on u, we write r_i as a cross product matrix 
        # coeffs = sum(w_i inv(J) [r_i])
        for i,xyz in enumerate(xyzs):
            r_i = xyz - xyz_c
            r_i_ss = self._skew_symmetric(r_i)

            invJ_ri_x = np.linalg.solve(J, r_i_ss)

            # Assign coefficients for this node to appropriate block of coefficient matrix 
            coeffs[0:3, 6*i:6*i + 3] -= w_i * (r_ref_x @ invJ_ri_x)
            coeffs[3:6, 6*i:6*i + 3] = w_i * invJ_ri_x

        # This penalty stiffness (w.T * w) can be assembled like the stiffness for any regular element 
        K_el = self._stiffness * (coeffs.T @ coeffs)
        return K_el

    def get_all_nodes(self) -> List[Node3D]:
        return [*self.independent_nodes, self.reference_node]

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
        nodes = self.get_all_nodes()
        u = np.zeros(6 * len(nodes))

        for i,node in enumerate(nodes):
            u[6*i + 0] = node.DX[combo_name]
            u[6*i + 1] = node.DY[combo_name]
            u[6*i + 2] = node.DZ[combo_name]
            u[6*i + 3] = node.RX[combo_name]
            u[6*i + 4] = node.RY[combo_name]
            u[6*i + 5] = node.RZ[combo_name]

        return u

    @staticmethod
    def _skew_symmetric(xyz:np.ndarray) -> np.ndarray:
        return np.array([[0.0, -xyz[2], xyz[1]], 
                        [xyz[2], 0.0, -xyz[0]],
                        [-xyz[1], xyz[0], 0.0]])



        


