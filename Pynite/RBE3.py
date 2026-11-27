from typing import Iterable, List

import numpy as np

from Pynite import FEModel3D
from Pynite.Node3D import Node3D

class RBE3:
    def __init__(self, model:FEModel3D, name:str, dependent_node:Node3D, independent_nodes:Iterable[Node3D]):
        """
        
        """

        self.name:str = name
        self.ID : int | None = None 
        self.dependent_node: Node3D = dependent_node
        self.independent_nodes:List[Node3D] = list(independent_nodes)
        #self.weights:np.ndarray[float] = np.array(weights) if weights else None

    def K(self, penalty_stiffness):
        """
        
        """



        # Translation u_c and small rotation θ that minimizes 
        # sum(w_i * |u_i - (u_c + θ × r_i)|² ) where r_i is a vector from xyz_c to node 

        # For displacement dofs: 
        # The constraint equation is, with w_i normalized such that sum(w_i) = 1.0 
        # u_c = sum(w_i * u_i), or 
        # sum(w_i * u_i) - u_c = 0.0, or 
        # [w_0 w_1 ... w_n, -1.0].T * [u_0, u_1, ..., u_n, u_c]

        # Weighted centroid 
        nnodes = len(self.independent_nodes)
        

        # Weights, for now they're all 1/n (only relative scale matters, we normalize so the sum is 1)
        coeffs = np.zeros((6, 6*(nnodes + 1)))
        I_3x3 = np.eye(3)

        # Populate displacement part with 
        # [-1/n, 0, 0, 0, 0, 0,    -1/n, 0, 0, 0, 0, 0, ...,  1, 0, 0, 0, 0, 0], 
        # [0, -1/n, 0, 0, 0, 0,    0, -1/n, 0, 0, 0, 0, ...,  0, 1, 0, 0, 0, 0]
        for i in range(nnodes):
            coeffs[0:3, 6*i:6*i+3] = -1.0/nnodes * I_3x3

        # The last block to the right gets a plain identity matrix
        coeffs[0:3, -6:-3] = I_3x3

        return penalty_stiffness * (coeffs.T @ coeffs) # Can return here if we're coupling displacements only

    
        # Calculate weighted centroid of independent nodes
        
        xyzs = np.empty((nnodes, 3))
        for i,node in enumerate(self.independent_nodes):
            xyzs[i, 0] = node.X
            xyzs[i, 1] = node.Y
            xyzs[i, 2] = node.Z 

        # Position of dependent node
        xyz_dep = np.array([self.dependent_node.X, self.dependent_node.Y, self.dependent_node.Z]).reshape((1, 3))

        # Average position of independent nodes 
        xyz_c = np.sum(xyzs, axis=0) / nnodes

        # Accumulate inertia tensor 
        J = np.zeros((3,3)) # Inertia tensor 
        for xyz in xyzs:
            r_i = xyz - xyz_c 
            w_i = 1.0 / nnodes 
            J += w_i * (r_i@r_i * np.eye(3) - np.outer(r_i, r_i))

        # Contribution from each independent node to the rotation of the dependent node is 
        # sum(w_i inv(J) (r_i x u)
        # Since we want coefficients on u, we write r_i as a cross product matrix 
        # coeffs = sum(w_i inv(J) [r_i])
        for i,node in enumerate(self.independent_nodes):
            w_i = 1.0 / nnodes 
            r_i = xyzs[i] - xyz_c
            r_i_ss = np.array([[0.0, -r_i[2], r_i[1]], 
                               [r_i[2], 0.0, -r_i[0]],
                               [-r_i[1], r_i[0], 0.0]])
            coeffs_i = w_i * np.linalg.solve(J, r_i_ss)

            # Assign coefficients for this node to appropriate block of coefficient matrix 
            coeffs[3:6, 6*i:6*i + 3] += coeffs_i
            

        # This penalty stiffness (w.T * w) can be assembled like the stiffness for any regular element 
        penalty_stiffness = penalty_stiffness * (coeffs.T @ coeffs)

        return penalty_stiffness

    def get_all_nodes(self) -> List[Node3D]:
        return [*self.independent_nodes, self.dependent_node]


        


