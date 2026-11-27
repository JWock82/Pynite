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

        # Calculate weighted centroid of independent nodes
        nnodes = len(self.independent_nodes)
        xyzs = np.empty((nnodes, 3))
        for i,node in enumerate(self.independent_nodes):
            xyzs[i, 0] = node.X
            xyzs[i, 1] = node.Y
            xyzs[i, 2] = node.Z 

        # This is the coordinates of the dependent node 
        xyz_dep = np.array([self.dependent_node.X, self.dependent_node.Y, self.dependent_node.Z]).reshape((1, 3))

        # Translation u_c and small rotation θ that minimizes 
        # sum(w_i * |u_i - (u_c + θ × r_i)|² ) where r_i is a vector from xyz_c to node 

        # For displacement dofs: 
        # The constraint equation is, with w_i normalized such that sum(w_i) = 1.0 
        # u_c = sum(w_i * u_i), or 
        # sum(w_i * u_i) - u_c = 0.0, or 
        # [w_0 w_1 ... w_n, -1.0].T * [u_0, u_1, ..., u_n, u_c]

        # Weighted centroid 
        #xyz_c = np.sum(xyzs * weights) / sum(weights)

        # Weights, for now they're all 1/n (only relative scale matters, we normalize so the sum is 1)
        coeffs = np.tile(-np.eye(6), nnodes + 1) # This is <nnodes> identity matrices stacked one after another
        coeffs[:-6:, :-6] *= -1.0/nnodes # All of them except the rightmost should have coeffs of -1/nnodes

        # This penalty stiffness (w.T * w) can be assembled like the stiffness for any regular element 
        penalty_stiffness = penalty_stiffness * (coeffs.T @ coeffs)

        return penalty_stiffness

    def get_all_nodes(self) -> List[Node3D]:
        return [*self.independent_nodes, self.dependent_node]


        


