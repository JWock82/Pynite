from __future__ import annotations  # Allows more recent type hints features
from typing import TYPE_CHECKING
from math import isclose

import warnings

from numpy import array, zeros, subtract, matmul, asarray, isfinite, vstack, ndarray, concatenate, bincount, diag, copy
from numpy.linalg import solve, norm, LinAlgError

from Pynite.LoadCombo import LoadCombo
from Pynite.Section import PLASTIC_TOL

if TYPE_CHECKING:
    from Pynite.FEModel3D import FEModel3D
    from numpy import float64
    from numpy.typing import NDArray
    from scipy.sparse import lil_matrix


def _prepare_model(model: FEModel3D, n_modes: int = 0) -> None:
    """Prepares a model for analysis by ensuring at least one load combination is defined, generating all meshes that have not already been generated, activating all non-linear members, and internally numbering all nodes and elements.

    :param model: The model being prepared for analysis.
    :type model: FEModel3D
    :param n_modes: The number of modes to be used for modal analysis. Default is 0.
    :type n_modes: int
    """

    # Clear the previous solution type. Member methods change their behavior based on it (for
    # example, a 'Pushover' solution reads member forces from the pushover's step-by-step
    # history). A new analysis starts with no solution until its solver sets one.
    model.solution = None

    # Reset any nodal displacements
    model._D = {}
    for node in model.nodes.values():
        node.DX = {}
        node.DY = {}
        node.DZ = {}
        node.RX = {}
        node.RY = {}
        node.RZ = {}

    # Ensure there is at least 1 load combination to solve if the user didn't define any
    if model.load_combos == {}:
        # Create and add a default load combination to the dictionary of load combinations
        model.load_combos['Combo 1'] = LoadCombo('Combo 1', factors={'Case 1':1.0})

    # Remove any modal load combinations from prior modal analyses
    to_remove = [name for name, combo in model.load_combos.items() if combo.combo_tags != None and 'modal' in combo.combo_tags]
    for name in to_remove:
        model.load_combos.pop(name)

    # Set up new load combinations for modal analysis if necessary
    for i in range(n_modes):
        model.add_load_combo(f'Mode {i + 1}', {}, ['modal'])

    # Generate all basic meshes that haven't been generated yet or need updating
    for mesh in model.meshes.values():
        if not mesh.is_generated or mesh.needs_update:
            mesh.generate()

    # Generate all shear wall meshes that haven't been generated yet or need updating
    for shear_wall in model.shear_walls.values():
        if not shear_wall.is_generated or shear_wall.needs_update:
            shear_wall.generate()

    # Generate all mat foundation meshes that haven't been generated yet or need updating
    for mat in model.mats.values():
        if not mat.is_generated or mat.needs_update:
            mat.generate()

    # Activate all springs and members for all load combinations
    for spring in model.springs.values():
        for combo_name in model.load_combos.keys():
            spring.active[combo_name] = True

    # Activate all support springs for all load combinations
    for node in model.nodes.values():
        for spring in (node.spring_DX, node.spring_DY, node.spring_DZ, node.spring_RX, node.spring_RY, node.spring_RZ):
            if spring[0] is not None:
                spring[2] = {combo_name: True for combo_name in model.load_combos}

    # Activate all physical members for all load combinations
    for phys_member in model.members.values():
        for combo_name in model.load_combos.keys():
            phys_member.active[combo_name] = True

    # Reset all penalty stiffnesses for RBE3 elements
    for rbe3 in model.rbe3s.values():
        rbe3.set_penalty_stiffness(None)

    # Assign an internal ID to all nodes and elements in the model. This number is different from the name used by the user to identify nodes and elements.
    _renumber(model)


def _identify_combos(model: FEModel3D, combo_tags: list[str] | None = None) -> list[LoadCombo]:
    """Returns a list of load combinations that are to be run based on tags given by the user.

    :param model: The model being analyzed.
    :type model: FEModel3D
    :param combo_tags: A list of tags used for the load combinations to be evaluated. Defaults to `None` in which case all load combinations will be added to the list of load combinations to be run.
    :type combo_tags: list, optional
    :return: A list containing the load combinations to be analyzed.
    :rtype: list
    """

    # Identify which load combinations to evaluate
    if combo_tags is None:
        # Evaluate all load combinations if not tags have been provided
        combo_list = list(model.load_combos.values())
    else:
        # Initialize the list of load combinations to be evaluated
        combo_list = []
        # Step through each load combination in the model
        for combo in model.load_combos.values():
            # Check if this load combination is tagged with any of the tags we're looking for
            if combo.combo_tags is not None and any(tag in combo.combo_tags for tag in combo_tags):
                # Add the load combination to the list of load combinations to be evaluated
                combo_list.append(combo)

    # Return the list of load combinations to be evaluated
    return combo_list


def _check_stability(model: FEModel3D, K: NDArray[float64]) -> None:
    """
    Identifies nodal instabilities in a model's stiffness matrix.
    """

    # Initialize the `unstable` flag to `False`
    unstable = False

    # Step through each diagonal term in the stiffness matrix
    for i in range(K.shape[0]):

        # Determine which node this term belongs to
        node = [node for node in model.nodes.values() if node.ID == int(i/6)][0]

        # Determine which degree of freedom this term belongs to
        dof = i % 6

        # Check to see if this degree of freedom is supported
        if dof == 0:
            supported = node.support_DX
        elif dof == 1:
            supported = node.support_DY
        elif dof == 2:
            supported = node.support_DZ
        elif dof == 3:
            supported = node.support_RX
        elif dof == 4:
            supported = node.support_RY
        elif dof == 5:
            supported = node.support_RZ

        # Check if the degree of freedom on this diagonal is unstable
        if isclose(K[i, i], 0) and not supported:

            # Flag the model as unstable
            unstable = True

            # Identify which direction this instability affects
            if i%6 == 0:
                direction = 'for translation in the global X direction.'
            if i%6 == 1:
                direction = 'for translation in the global Y direction.'
            if i%6 == 2:
                direction = 'for translation in the global Z direction.'
            if i%6 == 3:
                direction = 'for rotation about the global X axis.'
            if i%6 == 4:
                direction = 'for rotation about the global Y axis.'
            if i%6 == 5:
                direction = 'for rotation about the global Z axis.'

            # Print a message to the console
            print('* Nodal instability detected: node ' + node.name + ' is unstable ' + direction)

    if unstable:
        raise Exception('Unstable node(s). See console output for details.')

    return


# Exception message shared by the global-instability checks below
_SINGULAR_MSG = ('The stiffness matrix is singular, which implies rigid body motion. The structure '
                 'is unstable. Aborting analysis.')


def _factorize_K11(K11):
    """Factorizes the sparse partitioned stiffness matrix ``K11`` once, so it can be reused.

    In a linear analysis the stiffness matrix is the same for every load combination; only the
    right-hand side changes. ``spsolve`` factorizes the matrix again on every call, which is the most
    expensive part of each solution. An LU factorization (``scipy.sparse.linalg.splu``) can be
    computed once and then applied to any number of right-hand sides at the cost of a forward and a
    back substitution.

    If the factorization fails (``splu`` raises ``RuntimeError`` when the matrix is exactly
    singular), ``None`` is returned. The caller then falls back to ``spsolve`` for each load
    combination, so an unstable model is reported exactly as it was before.

    :param K11: The partitioned stiffness matrix for the unknown displacements (SciPy sparse).
    :return: A function that takes a right-hand side and returns the solved displacements, or
             ``None`` if the matrix could not be factorized.
    """

    from scipy.sparse.linalg import splu

    try:
        # `splu` requires the compressed sparse column (csc) format
        lu = splu(K11.tocsc())
    except RuntimeError:
        # Exactly singular matrix: let the per-combination `spsolve` path handle and report it
        return None

    # The `solve` method of the factorization solves K11 @ x = rhs for a given rhs
    return lu.solve


def _solve_unknown_disp(K11, rhs, sparse: bool = True, check_stability: bool = True, tol: float = 1e-6,
                        solver=None):
    """Solves ``K11 @ x = rhs`` for the unknown displacements, raising on a singular stiffness matrix.

    The nodal stability check (:func:`_check_stability`) only catches degrees of freedom with a zero
    stiffness on the diagonal. It does not catch *global* instability, where every diagonal term is
    non-zero but the assembled matrix is still rank-deficient -- for example a mechanism created by
    member end releases (a beam with an internal hinge and no support there), or a structure with
    insufficient supports (rigid body motion). In those cases the underlying solvers do not reliably
    report the problem: ``scipy.sparse.linalg.spsolve`` may return ``NaN`` (with only a
    ``MatrixRankWarning``) or even finite-but-meaningless values, and ``numpy.linalg.solve`` may miss
    the singularity due to floating point round-off. The model then silently reports erroneous
    results.

    When ``check_stability`` is ``True`` the computed displacements are verified against equilibrium
    by measuring the relative residual ``||K11 @ x - rhs|| / ||rhs||``. A stable structure -- even a
    numerically ill-conditioned one -- solves to within round-off (the direct solvers are backward
    stable), whereas a singular system yields ``NaN``/``inf`` or finite values with an O(1) residual.
    For the homogeneous ``rhs == 0`` edge case, an invertible system has the unique solution
    ``x == 0``; a non-zero solved displacement is therefore treated as unstable. These checks are
    robust indicators of global instability that, unlike inspecting the factorization's pivot
    magnitudes, do not misclassify legitimately ill-conditioned but stable models. When
    ``check_stability`` is ``False`` the bare solvers are used unchanged.

    :param K11: The partitioned stiffness matrix for the unknown displacements (square, ``n``x``n``).
    :param rhs: The right-hand side vector (shape ``(n, 1)``).
    :param sparse: Whether ``K11`` is a SciPy sparse matrix. Defaults to ``True``.
    :param check_stability: Whether to check for global instability after solving. Defaults to ``True``.
    :param tol: Relative residual above which the matrix is treated as singular. Defaults to ``1e-6``.
    :param solver: Optional function returned by :func:`_factorize_K11` for this ``K11``. When given
                   (sparse case only), it is used instead of ``spsolve``, so the matrix is not
                   factorized again. The stability check below is applied the same way. Defaults to
                   ``None``.
    :raises Exception: If the stiffness matrix is singular (the structure is unstable).
    :return: The solved displacement vector, shape ``(n, 1)``.
    """

    singular_warning = False
    if sparse:
        from scipy.sparse.linalg import MatrixRankWarning, spsolve

        K = K11.tocsr()
        if solver is not None:
            # Reuse the factorization computed once by `_factorize_K11` (forward and back
            # substitution only). A nearly singular matrix is still caught by the residual check below.
            x = solver(asarray(rhs, dtype=float))
        else:
            # A singular matrix makes `spsolve` emit a `MatrixRankWarning`; we detect that case below
            # via the residual/finiteness check and raise a descriptive error, so suppress the bare
            # warning.
            with warnings.catch_warnings(record=True) as caught_warnings:
                warnings.simplefilter('always', MatrixRankWarning)
                x = spsolve(K, rhs)
            singular_warning = any(warning.category is MatrixRankWarning for warning in caught_warnings)
    else:
        K = asarray(K11, dtype=float)
        try:
            x = solve(K, rhs)
        except LinAlgError as exc:
            raise Exception(_SINGULAR_MSG) from exc

    x = asarray(x, dtype=float).reshape(len(x), 1)

    if check_stability:
        residual = norm(K @ x - rhs)
        rhs_norm = norm(rhs)
        if rhs_norm > 0:
            unstable = residual > tol * rhs_norm
        else:
            # For a homogeneous system, an invertible matrix has the unique solution x == 0, so an
            # absolute displacement tolerance is appropriate here.
            unstable = norm(x) > tol

        if (sparse and singular_warning) or not isfinite(x).all() or unstable:
            raise Exception(_SINGULAR_MSG)

    return x


def _first_order(model: FEModel3D, combo_name: str, P1: NDArray[float64], FER1: NDArray[float64], D1_indices: list[int], D2_indices: list[int], D2: NDArray[float64], log: bool = True, sparse: bool = True, check_stability: bool = False, max_iter: int = 30, spring_tolerance: float = 0, member_tolerance: float = 0, num_steps: int = 1) -> None:
    """Performs the shared first-order elastic/tension-compression-only solution path.

    This helper is used by both ``FEModel3D.analyze`` and pushover preload so the normal
    first-order workflow lives in one place.
    """

    # Calculate the incremental enforced displacement vector
    Delta_D2 = D2/num_steps

    # Calculate the incremental global fixed end reaction vector
    Delta_FER1 = FER1/num_steps

    # Calculate the incremental global nodal force vector
    Delta_P1 = P1/num_steps

    # Apply the load incrementally
    load_step = 1
    while load_step <= num_steps:

        # Keep track of the number of iterations in this load step
        iter_count = 1
        convergence = False
        divergence = False

        # Iterate until convergence or divergence occurs
        while convergence == False and divergence == False:

            # Check for tension/compression-only divergence
            if iter_count > max_iter:
                divergence = True
                raise Exception('Model diverged during tension/compression-only analysis')

            # Report which load step we are on
            if log:
                print(f'- Analyzing load step #{str(load_step)}')

            # Get the partitioned global stiffness matrix K11, K12, K21, K22
            if sparse == True:
                K11, K12, K21, K22 = _partition(model, model.Ke(combo_name, log, check_stability, sparse).tocsr(), D1_indices, D2_indices)
            else:
                K11, K12, K21, K22 = _partition(model, model.Ke(combo_name, log, check_stability, sparse), D1_indices, D2_indices)

            if K11.shape == (0, 0):
                # All displacements are known, so Delta_D1 is an empty vector
                Delta_D1 = []
            else:
                # Calculate the unknown displacements Delta_D1. The partitioned stiffness matrix
                # originates as `coo` and is converted to `csr`/`csc` for mathematical operations.
                # `_solve_unknown_disp` also detects global instability (a singular matrix) that
                # the bare solvers can silently miss.
                if sparse == True:
                    rhs = subtract(subtract(Delta_P1, Delta_FER1), K12 @ Delta_D2)
                else:
                    rhs = subtract(subtract(Delta_P1, Delta_FER1), matmul(K12, Delta_D2))
                Delta_D1 = _solve_unknown_disp(K11, rhs, sparse, check_stability)

            # Store or sum the calculated displacements to the model and the nodes in the model
            if load_step == 1:
                _store_displacements(model, Delta_D1, Delta_D2, D1_indices, D2_indices, model.load_combos[combo_name])
            else:
                _sum_displacements(model, Delta_D1, Delta_D2, D1_indices, D2_indices, model.load_combos[combo_name])

            # Check for tension/compression-only convergence at this load step
            convergence = _check_TC_convergence(model, combo_name, log=log, spring_tolerance=spring_tolerance, member_tolerance=member_tolerance)

            if convergence == False:

                if log:
                    print(f'- Undoing load step #{load_step} due to failed convergence.')

                # Undo the latest analysis step to prepare for re-analysis of the load step
                _sum_displacements(model, -Delta_D1, -Delta_D2, D1_indices, D2_indices, model.load_combos[combo_name])

            else:
                # Move on to the next load step
                load_step += 1

            # Keep track of the number of tension/compression only iterations
            iter_count += 1

    # Flag the model as solved
    model.solution = 'Nonlinear TC'


def _PDelta(model: FEModel3D, combo_name: str, P1: NDArray[float64], FER1: NDArray[float64], D1_indices: list[int], D2_indices: list[int], D2: NDArray[float64], log: bool = True, sparse: bool = True, check_stability: bool = False, max_iter: int = 30) -> None:
    """Performs second order (P-Delta) analysis. This type of analysis is appropriate for most models using beams, columns and braces. Second order analysis is usually required by material-specific codes. Models with slender members and/or members with combined bending and axial loads will generally have more significant P-Delta effects. P-Delta effects in plates/quads are not considered by Pynite at this time.

    :param model: The finite element model to be solved.
    :type: FEModel3D
    :param combo_name: The name of the load combination to evaluate.
    :type combo_name: str
    :param P1: An array of the loads to apply.
    :type P1: numpy array
    :param FER1: An array of the fixed end reactions.
    :type FER1: numpy array
    :param log: Prints updates to the console if set to True. Default == False.
    :type log: bool, optional
    :param check_stability: When set to True, checks the stiffness matrix for any unstable degrees of freedom and reports them back to the console. This does add to the solution time. Defaults to True.
    :type check_stability: bool, optional
    :param max_iter: The maximum number of iterations permitted. If this value is exceeded the program will report divergence. Defaults to 30.
    :type max_iter: int, optional
    :param sparse: Indicates whether the sparse matrix solver should be used. A matrix can be considered sparse or dense depening on how many zero terms there are. Structural stiffness matrices often contain many zero terms. The sparse solver can offer faster solutions for such matrices. Using the sparse solver on dense matrices may lead to slower solution times. Be sure ``scipy`` is installed to use the sparse solver. Default is True.
    :type sparse: bool, optional
    :param check_stability: Indicates whether nodal stability should be checked. This slows down the analysis considerably, but can be useful for small models or for debugging. Default is `False`.
    :type check_stability: bool, optional
    :raises ValueError: Occurs when there is a singularity in the stiffness matrix, which indicates an unstable structure.
    :raises Exception: Occurs when a model fails to converge.
    """

    # Import `scipy` features if the sparse solver is being used
    if sparse == True:
        from scipy.sparse.linalg import spsolve

    convergence_TC = False  # Tracks tension/compression-only convergence
    divergence_TC = False   # Tracks tension/compression-only divergence
    iter_count_TC = 1

    # Iterate until either T/C convergence or divergence occurs. Perform at least 2 iterations for the P-Delta analysis.
    while convergence_TC == False and divergence_TC == False:

        # Inform the user which iteration we're on
        if log:
            print('- Beginning tension/compression-only iteration #' + str(iter_count_TC))

        # There will be 2 solution steps in the P-Delta analysis:
        # Step 1 - Analyze based on initial stiffness
        # Step 2 - Calculate geometric stiffness and add its effects
        for solution_step in [1, 2]:

            # Determine if the user has selected a sparse solution
            if sparse == True:

                if solution_step == 1:

                    # Calculate the partitioned initial stiffness matrices. These matrices must be recalculated on each T/C iteration due to tension/compression-only members deactivating or reactivating.
                    if log:
                        print('- Calculating initial stiffness matrix')
                    K11, K12, K21, K22 = _partition(model, model.Ke(combo_name, log, check_stability, sparse), D1_indices, D2_indices)

                    # The initial stiffness matrices are in `coo` format from construction. They will be converted to `csr` format for efficient mathematical operations.
                    K11 = K11.tocsr()
                    K12 = K12.tocsr()
                    K21 = K21.tocsr()
                    K22 = K22.tocsr()

                # Check if we are ready to calculate the geometric stiffness
                if solution_step == 2:

                    # After the first iteration, the geometric stiffness matrix will be added to the linear elastic stiffness matrix.
                    if log: print('- Calculating geometric stiffness matrix')
                    Kg11, Kg12, Kg21, Kg22 = _partition(model, model.Kg(combo_name, log, sparse, False), D1_indices, D2_indices)

                    # The Kg stiffness matrices are in `coo` format from construction. They will be converted to `csr` format for efficient addition. Note that the `+` operator performs matrix addition on `csr` matrices.
                    if log: print('- Summing initial & geometric stiffness matrices')
                    K11 = K11 + Kg11.tocsr()
                    K12 = K12 + Kg12.tocsr()
                    K21 = K21 + Kg21.tocsr()
                    K22 = K22 + Kg22.tocsr()

            # Determine if the user has selected a dense solution
            else:

                if solution_step == 1:

                    # Calculate the partitioned initial stiffness matrices. These matrices must be recalculated on each T/C iteration due to tension/compression-only members deactivating or reactivating.
                    K11, K12, K21, K22 = _partition(model, model.Ke(combo_name, log, check_stability, sparse), D1_indices, D2_indices)

                # Check if we are ready to calculate the geometric stiffness
                if solution_step == 2:

                    # After the first iteration, the geometric stiffness matrix will be added to the linear elastic stiffness matrix.
                    Kg11, Kg12, Kg21, Kg22 = _partition(model, model.Kg(combo_name, log, sparse, False), D1_indices, D2_indices)

                    K11 = K11 + Kg11
                    K12 = K12 + Kg12
                    K21 = K21 + Kg21
                    K22 = K22 + Kg22

            # Calculate the global displacement vector
            if log:
                print('- Calculating the global displacement vector')
            if K11.shape == (0, 0):
                # All displacements are known, so D1 is an empty vector
                D1 = []
            else:
                try:
                    # Calculate the displacements, `D1`
                    if sparse == True:
                        # The partitioned stiffness matrix is already in `csr` format. The `@` operator performs matrix multiplication on sparse matrices.
                        D1 = spsolve(K11.tocsr(), subtract(subtract(P1, FER1), K12.tocsr() @ D2))
                        D1 = D1.reshape(len(D1), 1)
                    else:
                        # The partitioned stiffness matrix is in `csr` format. It will be converted to a 2D dense array for mathematical operations.
                        D1 = solve(K11, subtract(subtract(P1, FER1), matmul(K12, D2)))

                except:
                    # Return out of the method if 'K' is singular and provide an error message
                    raise ValueError('The stiffness matrix is singular, which indicates that the structure is unstable.')

            # Store the calculated displacements
            _store_displacements(model, D1, D2, D1_indices, D2_indices, model.load_combos[combo_name])

        # Check whether the tension/compression-only analysis has converged and deactivate any members that are showing forces they can't hold
        convergence_TC = _check_TC_convergence(model, combo_name, log)

        # Report on convergence of tension/compression only analysis
        if convergence_TC == False:

            if log:
                print('- Tension/compression-only analysis did not converge on this iteration')
                print('- Tension/compression-only members will be deactivated or reactivated as necessary')
                print('- P-Delta analysis will be rerun')

            # Increment the tension/compression-only iteration count
            iter_count_TC += 1

        else:
            if log:
                print('- Tension/compression-only analysis converged after ' + str(iter_count_TC) + ' iteration(s)')

        # Check for divergence in the tension/compression-only analysis
        if iter_count_TC > max_iter:
            divergence_TC = True
            raise Exception('- Model diverged during tension/compression-only analysis')

    # Flag the model as solved
    model.solution = 'P-Delta'


class PushoverLimitReached(Exception):
    """Raised internally by the pushover solver when the structure can resist no further load.

    This is an expected outcome of a pushover analysis (it is usually the result being sought),
    not an error. `FEModel3D.analyze_pushover` catches it, records the load at which it happened,
    and ends the analysis of that load combination gracefully.

    :ivar kind: 'mechanism' when plastic hinges have formed a collapse mechanism,
                'limit_point' when the structure has reached a stability limit point (its
                tangent stiffness has vanished or become negative), or 'unstable' when the
                stiffness matrix could not be solved at all.
    :ivar stiffness_ratio: The current stiffness parameter (tangent stiffness along the pushover
                           load pattern relative to the initial tangent stiffness), when known.
    """

    def __init__(self, kind: str, message: str, stiffness_ratio: float | None = None) -> None:
        super().__init__(message)
        self.kind = kind
        self.stiffness_ratio = stiffness_ratio


def _sub_members(model: FEModel3D):
    """Yields every sub-member in the model.

    Pynite splits each physical member into sub-members wherever another node lies along its
    length. The sub-members are the actual finite elements used in the analysis, so plastic hinges
    form at sub-member ends (which is why intermediate nodes control where hinges can form).
    """
    for phys_member in model.members.values():
        yield from phys_member.sub_members.values()


def _pushover_K11(model: FEModel3D, combo_name: str, push_combo: str, step_num: int, D1_indices: list[int], D2_indices: list[int], log: bool, sparse: bool, check_stability: bool, P_Delta: bool):
    """Returns the partitioned tangent stiffness matrix `[K11]` for a pushover load step:
    the elastic stiffness, plus the plastic reduction matrix, plus (optionally) the geometric
    stiffness. `[K12]` is not needed because enforced displacements do not change during the
    pushover steps.

    The "tangent" stiffness is the structure's stiffness in its current state, for the next small
    load increment only. It changes from step to step as hinges form and axial forces change.

    "Partitioned" means the degrees of freedom are split into two groups: the free ones, whose
    displacements are unknown (`D1`), and the supported ones, whose displacements are known
    (`D2`). `[K11]` relates loads to displacements at the free degrees of freedom only, which is
    the part of the matrix needed to solve for the unknown displacements.
    """

    if log: print('- Calculating elastic stiffness matrix [Ke]')
    Ke11 = _partition(model, model.Ke(combo_name, log, check_stability, sparse), D1_indices, D2_indices)[0]

    # The plastic reduction matrix (Equation 10.16) is negative. Added to the elastic stiffness,
    # it removes the stiffness that would let a plastic hinge pick up more force than its yield
    # surface allows, while still letting the hinge rotate (and stretch) freely along the surface.
    # Members with no plastic hinges contribute nothing to it.
    if log: print('- Calculating plastic reduction matrix [Km]')
    Km11 = _partition(model, model.Km(combo_name, push_combo, step_num, log, sparse), D1_indices, D2_indices)[0]

    if sparse:
        # The matrices are in `coo` format from construction. Convert them to `csr` format for
        # efficient arithmetic.
        K11 = Ke11.tocsr() + Km11.tocsr()
    else:
        K11 = Ke11 + Km11

    # Add geometric stiffness if second-order effects were requested. Note that `combo_name` is
    # the primary load combination the pushover load is being added to. The axial forces used to
    # build `[Kg]` are the accumulated nonlinear member forces stored under that combination.
    if P_Delta:
        if log: print('- Calculating geometric stiffness matrix [Kg]')
        Kg11 = _partition(model, model.Kg(combo_name, log, sparse, False), D1_indices, D2_indices)[0]
        K11 = K11 + (Kg11.tocsr() if sparse else Kg11)

    return K11


def _check_pushover_stiffness(model: FEModel3D, combo_name: str, Delta_P: NDArray[float64], Delta_D1: NDArray[float64], P_Delta: bool, mechanism_tol: float) -> None:
    """Checks the tangent stiffness of the structure along the pushover load pattern, and raises
    `PushoverLimitReached` if the structure can resist no further load.

    The check uses the "current stiffness parameter" of Equation 12.26 (Section 12.4.1) of
    `Matrix Structural Analysis, 2nd Edition`, which the text attributes to Bergan et al.
    ("Solution Techniques for Nonlinear Finite Element Problems," Intl. J. Num. Meth. in Engr.,
    Vol. 12, 1978):

        S_i = {dD_1}^T{P_ref} / {dD_i}^T{P_ref}

    Here it is computed as the stiffness along the load pattern, `|dP|^2 / (dP . dD)`, divided by
    its value on the first pushover step. This is the same quantity normalized for the size of the
    load step, which is needed because steps are cut back so that plastic hinges form at the end
    of a step. S starts at 1, falls as the structure softens, and, as the text notes, becomes zero
    at a limit point (except at bifurcation points). A negative value means the structure is past
    a limit point.

    The text uses S to size load increments (Equation 12.27) and detects limit points by loss of
    positive definiteness of the stiffness matrix (Section 12.7). Declaring collapse when S falls
    below `mechanism_tol` is Pynite's own criterion, not the text's. It is used because the small
    residual stiffness kept at plastic hinges (`Pynite.Member3D.RESIDUAL_HINGE_STIFFNESS`, per
    footnote 5 of Section 12.7) keeps the stiffness matrix technically positive definite at a
    first-order mechanism.
    """

    Delta_P = asarray(Delta_P, dtype=float).reshape(-1)
    Delta_D1 = asarray(Delta_D1, dtype=float).reshape(-1)

    # Treat the whole structure as a single spring loaded along the pushover pattern. Its
    # stiffness is load/displacement, measured in the direction of the load:
    #   load_norm = dP . dP  (the size of the load increment, squared)
    #   work      = dP . dD  (the load increment times the displacement it caused, summed over
    #                         every degree of freedom; proportional to the work done by the load)
    #   k = load_norm/work   (the effective stiffness along the load pattern)
    load_norm = float(Delta_P @ Delta_P)
    work = float(Delta_P @ Delta_D1)

    # A load increment with no load on the free degrees of freedom (for example, a pushover made
    # up entirely of enforced displacements) carries no stiffness information
    if load_norm == 0.0:
        return

    # Zero or negative work means the structure deflected against the direction it was pushed, or
    # not at all. A structure in that state can't carry any more of this load pattern.
    if work <= 0.0:
        k0 = model._pushover_k0.get(combo_name)
        raise PushoverLimitReached(
            'limit_point',
            'the structure reached a stability limit point (its tangent stiffness along the '
            'pushover load pattern is no longer positive)',
            stiffness_ratio=(load_norm/work)/k0 if (k0 and work != 0.0) else None)

    k = load_norm/work

    # The first pushover step sets the reference stiffness
    k0 = model._pushover_k0.get(combo_name)
    if k0 is None:
        model._pushover_k0[combo_name] = k
        return

    # Compare the current stiffness to the initial stiffness. A small ratio means the structure
    # has almost no stiffness left against this load pattern. Without P-Delta that can only be
    # caused by plastic hinges (a mechanism); with P-Delta it may also be instability, so it is
    # reported as a limit point.
    ratio = k/k0
    if ratio < mechanism_tol:
        kind = 'limit_point' if P_Delta else 'mechanism'
        description = ('the structure reached a stability limit point' if P_Delta
                       else 'plastic hinges formed a collapse mechanism')
        raise PushoverLimitReached(
            kind,
            f'{description} (its tangent stiffness along the pushover load pattern dropped to '
            f'{ratio:.2e} of its initial value)',
            stiffness_ratio=ratio)


def _pushover_step(model: FEModel3D, combo_name: str, push_combo: str, step_num: int, Delta_P1: NDArray[float64], Delta_FER1: NDArray[float64], D1_indices: list[int], D2_indices: list[int], D2: NDArray[float64], log: bool = True, sparse: bool = True, check_stability: bool = False, tol: float = 0, P_Delta: bool = False, max_iter: int = 30, mechanism_tol: float = 1e-3, push_scale: float = 1.0) -> float:
    """Apply one trial pushover increment and retry it until the step is valid.

    This follows the plastic hinge method of Chapters 10 and 12 of `Matrix Structural Analysis,
    2nd Edition`. Each trial is checked, in this order, for:

    1. Tension/compression-only status changes. The step is repeated with the new status.
    2. Plastic hinges unloading elastically (a negative plastic deformation magnitude, `lambda`,
       Section 10.2.1). The step is repeated with those ends treated as elastic.
    3. A force point crossing the yield surface (a new hinge forming, Section 12.6). The
       increment is reduced so the hinge forms at the end of the step.

    Invalid trials are rolled back before the step is solved again. A valid trial commits its
    displacement and member force changes. In a second-order (`P_Delta`) analysis, the nodes are
    then moved to their deformed positions and the member forces rotated to match, so the next
    step starts from the deformed shape (Section 12.5).

    :param model: The finite-element model being analyzed.
    :param combo_name: The primary load combination receiving the increment.
    :param push_combo: The load combination defining the pushover pattern.
    :param step_num: The current pushover step number.
    :param Delta_P1: Partitioned unknown-DOF nodal force increment.
    :param Delta_FER1: Partitioned unknown-DOF fixed-end reaction increment.
    :param D1_indices: Global indices of the unknown degrees of freedom.
    :param D2_indices: Global indices of the known degrees of freedom.
    :param D2: Known/enforced displacement vector. Enforced displacements are applied in full by
               the primary load combination's preload, so they do not change during the pushover
               steps. This argument is only used for its shape.
    :param log: Whether to print progress messages. Defaults to ``True``.
    :param sparse: Whether to use sparse matrix operations. Defaults to ``True``.
    :param check_stability: Whether to check stiffness-matrix stability.
    :param tol: Tolerance for tension/compression-only convergence checks.
    :param P_Delta: Whether to include geometric stiffness effects.
    :param max_iter: Maximum number of retries allowed for this step.
    :param mechanism_tol: The structure is considered to have collapsed when its tangent stiffness
                          along the pushover load pattern falls below this fraction of its
                          initial value.
    :param push_scale: The fraction of one full pushover increment (one application of
                       `push_combo`) that `Delta_P1` and `Delta_FER1` represent.
                       Used to scale each member's own fixed end reactions.
    :return: Fraction of the requested increment accepted after cutbacks.
    :raises PushoverLimitReached: If the structure can resist no further load.
    :raises RuntimeError: If the step exceeds ``max_iter`` retries.
    """

    # Enforced displacements (support settlements, etc.) are applied in full by the primary load
    # combination before the pushover begins. They do not change during the pushover steps, so
    # their increment is zero.
    Delta_D2 = zeros(asarray(D2, dtype=float).shape)

    # Every hinge starts each step free to continue plastic flow. Hinges found to be unloading are
    # flagged below, and stay flagged (elastic) until the step is accepted.
    for sub_member in _sub_members(model):
        sub_member.i_reversal = False
        sub_member.j_reversal = False

    iter_count = 0
    step_ratio = 1.0
    last_reasons = []
    kept_plastic = set()

    # Each member's own local fixed end reactions for one full pushover increment. These must come
    # from the member itself: the global fixed end reaction vector sums the contributions of every
    # member framing into a node, so it cannot be used to recover a single member's end forces.
    member_fer = {sub_member.name: sub_member.fer(push_combo) for sub_member in _sub_members(model)}

    # The load step may need several attempts. Each attempt ("trial") is checked, and if anything
    # changed during it (a hinge formed partway, a hinge unloaded, a tension-only member went
    # slack), the trial is undone and the step is solved again with that change accounted for.
    while True:

        # Ensure the maximum number of retries has not been exceeded on this load step
        iter_count += 1
        if iter_count > max_iter:
            reasons = '; '.join(last_reasons) if last_reasons else 'non-convergent step validation checks'
            raise RuntimeError(
                f"Pushover load step {step_num} for load combination '{combo_name}' did not converge "
                f"after {max_iter} retries ({reasons}). "
                "Reduce the pushover increment, relax nonlinear demands, or increase max_iter."
            )

        # Form the tangent stiffness matrix for the current state of the structure
        K11 = _pushover_K11(model, combo_name, push_combo, step_num, D1_indices, D2_indices, log, sparse, check_stability, P_Delta)

        # Solve [K11]{dD1} = {dP1} for the displacement increment at the free degrees of freedom.
        # The load increment is the nodal loads minus the fixed end reactions from member loads
        # (member loads are converted to equivalent nodal loads this way). `step_ratio` shrinks
        # the increment when an earlier trial found a hinge forming partway through it.
        if log: print('- Calculating changes to the global displacement vector')
        Delta_P = step_ratio*subtract(Delta_P1, Delta_FER1)
        if K11.shape == (0, 0):
            # All displacements are known, so D1 is an empty vector
            Delta_D1 = zeros((0, 1))
        else:
            try:
                if sparse:
                    from scipy.sparse.linalg import spsolve
                    with warnings.catch_warnings():
                        # A singular matrix is reported below as an unstable structure
                        warnings.simplefilter('ignore')
                        Delta_D1 = spsolve(K11.tocsr(), Delta_P)
                    Delta_D1 = asarray(Delta_D1).reshape(-1, 1)
                else:
                    Delta_D1 = solve(K11, Delta_P)
            # A singular (or nearly singular) stiffness matrix means the structure has no stiffness
            # against some pattern of movement: it has become unstable
            except (LinAlgError, RuntimeError, ValueError) as exc:
                raise PushoverLimitReached('unstable', f'the stiffness matrix became singular ({exc})') from exc

            if not isfinite(Delta_D1).all():
                raise PushoverLimitReached('unstable', 'the stiffness matrix became singular')

        # Stop if the structure has no stiffness left to resist the pushover load.
        #
        # This check must come before the trial checks below, not after them. Past a stability
        # limit point, the solved displacement increment runs backward, which makes `lambda`
        # negative at the existing hinges. The unloading check would then flag those hinges as
        # elastic and re-solve with the structure stiffer, so the analysis would keep carrying
        # load past its true limit. Checking here catches the loss of stiffness first. Moving this
        # check to after the trial is validated lets every second-order example in
        # `Testing/test_pushover.py` run to the full load instead of stopping at its limit point.
        _check_pushover_stiffness(model, combo_name, Delta_P, Delta_D1, P_Delta, mechanism_tol)

        # Tentatively add the displacement increment to the model's displacements, so the checks
        # below see the structure in its deflected state. It is removed again if the trial fails.
        _sum_displacements(model, Delta_D1, Delta_D2, D1_indices, D2_indices, model.load_combos[combo_name])

        # Check for tension/compression-only status changes caused by this tentative load step.
        tc_changed = not _check_TC_convergence(model, combo_name, log, spring_tolerance=tol, member_tolerance=tol)

        # Unpartition the displacement increment for this trial
        Delta_D = _unpartition(model, Delta_D1, Delta_D2, D1_indices, D2_indices)

        reversal_locations = []
        reloading_locations = []
        for sub_member in _sub_members(model):

            # Which ends were treated as unloading (elastic) in this trial
            i_unloading, j_unloading = sub_member.i_reversal, sub_member.j_reversal

            # Find the magnitudes of the plastic deformations at the member's active hinges. A
            # negative value means the hinge is unloading elastically from the yield surface, in
            # which case it is flagged and treated as elastic when the step is repeated.
            lamb = sub_member.lamb(Delta_D, combo_name, push_combo, step_num)
            if lamb[0, 0] < 0 and (sub_member.name, 'i') not in kept_plastic:
                sub_member.i_reversal = True
                reversal_locations.append(f'{sub_member.name} i-node')
                if log: print(f'- Plastic hinge unloading at member {sub_member.name} i-node')
            if lamb[1, 0] < 0 and (sub_member.name, 'j') not in kept_plastic:
                sub_member.j_reversal = True
                reversal_locations.append(f'{sub_member.name} j-node')
                if log: print(f'- Plastic hinge unloading at member {sub_member.name} j-node')

            # Pick out this member's 12 end displacements (6 at each node) from the model's global
            # displacement vector, and rotate them from global X, Y, Z into the member's own local
            # axes using its transformation matrix [T]
            i_dofs = slice(sub_member.i_node.ID*6, sub_member.i_node.ID*6 + 6)
            j_dofs = slice(sub_member.j_node.ID*6, sub_member.j_node.ID*6 + 6)
            T = sub_member.T()
            Delta_d = T @ vstack((Delta_D[i_dofs], Delta_D[j_dofs]))
            Delta_fer = step_ratio*push_scale*member_fer[sub_member.name]

            # The change in the member's end forces for this step: its tangent stiffness times
            # its displacement increment, plus the fixed end reactions from any member loads
            sub_member.df_nonlin[combo_name] = sub_member.f(combo_name, Delta_d, Delta_fer)

            # A hinge treated as unloading must actually move back inside its yield surface. If it
            # moved outward through the surface instead, it was not unloading: treat it as plastic
            # again, and keep it plastic for the rest of this step so it can't flip back and forth.
            f = asarray(sub_member.f_nonlin[combo_name], dtype=float).reshape(-1)
            df = asarray(sub_member.df_nonlin[combo_name], dtype=float).reshape(-1)
            for end, dof, unloading in (('i', 0, i_unloading), ('j', 6, j_unloading)):
                if unloading:
                    Phi_start = sub_member.section.Phi(*f[[dof, dof + 4, dof + 5]])
                    Phi_end = sub_member.section.Phi(*(f[[dof, dof + 4, dof + 5]] + df[[dof, dof + 4, dof + 5]]))
                    if Phi_end > max(1.0, Phi_start):
                        setattr(sub_member, end + '_reversal', False)
                        kept_plastic.add((sub_member.name, end))
                        reloading_locations.append(f'{sub_member.name} {end}-node')

        if tc_changed or reversal_locations or reloading_locations:

            # The stiffness of the structure changed during the step, so repeat it with the new
            # stiffness before checking it against the yield surface
            last_reasons = []
            if tc_changed:
                last_reasons.append('tension/compression-only status changes')
            if reversal_locations:
                last_reasons.append('plastic hinge unloading at ' + ', '.join(reversal_locations))
            if reloading_locations:
                last_reasons.append('hinge treated as unloading moved outward at ' + ', '.join(reloading_locations))
            if log: print('- Restarting load step due to ' + ' and '.join(last_reasons))

        else:

            # Check if this trial pushed any force point beyond the yield surface, and by how much
            tau = _load_step_ratio(model, combo_name)

            # If a hinge formed partway through the step, shrink the step so the hinge forms
            # exactly at its end, then solve it again. The rest of the increment is applied in the
            # following step(s), with the new hinge included in the stiffness.
            if round(tau, 3) < 1.0:
                step_ratio *= tau
                last_reasons = ['yield surface overshoot']
                if log: print(f'- Reducing load step to {step_ratio:.4f} of the increment so hinges form at the end of the step')

            else:

                # The trial is valid: commit the member force changes. Cached member results
                # (`_solved_combo`) were already cleared by `_check_TC_convergence` earlier in this
                # trial, and nothing since then has recalculated them, so member diagrams and
                # traces will be rebuilt from these committed forces.
                for sub_member in _sub_members(model):
                    sub_member.f_nonlin[combo_name] = sub_member.f_nonlin[combo_name] + sub_member.df_nonlin[combo_name].reshape(12)

                # In a second-order analysis, the next step starts from the deformed shape. Move
                # the nodes and rotate the member forces to match (Section 12.5). A first-order
                # analysis keeps the original geometry by definition.
                if P_Delta:
                    _update_pushover_geometry(model, Delta_D, combo_name)

                return step_ratio

        # Undo the tentative load step before trying again
        _sum_displacements(model, -Delta_D1, Delta_D2, D1_indices, D2_indices, model.load_combos[combo_name])


def _yield_fraction(Phi, f: NDArray[float64], df: NDArray[float64], tol: float = 1e-9, max_iter: int = 100) -> float:
    """Returns the fraction `tau` of a force increment at which a section's force point reaches its
    yield surface. That is, it solves `Phi(f + tau*df) = 1` for `tau` between 0 and 1.

    The "force point" is the axial force and the two bending moments at one end of a member,
    `(fx, my, mz)`. The yield surface is the set of force combinations that fully plastify the
    section (`Phi = 1`). Inside it (`Phi < 1`) the section is elastic.

    This is Equation 12.34 of `Matrix Structural Analysis, 2nd Edition`, solved by the method of
    false position (regula falsi, Equation 12.35), which always brackets the root. The Illinois
    modification is used so the bracket shrinks from both sides and convergence stays fast even
    for strongly curved surfaces.

    :param Phi: The yield function, `Phi(fx, my, mz)`.
    :param f: The force point `(fx, my, mz)` at the start of the increment.
    :param df: The change in the force point over the full increment.
    :return: The fraction of the increment that reaches the yield surface. If the yield surface
             is not crossed during the increment, 1.0 is returned.
    """

    f = asarray(f, dtype=float).reshape(-1)
    df = asarray(df, dtype=float).reshape(-1)

    # g(tau) is how far the force point is from the yield surface after a fraction tau of the
    # increment: negative inside the surface, zero on it, and positive outside it
    def g(tau):
        return Phi(*(f + tau*df)) - 1.0

    tau_l, tau_u = 0.0, 1.0
    g_l, g_u = g(tau_l), g(tau_u)

    # The yield surface is only crossed if the force point starts inside it and ends outside it
    if g_l >= 0 or g_u <= 0:
        return 1.0

    tau_r = tau_l
    side = 0
    for _ in range(max_iter):

        # Draw a straight line between the two current guesses and take the point where that
        # line predicts g = 0 as the new guess
        # Equation 12.35
        tau_r = tau_u - g_u*(tau_l - tau_u)/(g_l - g_u)
        g_r = g(tau_r)

        if abs(g_r) <= tol:
            return tau_r

        # Replace whichever guess has the same sign as the new estimate
        if g_r*g_l > 0:
            tau_l, g_l = tau_r, g_r
            # Illinois modification: halve the stale end's value if it is retained twice running
            if side == -1:
                g_u /= 2
            side = -1
        else:
            tau_u, g_u = tau_r, g_r
            if side == 1:
                g_l /= 2
            side = 1

    # Fall back to the lower bound, which is guaranteed to be inside the surface
    return tau_l


def _load_step_ratio(model: FEModel3D, combo_name: str) -> float:
    """
    It is desirable to ensure plastic hinges occur at the end of a load step. This method checks
    if the current trial load step has caused any plastic hinges to form. If so, it calculates the
    fraction of the load step that should be applied to ensure the hinge forms at the end of the
    load step.

    See Section 12.6 of `Matrix Structural Analysis, Second Edition` for more information.

    :return: The smallest such fraction found in the model, or 1.0 if no hinges formed.
    """

    tau_min = 1.0

    for sub_member in _sub_members(model):

        Phi = sub_member.section.Phi
        f = asarray(sub_member.f_nonlin[combo_name], dtype=float).reshape(-1)
        df = asarray(sub_member.df_nonlin[combo_name], dtype=float).reshape(-1)

        # Check the i-end (k = 0) and the j-end (k = 6) of the member
        for k in (0, 6):

            # A member's local end force vector lists [Fx, Fy, Fz, Mx, My, Mz] for the i-end and
            # then the same six for the j-end. Pick out the axial force and the two bending moments
            # (fx, my, mz) at this end: the force point at the start of the step, and its change.
            f_end = f[[k, k + 4, k + 5]]
            df_end = df[[k, k + 4, k + 5]]

            # Only ends that are elastic at the start of the step are checked. If the step pushes
            # one beyond the yield surface, find the fraction of the step that just reaches it.
            # Ends that are already plastic hinges are not checked: the plastic reduction matrix
            # keeps their force points moving along the yield surface rather than through it.
            if Phi(*f_end) < 1 - PLASTIC_TOL and Phi(*(f_end + df_end)) > 1.0:
                tau_min = min(tau_min, _yield_fraction(Phi, f_end, df_end))

    return tau_min


def _plastic_hinges(model: FEModel3D, combo_name: str) -> set[tuple[str, str]]:
    """Returns the set of `(sub-member name, end)` pairs, with `end` being 'i' or 'j', where a
    plastic hinge currently exists for the given load combination."""

    hinges = set()
    for sub_member in _sub_members(model):
        # Members without a section (no yield surface defined), or not yet analyzed for this
        # load combination, can't have plastic hinges
        if sub_member.section is None or combo_name not in sub_member.f_nonlin:
            continue
        for end in ('i', 'j'):
            if sub_member.is_plastic(combo_name, end):
                hinges.add((sub_member.name, end))
    return hinges


def _update_pushover_geometry(model: FEModel3D, Delta_D: NDArray[float64], combo_name: str) -> None:
    """Moves the model's nodes by the translations from an accepted second-order pushover step,
    and rotates each member's accumulated end forces into its new local axes.

    `Matrix Structural Analysis, 2nd Edition` performs second-order analysis in an "updated"
    form: each step starts from the deformed shape at the end of the previous step, so axial
    forces tilt with the members carrying them (Section 12.5.1). A member's end forces are stored
    in its own local axes, so when it rotates they must be re-expressed in its new local axes
    (Section 12.5.2, Equation 12.33: {2F} = [2T][1T]^T{1F}).

    The node coordinates are changed in place. `FEModel3D.analyze_pushover` restores the user's
    original coordinates before each load combination and when the analysis ends.
    """

    # Each member's transformation matrix before the nodes move
    T_old = {sub_member.name: sub_member.T() for sub_member in _sub_members(model)}

    # Move each node by the translations (not the rotations) it underwent during this step
    for node in model.nodes.values():
        i = node.ID*6
        node.X += float(Delta_D[i, 0])
        node.Y += float(Delta_D[i + 1, 0])
        node.Z += float(Delta_D[i + 2, 0])

    # Re-express each member's end forces in its new local axes: rotate them from the old local
    # axes to global axes ([T_old]^T), then from global axes to the new local axes ([T_new])
    for sub_member in _sub_members(model):
        f = asarray(sub_member.f_nonlin[combo_name], dtype=float).reshape(12, 1)
        sub_member.f_nonlin[combo_name] = (sub_member.T() @ T_old[sub_member.name].T @ f).reshape(12)


def _unpartition(model: FEModel3D, V1: NDArray[float64], V2: NDArray[float64], V1_indices: list[int], V2_indices: list[int]) -> NDArray[float64]:
    """Unpartitions a vector and returns it as a global vector including all dofs.

    :param model: The finite element model being evaluated
    :type model: FEModel3D
    :param V1: An array of vector terms corresponding to the unrestrained degrees of freedom.
    :type V1: array
    :param V2: An array of vector terms corresponding to the degrees of freedom with boundary conditions.
    :type V2: array
    :param V1_indices: A list of the degree of freedom indices for each term in V1
    :type V1_indices: list
    :param V2_indices: A list of the degree of freedom indices for each term in V2
    :type V2_indices: list
    :return: Expanded vector
    :rtype: array
    """

    # Start with a global vector of zeros, one term for each of the 6 dofs at every node
    V = zeros((len(model.nodes)*6, 1))

    # Each term in `V1` belongs at the global dof index listed at the same position in
    # `V1_indices`. NumPy's integer-array indexing places all of them in a single vectorized step.
    # The previous implementation looped over every dof and searched the index lists with
    # `list.index()` for each one, which scaled with the square of the number of dofs and became
    # a bottleneck on large plate/quad models.
    if len(V1_indices) > 0:
        # Reshape `V1` to a column so it lines up with the rows being filled, whether it arrives as
        # an (n, 1) array or as a flat list/array
        V[V1_indices, :] = asarray(V1, dtype=float).reshape(-1, 1)

    # Place the terms of `V2` (the dofs with boundary conditions) at their global indices the same
    # way. `V1_indices` and `V2_indices` never share a dof, so the order of these two steps does
    # not matter.
    if len(V2_indices) > 0:
        # Reshape `V2` to a column, as was done for `V1`
        V[V2_indices, :] = asarray(V2, dtype=float).reshape(-1, 1)

    # Return the vector
    return V


def _store_displacements(model: FEModel3D, D1: NDArray[float64], D2: NDArray[float64], D1_indices: list[int], D2_indices: list[int], combo: LoadCombo) -> None:
    """Stores calculated displacements from the solver into the model's displacement vector `_D` and into each node object in the model

    :param model: The finite element model being evaluated.
    :type model: FEModel3D
    :param D1: An array of calculated displacements
    :type D1: array
    :param D2: An array of enforced displacements
    :type D2: array
    :param D1_indices: A list of the degree of freedom indices for each displacement in D1
    :type D1_indices: list
    :param D2_indices: A list of the degree of freedom indices for each displacement in D2
    :type D2_indices: list
    :param combo: The load combination to store the displacements for.
    :type combo: LoadCombo
    """

    # The raw results from the solver are partitioned. Unpartition them.
    D = _unpartition(model, D1, D2, D1_indices, D2_indices)

    if combo != None:

        # Store the displacements in the model's global displacement vector
        model._D[combo.name] = D

        # Store the calculated global nodal displacements into each node object
        for node in model.nodes.values():

            node.DX[combo.name] = D[node.ID*6 + 0, 0]
            node.DY[combo.name] = D[node.ID*6 + 1, 0]
            node.DZ[combo.name] = D[node.ID*6 + 2, 0]
            node.RX[combo.name] = D[node.ID*6 + 3, 0]
            node.RY[combo.name] = D[node.ID*6 + 4, 0]
            node.RZ[combo.name] = D[node.ID*6 + 5, 0]


def _sum_displacements(model: FEModel3D, Delta_D1: NDArray[float64], Delta_D2: NDArray[float64], D1_indices: list[int], D2_indices: list[int], combo: LoadCombo) -> None:
    """Sums calculated displacements for a load step from the solver into the model's displacement vector `_D` and into each node object in the model.

    :param model: The finite element model being evaluated.
    :type model: FEModel3D
    :param Delta_D1: An array of calculated displacements for a load step
    :type Delta_D1: array
    :param Delta_D2: An array of enforced displacements for a load step
    :type Delta_D2: array
    :param D1_indices: A list of the degree of freedom indices for each displacement in D1
    :type D1_indices: list
    :param D2_indices: A list of the degree of freedom indices for each displacement in D2
    :type D2_indices: list
    :param combo: The load combination to store the displacements for
    :type combo: LoadCombo
    """

    # The raw results from the solver are partitioned. Unpartition them.
    Delta_D = _unpartition(model, Delta_D1, Delta_D2, D1_indices, D2_indices)

    # Sum the load step's global displacement vector with the model's global displacement vector
    model._D[combo.name] += Delta_D

    # Sum the load step's calculated global nodal displacements to each node object's global displacement
    for node in model.nodes.values():

        node.DX[combo.name] += Delta_D[node.ID*6 + 0, 0]
        node.DY[combo.name] += Delta_D[node.ID*6 + 1, 0]
        node.DZ[combo.name] += Delta_D[node.ID*6 + 2, 0]
        node.RX[combo.name] += Delta_D[node.ID*6 + 3, 0]
        node.RY[combo.name] += Delta_D[node.ID*6 + 4, 0]
        node.RZ[combo.name] += Delta_D[node.ID*6 + 5, 0]


def _check_TC_convergence(model: FEModel3D, combo_name: str = "Combo 1", log: bool = True, spring_tolerance: float = 0, member_tolerance: float = 0) -> bool:
    """Checks for convergence in tension-only and compression-only analysis.

    This function evaluates the status of tension-only and compression-only springs and members
    within the finite element model for a given load combination. Its primary purpose is to
    determine if the non-linear analysis has converged by checking if any adjustments to the
    active status of these elements are required.

    The function performs the following checks:
    *   **Nodal Spring Convergence**: It iterates through each nodal spring and assesses whether
        its active state (whether it is resisting force) aligns with the current displacement
        and its tension-only or compression-only designation. If a spring's active
        status needs to change based on the displacement and a specified tolerance, the analysis
        is flagged as not converged, and the spring's `active` status is updated.
    *   **Member Convergence**: It checks each physical member in the model. If a
        tension-only member is active but has a maximum axial force greater than the
        `member_tolerance` (indicating compression), or if a compression-only member is active
        but has a minimum axial force less than `-member_tolerance` (indicating tension),
        that physical member and all its sub-members are deactivated. Inactive members and
        springs are reactivated when their local end displacements indicate a force they can
        resist. Either change flags the analysis as not converged.
    *   **Sub-member Reset**: After checking, the `_solved_combo` flag for all sub-members is
        reset to `None`. This ensures that they will be resegmented and re-evaluated in subsequent
        iterations of the analysis, allowing for further changes as needed for convergence.

    :param model: The finite element model currently being evaluated.
    :type model: FEModel3D
    :param combo_name: The name of the load combination for which the convergence check is
        being performed. Defaults to "Combo 1".
    :type combo_name: str, optional
    :param log: A boolean flag. If `True`, the function prints status updates and information
        about the convergence check to the console. Defaults to `True`.
    :type log: bool, optional
    :param spring_tolerance: A float value representing the displacement tolerance for
        tension/compression-only support springs. Springs will switch active state if their
        displacement is beyond this tolerance in the disallowed direction. Defaults to 0.
    :type spring_tolerance: float, optional
    :param member_tolerance: A float value representing the axial force tolerance for
        tension/compression-only members. Members will be deactivated if their axial force
        is beyond this tolerance in the disallowed direction. Defaults to 0.
    :type member_tolerance: float, optional
    :return: **True** if all tension-only and compression-only elements have converged (no
        changes in active status are needed), **False** otherwise (indicating that further
        iterations of the analysis are required).
    :rtype: bool
    """

    # Assume the model has converged until we find out otherwise
    convergence = True

    # Provide an update to the console if requested by the user
    if log:
        print("- Checking for tension/compression-only support spring convergence")

    # Loop through each node and each directional spring to check and update their active status
    for node in model.nodes.values():

        for direction in ["DX", "DY", "DZ", "RX", "RY", "RZ"]:
            spring = getattr(node, f"spring_{direction}")
            displacement = getattr(node, direction)[combo_name]

            if spring[1] is not None:
                # Determine if the spring should be active based on its designation ('+' or '-') and the displacement
                should_be_active = (
                    spring[1] == "-" and displacement <= -spring_tolerance
                ) or (spring[1] == "+" and displacement >= spring_tolerance)

                # Check if there's a need to switch the active state of the spring
                if spring[2][combo_name] != should_be_active:
                    spring[2][combo_name] = should_be_active
                    convergence = False

    # Check tension/compression-only springs
    if log:
        print('- Checking for tension/compression-only spring convergence')

    for spring in model.springs.values():

        if spring.active[combo_name] == True:

            # Check if tension-only conditions exist
            if (spring.tension_only == True) and (spring.axial(combo_name) > spring_tolerance):
                if log:
                    print(f'- Deactivating spring {spring.name}')
                spring.active[combo_name] = False
                convergence = False

            # Check if compression-only conditions exist
            elif (spring.comp_only == True) and (spring.axial(combo_name) < -spring_tolerance):
                if log:
                    print(f'- Deactivating spring {spring.name}')
                spring.active[combo_name] = False
                convergence = False

        elif spring.tension_only or spring.comp_only:

            # Spring axial force uses compression-positive sign convention.
            d = spring.d(combo_name)
            N = -spring.ks*(d[6, 0] - d[0, 0])

            if (spring.tension_only and N < -spring_tolerance) or (spring.comp_only and N > spring_tolerance):
                if log:
                    print(f'- Reactivating spring {spring.name}')
                spring.active[combo_name] = True
                convergence = False

    # Check tension/compression only members
    if log:
        print('- Checking for tension/compression-only member convergence')
    for phys_member in model.members.values():

        # Only run the tension/compression only check if the member is still active
        if phys_member.active[combo_name] == True:

            # Check if a tension-only conditions exist
            if phys_member.tension_only == True and phys_member.max_axial(combo_name) > member_tolerance:

                # Deactivate the physical member
                if log:
                    print(f'- Deactivating member {phys_member.name}')
                phys_member.active[combo_name] = False

                # Deactivate all the sub-members
                for sub_member in phys_member.sub_members.values():
                    sub_member.active[combo_name] = False

                # Flag the analysis as not converged
                convergence = False

            # Check if a compression-only conditions exist
            elif phys_member.comp_only == True and phys_member.min_axial(combo_name) < - member_tolerance:

                # Deactivate the physical member
                if log:
                    print(f'- Deactivating member {phys_member.name}')
                phys_member.active[combo_name] = False

                # Deactivate all the sub-members
                for sub_member in phys_member.sub_members.values():
                    sub_member.active[combo_name] = False

                # Flag the analysis as not converged
                convergence = False

        elif phys_member.tension_only or phys_member.comp_only:

            # Estimate the axial force from the physical member's local end
            # displacements, using compression-positive sign convention.
            d = phys_member.d(combo_name)
            N = -phys_member.section.A*phys_member.material.E/phys_member.L()*(d[6, 0] - d[0, 0])

            if (phys_member.tension_only and N < -member_tolerance) or (phys_member.comp_only and N > member_tolerance):

                if log:
                    print(f'- Reactivating member {phys_member.name}')
                phys_member.active[combo_name] = True

                for sub_member in phys_member.sub_members.values():
                    sub_member.active[combo_name] = True

                convergence = False

        # Reset the sub-member's flag to unsolved. This will allow it to resolve for the same load combination after subsequent iterations have made further changes.
        for sub_member in phys_member.sub_members.values():
            sub_member._solved_combo = None

    # Return whether the TC analysis has converged
    return convergence


def _calc_reactions(model: FEModel3D, log: bool = False, combo_tags: list[str] | None = None) -> None:
    """
    Calculates reactions internally once the model is solved.

    Parameters
    ----------
    model : FEModel3D
        The finite element model to calculate reactions for.
    log : bool, optional
        Prints updates to the console if set to True. Default == False.
    combo_tags : string, optional
        A list of tags that will be used to identify which load combinations need their reactions calculated. If set to `None` then all load combinations will have their reactions calculated. Default is `None`.
    """

    # Print a status update to the console
    if log:
        print('- Calculating reactions')

    # Identify which load combinations to evaluate
    combo_list = _identify_combos(model, combo_tags)

    # Calculate the reactions node by node
    for node in model.nodes.values():

        # Step through each load combination
        for combo in combo_list:

            # Initialize reactions for this node and load combination
            node.RxnFX[combo.name] = 0.0
            node.RxnFY[combo.name] = 0.0
            node.RxnFZ[combo.name] = 0.0
            node.RxnMX[combo.name] = 0.0
            node.RxnMY[combo.name] = 0.0
            node.RxnMZ[combo.name] = 0.0

            # Determine if the node has any supports
            if (node.support_DX or node.support_DY or node.support_DZ
            or  node.support_RX or node.support_RY or node.support_RZ):

                # Sum the spring end forces at the node
                for spring in model.springs.values():

                    if spring.i_node == node and spring.active[combo.name] == True:

                        # Get the spring's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        spring_F = spring.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += spring_F[0, 0]
                        if node.support_DY: node.RxnFY[combo.name] += spring_F[1, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += spring_F[2, 0]
                        if node.support_RX: node.RxnMX[combo.name] += spring_F[3, 0]
                        if node.support_RY: node.RxnMY[combo.name] += spring_F[4, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += spring_F[5, 0]

                    elif spring.j_node == node and spring.active[combo.name] == True:

                        # Get the spring's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        spring_F = spring.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += spring_F[6, 0]
                        if node.support_DY: node.RxnFY[combo.name] += spring_F[7, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += spring_F[8, 0]
                        if node.support_RX: node.RxnMX[combo.name] += spring_F[9, 0]
                        if node.support_RY: node.RxnMY[combo.name] += spring_F[10, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += spring_F[11, 0]

                # Step through each physical member in the model
                for phys_member in model.members.values():

                    # Sum the sub-member end forces at the node
                    for member in phys_member.sub_members.values():

                        if member.i_node == node:

                            # Get the member's global force matrix
                            # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                            member_F = member.F(combo.name)

                            if node.support_DX: node.RxnFX[combo.name] += member_F[0, 0]
                            if node.support_DY: node.RxnFY[combo.name] += member_F[1, 0]
                            if node.support_DZ: node.RxnFZ[combo.name] += member_F[2, 0]
                            if node.support_RX: node.RxnMX[combo.name] += member_F[3, 0]
                            if node.support_RY: node.RxnMY[combo.name] += member_F[4, 0]
                            if node.support_RZ: node.RxnMZ[combo.name] += member_F[5, 0]

                        elif member.j_node == node:

                            # Get the member's global force matrix
                            # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                            member_F = member.F(combo.name)

                            if node.support_DX: node.RxnFX[combo.name] += member_F[6, 0]
                            if node.support_DY: node.RxnFY[combo.name] += member_F[7, 0]
                            if node.support_DZ: node.RxnFZ[combo.name] += member_F[8, 0]
                            if node.support_RX: node.RxnMX[combo.name] += member_F[9, 0]
                            if node.support_RY: node.RxnMY[combo.name] += member_F[10, 0]
                            if node.support_RZ: node.RxnMZ[combo.name] += member_F[11, 0]

                # Sum the plate forces at the node
                for plate in model.plates.values():

                    if plate.i_node == node:

                        # Get the plate's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        plate_F = plate.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += plate_F[0, 0]
                        if node.support_DY: node.RxnFY[combo.name] += plate_F[1, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += plate_F[2, 0]
                        if node.support_RX: node.RxnMX[combo.name] += plate_F[3, 0]
                        if node.support_RY: node.RxnMY[combo.name] += plate_F[4, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += plate_F[5, 0]

                    elif plate.j_node == node:

                        # Get the plate's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        plate_F = plate.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += plate_F[6, 0]
                        if node.support_DY: node.RxnFY[combo.name] += plate_F[7, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += plate_F[8, 0]
                        if node.support_RX: node.RxnMX[combo.name] += plate_F[9, 0]
                        if node.support_RY: node.RxnMY[combo.name] += plate_F[10, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += plate_F[11, 0]

                    elif plate.m_node == node:

                        # Get the plate's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        plate_F = plate.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += plate_F[12, 0]
                        if node.support_DY: node.RxnFY[combo.name] += plate_F[13, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += plate_F[14, 0]
                        if node.support_RX: node.RxnMX[combo.name] += plate_F[15, 0]
                        if node.support_RY: node.RxnMY[combo.name] += plate_F[16, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += plate_F[17, 0]

                    elif plate.n_node == node:

                        # Get the plate's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        plate_F = plate.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += plate_F[18, 0]
                        if node.support_DY: node.RxnFY[combo.name] += plate_F[19, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += plate_F[20, 0]
                        if node.support_RX: node.RxnMX[combo.name] += plate_F[21, 0]
                        if node.support_RY: node.RxnMY[combo.name] += plate_F[22, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += plate_F[23, 0]

                # Sum the quad forces at the node
                for quad in model.quads.values():

                    if quad.i_node == node:

                        # Get the quad's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        quad_F = quad.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += quad_F[0, 0]
                        if node.support_DY: node.RxnFY[combo.name] += quad_F[1, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += quad_F[2, 0]
                        if node.support_RX: node.RxnMX[combo.name] += quad_F[3, 0]
                        if node.support_RY: node.RxnMY[combo.name] += quad_F[4, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += quad_F[5, 0]

                    elif quad.j_node == node:

                        # Get the quad's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        quad_F = quad.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += quad_F[6, 0]
                        if node.support_DY: node.RxnFY[combo.name] += quad_F[7, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += quad_F[8, 0]
                        if node.support_RX: node.RxnMX[combo.name] += quad_F[9, 0]
                        if node.support_RY: node.RxnMY[combo.name] += quad_F[10, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += quad_F[11, 0]

                    elif quad.m_node == node:

                        # Get the quad's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        quad_F = quad.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += quad_F[12, 0]
                        if node.support_DY: node.RxnFY[combo.name] += quad_F[13, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += quad_F[14, 0]
                        if node.support_RX: node.RxnMX[combo.name] += quad_F[15, 0]
                        if node.support_RY: node.RxnMY[combo.name] += quad_F[16, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += quad_F[17, 0]

                    elif quad.n_node == node:

                        # Get the quad's global force matrix
                        # Storing it as a local variable eliminates the need to rebuild it every time a term is needed
                        quad_F = quad.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += quad_F[18, 0]
                        if node.support_DY: node.RxnFY[combo.name] += quad_F[19, 0]
                        if node.support_DZ: node.RxnFZ[combo.name] += quad_F[20, 0]
                        if node.support_RX: node.RxnMX[combo.name] += quad_F[21, 0]
                        if node.support_RY: node.RxnMY[combo.name] += quad_F[22, 0]
                        if node.support_RZ: node.RxnMZ[combo.name] += quad_F[23, 0]

                # Sum the RBE3 forces at the node
                for rbe3 in model.rbe3s.values():
                    rbe_nodes = rbe3.nodes()
                    if node in rbe_nodes:
                        i_node = rbe_nodes.index(node)
                        rbe_F = rbe3.F(combo.name)

                        if node.support_DX: node.RxnFX[combo.name] += rbe_F[6*i_node + 0]
                        if node.support_DY: node.RxnFY[combo.name] += rbe_F[6*i_node + 1]
                        if node.support_DZ: node.RxnFZ[combo.name] += rbe_F[6*i_node + 2]
                        if node.support_RX: node.RxnMX[combo.name] += rbe_F[6*i_node + 3]
                        if node.support_RY: node.RxnMY[combo.name] += rbe_F[6*i_node + 4]
                        if node.support_RZ: node.RxnMZ[combo.name] += rbe_F[6*i_node + 5]

                # Sum the joint loads applied to the node
                for load in node.NodeLoads:

                    for case, factor in combo.factors.items():

                        if load[2] == case:

                            if load[0] == 'FX' and node.support_DX:
                                node.RxnFX[combo.name] -= load[1]*factor
                            elif load[0] == 'FY' and node.support_DY:
                                node.RxnFY[combo.name] -= load[1]*factor
                            elif load[0] == 'FZ' and node.support_DZ:
                                node.RxnFZ[combo.name] -= load[1]*factor
                            elif load[0] == 'MX' and node.support_RX:
                                node.RxnMX[combo.name] -= load[1]*factor
                            elif load[0] == 'MY' and node.support_RY:
                                node.RxnMY[combo.name] -= load[1]*factor
                            elif load[0] == 'MZ' and node.support_RZ:
                                node.RxnMZ[combo.name] -= load[1]*factor

            # Calculate any reactions due to active spring supports at the node
            if node.spring_DX[0] is not None and node.spring_DX[2][combo.name] == True:
                k = float(node.spring_DX[0])
                DX = node.DX[combo.name]
                node.RxnFX[combo.name] -= k*DX
            if node.spring_DY[0] is not None and node.spring_DY[2][combo.name] == True:
                k = float(node.spring_DY[0])
                DY = node.DY[combo.name]
                node.RxnFY[combo.name] -= k*DY
            if node.spring_DZ[0] is not None and node.spring_DZ[2][combo.name] == True:
                k = float(node.spring_DZ[0])
                DZ = node.DZ[combo.name]
                node.RxnFZ[combo.name] -= k*DZ
            if node.spring_RX[0] is not None and node.spring_RX[2][combo.name] == True:
                k = float(node.spring_RX[0])
                RX = node.RX[combo.name]
                node.RxnMX[combo.name] -= k*RX
            if node.spring_RY[0] is not None and node.spring_RY[2][combo.name] == True:
                k = float(node.spring_RY[0])
                RY = node.RY[combo.name]
                node.RxnMY[combo.name] -= k*RY
            if node.spring_RZ[0] is not None and node.spring_RZ[2][combo.name] == True:
                k = float(node.spring_RZ[0])
                RZ = node.RZ[combo.name]
                node.RxnMZ[combo.name] -= k*RZ


def _check_statics(model: FEModel3D, combo_tags: list[str] | None = None) -> None:
    '''
    Checks static equilibrium and prints results to the console.

    Parameters
    ----------
    precision : number
        The number of decimal places to carry the results to.
    '''

    print('+----------------+')
    print('| Statics Check: |')
    print('+----------------+')
    print('')

    from prettytable import PrettyTable

    # Start a blank table and create a header row
    statics_table = PrettyTable()
    statics_table.field_names = ['Load Combination', 'Sum FX', 'Sum RX', 'Sum FY', 'Sum RY', 'Sum FZ', 'Sum RZ', 'Sum MX', 'Sum RMX', 'Sum MY', 'Sum RMY', 'Sum MZ', 'Sum RMZ']

    # Identify which load combinations to evaluate
    if combo_tags is None:
        combo_list = model.load_combos.values()
    else:
        combo_list = []
        for combo in model.load_combos.values():
            if any(tag in combo.combo_tags for tag in combo_tags):
                combo_list.append(combo)

    # Step through each load combination
    for combo in combo_list:

        # Initialize force and moment summations to zero
        SumFX, SumFY, SumFZ = 0.0, 0.0, 0.0
        SumMX, SumMY, SumMZ = 0.0, 0.0, 0.0
        SumRFX, SumRFY, SumRFZ = 0.0, 0.0, 0.0
        SumRMX, SumRMY, SumRMZ = 0.0, 0.0, 0.0

        # Get the global force vector and the global fixed end reaction vector
        P = model.P(combo.name)
        FER = model.FER(combo.name)

        # Step through each node and sum its forces
        for node in model.nodes.values():

            # Get the node's coordinates
            X = node.X
            Y = node.Y
            Z = node.Z

            # Get the nodal forces
            FX = P[node.ID*6+0][0] - FER[node.ID*6+0][0]
            FY = P[node.ID*6+1][0] - FER[node.ID*6+1][0]
            FZ = P[node.ID*6+2][0] - FER[node.ID*6+2][0]
            MX = P[node.ID*6+3][0] - FER[node.ID*6+3][0]
            MY = P[node.ID*6+4][0] - FER[node.ID*6+4][0]
            MZ = P[node.ID*6+5][0] - FER[node.ID*6+5][0]

            # Get the nodal reactions
            RFX = node.RxnFX[combo.name]
            RFY = node.RxnFY[combo.name]
            RFZ = node.RxnFZ[combo.name]
            RMX = node.RxnMX[combo.name]
            RMY = node.RxnMY[combo.name]
            RMZ = node.RxnMZ[combo.name]

            # Sum the global forces
            SumFX += FX
            SumFY += FY
            SumFZ += FZ
            SumMX += MX - FY*Z + FZ*Y
            SumMY += MY + FX*Z - FZ*X
            SumMZ += MZ - FX*Y + FY*X

            # Sum the global reactions
            SumRFX += RFX
            SumRFY += RFY
            SumRFZ += RFZ
            SumRMX += RMX - RFY*Z + RFZ*Y
            SumRMY += RMY + RFX*Z - RFZ*X
            SumRMZ += RMZ - RFX*Y + RFY*X

        # Add the results to the table
        statics_table.add_row([combo.name, f'{SumFX:.3g}', f'{SumRFX:.3g}',
                                            f'{SumFY:.3g}', f'{SumRFY:.3g}',
                                            f'{SumFZ:.3g}', f'{SumRFZ:.3g}',
                                            f'{SumMX:.3g}', f'{SumRMX:.3g}',
                                            f'{SumMY:.3g}', f'{SumRMY:.3g}',
                                            f'{SumMZ:.3g}', f'{SumRMZ:.3g}'])

    # Print the static check table
    print(statics_table)
    print('')


def _partition_D(model: FEModel3D) -> tuple[list[int], list[int], NDArray[float64]]:
    """Builds a list with known nodal displacements and with the positions in global stiffness matrix of known and unknown nodal displacements

    :return: A list of the global matrix indices for the unknown nodal displacements (D1_indices). A list of the global matrix indices for the known nodal displacements (D2_indices). A list of the known nodal displacements (D2).
    :rtype: list, list, list
    """

    D1_indices = []  # A list of the indices for the unknown nodal displacements
    D2_indices = []  # A list of the indices for the known nodal displacements
    D2 = []          # A list of the values of the known nodal displacements

    # Create the auxiliary table
    for node in model.nodes.values():

        # Unknown displacement DX
        if node.support_DX == False and node.EnforcedDX == None:
            D1_indices.append(node.ID*6 + 0)
        # Known displacement DX
        elif node.EnforcedDX != None:
            D2_indices.append(node.ID*6 + 0)
            D2.append(node.EnforcedDX)
        # Support at DX
        else:
            D2_indices.append(node.ID*6 + 0)
            D2.append(0.0)

        # Unknown displacement DY
        if node.support_DY == False and node.EnforcedDY == None:
            D1_indices.append(node.ID*6 + 1)
        # Known displacement DY
        elif node.EnforcedDY != None:
            D2_indices.append(node.ID*6 + 1)
            D2.append(node.EnforcedDY)
        # Support at DY
        else:
            D2_indices.append(node.ID*6 + 1)
            D2.append(0.0)

        # Unknown displacement DZ
        if node.support_DZ == False and node.EnforcedDZ == None:
            D1_indices.append(node.ID*6 + 2)
        # Known displacement DZ
        elif node.EnforcedDZ != None:
            D2_indices.append(node.ID*6 + 2)
            D2.append(node.EnforcedDZ)
        # Support at DZ
        else:
            D2_indices.append(node.ID*6 + 2)
            D2.append(0.0)

        # Unknown displacement RX
        if node.support_RX == False and node.EnforcedRX == None:
            D1_indices.append(node.ID*6 + 3)
        # Known displacement RX
        elif node.EnforcedRX != None:
            D2_indices.append(node.ID*6 + 3)
            D2.append(node.EnforcedRX)
        # Support at RX
        else:
            D2_indices.append(node.ID*6 + 3)
            D2.append(0.0)

        # Unknown displacement RY
        if node.support_RY == False and node.EnforcedRY == None:
            D1_indices.append(node.ID*6 + 4)
        # Known displacement RY
        elif node.EnforcedRY != None:
            D2_indices.append(node.ID*6 + 4)
            D2.append(node.EnforcedRY)
        # Support at RY
        else:
            D2_indices.append(node.ID*6 + 4)
            D2.append(0.0)

        # Unknown displacement RZ
        if node.support_RZ == False and node.EnforcedRZ == None:
            D1_indices.append(node.ID*6 + 5)
        # Known displacement RZ
        elif node.EnforcedRZ != None:
            D2_indices.append(node.ID*6 + 5)
            D2.append(node.EnforcedRZ)
        # Support at RZ
        else:
            D2_indices.append(node.ID*6 + 5)
            D2.append(0.0)

    # Legacy code on the next lines. I will leave it here until the line that follows has been proven over time.
    # from numpy import atleast_2d
    # D2 = atleast_2d(D2)

    # Convert D2 from a list to a matrix
    D2 = array(D2, ndmin=2).T

    # Return the indices and the known displacements
    return D1_indices, D2_indices, D2


def _partition(model: FEModel3D, unp_matrix: NDArray[float64] | lil_matrix, D1_indices: list[int], D2_indices: list[int]) -> tuple[NDArray[float64], NDArray[float64]] | tuple[NDArray[float64], NDArray[float64], NDArray[float64], NDArray[float64]]:
    """Partitions a matrix (or vector) into submatrices (or subvectors) based on degree of freedom boundary conditions.

    :param unp_matrix: The unpartitioned matrix (or vector) to be partitioned.
    :type unp_matrix: ndarray or lil_matrix
    :param D1_indices: A list of the indices for degrees of freedom that have unknown displacements.
    :type D1_indices: list
    :param D2_indices: A list of the indices for degrees of freedom that have known displacements.
    :type D2_indices: list
    :return: Partitioned submatrices (or subvectors) based on degree of freedom boundary conditions.
    :rtype: array, array, array, array
    """

    # Convert sparse matrices to CSR so they support efficient slicing
    if hasattr(unp_matrix, 'tocsr'):
        unp_matrix = unp_matrix.tocsr()

    # Determine if this is a 1D vector or a 2D matrix

    # 1D vectors
    if unp_matrix.shape[1] == 1:
        # Partition the vector into 2 subvectors
        m1 = unp_matrix[D1_indices, :]
        m2 = unp_matrix[D2_indices, :]
        return m1, m2
    # 2D matrices
    else:
        # Partition the matrix into 4 submatrices
        m11 = unp_matrix[D1_indices, :][:, D1_indices]
        m12 = unp_matrix[D1_indices, :][:, D2_indices]
        m21 = unp_matrix[D2_indices, :][:, D1_indices]
        m22 = unp_matrix[D2_indices, :][:, D2_indices]
        return m11, m12, m21, m22


def _renumber(model: FEModel3D) -> None:
    """
    Assigns node and element ID numbers to be used internally by the program. Numbers are
    assigned according to the order in which they occur in each dictionary.
    """

    # Number each node in the model
    for id, node in enumerate(model.nodes.values()):
        node.ID = id

    # Number each spring in the model
    for id, spring in enumerate(model.springs.values()):
        spring.ID = id

    # Descritize all the physical members and number each member in the model
    id = 0
    for phys_member in model.members.values():
        phys_member.descritize()
        for member in phys_member.sub_members.values():
            member.ID = id
            id += 1

    # Number each plate in the model
    for id, plate in enumerate(model.plates.values()):
        plate.ID = id

    # Number each quadrilateral in the model
    for id, quad in enumerate(model.quads.values()):
        quad.ID = id

def _extract_stiffness_diagonal(stiffness:NDArray[float64]|tuple[list[ndarray], list[ndarray], list[ndarray]], size:int) -> NDArray[float64]:
    """
    Extract diagonal entries of a global stiffness matrix

    stiffness is either a single numpy array (dense) or the lists 
    (row_parts, col_parts, data_parts) used in FEModel3D.Ke()

    Returns an numpy array with the diagonal entries of the global stiffness matrix
    """
    if isinstance(stiffness, ndarray):
        # Stiffness is a dense matrix, simply extract the diagonal
        # Must be a copy since view will change under the caller while assembling stiffness
        return copy(diag(stiffness))
    elif isinstance(stiffness, tuple) and len(stiffness) == 3:
        # Stiffness is (rows, cols, data) for scipy coo_matrix
        rows, cols, data = stiffness

        # We need to sum over datas where dofs are equal (i.e the diagonal) and are in dofs
        rows = concatenate(rows)
        cols = concatenate(cols)
        data = concatenate(data)

        mask = (rows == cols) # This will mask out diagonal entries
        # Use bincount to assemble stiffness
        # bincount sums weights per distinct dofs (first argument), so for example 
        # bincount([0, 1, 1, 2], [100, 100, 100, 100]) == [100, 200, 100] just like stiffness assembly
        diag_stiffness = bincount(rows[mask], data[mask], minlength=size)

        return diag_stiffness
    else:
        raise TypeError(f'Stiffness was neither of type ndarray or 3-tuple')




