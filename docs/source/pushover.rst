=================
Pushover Analysis
=================

Pushover analysis is a powerful way to consider nonlinear behavior in a structure. A pushover load pattern is applied to the structure in small increments while plastic hinges are allowed to form at member ends. The analysis tracks the structure's response until the full pushover load has been applied, a target displacement has been reached, or the structure collapses. P-Delta effects and tension/compression-only behavior can be included.

Pynite uses the plastic hinge method described in Chapters 10 and 12 of *Matrix Structural Analysis, 2nd Edition* by McGuire, Gallagher & Ziemian. Its pushover results have been validated against the published examples in that text (see `Validation`_ below).

How It Works
============

Here's how it works, step by step, in Pynite:

1. Each load combination (other than the pushover combination itself) is first applied in full using an elastic analysis that considers tension/compression-only behavior. This is the "preload". It gives Pynite the initial displacements and forces in the structure. Set ``P_Delta=True`` to include P-Delta effects in this stage.
2. The loads in the pushover load combination are then added in increments. The pushover combination's load factor sets the size of each increment. For each increment {dP}, the incremental displacements are found from the structure's tangent stiffness: {dD} = [Ke + Km]^(-1){dP}. [Km] is the plastic reduction matrix, which removes stiffness at any plastic hinges so their forces stay on the yield surface while they continue to deform. When ``P_Delta=True``, the geometric stiffness [Kg] is included too.
3. The increment is checked, and solved again if anything changed during it:

   a. Tension/compression-only elements and supports that changed status are updated.

   b. Plastic hinges that are unloading are found. A hinge is unloading when its plastic deformation (its {lambda} value) would be negative, meaning its forces are moving back inside the yield surface. Those hinges are treated as elastic.

   c. If the increment would push any member end beyond its yield surface, the increment is cut back so the new plastic hinge forms exactly at the end of the step. The rest of the increment is applied in the next step, with the new hinge included in the stiffness.

4. The accepted increment's displacements and member forces are added to those from the previous steps.
5. The structure's stiffness against the pushover load pattern is checked. If it has dropped to almost nothing (a collapse mechanism has formed), or become negative (a stability limit point has been passed), the analysis of that load combination stops and the collapse load is recorded.
6. Steps 2-5 are repeated until the full pushover load has been applied, the control displacement limit is reached, or the structure collapses.
7. Steps 1-6 are repeated for the next load combination, until all applicable load combinations have been evaluated for the pushover load.

Second-Order (P-Delta) Pushover Analysis
========================================

With ``P_Delta=True``, Pynite performs a second-order pushover analysis. Following Section 12.5 of the text, each load step starts from the deformed shape of the structure at the end of the previous step, so axial forces tilt with the members carrying them. This captures the destabilizing P-Delta effect as the structure sways.

To do this, the nodes are moved to their deformed positions as the analysis runs. Your model's original node coordinates are always restored: before each load combination is analyzed, while traces are evaluated, and when the analysis ends. Results are reported on the original geometry.

As with Pynite's other P-Delta analyses, P-little-delta effects (from curvature along a member) are captured by adding intermediate nodes along members.

Limitations
===========

* Plastic hinges can only form at nodes. Add intermediate nodes along members wherever a hinge could form, such as under concentrated loads. Intermediate nodes along columns also improve second-order (P-Delta) results.

* Nonlinear behavior of plates and quads is not considered in the analysis.

* Only the pushover load pattern is applied incrementally. Other loads defined by your load combinations are first run assuming elastic behavior. The pushover load is then added incrementally. For example, gravity loads should usually not vary as a seismic load is incrementally applied. If the preload alone yields any member ends, Pynite issues a warning and treats those ends as plastic hinges from the start of the pushover, but the plastic hinge method's assumptions are not fully met in that case.

* The built-in yield surface (Equation 10.18 of the text) approximates doubly symmetric wide flange (I-shaped) steel sections. Other shapes can be modeled with a custom yield surface (see `Custom Yield Surfaces`_ below).

* Second-order results use a simple step (Euler) method, as in the text, so they depend somewhat on the size of the load step. See `Determining an Appropriate Load Step`_ below.

Defining Members for Use with Pushover Analysis
===============================================

Capturing nonlinear behavior requires the plastic strength of each member's cross-section. Define member sections with ``add_steel_section``, which takes the plastic section moduli, rather than the elastic ``add_section``, and give the material a yield stress.

.. code-block:: python

    # Yield stress is required for pushover analysis (here 50 ksi)
    my_model.add_material('Steel', E=29000, G=11200, nu=0.3, rho=0.490/12**3, fy=50)

    # Arguments: name, A, Iy, Iz, J, Zy, Zz, material
    my_model.add_steel_section('W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Steel')

Pynite will assume that every member can develop its full cross-sectional strength at every node. Be cautioned that forces developing at member ends may require connections that are as strong as the member.

Custom Yield Surfaces
---------------------

A yield surface describes the combinations of axial force and bending moments that fully plastify a cross-section. You can define your own by creating a class that inherits from ``Pynite.Section.SteelSection`` (or ``Pynite.Section.Section``) and overriding its ``Phi(fx, my, mz)`` method. ``Phi`` must return 1.0 for force combinations on the yield surface, less than 1.0 inside it (elastic), and more than 1.0 outside it. The surface should be convex (bulging outward, with no dents), as yield surfaces for steel sections are.

Pynite also needs the gradient of the yield surface. If you don't provide one by overriding ``G``, the base ``Section.G`` calculates it numerically. For example, this section uses the simpler yield surface of Equation 10.5 of the text for strong axis bending:

.. code-block:: python

    from Pynite.Section import Section, SteelSection

    class Eq10_5Section(SteelSection):

        def Phi(self, fx=0, my=0, mz=0):
            Py = self.material.fy*self.A
            Mp = self.material.fy*self.Zz
            return max(abs(fx)/Py + 0.85*abs(mz)/Mp, abs(mz)/Mp)

        def G(self, fx, my, mz):
            # Use the base class's numerical gradient
            return Section.G(self, fx, my, mz)

    # Arguments: model, name, A, Iy, Iz, J, Zy, Zz, material
    my_model.sections['W12x65'] = Eq10_5Section(my_model, 'W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Steel')

Determining an Appropriate Load Step
====================================

The load step is set by the factor in the pushover load combination. Pynite automatically shortens a step when a plastic hinge forms partway through it, so hinges always form at the end of a step and large steps will not cause several hinges to be missed. However, the load step still affects accuracy:

* Second-order (``P_Delta=True``) results depend on the step size, because the stiffness is held constant through each step. Smaller steps are more accurate.
* The collapse load is only found to within one load step.

The textbook examples Pynite is validated against use steps of 0.25% to 1% of the pushover load. A good practice is to start with steps of about 1% (a factor of 0.01), and verify that a smaller step does not lead to significant changes in results.

Creating a Pushover Load Combination
====================================

Pushover analysis will run through your load combinations like any of Pynite's other solvers, except that it will incrementally add a static pushover load. In addition to the load combinations you would normally set up, you'll need to add a pushover load combination that defines the final pushover load, as well as the load step used to get there.

Since the pushover load combination is added to each of the other combinations, results will not be available for the pushover combination itself. Rather, pushover effects will show up in the results for the other load combinations.

.. code-block:: python

    # Add a pushover load combination
    my_model.add_load_combo('Push Combo', {'E': 0.01})

In the example above, any loads in the earthquake load case 'E' will be included in the pushover combination 'Push Combo'. The 0.01 factor on 'E' means the load will be applied 1% at a time until the full load (a load factor of 1.0) has been applied, or the analysis stops sooner. If the pushover combination contains more than one load case, all of their factors must be equal. The use of 'E' and 'Push Combo' are arbitrary. You can use any names you like for load cases and load combinations defining a pushover analysis.

It's often useful to make the pushover load larger than the structure can carry. The analysis will then stop at the structure's collapse load, and report it.

Running a Pushover Analysis
===========================

With a pushover load combination defined, we are ready to run a pushover analysis. Below is an example using the 'Push Combo' we defined above.

.. code-block:: python

    # Run the pushover analysis
    my_model.analyze_pushover(push_combo='Push Combo', P_Delta=True)

You can also stop once a control displacement is reached.

.. code-block:: python

    my_model.analyze_pushover(
        push_combo='Push Combo',
        control_node='N3',
        control_direction='DX',
        control_limit=6.0,
    )

Viewing Results
===============

The results of the last accepted pushover step are stored in each load combination's results, and can be viewed like any other results (member forces and diagrams, nodal displacements, reactions, and so on).

``pushover_results`` summarizes how the pushover analysis of a load combination went:

.. code-block:: python

    results = my_model.pushover_results('1.2D+1.0E')

    print(results['status'])       # Why the analysis stopped
    print(results['load_factor'])  # Fraction of the pushover load that was applied

    for event in results['hinge_events']:
        print(event['member'], event['end'], event['event'], event['load_factor'])

``status`` is one of:

* ``'completed'``: the full pushover load was applied.
* ``'target_displacement_reached'``: the control node reached its displacement limit.
* ``'mechanism'``: plastic hinges formed a collapse mechanism.
* ``'limit_point'``: the structure reached a stability limit point (second-order analysis).
* ``'unstable'``: the stiffness matrix became singular.

``load_factor`` is the fraction of the pushover loads that was applied. For a structure that collapsed, this is its collapse load factor.

``hinge_events`` lists, in order, each plastic hinge forming (``'formed'``) or unloading (``'unloaded'``), and the load factor at which it happened. Hinge locations are identified by sub-member name and end. Pynite splits each member into sub-members at its internal nodes, named in order along the member: a member ``M1`` with two internal nodes becomes sub-members ``M1a``, ``M1b`` and ``M1c``. The ``'i'`` end of a sub-member is its start, and the ``'j'`` end is its finish.

The analysis stops at the structure's collapse load by itself. The ``mechanism_tol`` argument of ``analyze_pushover`` controls how much stiffness the structure must lose before it is considered to have collapsed (0.001, or 0.1% of its initial stiffness, by default).

Tracing Results Through the Analysis
====================================

You can define custom traces that are evaluated after each accepted pushover step. This is useful for tracking a member result, a nodal displacement, or any other derived quantity through the analysis. Traces should be defined as callables that accept ``combo_name``, so they are re-evaluated at every pushover step rather than once at setup time.

.. code-block:: python

    traces = {
        'M1 Moment': lambda combo_name: my_model.members['M1'].moment('Mz', x=96.0, combo_name=combo_name),
        'Story Drift': lambda combo_name: my_model.nodes['N3'].DX[combo_name] - my_model.nodes['N1'].DX[combo_name],
    }

    my_model.analyze_pushover(
        push_combo='Push Combo',
        traces=traces,
    )

Each trace is a list of values, one per accepted pushover step. Get a trace with ``get_pushover_trace``, or plot it with ``plot_pushover_trace``, which also saves the plot as an image file.

.. code-block:: python

    drift = my_model.get_pushover_trace('1.2D+1.0E', 'Story Drift')
    my_model.plot_pushover_trace('Story Drift', combo_name='1.2D+1.0E')

Validation
==========

Pynite's pushover analysis is tested against the published examples of *Matrix Structural Analysis, 2nd Edition*. These tests are part of Pynite's test suite (``Testing/test_pushover.py``).

+---------+-------------------------------------------+----------------+----------------+
| Example | Structure                                 | First-order    | Second-order   |
|         |                                           | Pynite / text  | Pynite / text  |
+=========+===========================================+================+================+
| 8.6     | Beam-column, Equation 10.5 yield surface  | 325.7 / 325.7  |                |
+---------+-------------------------------------------+----------------+----------------+
| 10.4    | Beam-column                               | 330.8 / 331    | 315.9 / 316    |
+---------+-------------------------------------------+----------------+----------------+
| 10.5    | Pinned-base portal frame                  | 0.972 / 0.972  | 0.848 / 0.848  |
+---------+-------------------------------------------+----------------+----------------+
| 10.6    | Fixed-base two-bay frame                  | 311.9 / 312    | 268.6 / 270    |
+---------+-------------------------------------------+----------------+----------------+
| 10.7    | Frame with gravity preload                |                | 15.61 / 15.7   |
+---------+-------------------------------------------+----------------+----------------+
| 10.8    | Gable frame with distributed loads        | 2.123 / 2.13   | 1.865 / 1.86   |
+---------+-------------------------------------------+----------------+----------------+

Examples 8.6, 10.4 and 10.6 report the collapse load in kips. Examples 10.5 and 10.8 report a load factor, and Example 10.7 the lateral load in kips. The tests also check the order in which hinges form and the moments at collapse, where the text reports them. Two of these examples are also included as runnable scripts in Pynite's ``Examples`` folder: ``Pushover Analysis.py`` and ``Moment Frame - Pushover.py``.
