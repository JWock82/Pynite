=======
Springs
=======

Pynite has two kinds of springs:

- **Spring elements** connect two nodes to each other. They are covered on this page.
- **Support springs** connect a node to the ground. See "Adding Nodal Spring Supports" in :doc:`node`.

Creating a Spring Element
=========================

Use the ``FEModel3D.add_spring`` method. You'll need to specify a name, the i-node, the j-node, and the spring stiffness (force per unit displacement).

.. code-block:: python

    # Add a spring named 'S1' between nodes 'N1' and 'N2' with a stiffness of 100
    my_model.add_spring('S1', 'N1', 'N2', 100)

Once added to the model, the spring is stored in the ``springs`` dictionary of the model.

.. code-block:: python

    # Get the spring we just created from the model
    spring_1 = my_model.springs['S1']

Things to know about spring elements:

- They only have axial stiffness, along the line between their two nodes. They do not resist sideways movement or rotation, so the nodes may need other restraint to be stable.
- The two nodes must be at different locations. A spring's direction comes from the positions of its nodes, so a spring between coincident nodes will cause an error during analysis.

Tension-Only and Compression-Only Springs
=========================================

Springs can be made tension-only or compression-only by passing ``tension_only=True`` or ``comp_only=True``. The spring is in tension when its nodes move apart, and in compression when they move together.

.. code-block:: python

    # Add a tension-only spring
    my_model.add_spring('S2', 'N2', 'N3', 100, tension_only=True)

    # Add a compression-only spring
    my_model.add_spring('S3', 'N3', 'N4', 100, comp_only=True)

These springs make the solution iterative. Each load combination is solved separately, and can have different springs active. Use ``FEModel3D.analyze()`` or ``FEModel3D.analyze_PDelta()``. ``FEModel3D.analyze_linear()`` and ``FEModel3D.analyze_modal()`` can't model one-way behavior, and raise a ``ValueError`` if the model has any of these springs.

Getting Spring Results
======================

Use the ``axial`` method to get the force in a spring. Compression is positive and tension is negative.

.. code-block:: python

    # Print the axial force in spring 'S1' for load combination '1.2D+1.6L'
    print(my_model.springs['S1'].axial('1.2D+1.6L'))

    # Check whether a tension-only spring is active for that load combination
    print(my_model.springs['S2'].active['1.2D+1.6L'])

Example
=======

.. code-block:: python

    from Pynite import FEModel3D

    model = FEModel3D()

    # Three nodes in a line along the global X-axis
    model.add_node('N1', 0, 0, 0)
    model.add_node('N2', 5, 0, 0)
    model.add_node('N3', 10, 0, 0)

    # The ends are fixed. The middle node can only move along the X-axis.
    model.def_support('N1', True, True, True, True, True, True)
    model.def_support('N2', False, True, True, True, True, True)
    model.def_support('N3', True, True, True, True, True, True)

    # A tension-only spring on the left, and a two-way spring on the right
    model.add_spring('S1', 'N1', 'N2', 100, tension_only=True)
    model.add_spring('S2', 'N2', 'N3', 50)

    # Push the middle node each way
    model.add_node_load('N2', 'FX', 15, 'Right')
    model.add_node_load('N2', 'FX', -15, 'Left')
    model.add_load_combo('Right', {'Right': 1.0})
    model.add_load_combo('Left', {'Left': 1.0})

    model.analyze()

    # Pushed right, both springs work: 'S1' carries 10 in tension and 'S2' carries 5 in compression
    print(model.springs['S1'].axial('Right'))  # -10.0
    print(model.springs['S2'].axial('Right'))  # 5.0

    # Pushed left, 'S1' goes slack and 'S2' carries all 15 in tension
    print(model.springs['S1'].active['Left'])  # False
    print(model.springs['S2'].axial('Left'))   # -15.0

API Reference
=============

.. autoclass:: Pynite.Spring3D.Spring3D
   :members:
   :undoc-members:
   :show-inheritance:
