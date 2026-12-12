"""
Pushover analysis of a beam-column.

This is the beam-column of Examples 8.6 (p. 228) and 10.4 (p. 282) of `Matrix Structural
Analysis, 2nd Edition` (McGuire, Gallagher & Ziemian). It is pushed until it can carry no more
load, using a second-order (P-Delta) analysis. The text reports a second-order limit load of
316 kips.
"""

from Pynite.FEModel3D import FEModel3D

# Create the model
plastic_beam = FEModel3D()

# Define a material. Yield stress is required for pushover analysis to determine when plastic hinges form.
E = 29000  # ksi
G = 11200  # ksi
nu = 0.3
rho = 0.490/12**3  # kci
fy = 50  # ksi
plastic_beam.add_material('Stl_A992', E, G, nu, rho, fy)

# Define a cross-section
# Note that we are using the (plastic) `add_steel_section` method instead of the generic (elastic)`add_section` method. This is because the pushover analysis requires plastic section properties.
# Arguments: name, A, Iy, Iz, J, Zy, Zz, material
plastic_beam.add_steel_section('W12x65', 19.1, 174, 533, 2.18, 44.1, 96.8, 'Stl_A992')

# Add nodes
plastic_beam.add_node('N1', 0, 0, 0)
plastic_beam.add_node('N2', 8*12, 0, 0)
plastic_beam.add_node('N3', 24*12, 0, 0)

# Add some internal nodes to improve the accuracy of the P-Delta analysis. Plastic hinges can only
# form at nodes, so these also give hinges more places to form.
plastic_beam.add_node('N4', 4*12, 0, 0)
plastic_beam.add_node('N5', 12*12, 0, 0)
plastic_beam.add_node('N6', 16*12, 0, 0)
plastic_beam.add_node('N7', 20*12, 0, 0)

# Add supports
plastic_beam.def_support('N1', True, True, True, True, True, True)
plastic_beam.def_support('N3', False, True, True, False, False, False)

# Add a member
plastic_beam.add_member('M1', 'N1', 'N3', 'Stl_A992', 'W12x65')

# Define the pushover loads. P is set higher than the beam can carry, so the analysis will find
# the load at which it stops being able to resist more. Expect the first plastic hinge to form at
# the fixed end (N1) at about 252 kips, and the limit load to be reached at about 316 kips when a
# second hinge forms at the load point (N2).
P = 350.0
plastic_beam.add_node_load('N2', 'FY', -0.3*P, 'Push')
plastic_beam.add_node_load('N3', 'FX', -P, 'Push')

# Add load combinations

# At least one primary elastic combo is required for pushover analysis to have a base case to apply pushover loads to. In this case, the Primary combo has no loads in it, so the pushover loads will be applied to an initially unloaded structure.
plastic_beam.add_load_combo('Primary', {})

# The pushover combo defines where the pushover loads are found, and what load factor to apply to
# them at each pushover step. The solver will solve any primary load combos first, and then start
# applying the pushover loads to the solutions incrementally until 100% of the pushover loads are
# applied. In this case, we apply 1% of the pushover loads at each step, so it will take 100 steps
# to apply 100% of the pushover loads.
plastic_beam.add_load_combo('Pushover', {'Push': 0.01})

# We can also define a target displacement for the pushover analysis to stop at. The pushover
# analysis will continue until 100% of the pushover loads are applied, the target displacement is
# reached, or the structure collapses (a plastic mechanism forms or a stability limit point is
# reached), whichever comes first. Let's stop the analysis if 6" of displacement is ever reached at
# node 2.
control_node = 'N2'
control_direction = 'DY'
control_limit = -6.0

# We can define traces to track values of interest at each step of the pushover analysis. We can
# trace just about anything by defining simple functions in a `traces` dictionary. `lambda`
# expressions are a convenient way to define simple trace functions that can access the pushover
# combo results for each load combo and load step. Traces are an optional feature for pushover
# analysis intended to help visualize the progression of key response quantities.
traces = {
    'Fixed End Moment': lambda combo_name: plastic_beam.members['M1'].moment('Mz', x=0.0, combo_name=combo_name),
    'Load Point Moment': lambda combo_name: plastic_beam.members['M1'].moment('Mz', x=96.0, combo_name=combo_name),
    'Load Point Deflection': lambda combo_name: plastic_beam.nodes['N2'].DY[combo_name],
}

# Analyze the model
plastic_beam.analyze_pushover(log=True,
                              check_stability=False,
                              push_combo='Pushover',
                              control_node=control_node,
                              control_direction=control_direction,
                              control_limit=control_limit,
                              traces=traces,
                              P_Delta=True)

# Plot the traces one by one
# plastic_beam.plot_pushover_trace('Fixed End Moment', combo_name='Primary')
# plastic_beam.plot_pushover_trace('Load Point Moment', combo_name='Primary')
# plastic_beam.plot_pushover_trace('Load Point Deflection', combo_name='Primary')

plastic_beam.members['M1'].plot_moment('Mz', combo_name='Primary', n_points=201)
plastic_beam.members['M1'].plot_deflection('dy', combo_name='Primary', n_points=201)

# Get a summary of the pushover analysis. `load_factor` is the fraction of the pushover loads that
# was applied, so for a structure that collapsed, P*load_factor is its collapse load.
# Hinge locations are reported by sub-member name. Pynite splits member M1 into sub-members M1a,
# M1b, M1c, ... at each internal node, in order along the member. In this model `M1a i-end` is at
# N1 (the fixed end), and `M1c i-end` is at N2 (the load point).
results = plastic_beam.pushover_results('Primary')
print(f"Status: {results['status']}")
print(f"Load reached: {P*results['load_factor']:.1f} kips")
for event in results['hinge_events']:
    print(f"  Hinge {event['event']} at member {event['member']} {event['end']}-end, "
          f"P = {P*event['load_factor']:.1f} kips")

# Get the final resulting moments from the Primary combo (where pushover results are stored)
M_N1 = plastic_beam.members['M1'].moment('Mz', x=0.0, combo_name='Primary')
M_N2 = plastic_beam.members['M1'].moment('Mz', x=96.0, combo_name='Primary')

print(f'Final Mz at x=0   : {M_N1}')
print(f'Final Mz at x=96  : {M_N2}')
