from Pynite import FEModel3D
from Pynite.Rendering import Renderer
from math import isclose


def test_shear_walls():

    # Create a new finite element model
    model = FEModel3D()

    # Define a material for our shear wall
    fm = 2000/1000*144  # ksf
    Em = 900*fm  # ksf
    Gm = 0.4*Em  # ksf
    nu = 0.17
    rho_m = 0.140  # kcf
    model.add_material('CMU', Em, Gm, nu, rho_m)

    # Create a wall in the 'XY' plane and the 'YZ' plane
    for wall_name in ['W1', 'W2']:

        if wall_name == 'W1':
            plane = 'XY'
            origin = [0, 0, 0]
        else:
            plane = 'YZ'
            origin = [40, 0, 0]

        # Add a new shear wall to the model
        model.add_shear_wall(wall_name, mesh_size=1, length=26, height=16, thickness=0.667, material_name='CMU', ky_mod=1, plane=plane, origin=origin)

        # Add openings to the wall
        # Pynite gives the option to add a tie's stiffness over the opening to simulate collectors/drag-struts tying the wall segments together. Since none of the openings defined below rise to the top of the wall, ties are not needed.
        model.shear_walls[wall_name].add_opening('Door 1', x_start=2, y_start=0, width=4, height=12, tie=None)
        model.shear_walls[wall_name].add_opening('Window 1', x_start=8, y_start=8, width=4, height=4, tie=None)
        model.shear_walls[wall_name].add_opening('Window 2', x_start=14, y_start=8, width=4, height=4, tie=None)
        model.shear_walls[wall_name].add_opening('Door 2', x_start=20, y_start=0, width=4, height=12, tie=None)

        # Add support across the entire base of the wall
        model.shear_walls[wall_name].add_support(elevation=0, x_start=0, x_end=26)

        # Add a story to the shear wall where loads will be applied
        # Note that `x_start` and `x_end` are optional arguments. If they are omitted, the story's length will default to the full length of the wall. `x_start` and `x_end` can be used to simulate loading from a partial depth diaphragm.
        model.shear_walls[wall_name].add_story('Roof', elevation=16, x_start=0, x_end=26)

        # Add a seismic shear force of 100 kips to the roof
        model.shear_walls[wall_name].add_shear(story_name='Roof', force=100, case='E')

        model.shear_walls[wall_name].add_flange(thickness=0.667, width=0.75*16, x=0, y_start=0, y_end=16, material='CMU', side='-z')
        model.shear_walls[wall_name].add_flange(thickness=0.667, width=0.75*16, x=7, y_start=0, y_end=16, material='CMU', side='+z')
        model.shear_walls[wall_name].add_flange(thickness=0.667, width=0.75*16, x=26, y_start=0, y_end=16, material='CMU', side='-z')

    # Add a load combination to the model
    model.add_load_combo('1.0E', {'E': 1.0}, combo_tags='strength')

    # Analyze the model. Use the linear solver for greater speed
    model.analyze_linear(log=True, check_statics=True)

    # Retain the stiffness example for future rigid diaphragm analysis.
    k = model.shear_walls[wall_name].stiffness('Roof')  # noqa: F841

    # model.shear_walls[wall_name].draw_coupling_beams(True)
    # model.shear_walls[wall_name].draw_piers(True)

    for pier in model.shear_walls[wall_name].piers.values():
        pier_name = pier.name
        sum_forces = pier.sum_forces('1.0E')
        print(f'Pier {pier_name} force sums: {sum_forces}')

    for beam in model.shear_walls[wall_name].coupling_beams.values():
        beam_name = beam.name
        sum_forces = beam.sum_forces('1.0E')
        print(f'Coupling beam {beam_name} force sums: {sum_forces}')

    # Check that the calculated stiffness is within 5% of the expected value
    # assert abs(1 - k/k_expected) <= 0.05

    # rndr = Renderer(model)
    # rndr.annotation_size = 0.25
    # rndr.combo_name = '1.0E'
    # rndr.color_map = 'Txy'
    # rndr.scalar_bar = True
    # rndr.render_loads = True
    # rndr.deformed_shape = True
    # rndr.deformed_scale = 300
    # rndr.render_model()

def test_piers_and_coupling_beams():

    # Create a finite element model for a shear wall with a large opening
    sw_model = FEModel3D()

    # Define a material for our shear wall
    fm = 2000/1000*144  # ksf
    Em = 900*fm  # ksf
    Gm = 0.4*Em  # ksf
    nu = 0.17
    rho_m = 0.140  # kcf
    sw_model.add_material('CMU', Em, Gm, nu, rho_m)

    # Add a new shear wall to the model
    sw_model.add_shear_wall('Wall1', mesh_size=0.5, length=20, height=15, thickness=1, material_name='CMU', ky_mod=1, plane='XY', origin=[5, 5, 5])

    # Add an opening to the wall
    sw_model.shear_walls['Wall1'].add_opening('Garage Door', x_start=3, y_start=0, width=14, height=12, tie=None)

    # Add support across the entire base of the wall
    sw_model.shear_walls['Wall1'].add_support(elevation=0, x_start=0, x_end=20)

    # Add a story to the shear wall where loads will be applied
    # Note that `x_start` and `x_end` are optional arguments. If they are omitted, the story's length will default to the full length of the wall. `x_start` and `x_end` can be used to simulate loading from a partial depth diaphragm.
    sw_model.shear_walls['Wall1'].add_story('Roof', elevation=15 - 1.5, x_start=0, x_end=20)

    # Add a seismic shear force of 100 kips to the roof
    sw_model.shear_walls['Wall1'].add_shear(story_name='Roof', force=100, case='E')

    # Add a load combination to the model
    sw_model.add_load_combo('1.0E', {'E': 1.0}, combo_tags='strength')

    # Analyze the shear wall model. Use the linear solver for greater speed
    sw_model.analyze_linear(log=True, check_statics=True)

    # model.shear_walls['Wall1'].draw_piers()

    # Obtain the summed forces for the piers and coupling beams in the shear wall
    P_P1_bot_sw, M_P1_bot_sw, V_P1_bot_sw, MVL_P1_bot_sw = sw_model.shear_walls['Wall1'].piers['P1'].sum_forces('1.0E', 'bottom')
    P_P1_top_sw, M_P1_top_sw, V_P1_top_sw, MVL_P1_top_sw = sw_model.shear_walls['Wall1'].piers['P1'].sum_forces('1.0E', 'top')

    P_P3_bot_sw, M_P3_bot_sw, V_P3_bot_sw, MVL_P3_bot_sw = sw_model.shear_walls['Wall1'].piers['P3'].sum_forces('1.0E', 'bottom')
    P_P3_top_sw, M_P3_top_sw, V_P3_top_sw, MVL_P3_top_sw = sw_model.shear_walls['Wall1'].piers['P3'].sum_forces('1.0E', 'top')

    P_B1_L_sw, M_B1_L_sw, V_B1_L_sw, MVH_B1_L_sw = sw_model.shear_walls['Wall1'].coupling_beams['B1'].sum_forces('1.0E', 'left')
    P_B1_R_sw, M_B1_R_sw, V_B1_R_sw, MVH_B1_R_sw = sw_model.shear_walls['Wall1'].coupling_beams['B1'].sum_forces('1.0E', 'right')

    # Create a beam/column model to represent the shear wall in a simplified manner
    # This will be used to compare results
    beam_model = FEModel3D()

    beam_model.add_node('N1', 5+1.5, 0, 0)
    beam_model.add_node('N2', 5+20-1.5, 0, 0)
    beam_model.add_node('N3', 5+1.5, 15-1.5, 0)
    beam_model.add_node('N4', 5+20-1.5, 15-1.5, 0)

    beam_model.def_support('N1', True, True, True, True, True, True)
    beam_model.def_support('N2', True, True, True, True, True, True)

    beam_model.add_material('CMU', Em, Gm, nu, rho_m)
    beam_model.add_section('Typ Member', 1*3, 3*1**3/12, 1*3**3/12, 100)

    beam_model.add_member('P1', 'N1', 'N3', 'CMU', 'Typ Member')
    beam_model.add_member('P3', 'N2', 'N4', 'CMU', 'Typ Member')
    beam_model.add_member('B1', 'N3', 'N4', 'CMU', 'Typ Member')

    p = 100/(20 - 2*1.5)
    beam_model.add_member_dist_load('B1', 'FX', p, p, case='E')
    beam_model.add_load_combo('1.0E', {'E': 1.0}, combo_tags='strength')

    # Analyze the simplified beam model
    beam_model.analyze()

    # Uncomment to render the shear wall model (for debugging purposes)
    # from Pynite.Visualization import Renderer
    # rndr = Renderer(sw_model)
    # rndr.combo_name = '1.0E'
    # rndr.render_loads = True
    # rndr.deformed_shape = True
    # rndr.deformed_scale = 1000
    # rndr.color_map = 'Sy'
    # rndr.render_model()

    # Uncomment to render the simplified beam model (for debugging purposes)
    # from Pynite.Visualization import Renderer
    # rndr = Renderer(beam_model)
    # rndr.combo_name = '1.0E'
    # rndr.render_loads = True
    # rndr.member_diagrams = 'Mz'
    # rndr.render_model()

    # Obtain the summed forces for the members in the simplified beam model
    P_P1_bot_bm = beam_model.members['P1'].axial(0, '1.0E')
    M_P1_bot_bm = beam_model.members['P1'].moment('Mz', 0, '1.0E')
    V_P1_bot_bm = beam_model.members['P1'].shear('Fy', 0, '1.0E')

    P_P1_top_bm = beam_model.members['P1'].axial(12, '1.0E')
    M_P1_top_bm = beam_model.members['P1'].moment('Mz', 12, '1.0E')
    V_P1_top_bm = beam_model.members['P1'].shear('Fy', 12, '1.0E')

    P_P3_bot_bm = beam_model.members['P3'].axial(0, '1.0E')
    M_P3_bot_bm = beam_model.members['P3'].moment('Mz', 0, '1.0E')
    V_P3_bot_bm = beam_model.members['P3'].shear('Fy', 0, '1.0E')

    P_P3_top_bm = beam_model.members['P3'].axial(12, '1.0E')
    M_P3_top_bm = beam_model.members['P3'].moment('Mz', 12, '1.0E')
    V_P3_top_bm = beam_model.members['P3'].shear('Fy', 12, '1.0E')

    P_B1_L_bm = beam_model.members['B1'].axial(1.5, '1.0E')
    M_B1_L_bm = beam_model.members['B1'].moment('Mz', 1.5, '1.0E')
    V_B1_L_bm = beam_model.members['B1'].shear('Fy', 1.5, '1.0E')

    P_B1_R_bm = beam_model.members['B1'].axial(20 - 2*1.5, '1.0E')
    M_B1_R_bm = beam_model.members['B1'].moment('Mz', 20 - 2*1.5, '1.0E')
    V_B1_R_bm = beam_model.members['B1'].shear('Fy', 20 - 2*1.5, '1.0E')

    # Compare results from the two models.
    assert abs(P_P1_bot_sw/P_P1_bot_bm - 1.0) < 0.35 and P_P1_bot_sw/P_P1_bot_bm > 0, 'Pier P1 bottom axial force mismatch: ' + str(round(P_P1_bot_sw, 1)) + ' vs ' + str(round(P_P1_bot_bm, 1))
    assert abs(M_P1_bot_sw/M_P1_bot_bm - 1.0) < 0.35 and M_P1_bot_sw/M_P1_bot_bm > 0, 'Pier P1 bottom moment mismatch: ' + str(round(M_P1_bot_sw, 1)) + ' vs ' + str(round(M_P1_bot_bm, 1))
    assert abs(V_P1_bot_sw/V_P1_bot_bm - 1.0) < 0.35 and V_P1_bot_sw/V_P1_bot_bm > 0, 'Pier P1 bottom shear mismatch: ' + str(round(V_P1_bot_sw, 1)) + ' vs ' + str(round(V_P1_bot_bm, 1))

    assert abs(P_P1_top_sw/P_P1_top_bm - 1.0) < 0.35 and P_P1_top_sw/P_P1_top_bm > 0, 'Pier P1 top axial force mismatch: ' + str(round(P_P1_top_sw, 1)) + ' vs ' + str(round(P_P1_top_bm, 1))
    assert abs(M_P1_top_sw/M_P1_top_bm - 1.0) < 0.35 and M_P1_top_sw/M_P1_top_bm > 0, 'Pier P1 top moment mismatch: ' + str(round(M_P1_top_sw, 1)) + ' vs ' + str(round(M_P1_top_bm, 1))
    assert abs(V_P1_top_sw/V_P1_top_bm - 1.0) < 0.35 and V_P1_top_sw/V_P1_top_bm > 0, 'Pier P1 top shear mismatch: ' + str(round(V_P1_top_sw, 1)) + ' vs ' + str(round(V_P1_top_bm, 1))

    assert abs(P_P3_top_sw/P_P3_top_bm - 1.0) < 0.35 and P_P3_top_sw/P_P3_top_bm > 0, 'Pier P3 top axial force mismatch: ' + str(round(P_P3_top_sw, 1)) + ' vs ' + str(round(P_P3_top_bm, 1))
    assert abs(M_P3_top_sw/M_P3_top_bm - 1.0) < 0.35 and M_P3_top_sw/M_P3_top_bm > 0, 'Pier P3 top moment mismatch: ' + str(round(M_P3_top_sw, 1)) + ' vs ' + str(round(M_P3_top_bm, 1))
    assert abs(V_P3_top_sw/V_P3_top_bm - 1.0) < 0.35 and V_P3_top_sw/V_P3_top_bm > 0, 'Pier P3 top shear mismatch: ' + str(round(V_P3_top_sw, 1)) + ' vs ' + str(round(V_P3_top_bm, 1))

    assert abs(P_P3_bot_sw/P_P3_bot_bm - 1.0) < 0.35 and P_P3_bot_sw/P_P3_bot_bm > 0, 'Pier P3 bottom axial force mismatch: ' + str(round(P_P3_bot_sw, 1)) + ' vs ' + str(round(P_P3_bot_bm, 1))
    assert abs(M_P3_bot_sw/M_P3_bot_bm - 1.0) < 0.35 and M_P3_bot_sw/M_P3_bot_bm > 0, 'Pier P3 bottom moment mismatch: ' + str(round(M_P3_bot_sw, 1)) + ' vs ' + str(round(M_P3_bot_bm, 1))
    assert abs(V_P3_bot_sw/V_P3_bot_bm - 1.0) < 0.35 and V_P3_bot_sw/V_P3_bot_bm > 0, 'Pier P3 bottom shear mismatch: ' + str(round(V_P3_bot_sw, 1)) + ' vs ' + str(round(V_P3_bot_bm, 1))

    assert abs(P_B1_L_sw/P_B1_L_bm - 1.0) < 0.35 and P_B1_L_sw/P_B1_L_bm > 0, 'Beam B1 left axial force mismatch: ' + str(round(P_B1_L_sw, 1)) + ' vs ' + str(round(P_B1_L_bm, 1))
    assert abs(M_B1_L_sw/M_B1_L_bm - 1.0) < 0.35 and M_B1_L_sw/M_B1_L_bm > 0, 'Beam B1 left moment mismatch: ' + str(round(M_B1_L_sw, 1)) + ' vs ' + str(round(M_B1_L_bm, 1))
    assert abs(V_B1_L_sw/V_B1_L_bm - 1.0) < 0.35 and V_B1_L_sw/V_B1_L_bm > 0, 'Beam B1 left shear mismatch: ' + str(round(V_B1_L_sw, 1)) + ' vs ' + str(round(V_B1_L_bm, 1))

    assert abs(P_B1_R_sw/P_B1_R_bm - 1.0) < 0.35 and P_B1_R_sw/P_B1_R_bm > 0, 'Beam B1 right axial force mismatch: ' + str(round(P_B1_R_sw, 1)) + ' vs ' + str(round(P_B1_R_bm, 1))
    assert abs(M_B1_R_sw/M_B1_R_bm - 1.0) < 0.35 and M_B1_R_sw/M_B1_R_bm > 0, 'Beam B1 right moment mismatch: ' + str(round(M_B1_R_sw, 1)) + ' vs ' + str(round(M_B1_R_bm, 1))
    assert abs(V_B1_R_sw/V_B1_R_bm - 1.0) < 0.35 and V_B1_R_sw/V_B1_R_bm > 0, 'Beam B1 right shear mismatch: ' + str(round(V_B1_R_sw, 1)) + ' vs ' + str(round(V_B1_R_bm, 1))

    # Run a few simple statics checks on the piers
    assert round(V_P1_bot_sw, 3) == 50 and round(V_P3_bot_sw, 3) == 50, 'Failed shear wall pier statics check (sum of shears != 0).'
    assert round(P_P1_bot_sw, 3) == -round(P_P3_bot_sw, 3), 'Failed shear wall pier statics check (sum of axial forces != 0.)'
    assert round(M_P1_bot_sw, 3) == round(M_P3_bot_sw, 3), 'Failed shear wall pier statics check (sum of moments != 0).'


def test_shear_wall_piers_only_include_their_own_elements():
    model = FEModel3D()
    model.add_material('Concrete', 1000, 400, 0.2, 0.15)

    for wall_name, origin in [('Wall1', [0, 0, 0]), ('Wall2', [0, 0, 20])]:
        model.add_shear_wall(
            wall_name,
            mesh_size=1,
            length=2,
            height=2,
            thickness=0.5,
            material_name='Concrete',
            plane='XY',
            origin=origin,
        )
        model.shear_walls[wall_name].generate()

    wall1_elements = set(model.meshes['Wall1'].elements.values())
    wall2_elements = set(model.meshes['Wall2'].elements.values())

    wall1_pier_elements = set(model.shear_walls['Wall1'].piers['P1'].plates)
    wall2_pier_elements = set(model.shear_walls['Wall2'].piers['P1'].plates)

    assert set(model.shear_walls['Wall1'].elements.values()) == wall1_elements
    assert set(model.shear_walls['Wall2'].elements.values()) == wall2_elements
    assert wall1_pier_elements == wall1_elements
    assert wall2_pier_elements == wall2_elements
    assert wall1_pier_elements.isdisjoint(wall2_pier_elements)


def test_quad_shear_wall():

    sw = FEModel3D()

    # Add a material
    E = 57000*(4000)**0.5/1000*12**2
    nu = 0.17
    G = E/(2*(1 + nu))
    sw.add_material('Concrete', E, G, nu, 0.150)

    # Define section properties
    t = 1
    L = 10
    H = 20
    A = L*t
    I = t*L**3/12

    mesh_size = 1
    sw.add_rectangle_mesh('MSH1', mesh_size, L, H, t, 'Concrete', element_type='Quad')
    sw.meshes['MSH1'].generate()

    V = 1000
    for node in sw.nodes.values():
        if node.Y == 0:
            sw.def_support(node.name, True, True, True, True, True, True)
        elif node.Y == H:
            sw.add_node_load(node.name, 'FX', V/11)

    sw.analyze()

    # Calculated solution
    delta1 = max([node.DX['Combo 1'] for node in sw.nodes.values()])

    # Theoretical solution
    delta2 = V*H**3/(3*E*I) + 1.2*V*H/(G*A)

    # Check that the solution matches the theoretical solution within 0.1%
    assert abs(1 - delta1/delta2) < 0.001, 'Failed quad shear wall test.'

    rndr = Renderer(sw)
    rndr.annotation_size = 5
    rndr.window_width = 700
    rndr.window_height = 700
    rndr.plotter.off_screen = True


def test_rect_shear_wall():

    sw = FEModel3D()

    # Add a material
    E = 57000*(4000)**0.5/1000*12**2
    nu = 0.17
    G = E/(2*(1 + nu))
    sw.add_material('Concrete', E, G, nu, 0.150)

    # Define section properties
    t = 1
    L = 10
    H = 20
    A = L*t
    I = t*L**3/12

    mesh_size = 1
    sw.add_rectangle_mesh('MSH1', mesh_size, L, H, t, 'Concrete', element_type='Rect')
    sw.meshes['MSH1'].generate()

    V = 1000
    for node in sw.nodes.values():
        if node.Y == 0:
            sw.def_support(node.name, True, True, True, True, True, True)
        elif node.Y == H:
            sw.add_node_load(node.name, 'FX', V/11)

    sw.analyze()

    # Calculated solution
    delta1 = max([node.DX['Combo 1'] for node in sw.nodes.values()])

    # Theoretical solution
    delta2 = V*H**3/(3*E*I) + 1.2*V*H/(G*A)

    # Check that the solution matches the theoretical solution within 0.1%
    assert abs(1 - delta1/delta2) < 0.001, 'Failed rect plate shear wall test.'


def test_cracked_rect_shear_wall():

    sw = FEModel3D()

    # Define a material
    E = 57000*(4000)**0.5/1000*12**2
    nu = 0.17
    G = E/(2*(1 + nu))
    sw.add_material('Concrete', E, G, nu, 0.150)

    # Define geometry and section properties
    t = 1
    L = 10
    H = 20
    A = L*t
    I = 0.35*t*L**3/12

    mesh_size = 1
    sw.add_rectangle_mesh('MSH1', mesh_size, L, H, t, 'Concrete', ky_mod=0.35, element_type='Rect')
    sw.meshes['MSH1'].generate()

    V = 1000
    for node in sw.nodes.values():
        if node.Y == 0:
            sw.def_support(node.name, True, True, True, True, True, True)
        elif node.Y == H:
            sw.add_node_load(node.name, 'FX', V/11)

    sw.analyze()

    # Calculated solution
    delta1 = max([node.DX['Combo 1'] for node in sw.nodes.values()])

    # Theoretical solution
    delta2 = V*H**3/(3*E*I) + 1.2*V*H/(G*A)

    # Check that the solution matches the theoretical solution within 2%
    assert abs(1 - delta1/delta2) < 0.02, 'Failed cracked rect plate shear wall test.'


def test_shear_wall_openings():
    # This example demonstrates how to analyze a shear wall with openings. It
    # follows Section 10.5.3 of "Masonry Structures - Behavior and Design, 2nd
    # Edition" by Robert G. Drysdale, Ahmad A. Hamid, and Lawrie R. Baker. The
    # solution given in that text is obtained using an approximation method that
    # isn't nearly as accurate as the finite element method, so some differences
    # in the final results are expected.

    # Create a finite element model
    model = FEModel3D()

    # Set material properties for the wall (2 ksi masonry)
    f_m = 2000        # Masonry compressive strength (psi)
    E = 900*f_m/1000  # Masonry modulus of elasticity (ksi)
    nu = 0.17         # Poisson's ratio for masonry
    rho = 78/1000/12**2/7.625  # Masonry unit weight (kip/in^3)
    model.add_material('Masonry', E, 0.4*E, nu, rho)

    # Choose a desired mesh size. The program will try to stick to this as best as it can.
    mesh_size = 6  # in

    # Set the wall's dimensions
    width = 26*12   # Wall overall width (in)
    height = 16*12  # Wall overall height (in)
    t = 8           # Masonry thickness (in)

    # Generate the rectangular mesh
    # The effects of cracked masonry can be modeled by adjusting the `ky_mod` factor. For this example
    # uncracked masonry will be used to match the textbook problem.
    model.add_rectangle_mesh('MSH1', mesh_size, width, height, t, 'Masonry', kx_mod=1, ky_mod=1,
                                origin=[0, 0, 0], plane='XY', element_type='Rect')

    # Add a 4' wide x 12' tall door opening to the mesh
    model.meshes['MSH1'].add_rect_opening(name='Door 1', x_left=2*12, y_bott=0*12, width=4*12, height=12*12)

    # Add a 4' wide x 4' tall window opening to the mesh
    model.meshes['MSH1'].add_rect_opening(name='Window 1', x_left=8*12, y_bott=8*12, width=4*12, height=4*12)

    # Add another 4' wide x 4' tall window opening to the mesh
    model.meshes['MSH1'].add_rect_opening(name='Window 2', x_left=14*12, y_bott=8*12, width=4*12, height=4*12)

    # Add another 4' wide x 12' tall door opening to the mesh
    model.meshes['MSH1'].add_rect_opening(name='Door 2', x_left=20*12, y_bott=0*12, width=4*12, height=12*12)

    # Generate the mesh now that we've defined all the openings
    model.meshes['MSH1'].generate()

    # Shear at the top of the wall
    V = 100  # kip

    # The shear at the top of the wall will be distributed evently to all the
    # nodes at the top of the wall. Determine how many nodes are at the top of the
    # wall.
    n = len([node for node in model.nodes.values() if isclose(node.Y, height)])
    v = V/n

    # Add supports and loads to the nodes
    for node in model.nodes.values():

        # Determine if the node is at the base of the wall
        if isclose(node.Y, 0):
            # Fix the base of the wall
            model.def_support(node.name, True, True, True, True, True, True)
        # Determine if the node is at the top of the wall
        elif isclose(node.Y, height):
            # Add out-of-plane support (provided by the diaphragm)
            model.def_support(node.name, False, False, True, False, False, False)
            # Add a seismic shear load to the top of the wall (applied by the diaphragm)
            model.add_node_load(node.name, 'FX', v, case='E')

    # Add a load combination named 'Seismic' with a factor of 1.0 applied to any loads designated as
    # 'E'.
    model.add_load_combo('Seismic', {'E': 1.0})

    # Analyze the model
    model.analyze(log=True, check_statics=True)

    # # Render the model and plot the `Txy` shears.
    # # window = render_model(model, text_height=1, render_loads=True, deformed_shape=True,
    # #                       deformed_scale=200, color_map='Txy', scalar_bar=False,
    # #                       combo_name='Seismic', labels=False, screenshot='console')
    # from Pynite.Visualization import Renderer
    # renderer = Renderer(model)
    # renderer.combo_name = 'Seismic'
    # renderer.color_map = 'Txy'
    # renderer.annotation_size = 1
    # renderer.deformed_shape = True
    # renderer.deformed_scale = 200
    # renderer.scalar_bar = True
    # # renderer.render_model()
    # renderer.screenshot()

    # The reference text gives a deflection coefficient of 7.623 for a unit load, so its rigidity is
    # E*t/7.623 = 1889 kip/in. Pynite gives about 1162 kip/in. The text's approximate method treats
    # spandrels as rigid and piers as fixed-fixed, so it is too stiff to compare against directly.
    d_max = max([node.DX['Seismic'] for node in model.nodes.values()])
    # print('Max displacement: ', d_max, 'in')
    # print('Expected displacement from reference text: ', V*7.623/(E*t), 'in')
    # print('Wall rigidity: ', V/d_max, 'kips/in')
    # print('Expected rigidity from reference text: ', E*t/7.623, 'kips/in')

    # Build the same wall using the `ShearWall` class. It must produce exactly the same mesh,
    # properties, supports, and loads as the hand-built model above, and so the same deflection.
    sw_model = FEModel3D()
    sw_model.add_material('Masonry', E, 0.4*E, nu, rho)
    sw_model.add_shear_wall('Wall', mesh_size, width, height, t, 'Masonry', ky_mod=1, plane='XY')
    wall = sw_model.shear_walls['Wall']
    wall.add_opening('Door 1', x_start=2*12, y_start=0*12, width=4*12, height=12*12)
    wall.add_opening('Window 1', x_start=8*12, y_start=8*12, width=4*12, height=4*12)
    wall.add_opening('Window 2', x_start=14*12, y_start=8*12, width=4*12, height=4*12)
    wall.add_opening('Door 2', x_start=20*12, y_start=0*12, width=4*12, height=12*12)
    wall.add_support()
    wall.add_story('Roof', elevation=height)
    wall.add_shear('Roof', V, case='E')
    sw_model.add_load_combo('Seismic', {'E': 1.0})
    sw_model.analyze_linear()

    d_max_sw = max([node.DX['Seismic'] for node in sw_model.nodes.values()])
    assert abs(1 - d_max_sw/d_max) < 1e-6, 'ShearWall deflection does not match the equivalent hand-built mesh.'


def test_shear_wall_modification_and_regeneration():
    """Test the ability to modify a shear wall after generation and then regenerate it.
    
    This test creates a shear wall, generates it, analyzes it, and stores the initial stiffness.
    Then it modifies the wall by adding an opening and regenerates it, and analyzes it again
    to verify that the modification was successful and the stiffness has changed.
    """
    
    # Create a new finite element model
    model = FEModel3D()
    
    # Define a material for our shear wall
    fm = 2000/1000*144  # ksf
    Em = 900*fm  # ksf
    Gm = 0.4*Em  # ksf
    nu = 0.17
    rho_m = 0.140  # kcf
    model.add_material('CMU', Em, Gm, nu, rho_m)
    
    # Create a wall in the 'XY' plane
    model.add_shear_wall('Wall', mesh_size=2, length=24, height=16, thickness=0.667, 
                         material_name='CMU', ky_mod=1, plane='XY', origin=[0, 0, 0])
    
    # Add support across the entire base of the wall
    model.shear_walls['Wall'].add_support(elevation=0, x_start=0, x_end=24)
    
    # Add a story to the shear wall where loads will be applied
    model.shear_walls['Wall'].add_story('Roof', elevation=16, x_start=0, x_end=24)
    
    # Add a seismic shear force of 100 kips to the roof
    model.shear_walls['Wall'].add_shear(story_name='Roof', force=100, case='E')
    
    # Generate the wall initially
    model.shear_walls['Wall'].generate()
    
    # Add a load combination to the model
    model.add_load_combo('1.0E', {'E': 1.0}, combo_tags='strength')
    
    # Analyze the model for the first time
    model.analyze_linear(log=True, check_statics=True)
    
    # Find the stiffness of the initial wall
    k_initial = model.shear_walls['Wall'].stiffness('Roof')
    print(f'Initial wall stiffness: {k_initial:.2f} kips/in')
    
    # Count the number of elements before modification
    num_elements_before = len(model.quads) + len(model.plates)
    print(f'Number of elements before modification: {num_elements_before}')
    
    # Now modify the wall by adding an opening
    model.shear_walls['Wall'].add_opening('Door', x_start=6, y_start=0, width=6, height=12, tie=None)
    model.shear_walls['Wall'].add_opening('Window', x_start=16, y_start=8, width=6, height=4, tie=None)
    
    # Regenerate the wall with the new openings
    model.shear_walls['Wall'].generate()
    
    # Clear the previous analysis results to prepare for re-analysis
    # The model needs to be reanalyzed with the modified geometry
    model.analyze_linear(log=True, check_statics=True)
    
    # Find the stiffness of the modified wall
    k_modified = model.shear_walls['Wall'].stiffness('Roof')
    print(f'Modified wall stiffness (with openings): {k_modified:.2f} kips/in')
    
    # Count the number of elements after modification
    num_elements_after = len(model.quads) + len(model.plates)
    print(f'Number of elements after modification: {num_elements_after}')
    
    # Verify that the wall was successfully modified and regenerated
    assert k_modified < k_initial, 'Modified wall should have lower stiffness due to openings.'
    assert num_elements_after < num_elements_before, 'Modified wall should have fewer elements due to openings.'
    
    print('✓ Test passed: Wall was successfully modified and regenerated.')


if __name__ == '__main__':
    # test_shear_walls()
    test_piers_and_coupling_beams()
    # test_shear_wall_modification_and_regeneration()
