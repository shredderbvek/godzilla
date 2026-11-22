# E.B. Marin (2006), SAND2006-4170, Table 4.3 and Fig. 4.14.
# One-element constitutive verification for an Al single crystal compressed
# along [421].  Units are mm, MPa, and s.  No cohesive-zone model is used.

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]

[Mesh]
  [cube]
    type = GeneratedMeshGenerator
    dim = 3
    elem_type = HEX8
    nx = 1
    ny = 1
    nz = 1
  []
  [pin_origin]
    type = ExtraNodesetGenerator
    input = cube
    new_boundary = pin_origin
    coord = '0 0 0'
    use_closest_node = true
  []
  [pin_x_edge]
    type = ExtraNodesetGenerator
    input = pin_origin
    new_boundary = pin_x_edge
    coord = '1 0 0'
    use_closest_node = true
  []
[]

[Physics/SolidMechanics/QuasiStatic/all]
  strain = FINITE
  add_variables = true
  generate_output = 'stress_xx stress_yy stress_zz stress_xy stress_xz stress_yz strain_zz'
[]

[BCs]
  [bottom_z]
    type = DirichletBC
    variable = disp_z
    boundary = back
    value = 0
  []
  [origin_x]
    type = DirichletBC
    variable = disp_x
    boundary = pin_origin
    value = 0
  []
  [origin_y]
    type = DirichletBC
    variable = disp_y
    boundary = pin_origin
    value = 0
  []
  [edge_y]
    type = DirichletBC
    variable = disp_y
    boundary = pin_x_edge
    value = 0
  []
  [compress_z]
    type = FunctionDirichletBC
    variable = disp_z
    boundary = front
    # L/L0 = exp(-eps_dot*t), with eps_dot = 1e-3 /s and L0 = 1 mm.
    function = 'exp(-1e-3*t) - 1'
  []
[]

[Materials]
  [elasticity]
    type = ComputeElasticityTensorCP
    # Marin Table 4.3: C11=108.2 GPa, C12=61.3 GPa, C44=28.5 GPa.
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    # MOOSE uses Bunge angles.  These correspond to Marin's Kocks angles
    # (180, 77.4, 26.6) degrees for compression along [421].
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [stress]
    type = ComputeMultipleCrystalPlasticityStress
    crystal_plasticity_models = voce
    tan_mod_type = exact
    maximum_substep_iteration = 10
  []
  [voce]
    type = CrystalPlasticityKalidindiVoceUpdate
    number_slip_systems = 12
    slip_sys_file_name = slip_systems_FCC.txt
    crystal_lattice_type = FCC

    # Marin Table 4.3 flow rule.
    ao = 1e-3
    xm = 0.01

    # Exact Marin scalar Voce mode: n=1 and q_ab=1 for every pair (r=1).
    h = 28.4
    gss_initial = 3.7
    gss_sat_initial = 37.8
    xm_gss = 5e-4
    ao_sat = 5e10
    n_gss = 1
    r = 1
    is_gss_sat_constant = false

    slip_increment_tolerance = 0.02
    resistance_tol = 1e-8
    stol = 1e-8
  []
[]

[AuxVariables]
  [gss_0]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_0]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_1]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_1]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_2]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_2]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_3]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_3]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_4]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_4]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_5]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_5]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_6]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_6]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_7]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_7]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_8]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_8]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_9]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_9]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_10]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_10]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_11]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_11]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [gss_0]
    type = MaterialStdVectorAux
    variable = gss_0
    property = slip_resistance
    index = 0
    execute_on = 'initial timestep_end'
  []
  [slip_rate_0]
    type = MaterialStdVectorAux
    variable = slip_rate_0
    property = slip_increment
    index = 0
    execute_on = 'initial timestep_end'
  []
  [gss_1]
    type = MaterialStdVectorAux
    variable = gss_1
    property = slip_resistance
    index = 1
    execute_on = 'initial timestep_end'
  []
  [slip_rate_1]
    type = MaterialStdVectorAux
    variable = slip_rate_1
    property = slip_increment
    index = 1
    execute_on = 'initial timestep_end'
  []
  [gss_2]
    type = MaterialStdVectorAux
    variable = gss_2
    property = slip_resistance
    index = 2
    execute_on = 'initial timestep_end'
  []
  [slip_rate_2]
    type = MaterialStdVectorAux
    variable = slip_rate_2
    property = slip_increment
    index = 2
    execute_on = 'initial timestep_end'
  []
  [gss_3]
    type = MaterialStdVectorAux
    variable = gss_3
    property = slip_resistance
    index = 3
    execute_on = 'initial timestep_end'
  []
  [slip_rate_3]
    type = MaterialStdVectorAux
    variable = slip_rate_3
    property = slip_increment
    index = 3
    execute_on = 'initial timestep_end'
  []
  [gss_4]
    type = MaterialStdVectorAux
    variable = gss_4
    property = slip_resistance
    index = 4
    execute_on = 'initial timestep_end'
  []
  [slip_rate_4]
    type = MaterialStdVectorAux
    variable = slip_rate_4
    property = slip_increment
    index = 4
    execute_on = 'initial timestep_end'
  []
  [gss_5]
    type = MaterialStdVectorAux
    variable = gss_5
    property = slip_resistance
    index = 5
    execute_on = 'initial timestep_end'
  []
  [slip_rate_5]
    type = MaterialStdVectorAux
    variable = slip_rate_5
    property = slip_increment
    index = 5
    execute_on = 'initial timestep_end'
  []
  [gss_6]
    type = MaterialStdVectorAux
    variable = gss_6
    property = slip_resistance
    index = 6
    execute_on = 'initial timestep_end'
  []
  [slip_rate_6]
    type = MaterialStdVectorAux
    variable = slip_rate_6
    property = slip_increment
    index = 6
    execute_on = 'initial timestep_end'
  []
  [gss_7]
    type = MaterialStdVectorAux
    variable = gss_7
    property = slip_resistance
    index = 7
    execute_on = 'initial timestep_end'
  []
  [slip_rate_7]
    type = MaterialStdVectorAux
    variable = slip_rate_7
    property = slip_increment
    index = 7
    execute_on = 'initial timestep_end'
  []
  [gss_8]
    type = MaterialStdVectorAux
    variable = gss_8
    property = slip_resistance
    index = 8
    execute_on = 'initial timestep_end'
  []
  [slip_rate_8]
    type = MaterialStdVectorAux
    variable = slip_rate_8
    property = slip_increment
    index = 8
    execute_on = 'initial timestep_end'
  []
  [gss_9]
    type = MaterialStdVectorAux
    variable = gss_9
    property = slip_resistance
    index = 9
    execute_on = 'initial timestep_end'
  []
  [slip_rate_9]
    type = MaterialStdVectorAux
    variable = slip_rate_9
    property = slip_increment
    index = 9
    execute_on = 'initial timestep_end'
  []
  [gss_10]
    type = MaterialStdVectorAux
    variable = gss_10
    property = slip_resistance
    index = 10
    execute_on = 'initial timestep_end'
  []
  [slip_rate_10]
    type = MaterialStdVectorAux
    variable = slip_rate_10
    property = slip_increment
    index = 10
    execute_on = 'initial timestep_end'
  []
  [gss_11]
    type = MaterialStdVectorAux
    variable = gss_11
    property = slip_resistance
    index = 11
    execute_on = 'initial timestep_end'
  []
  [slip_rate_11]
    type = MaterialStdVectorAux
    variable = slip_rate_11
    property = slip_increment
    index = 11
    execute_on = 'initial timestep_end'
  []
[]

[Postprocessors]
  [stress_xx]
    type = ElementAverageValue
    variable = stress_xx
    use_displaced_mesh = true
  []
  [stress_yy]
    type = ElementAverageValue
    variable = stress_yy
    use_displaced_mesh = true
  []
  [stress_zz]
    type = ElementAverageValue
    variable = stress_zz
    use_displaced_mesh = true
  []
  [stress_xy]
    type = ElementAverageValue
    variable = stress_xy
    use_displaced_mesh = true
  []
  [stress_xz]
    type = ElementAverageValue
    variable = stress_xz
    use_displaced_mesh = true
  []
  [stress_yz]
    type = ElementAverageValue
    variable = stress_yz
    use_displaced_mesh = true
  []
  [disp_z]
    type = AverageNodalVariableValue
    variable = disp_z
    boundary = front
  []
  [disp_x_right]
    type = AverageNodalVariableValue
    variable = disp_x
    boundary = right
  []
  [disp_y_top]
    type = AverageNodalVariableValue
    variable = disp_y
    boundary = top
  []
  [true_compressive_strain]
    type = ParsedPostprocessor
    pp_names = disp_z
    expression = '-log(1 + disp_z)'
  []
  [true_compressive_stress]
    type = ParsedPostprocessor
    pp_names = stress_zz
    expression = '-stress_zz'
  []
  [true_lateral_strain_x]
    type = ParsedPostprocessor
    pp_names = disp_x_right
    expression = 'log(1 + disp_x_right)'
  []
  [true_lateral_strain_y]
    type = ParsedPostprocessor
    pp_names = disp_y_top
    expression = 'log(1 + disp_y_top)'
  []
  [gss_0]
    type = ElementAverageValue
    variable = gss_0
    use_displaced_mesh = true
  []
  [slip_rate_0]
    type = ElementAverageValue
    variable = slip_rate_0
    use_displaced_mesh = true
  []
  [gss_1]
    type = ElementAverageValue
    variable = gss_1
    use_displaced_mesh = true
  []
  [slip_rate_1]
    type = ElementAverageValue
    variable = slip_rate_1
    use_displaced_mesh = true
  []
  [gss_2]
    type = ElementAverageValue
    variable = gss_2
    use_displaced_mesh = true
  []
  [slip_rate_2]
    type = ElementAverageValue
    variable = slip_rate_2
    use_displaced_mesh = true
  []
  [gss_3]
    type = ElementAverageValue
    variable = gss_3
    use_displaced_mesh = true
  []
  [slip_rate_3]
    type = ElementAverageValue
    variable = slip_rate_3
    use_displaced_mesh = true
  []
  [gss_4]
    type = ElementAverageValue
    variable = gss_4
    use_displaced_mesh = true
  []
  [slip_rate_4]
    type = ElementAverageValue
    variable = slip_rate_4
    use_displaced_mesh = true
  []
  [gss_5]
    type = ElementAverageValue
    variable = gss_5
    use_displaced_mesh = true
  []
  [slip_rate_5]
    type = ElementAverageValue
    variable = slip_rate_5
    use_displaced_mesh = true
  []
  [gss_6]
    type = ElementAverageValue
    variable = gss_6
    use_displaced_mesh = true
  []
  [slip_rate_6]
    type = ElementAverageValue
    variable = slip_rate_6
    use_displaced_mesh = true
  []
  [gss_7]
    type = ElementAverageValue
    variable = gss_7
    use_displaced_mesh = true
  []
  [slip_rate_7]
    type = ElementAverageValue
    variable = slip_rate_7
    use_displaced_mesh = true
  []
  [gss_8]
    type = ElementAverageValue
    variable = gss_8
    use_displaced_mesh = true
  []
  [slip_rate_8]
    type = ElementAverageValue
    variable = slip_rate_8
    use_displaced_mesh = true
  []
  [gss_9]
    type = ElementAverageValue
    variable = gss_9
    use_displaced_mesh = true
  []
  [slip_rate_9]
    type = ElementAverageValue
    variable = slip_rate_9
    use_displaced_mesh = true
  []
  [gss_10]
    type = ElementAverageValue
    variable = gss_10
    use_displaced_mesh = true
  []
  [slip_rate_10]
    type = ElementAverageValue
    variable = slip_rate_10
    use_displaced_mesh = true
  []
  [gss_11]
    type = ElementAverageValue
    variable = gss_11
    use_displaced_mesh = true
  []
  [slip_rate_11]
    type = ElementAverageValue
    variable = slip_rate_11
    use_displaced_mesh = true
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  automatic_scaling = true
  nl_abs_tol = 1e-6
  nl_rel_tol = 1e-6
  nl_max_its = 30
  start_time = 0
  end_time = 600
  dtmin = 1e-5
  dtmax = 4
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 0.04
    optimal_iterations = 18
    iteration_window = 3
    growth_factor = 1.25
    cutback_factor = 0.5
  []
[]

[Outputs]
  csv = true
  exodus = true
[]
