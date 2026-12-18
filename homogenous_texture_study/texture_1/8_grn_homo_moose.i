# Eight-grain 2x2x2 Al aggregate under uniaxial compression.  Each HEX8 is one
# grain.  This is a small CZM-free polycrystal regression test, not a statistical
# representative volume element.  All grains use Marin's scalar hardening law.

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]

[Mesh]
  [aggregate]
    type = GeneratedMeshGenerator
    dim = 3
    elem_type = HEX8
    nx = 2
    ny = 2
    nz = 2
  []
  [grain_1]
    type = SubdomainBoundingBoxGenerator
    input = aggregate
    bottom_left = '0 0 0'
    top_right = '0.5 0.5 0.5'
    block_id = 1
    block_name = grain_1
  []
  [grain_2]
    type = SubdomainBoundingBoxGenerator
    input = grain_1
    bottom_left = '0.5 0 0'
    top_right = '1 0.5 0.5'
    block_id = 2
    block_name = grain_2
  []
  [grain_3]
    type = SubdomainBoundingBoxGenerator
    input = grain_2
    bottom_left = '0 0.5 0'
    top_right = '0.5 1 0.5'
    block_id = 3
    block_name = grain_3
  []
  [grain_4]
    type = SubdomainBoundingBoxGenerator
    input = grain_3
    bottom_left = '0.5 0.5 0'
    top_right = '1 1 0.5'
    block_id = 4
    block_name = grain_4
  []
  [grain_5]
    type = SubdomainBoundingBoxGenerator
    input = grain_4
    bottom_left = '0 0 0.5'
    top_right = '0.5 0.5 1'
    block_id = 5
    block_name = grain_5
  []
  [grain_6]
    type = SubdomainBoundingBoxGenerator
    input = grain_5
    bottom_left = '0.5 0 0.5'
    top_right = '1 0.5 1'
    block_id = 6
    block_name = grain_6
  []
  [grain_7]
    type = SubdomainBoundingBoxGenerator
    input = grain_6
    bottom_left = '0 0.5 0.5'
    top_right = '0.5 1 1'
    block_id = 7
    block_name = grain_7
  []
  [grain_8]
    type = SubdomainBoundingBoxGenerator
    input = grain_7
    bottom_left = '0.5 0.5 0.5'
    top_right = '1 1 1'
    block_id = 8
    block_name = grain_8
  []
  [pin_origin]
    type = ExtraNodesetGenerator
    input = grain_8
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
  generate_output = 'stress_zz strain_zz'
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
    function = 'exp(-1e-3*t) - 1'
  []
[]

[Materials]
  [elasticity_1]
    type = ComputeElasticityTensorCP
    block = grain_1
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_2]
    type = ComputeElasticityTensorCP
    block = grain_2
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_3]
    type = ComputeElasticityTensorCP
    block = grain_3
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_4]
    type = ComputeElasticityTensorCP
    block = grain_4
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_5]
    type = ComputeElasticityTensorCP
    block = grain_5
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_6]
    type = ComputeElasticityTensorCP
    block = grain_6
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_7]
    type = ComputeElasticityTensorCP
    block = grain_7
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
    euler_angle_1 = 270.0
    euler_angle_2 = 77.4
    euler_angle_3 = 63.4
  []
  [elasticity_8]
    type = ComputeElasticityTensorCP
    block = grain_8
    C_ijkl = '108200 61300 61300 108200 61300 108200 28500 28500 28500'
    fill_method = symmetric9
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
    ao = 1e-3
    xm = 0.01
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

[Postprocessors]
  [stress_zz]
    type = ElementAverageValue
    variable = stress_zz
  []
  [disp_z]
    type = AverageNodalVariableValue
    variable = disp_z
    boundary = front
  []
  [true_compressive_strain]
    type = ParsedPostprocessor
    pp_names = disp_z
    expression = '-log(1 + disp_z)'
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
  end_time = 20
  dtmin = 1e-5
  dtmax = 0.5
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
