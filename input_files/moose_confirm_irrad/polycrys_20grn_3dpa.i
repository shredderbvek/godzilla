# Native Kalidindi baseline: equivalent constant-saturation Voce law (r=1, n=1)
g_0 = 189.61976305
g_sat = 264.61976305
N_sat = 5e13
d_sat = 1.5e-5
b = 2.56e-7
G = 77000
alpha = 0.4
dose = 3
dose_sat_N = 5
dose_sat_d = 3

delta_tau = ${fparse  alpha * G * b * sqrt(N_sat * (1 - exp(-dose/dose_sat_N))* d_sat * (1 - exp(-dose/dose_sat_d)))}
g_0_shifted = ${fparse g_0 + delta_tau}
g_sat_shifted = ${fparse g_sat + delta_tau}


# Abaqus CZM conversion assumes 1 mm constitutive thickness.
# =================================================
# Cohesive zone parameters
# =================================================

# Penalty stiffness (MPa/mm)
K_nn = 1e7

# Independent cohesive strengths (MPa)
T_n_0 = 1000
T_s_0 = 500

# Unirradiated fracture energies (N/mm)
G_Ic_0 = 10.0
G_IIc_0 = 10.0

# Irradiation degradation
f = 0.4
dose_sat_czm = 7

degradation_factor = ${fparse 1 - f * (1 - exp(-dose/dose_sat_czm))}

G_Ic = ${fparse G_Ic_0 * degradation_factor}
G_IIc = ${fparse G_IIc_0 * degradation_factor}

# Mixed-mode parameters
eta_BK = 1.0
czm_viscosity = 1e-4

#czm visualization
grain_blocks = '1 2 3 4 5 6 7 8 9 10
                11 12 13 14 15 16 17 18 19 20'


[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]
[Problem]
  extra_tag_vectors = 'ref'
  kernel_coverage_check = false
  material_coverage_check = false
[]

[UserObjects]
  [orientation_reader]
    type = PropertyReadFile
    prop_file_name = euler_angles.csv
    read_type = block
    nprop = 3
    nblock = 20
    use_zero_based_block_indexing = false
  []
[]

[Mesh]
  parallel_type = replicated

  [bulk_mesh]
    type = FileMeshGenerator
    file = n20-id1.msh
  []

  [external_boundaries]
    type = SideSetsFromNormalsGenerator
    input = bulk_mesh

    normals = '-1  0  0
                1  0  0
                0 -1  0
                0  1  0
                0  0 -1
                0  0  1'

    new_boundary = 'left right bottom top back front'
    fixed_normal = true
  []

  [split_grain_boundaries]
    type = BreakMeshByBlockGenerator
    input = external_boundaries
    split_interface = false
  []
  [grain_boundary_mesh]
  type = LowerDBlockFromSidesetGenerator
  input = split_grain_boundaries
  sidesets = interface
  new_block_id = 10001
  new_block_name = grain_boundaries
[]
[]

[Physics/SolidMechanics/QuasiStatic/all]
  strain = FINITE
  add_variables = true
  extra_vector_tags = 'ref'
  generate_output = 'stress_xx stress_yy stress_zz stress_xy stress_xz stress_yz strain_xx strain_zz'
  block = ${grain_blocks}
[]
[Physics/SolidMechanics/CohesiveZone]
  [gb]
    boundary = interface
    strain = FINITE
    generate_output = 'normal_traction tangent_traction normal_jump tangent_jump pk1_traction_x'
  []
[]
[BCs]
  [fix_x]
    type = DirichletBC
    variable = disp_x
    value = 0
    boundary = left
  []
  [fix_y]
    type = DirichletBC
    variable = disp_y
    value = 0
    boundary = bottom
  []
  [fix_z]
    type = DirichletBC
    variable = disp_z
    value = 0
    boundary = back
  []
  [pull_x]
    type = FunctionDirichletBC
    variable = disp_x
    boundary = right
    function = '0.05*t'
  []
[]
[Materials]
    [updated_euler_angle]
        type = ComputeUpdatedEulerAngle
        block = ${grain_blocks}
    []
    [elasticity]
        type = ComputeElasticityTensorCP

        C_ijkl = '185000 125000 125000
                    185000 125000 185000
                    118000 118000 118000'

        fill_method = symmetric9
        read_prop_user_object = orientation_reader
        block = ${grain_blocks}
    []
  [stress]
    type = ComputeMultipleCrystalPlasticityStress
    crystal_plasticity_models = 'trial_xtalpl'
    tan_mod_type = exact
    block = ${grain_blocks}
  []
  [trial_xtalpl]
    type = CrystalPlasticityKalidindiUpdate
    number_slip_systems = 12
    slip_sys_file_name = slip_systems_FCC.txt
    crystal_lattice_type = FCC
    ao = 1e-3
    xm = 0.05
    # Original fixed h retained; dose shift does not renormalize h.
    h = 670.37006639333
    gss_initial = ${g_0_shifted}
    t_sat = ${g_sat_shifted}
    gss_a = 1
    r = 1
    slip_increment_tolerance = 0.02
    resistance_tol = 1e-8
    stol = 1e-8
    block = ${grain_blocks}
  []
  [czm]
    type = BiLinearMixedModeTraction
    boundary = interface
    penalty_stiffness = ${K_nn}
    normal_strength = ${T_n_0}
    shear_strength = ${T_s_0}
    GI_c = ${G_Ic}
    GII_c = ${G_IIc}
    mixed_mode_criterion = BK
    eta = ${eta_BK}
    viscosity = ${czm_viscosity}
  []
[]

[AuxVariables]
    [gb_damage]
      family = MONOMIAL
      order = CONSTANT
      block = grain_boundaries
    []
    [euler_angle_1]
        family = MONOMIAL
        order = CONSTANT
    []

    [euler_angle_2]
        family = MONOMIAL
        order = CONSTANT
    []

    [euler_angle_3]
        family = MONOMIAL
        order = CONSTANT
    []  
  [reaction_x]
    family = LAGRANGE
    order = FIRST
    block = ${grain_blocks}
  []
  [gss_01_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_02_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_03_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_04_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_05_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_06_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_07_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_08_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_09_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_10_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_11_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [gss_12_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_01_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_02_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_03_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_04_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_05_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_06_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_07_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_08_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_09_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_10_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_11_aux]
    family = MONOMIAL
    order = CONSTANT
  []
  [slip_rate_12_aux]
    family = MONOMIAL
    order = CONSTANT
  []
[]

[AuxKernels]
  [gb_damage]
    type = MaterialRealAux
    variable = gb_damage
    property = damage
    boundary = interface
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [reaction_x]
    type = ReactionForceAux
    vector_tag = ref
    v = disp_x
    variable = reaction_x
  []
  [gss_01]
    type = MaterialStdVectorAux
    variable = gss_01_aux
    property = slip_resistance
    index = 0
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_02]
    type = MaterialStdVectorAux
    variable = gss_02_aux
    property = slip_resistance
    index = 1
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_03]
    type = MaterialStdVectorAux
    variable = gss_03_aux
    property = slip_resistance
    index = 2
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_04]
    type = MaterialStdVectorAux
    variable = gss_04_aux
    property = slip_resistance
    index = 3
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_05]
    type = MaterialStdVectorAux
    variable = gss_05_aux
    property = slip_resistance
    index = 4
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_06]
    type = MaterialStdVectorAux
    variable = gss_06_aux
    property = slip_resistance
    index = 5
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_07]
    type = MaterialStdVectorAux
    variable = gss_07_aux
    property = slip_resistance
    index = 6
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_08]
    type = MaterialStdVectorAux
    variable = gss_08_aux
    property = slip_resistance
    index = 7
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_09]
    type = MaterialStdVectorAux
    variable = gss_09_aux
    property = slip_resistance
    index = 8
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_10]
    type = MaterialStdVectorAux
    variable = gss_10_aux
    property = slip_resistance
    index = 9
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_11]
    type = MaterialStdVectorAux
    variable = gss_11_aux
    property = slip_resistance
    index = 10
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_12]
    type = MaterialStdVectorAux
    variable = gss_12_aux
    property = slip_resistance
    index = 11
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_01]
    type = MaterialStdVectorAux
    variable = slip_rate_01_aux
    property = slip_increment
    index = 0
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_02]
    type = MaterialStdVectorAux
    variable = slip_rate_02_aux
    property = slip_increment
    index = 1
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_03]
    type = MaterialStdVectorAux
    variable = slip_rate_03_aux
    property = slip_increment
    index = 2
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_04]
    type = MaterialStdVectorAux
    variable = slip_rate_04_aux
    property = slip_increment
    index = 3
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_05]
    type = MaterialStdVectorAux
    variable = slip_rate_05_aux
    property = slip_increment
    index = 4
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_06]
    type = MaterialStdVectorAux
    variable = slip_rate_06_aux
    property = slip_increment
    index = 5
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_07]
    type = MaterialStdVectorAux
    variable = slip_rate_07_aux
    property = slip_increment
    index = 6
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_08]
    type = MaterialStdVectorAux
    variable = slip_rate_08_aux
    property = slip_increment
    index = 7
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_09]
    type = MaterialStdVectorAux
    variable = slip_rate_09_aux
    property = slip_increment
    index = 8
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_10]
    type = MaterialStdVectorAux
    variable = slip_rate_10_aux
    property = slip_increment
    index = 9
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_11]
    type = MaterialStdVectorAux
    variable = slip_rate_11_aux
    property = slip_increment
    index = 10
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_12]
    type = MaterialStdVectorAux
    variable = slip_rate_12_aux
    property = slip_increment
    index = 11
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [euler_angle_1]
  type = MaterialRealVectorValueAux
  variable = euler_angle_1
  property = updated_Euler_angle
  component = 0
  execute_on = 'INITIAL TIMESTEP_END'
  block = ${grain_blocks}
[]

[euler_angle_2]
  type = MaterialRealVectorValueAux
  variable = euler_angle_2
  property = updated_Euler_angle
  component = 1
  execute_on = 'INITIAL TIMESTEP_END'
  block = ${grain_blocks}
[]

[euler_angle_3]
  type = MaterialRealVectorValueAux
  variable = euler_angle_3
  property = updated_Euler_angle
  component = 2
  execute_on = 'INITIAL TIMESTEP_END'
  block = ${grain_blocks}
[]
[]

[Postprocessors]
  [eng_strain_x]
    type = AverageNodalVariableValue
    variable = disp_x
    boundary = right
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [RF1_total_N]
    type = NodalSum
    variable = reaction_x
    boundary = right
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [RF1_fixed_N]
    type = NodalSum
    variable = reaction_x
    boundary = left
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [eng_stress_MPa]
    type = ParsedPostprocessor
    pp_names = 'RF1_total_N'
    expression = 'RF1_total_N / 1.0'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [force_imbalance_N]
    type = ParsedPostprocessor
    pp_names = 'RF1_total_N RF1_fixed_N'
    expression = 'RF1_total_N + RF1_fixed_N'
    execute_on = 'INITIAL TIMESTEP_END'
  []
  [S11_mean_MPa]
    type = ElementAverageValue
    variable = stress_xx
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_01]
    type = ElementAverageValue
    variable = gss_01_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_02]
    type = ElementAverageValue
    variable = gss_02_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_03]
    type = ElementAverageValue
    variable = gss_03_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_04]
    type = ElementAverageValue
    variable = gss_04_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_05]
    type = ElementAverageValue
    variable = gss_05_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_06]
    type = ElementAverageValue
    variable = gss_06_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_07]
    type = ElementAverageValue
    variable = gss_07_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_08]
    type = ElementAverageValue
    variable = gss_08_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_09]
    type = ElementAverageValue
    variable = gss_09_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_10]
    type = ElementAverageValue
    variable = gss_10_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_11]
    type = ElementAverageValue
    variable = gss_11_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gss_12]
    type = ElementAverageValue
    variable = gss_12_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_01]
    type = ElementAverageValue
    variable = slip_rate_01_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_02]
    type = ElementAverageValue
    variable = slip_rate_02_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_03]
    type = ElementAverageValue
    variable = slip_rate_03_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_04]
    type = ElementAverageValue
    variable = slip_rate_04_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_05]
    type = ElementAverageValue
    variable = slip_rate_05_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_06]
    type = ElementAverageValue
    variable = slip_rate_06_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_07]
    type = ElementAverageValue
    variable = slip_rate_07_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_08]
    type = ElementAverageValue
    variable = slip_rate_08_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_09]
    type = ElementAverageValue
    variable = slip_rate_09_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_10]
    type = ElementAverageValue
    variable = slip_rate_10_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_11]
    type = ElementAverageValue
    variable = slip_rate_11_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [slip_rate_12]
    type = ElementAverageValue
    variable = slip_rate_12_aux
    execute_on = 'INITIAL TIMESTEP_END'
    block = ${grain_blocks}
  []
  [gb_damage_mean]
    type = ElementAverageValue
    variable = gb_damage
    block = grain_boundaries
    execute_on = 'INITIAL TIMESTEP_END'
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
  end_time = 4
  dtmin = 1e-6
  dtmax = 0.005
  [TimeStepper]
    type = IterationAdaptiveDT
    dt = 1e-6
    optimal_iterations = 18
    iteration_window = 3
    growth_factor = 1.5
    cutback_factor = 0.5
  []
[]
[Outputs]
  csv = true
  exodus = true
  file_base = input_files/moose_confirm_irrad/output/polycrys_3pa
  execute_on = 'INITIAL TIMESTEP_END'
[]
