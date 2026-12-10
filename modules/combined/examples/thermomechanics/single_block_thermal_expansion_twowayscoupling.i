# This example aims to replicate the test cas "Single-block thermomechanics example" with two ways coupling
# of the paper 'Evaluation of coupling approaches for thermomechanical simulations'
# S.R. Novascone, B.W. Spencer, J.D. Hales, R.L. Williamson
# NED 2015

[Mesh]
  #rectangular block
  [block]
    type = GeneratedMeshGenerator
    dim = 3 
    xmin = 0
    xmax = 5
    ymin = 0
    ymax = 1
    zmin = 0
    zmax = 1
    nx = 20
    ny = 4
    nz = 4
    elem_type = HEX8
  []
  displacements = 'disp_x disp_y disp_z'
[]

[Variables]
  # We solve for the temperature and the displacements
  [T]
    initial_condition = 100
    # scaling = 1e7
  []
  [disp_x]
  []
  [disp_y]
  []
  [disp_z]
  []
[]


[Kernels]
  [htcond] #Heat conduction equation
    type = HeatConduction
    variable = T
    use_displaced_mesh = true
  []
  # [./TensorMechanics] #Action that creates equations for disp_x and disp_y
  #   displacements = 'disp_x disp_y'
  # [../]
[]

[Physics/SolidMechanics/QuasiStatic]
  displacements = 'disp_x disp_y disp_z'
  [block]
    strain = FINITE
    displacements = 'disp_x disp_y disp_z'
    eigenstrain_names = 'thermal_expansion'
    temperature = T
  []
[]

[Functions]
  [temperature_ramp]
    type = PiecewiseLinear
    x = '0 1'
    y = '100 1100'
  []
[]

[BCs]
  [fix_temp_right] #Temperature on the right boundary is fixed to 100 K
    type = DirichletBC
    variable = T
    boundary = right
    value = 100
  []
  [ramp_temp_left] #Temperature on the left boundary is fixed to 1100 K
    type = FunctionDirichletBC
    variable = T
    boundary = left 
    function = temperature_ramp
  []
  [fix_disp_x] #Displacements in the x-direction are fixed at the left
    type = DirichletBC
    variable = disp_x
    boundary = left
    value = 0
  []
  [fix_disp_y] #Displacements in the y-direction are fixed on all the boundary 
    type = DirichletBC
    variable = disp_y
    boundary = 'front back top bottom left right'
    value = 0
  []
  [fix_disp_z] #Displacements in the z-direction are fixed on all the boundary 
    type = DirichletBC
    variable = disp_z
    boundary = 'front back top bottom left right'
    value = 0
  [] 
[]

[Materials]
  [thcond] #Thermal conductivity is set to 1 W/mK
    type = GenericConstantMaterial
    prop_names = 'thermal_conductivity'
    prop_values = 1
  []
  [elasticity_tensor] #Sets isotropic elastic constants
    type = ComputeIsotropicElasticityTensor
    youngs_modulus = 1e6
    poissons_ratio = 0.3
  []
  [stress] #We use linear elasticity
    type = ComputeFiniteStrainElasticStress
  []
  [thermal_strain]
    type= ComputeThermalExpansionEigenstrain
    thermal_expansion_coeff = 1e-5
    #thermal_expansion_coeff = 1e-4
    temperature = T
    stress_free_temperature = 100
    eigenstrain_name = thermal_expansion
  []
[]

[Executioner]
  type = Transient
  num_steps = 1
  abort_on_solve_fail = true
  solve_type = PJFNK
  line_search= none
  verbose=true

  petsc_options_iname = '-pc_type -pc_hypre_type -pc_hypre_boomeramg_strong_threshold -ksp_gmres_restart'
  petsc_options_value = 'hypre boomeramg  0.7 101'

  # for reuse Jacobian (with NEWTON solve)
  #petsc_options_iname = '-pc_type -pc_hypre_type -pc_hypre_boomeramg_strong_threshold -snes_lag_jacobian'
  #petsc_options_value = 'hypre boomeramg   0.7    -2'
  
  l_max_its = 30
  nl_max_its = 50
  nl_rel_tol = 1e-8
  l_tol = 1e-12
  l_abs_tol = 1e-15

[]

[Outputs]
  exodus = true
  perf_graph = true
[]
