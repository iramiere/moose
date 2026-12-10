# Solves problem in a multi-system fixed point solve, relaxing v after its solve starting from
# the second multi-system fixed point iteration.

!include multi_system.i

[UserObjects]
  [relaxation]
    type = MultiSystemRelaxationTransformation
    variables = 'v'
    relaxation_factor = 1.2
    start_iteration = 1
  []
[]
