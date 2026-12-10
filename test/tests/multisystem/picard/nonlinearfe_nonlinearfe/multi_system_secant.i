# Solves problem in a multi-system fixed point solve, accelerating the iteration with
# a dynamic relaxation of v inspired by Aitken's method at the end of each multi-system fixed point iteration.

!include multi_system.i

[UserObjects]
  [secant]
    type = MultiSystemSecantTransformation
    variables = 'v'
    method = AITKEN
  []
[]
