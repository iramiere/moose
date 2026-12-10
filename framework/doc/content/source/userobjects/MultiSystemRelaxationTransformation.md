# MultiSystemRelaxationTransformation

!syntax description /UserObjects/MultiSystemRelaxationTransformation

## Description

This user object relaxes the multi-system fixed point iteration of [FEProblemSolve.md] by
transforming the [!param](/UserObjects/MultiSystemRelaxationTransformation/variables) right after the
solve of their solver system in each iteration. These variables may be only a subset of the variables
of this system: the other variables of the system keep their solved values. Let $x_k$ be the values of
the selected variables entering iteration $k$ and $f(x_k)$ the values obtained by the solve of their
system in iteration $k$. The transformation replaces $f(x_k)$ by the next iterate

!equation
x_{k+1} = x_k + \omega \left( f(x_k) - x_k \right)

where $\omega$ is the [!param](/UserObjects/MultiSystemRelaxationTransformation/relaxation_factor).
$\omega = 1$ gives the standard fixed-point update. Unlike successive over-relaxation (SOR), which requires $0 < \omega < 2$, this relaxation
scales the full update of the fixed point iteration. Reducing some error components may require
$\omega < 0$ or $\omega > 2$, so $\omega$ is not restricted.

The relaxation starts at the iteration
[!param](/UserObjects/MultiSystemRelaxationTransformation/start_iteration), counted from 0 in each time
step, and the iterations before it are standard fixed-point updates $x_{k+1} = f(x_k)$. Delaying the relaxation is
useful when the first evaluation does not depend on the initial value of the transformed variables, for
example for a temperature computed from a mechanical solution that does not depend on its initial value:
relaxing toward this initial value would only slow down the iteration.

The transformation is executed on `MULTISYSTEM_FIXED_POINT_TRANSFORMATION`, after the solve of every
system, and only acts after the solve of the system holding the transformed variables, so the systems
solved after it in the same iteration use the relaxed values. All variables must belong to the same
solver system; variables of different solver systems are relaxed with one object per system. The `multi_system_fixed_point_relaxation_factor` of the
[Executioner](Executioner/index.md) takes one factor per solver system, a factor of 1 leaving that
system unrelaxed, so each system can be relaxed independently. However, it applies to all the variables
of a solver system, restricts the factor to $(0, 2)$ and applies from the first iteration. The present
transformation can relax only some of the variables of a solver system, does not restrict $\omega$, and
can be delayed with [!param](/UserObjects/MultiSystemRelaxationTransformation/start_iteration). The two
should not be combined for the same solver system. The iteration count is reset on `MULTISYSTEM_FIXED_POINT_END`, at each time step, and when the
mesh changes.

For a dynamic relaxation factor or a secant update, see [MultiSystemSecantTransformation.md].

## Example Input Syntax

!listing test/tests/multisystem/picard/nonlinearfe_nonlinearfe/multi_system_relaxation.i block=UserObjects

!syntax parameters /UserObjects/MultiSystemRelaxationTransformation

!syntax inputs /UserObjects/MultiSystemRelaxationTransformation

!syntax children /UserObjects/MultiSystemRelaxationTransformation
