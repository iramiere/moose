# MultiSystemSecantTransformation

!syntax description /UserObjects/MultiSystemSecantTransformation

## Description

This user object accelerates the multi-system fixed point iteration of [FEProblemSolve.md] by
transforming the [!param](/UserObjects/MultiSystemSecantTransformation/variables) right after the solve
of their solver system in each iteration. These variables may be only some of the variables of this
solver system: the other variables of the system keep their solved values. Let $x_k$ be the values of
the selected variables entering iteration $k$,
$f$ the fixed point map, so that $f(x_k)$ is the values obtained by the solve of their system in
iteration $k$, and $r_k = f(x_k) - x_k$ the fixed point residual. The transformation replaces $f(x_k)$ by the next iterate $x_{k+1}$, computed with
one of the three updates selected by [!param](/UserObjects/MultiSystemSecantTransformation/method).

With `per_dof`, each degree of freedom is updated independently with a scalar secant step, as in
[SecantSolve.md]:

!equation
x_{k+1} = x_k - \dfrac{r_k (x_k - x_{k-1})}{r_k - r_{k-1}}

Degrees of freedom whose secant denominator vanishes keep their standard fixed-point update $x_{k+1} = f(x_k)$.

With `aitken`, the update is a dynamic relaxation inspired by Aitken's method,
$x_{k+1} = x_k + \omega_k r_k$, with a single relaxation factor shared by all transformed degrees of
freedom and updated at each iteration. With the default
[!param](/UserObjects/MultiSystemSecantTransformation/aitken_formula) `recursive`, the factor is given by

!equation
\omega_k = -\omega_{k-1} \dfrac{r_{k-1} \cdot (r_k - r_{k-1})}{\lVert r_k - r_{k-1} \rVert^2}

and with `crossed_secant` by its non-recursive form

!equation
\omega_k = -\dfrac{(x_k - x_{k-1}) \cdot (r_k - r_{k-1})}{\lVert r_k - r_{k-1} \rVert^2}

which only depends on the last two iterates, and not on how $x_k$ was obtained. The previous factor is
kept when $r_k - r_{k-1}$ is at round-off level. Because the factor is computed from inner products over
all the transformed degrees of freedom, this method is better suited than `per_dof` to problems where the
degrees of freedom are strongly coupled, for example by diffusion.

With `anderson`, the update is Anderson acceleration with depth 1 and mixing parameter
$\beta$ = [!param](/UserObjects/MultiSystemSecantTransformation/anderson_mixing):

!equation
\gamma_k = \dfrac{r_k \cdot (r_k - r_{k-1})}{\lVert r_k - r_{k-1} \rVert^2}, \qquad
x_{k+1} = x_k + \beta r_k - \gamma_k \left( x_k - x_{k-1} + \beta (r_k - r_{k-1}) \right)

where $\gamma_k$ minimizes the linearized fixed point residual. $\gamma_k$ is set to zero when
$r_k - r_{k-1}$ is at round-off level. The update can be written

!equation
x_{k+1} = (1 - \beta) \bar{x}_k + \beta \bar{f}_k, \qquad
\bar{x}_k = x_k - \gamma_k (x_k - x_{k-1}), \qquad
\bar{f}_k = f(x_k) - \gamma_k \left( f(x_k) - f(x_{k-1}) \right)

so $\beta$ relaxes between the combination $\bar{x}_k$ of the last two iterates and the same
combination $\bar{f}_k$ of their images by the fixed point map. Before the
acceleration starts, $\gamma_k = 0$, so $\beta$ is a static relaxation factor,
$x_{k+1} = x_k + \beta r_k$.

The secant updates need the iterates of a previous iteration, so they start at the iteration
[!param](/UserObjects/MultiSystemSecantTransformation/start_iteration), which defaults to 1 and is
counted from 0 in each time step. The iterations before it are static relaxations
$x_{k+1} = x_k + \omega_0 r_k$ with $\omega_0$ =
[!param](/UserObjects/MultiSystemSecantTransformation/initial_relaxation_factor) for `per_dof` and
`aitken`, and $\omega_0 = \beta$ for `anderson`. Their iterates are recorded,
so the first secant update uses the iterates of the preceding iteration, and with the `recursive` Aitken
formula, $\omega_0$ is the previous factor of the first update. Delaying the secant update is useful when
the first iterates are not consistent with the secant model, for example when the initial value of the
transformed variables is not used to compute their first evaluation, as for a temperature computed from
a mechanical solution that does not depend on its initial value.

The transformation is executed on `MULTISYSTEM_FIXED_POINT_TRANSFORMATION`, after the solve of every
system, and only acts after the solve of the system holding the transformed variables, so the systems
solved after it in the same iteration use the transformed values. All variables must belong to the same
solver system. Since $f(x_k)$ must be the solution of the system solve, the transformation should not
be combined with a `multi_system_fixed_point_relaxation_factor` of the same system in the
[Executioner](Executioner/index.md), which is applied before it. The iteration history is discarded on
`MULTISYSTEM_FIXED_POINT_END`, at each time step, and when the mesh changes.

## Example Input Syntax

!listing test/tests/multisystem/picard/nonlinearfe_nonlinearfe/multi_system_secant.i block=UserObjects

!syntax parameters /UserObjects/MultiSystemSecantTransformation

!syntax inputs /UserObjects/MultiSystemSecantTransformation

!syntax children /UserObjects/MultiSystemSecantTransformation
