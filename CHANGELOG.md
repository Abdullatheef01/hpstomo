# Changelog

## Unreleased

### Added

- Continuous integration (GitHub Actions): build and `make test` on every push
  and pull request.
- `CONTRIBUTING.md`.

### Changed

- `tests/test_gradient.f90` and `tests/test_smoothing.f90` exit with a non-zero
  status when they fail, so that `make test` and the CI report the failure.

## 2.0.0 (2026-12-08)

All changes were verified with `tests/test_gradient.f90` (adjoint-state gradient
vs. central finite differences for every event parameter and every velocity
coefficient, with and without regularisation) and with the synthetic example in
`examples/synthetic`.

### Fixed

- **Regularisation gradient added once per pick.** With `flag_reg = 1` or `2`,
  `tworays_grad_tikhonov` / `tworays_grad_tv_norm` added `lambda*dR/dw` to the
  gradient of every pick, so the regularisation gradient was multiplied by
  `npicks`, while the cost function contained it only once. The gradient was
  inconsistent with the cost (L-BFGS-B line searches) and the regularisation
  derivative was recomputed `npicks` times. It is now computed once per
  evaluation, in `grad_reflection`.
- **L-BFGS-B bounds of the velocity coefficients.** `nbd` was set only for the
  ray parameters; for the coefficients it was uninitialised. Depending on the
  memory contents, L-BFGS-B either stopped with `ERROR: INVALID NBD` at the start
  of the joint inversion (and the program wrote an uninitialised velocity model)
  or treated the coefficients with random bound types. `nbd` is now set for all
  variables (`flag_bounded`).
- **Gradient with respect to the one-way traveltimes.** The ray derivative at the
  end point (`dray`) was evaluated after `deflim_rt`, which moves points at or
  above the surface one grid cell down (z = dg1). Rays end at the surface, so
  `dJ/dt_s` and `dJ/dt_r` had errors of 10-300%. `dray` now uses the same
  clamping as the ray tracing.
- **Adjoint equations outside the model box.** Outside the box the velocity is
  evaluated at the clamped point, so the ray equations do not depend on the
  clamped coordinate there; the adjoint equations still used dv/dz, d2v/dz2, ...
  This gave errors of order 1e-3-1e-1 when the p_z residual is used (the part of
  the ray above the surface). Those terms are now switched off where the point is
  clamped.
- **Gradient with respect to the boundary B-spline coefficients.** `mirrorW2d`
  repeats the second and second-to-last rows and columns in ghost nodes; the
  derivative with respect to those coefficients must include both basis
  functions. This applies to the ray integrals, to the initial-slowness term
  (I0) and to the regularisation. New routine `folded_basis`.
- **Quadrature of the coefficient gradient.** Rectangle rule with step dt for
  every sample, including the last (shorter) step, replaced by the trapezoidal
  rule on the actual time grid: the gradient now converges as O(dt^2).
- **Array shape of the coefficient gradient.** `oneray_grad` recomputed the
  number of coefficients as `int((xLim(2)-xLim(1))/dg2)+1`, which round-off can
  truncate (e.g. 3.6/0.2 = 17.999...), giving an array of the wrong shape. It now
  uses `nz` and `nx`.
- **Clamping.** `deflim_rt_lim` moved points beyond the far edges one grid cell
  inside, which made the traced rays discontinuous; it is now a continuous clamp.
- **Total-variation regularisation.** The TV term used B-splines of spacing `h`
  (the integration step) instead of the velocity spacing `dg`, i.e. it
  regularised a different function, and read an uninitialised array. It now uses
  the derivatives of the B-spline velocity. **Results with `flag_reg = 1` change.**
- **Data weights.** `C(2)` and `C(4)` (picked depths) were `1/(sigmaX*sigmaZ)`;
  they are now `1/sigmaZ^2`. Results change only if `sigmaZ /= sigmaX`.
- **Precision.** Single-precision constants in the B-spline basis
  (`2.0/3.0`) and in the B-spline filter (`sqrt(3.0)`) limited the accuracy of the
  velocity and of its derivatives to ~1e-8.
- **Output model.** `v_out.bin` and `model_out.bin` are written from the last
  point accepted by L-BFGS-B, not from the last point evaluated (which can be a
  rejected line-search trial).
- **Gradient smoothing (`flag_smooth_grad = 1`).** The Bessel filter was applied
  to the gradient only, so L-BFGS-B received a direction that is not the
  gradient of the cost it minimises (its line search and curvature pairs then
  become inconsistent). The joint stage now optimises u with coefficients
  `w = w0 + S (u - w0)`, `S = A^-2`, and the gradient is `S dJ/dw`, exactly the
  gradient of the cost with respect to u. `A` now uses reflecting (Neumann)
  edges, which makes it symmetric (the old operator kept the edge values fixed,
  was not symmetric and was solved by conjugate gradients anyway), and the
  conjugate-gradient tolerance is relative (1e-13) instead of absolute (1e-6).
  The velocity bounds apply to u. New test: `tests/test_smoothing.f90`.
  In the synthetic example the result with `flag_smooth_grad = 1` has a
  smaller velocity error than without smoothing.
- **Initial receiver angle (`flag_eqmodel = 1`).** `constant_vel_m0` set
  `theta0_r = pi + asin(px_r*v0)`, which gives the receiver ray the opposite
  horizontal slowness of the pick; it is now `pi - asin(px_r*v0)`, like the
  source ray. `px*v0` is clamped to [-0.99, 0.99] (`asin` returned NaN for
  `|px*v0| >= 1`). The localisation stage corrected the angle in the synthetic
  example, so the final result there is unchanged.
- An invalid `flag_smooth_grad` now stops the run (`mpi_abort`) instead of
  printing an error and continuing with an undefined gradient.

### Changed

- The sum of the velocity gradients over the picks uses `MPI_Allreduce` of the
  local sums (and an OpenMP reduction) instead of gathering the `nz*nx` gradient
  of every pick on every rank, which needed `nz*nx*npicks` doubles on the stack.
  Results with different numbers of ranks/threads now differ at round-off level
  (summation order).
- The coefficient gradient and the regularisation gradient visit only the 4x4
  coefficients in the support of each sample, instead of all coefficients for
  every sample: about 8x faster per gradient in a small test (3 picks, 46x91
  coefficients), and the Tikhonov term about 50x faster per pick, in addition to
  being computed once instead of `npicks` times.
- `dJ/dtheta0` uses the exact initial slowness instead of the back-integrated
  one.
- Only `x` (with `f` and `g`) and `task` are broadcast at each L-BFGS-B call.
  The work arrays (`wa`, `iwa`, `csave`, `lsave`, `isave`, `dsave`, about
  `2mn + 5n` doubles) are used by rank 0 only and are no longer broadcast.

### Added

- `tests/test_gradient.f90`, `tests/test_smoothing.f90` and `make test`.
- `examples/synthetic`: synthetic dataset generator (from the stomo-adjoint
  Python code), configuration and plotting script.
- `CITATION.cff`.
- Example dataset updated to version 3 (Mendeley Data, doi:10.17632/b36m3sfrzj.3),
  computed with this version; the regularisation weight of the example was
  changed from 0.01 to 0.25 to compensate for the previous per-pick summation of
  the regularisation gradient.

## 1.0.0 (2024-06)

Initial version of the hpstomo source code.
