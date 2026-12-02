# Exact-tangent preconditioning benchmark

The comparison uses MTS2D commit `92a1741` as the baseline. Both versions use
Release builds with Apple Clang 21 and CHOLMOD on macOS arm64. Simulations and
BLAS each use one thread. All simulations run locally through MTSManager with
the same settings within each pair. The force tolerance is `epsR=1e-6`.

## Solver performance

The periodic `contiSquare` shear windows use seed 0, `QDSD=0.01`,
`initialGuessNoise=0.001`, no reconnection, and the adaptive rebuild policy.
The elastic windows advance from 0.08 to 0.105 in steps of 0.005. The
50 × 50 yielding window advances from 0.20 to 0.325 in steps of 0.025.
Each window uses two timed repetitions. Times include tangent preparation and
exclude the common initialization relaxation. Solver counts were identical
between repetitions.

| Mesh and window | Baseline time (s) | Updated time (s) | Force evaluations, baseline → updated | Increments below tolerance, baseline → updated |
|---|---:|---:|---:|---:|
| 50 × 50 elastic | 0.138 | 0.088 | 20 → 21 | 5/5 → 5/5 |
| 150 × 150 elastic | 2.444 | 1.133 | 58 → 23 | 5/5 → 5/5 |
| 50 × 50 yielding | 5.433 | 1.501 | 3765 → 1161 | 2/5 → 5/5 |

Elastic energies agreed at CSV precision, and recorded average stress
components differed by less than `1e-9`. The two yielding runs took different
relaxation paths and finished at different energies and stresses.

A separate 150 × 150 stress case applied one increment from 0.22 to 0.30,
with zero disorder and initial noise and `stepNoise=0.001`. Both versions
reached the 1500-iteration cap. The baseline fell back to plain L-BFGS and
ended with maximum force 0.0618 in 12.21 s. The updated solver retained its
factor and ended with maximum force 0.216 in 23.31 s. This case compares
results at the iteration cap.

## Periodic translations and stall recovery

The projected 150 × 150 elastic case with translation pins met the tolerance
on two of five increments with recovery disabled. Enabling recovery produced
three restarts, recovered zero stalled solves, and four of five increments
met the tolerance. Using the shift to regularize periodic translations
produced five of five converged increments and zero restarts. The updated
method uses this treatment for periodic meshes without contact.

The updated runs above and the fine-increment comparison below produced zero
stall restarts across 41 exact-tangent L-BFGS calls, including repetitions.
An additional 50 × 50 single-increment check raised `LBFGSEpsf` to `1e-8`
to force early solver termination. Three restarts reduced the final maximum
force from `7.60e-4` to `2.27e-5` relative to the same increment with
recovery disabled. The force tolerance was unmet in both runs.

## Rebuild policy and ordering

For five 150 × 150 elastic increments of 0.0005, adaptive refresh built three
factors and took 1.09 s. Building at every increment took 1.63 s and built
five factors. Both policies met the tolerance at every increment.

The [tangent microbenchmark](benchmark_tangent.cpp) used shear 0.08 and five
repetitions per size and assembly mode. At 150 × 150, raw assembly took 33 ms
and projected assembly took 66 ms. On the projected matrix, the default
AMD/METIS policy spent 139 ms on symbolic analysis and 31 ms on numerical
factorization. NESDIS/METIS spent 222 ms and 30 ms, respectively. Their
triangular-solve pairs took 3.81 ms and 3.56 ms. The default AMD/METIS ordering
and adaptive refresh policy are retained.
