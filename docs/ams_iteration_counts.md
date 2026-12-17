# Compact AMS and AMG iteration counts

Measured with Radia 5.6.0, the Netgen and NGSolve fork distributions at
`6.2.2608.post2003`, and six NGSolve threads. The Neumann cylinder uses
the zero-shift case from `tests/test_cylinder.py`. The three round-wire
helpers use their default meshes. The production prism uses `maxh=0.2`,
and the 2D cylinder uses `maxh=0.003`.

| Case | CG iterations by field solve |
| --- | --- |
| Neumann cylinder, order 2 | T 102, 109, 112; Omega 87, 89, 88 |
| A–phi round wire, order 1 | phi stage 0 71; A stage 1 36; phi stage 1 68 |
| A–T round wire, order 1 | T stage 0 32; A stage 1 36; T stage 1 32 |
| T–Omega round wire, order 1 | T stage 0 32; Omega stage 1 72; T stage 1 32 |
| A production prism, order 1, three stages | A stage 1 29; gauge stage 1 18; A stage 2 29; gauge stage 2 18; A stage 3 28; gauge stage 3 18 |
| 2D cylinder, order 1, two stages | A stage 1 2; A stage 2 2 |

The largest relative ladder-element difference between AMS and explicit sparse
Cholesky in the Neumann cylinder was `7.169e-12`.
