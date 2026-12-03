# Data assimilation and finite-lag API

[`aci_filter()`](https://biometryhub.github.io/acir/reference/aci_filter.md),
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md)
and
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
reconstruct hidden states: from the record up to each time, from the
whole record, and from the record up to a fixed number of steps ahead of
each time.
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
stores the finite-lag divergences used by the CIR estimators. The `lt_*`
helpers access a table without depending on its storage representation.
[`aci_conditional()`](https://biometryhub.github.io/acir/reference/aci_conditional.md)
describes the conditional question, and
[`aci_conditional_reduce()`](https://biometryhub.github.io/acir/reference/aci_conditional_reduce.md)
carries out the model reduction its `method = "reduce"` asks for. The
historical
[`lt_tail_bound()`](https://biometryhub.github.io/acir/reference/lt_tail_bound.md)
name is retained for compatibility, but its value is a heuristic tail
estimate, not a certified mathematical error bound. A lag table uses the
online smoother with the complete observation record, from
andreou2026cir Theorem 3 (Appendix G.1), as its reference. For a fixed
state dimension and N observation times, that reference costs O(N) work.
Table construction then costs work proportional to the retained lag
cells, with O(N^2) cells for a full table in the worst case.
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
costs O(N) at each lag, although actual timings can differ between lags.

## Scheme

Two discretizations of the same continuous-time smoothing problem are in
use, and `meta$scheme` on a path says which one produced it.
`"backward_ode_euler"` is
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md):
the continuous backward smoothing equations integrated with an Euler
step. `"theorem3_discrete"` is
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
and the lag table's reference smoother: the published leading-order
Theorem 3 updates composed on the sampling grid, under the explicit
single-step discretization. Neither scheme is defined by exact
conditioning of the discrete model produced by an Euler step. Both
approximate the continuous-time distribution, and they need not agree at
a finite step size. In the recorded ENSO comparison, maximum ACI gaps
were 0.104, 0.103, 0.156 and 0.483 for 401, 1001, 2001 and 4001
observation times. Those cases do not establish a general relation to
record length. See the Scheme section of
[`aci_online()`](https://biometryhub.github.io/acir/reference/aci_online.md)
for the comparison settings.
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) records
its smoother's scheme in `meta$smoother_scheme`.

## References

Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
identifying forward and backward causal influence ranges using
assimilative causal inference. arXiv:2510.21889v2, 4 August 2026.
[doi:10.48550/arXiv.2510.21889](https://doi.org/10.48550/arXiv.2510.21889)

Andreou, M., Chen, N. and Li, Y. (2026). An adaptive online smoother
with closed-form solutions and information-theoretic lag selection for
conditional Gaussian nonlinear systems. *Journal of Nonlinear Science*
**36**(4), 71.
[doi:10.1007/s00332-026-10271-x](https://doi.org/10.1007/s00332-026-10271-x)

## See also

[`aci()`](https://biometryhub.github.io/acir/reference/aci.md),
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
