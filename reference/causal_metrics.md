# Assimilative causal metrics and influence ranges

ACI compares two reconstructions of the same hidden state: the filter
uses observations through that time, and the smoother also uses the
later record. The comparison is conditional on the supplied model and
prior. The prior specifies initial uncertainty before assimilation, and
the model supplies the likelihood without being estimated from the
record. Relative entropy is oriented as smoother relative to filter. At
each time its value is in nats, the information units obtained using
natural logarithms. Summing the values and multiplying by the time step
gives an integrated value in nats times model time. This is influence
under the supplied assumptions, not an empirically identified causal
effect, intervention effect or significance statement. Numerical error
can also produce a positive computed value.
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) documents
examples with independent observed and hidden processes, including
positive results without any covariance correction. By default,
[`aci()`](https://biometryhub.github.io/acir/reference/aci.md) uses
[`aci_smoother()`](https://biometryhub.github.io/acir/reference/aci_smoother.md),
which numerically integrates the backward smoothing equations,
independently of `keep`.
[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md)
and `aci(table = ...)` use the online Theorem 3 smoother with the
complete record. Their values at lag zero can therefore differ from
default ACI.
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
summarizes the duration of influence on the discrete time grid. A finite
adaptive table is labelled `objective_on_truncated_table`; its
`tail_bound` field is a heuristic tail estimate and must not be
interpreted as a certified error bound. It is a diagnostic under the
retained record, not a guarantee about the cells the truncation dropped.
The `l1_linf` estimator is a ratio, integrated with composite Simpson by
default, following the ACI reference code; `quadrature = "sum"` uses the
L1 grid-function sum instead. The `exact` objective is a finite
threshold sum with no time-axis quadrature, so it is unaffected by that
choice.

## References

Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
identifying forward and backward causal influence ranges using
assimilative causal inference. arXiv:2510.21889v2, 4 August 2026.
[doi:10.48550/arXiv.2510.21889](https://doi.org/10.48550/arXiv.2510.21889)

## See also

[`lag_table()`](https://biometryhub.github.io/acir/reference/lag_table.md),
[`aci_range()`](https://biometryhub.github.io/acir/reference/aci_range.md)
