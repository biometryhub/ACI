################################################################################
## This file contains documentation-only roxygen blocks.  It keeps related
## low-level functions on a small number of discoverable help topics and adds
## argument documentation to functions whose implementation comments carry the
## scientific detail.  There is deliberately no executable code here.
################################################################################


#' Model and observation contracts
#'
#' Constructors and coercion helpers for uniformly sampled observations,
#' general stochastic models, and conditional-Gaussian nonlinear systems.
#' `aci_model_from_affine()` checks the supplied drifts at a finite set of
#' inputs before constructing a CGNS representation. Detected violations of
#' affinity are refused, but the probes do not prove the requirement everywhere.
#' The drifts must be linear in the hidden state plus terms independent of it.
#'
#' @name model_contracts
#' @seealso [aci_filter()], [stats::simulate()]
NULL

#' Data assimilation and finite-lag API
#'
#' `aci_filter()`, `aci_smoother()` and `aci_online()` reconstruct hidden
#' states: from the record up to each time, from the whole record, and from
#' the record up to a fixed number of steps ahead of each time. `lag_table()`
#' stores the finite-lag divergences used by the CIR estimators. The `lt_*`
#' helpers access a table without depending on its storage representation.
#' `aci_conditional()` describes the conditional question, and
#' `aci_conditional_reduce()` carries out the model reduction its
#' `method = "reduce"` asks for. The historical `lt_tail_bound()` name is
#' retained for compatibility, but its value is a
#' heuristic tail estimate, not a certified mathematical error bound. A lag
#' table uses the online smoother with the complete observation record,
#' from andreou2026cir Theorem 3 (Appendix G.1), as its reference. For a fixed
#' state dimension and N observation times, that reference costs O(N) work.
#' Table construction then costs work
#' proportional to the retained lag cells, with O(N^2) cells for a full table
#' in the worst case. `aci_online()` costs O(N) at each lag, although actual
#' timings can differ between lags.
#'
#' @section Scheme:
#' Two discretizations of the same continuous-time smoothing problem are in
#' use, and `meta$scheme` on a path says which one produced it.
#' `"backward_ode_euler"` is [aci_smoother()]: the continuous backward smoothing
#' equations integrated with an Euler step. `"theorem3_discrete"` is
#' [aci_online()] and the lag table's reference smoother: the published
#' leading-order Theorem 3 updates composed on the sampling grid, under the
#' explicit single-step discretization. Neither scheme is defined by exact
#' conditioning of the discrete model produced by an Euler step.
#' Both approximate the continuous-time distribution, and they need not agree
#' at a finite step size. In the recorded ENSO comparison, maximum ACI gaps
#' were 0.104, 0.103, 0.156 and 0.483 for 401, 1001, 2001 and 4001 observation
#' times. Those cases do not establish a general relation to record length.
#' See the Scheme section of [aci_online()] for the comparison settings.
#' `aci()` records its smoother's scheme in `meta$smoother_scheme`.
#'
#' @references
#' Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
#' identifying forward and backward causal influence ranges using assimilative
#' causal inference. arXiv:2510.21889v2, 4 August 2026.
#' \doi{10.48550/arXiv.2510.21889}
#'
#' Andreou, M., Chen, N. and Li, Y. (2026). An adaptive online smoother with
#' closed-form solutions and information-theoretic lag selection for
#' conditional Gaussian nonlinear systems. *Journal of Nonlinear Science*
#' **36**(4), 71. \doi{10.1007/s00332-026-10271-x}
#'
#' @name assimilation_api
#' @seealso [aci()], [aci_range()]
NULL

#' Assimilative causal metrics and influence ranges
#'
#' ACI compares two reconstructions of the same hidden state: the filter uses
#' observations through that time, and the smoother also uses the later record.
#' The comparison is conditional on the supplied model and prior. The prior
#' specifies initial uncertainty before assimilation, and the model supplies
#' the likelihood without being estimated from the record. Relative entropy
#' is oriented as smoother relative to filter. At each time its value is in
#' nats, the information units obtained using natural logarithms. Summing the
#' values and multiplying by the time step gives an integrated value in nats
#' times model time. This is influence under the supplied assumptions, not an
#' empirically identified causal effect, intervention effect or significance
#' statement. Numerical error can also produce a positive computed value.
#' [aci()] documents examples with independent observed and hidden processes,
#' including positive results without any covariance correction.
#' By default, `aci()` uses [aci_smoother()], which numerically integrates the
#' backward smoothing equations, independently of `keep`. `lag_table()` and
#' `aci(table = ...)` use the online Theorem 3 smoother with the complete
#' record. Their values at lag zero can therefore differ from default ACI.
#' `aci_range()` summarizes the duration of influence on the discrete time
#' grid. A finite adaptive table is labelled `objective_on_truncated_table`;
#' its `tail_bound` field is a heuristic tail estimate and must not be
#' interpreted as a certified error bound. It is a diagnostic under the
#' retained record, not a guarantee about the cells the truncation dropped. The
#' `l1_linf` estimator is a ratio, integrated with composite Simpson by
#' default, following the ACI reference code; `quadrature = "sum"` uses the L1
#' grid-function sum instead. The `exact` objective is a finite threshold sum
#' with no time-axis quadrature, so it is unaffected by that choice.
#'
#' @references
#' Andreou, M. and Chen, N. (2026). Bridging prediction and attribution:
#' identifying forward and backward causal influence ranges using assimilative
#' causal inference. arXiv:2510.21889v2, 4 August 2026.
#' \doi{10.48550/arXiv.2510.21889}
#' @name causal_metrics
#' @seealso [lag_table()], [aci_range()]
NULL


################################################################################
# References
################################################################################

#' References
#'
#' The published sources this package implements, and the shorthand keys used
#' to cite them in help pages and source comments. A key stands in for the work
#' itself, so `andreou2026aci eq. 7` means equation 7 of the first entry below,
#' and `moser2026extremes Appendix A` means Appendix A of the fourth.
#'
#' The `andreou2026aci`, `andreou2026cir`, and `jiang2026enkbs` papers have
#' associated MATLAB code, which the R implementation uses wherever possible.
#' Material attributed to `moser2026extremes` is implemented from the equations
#' alone and carries no claim of replaying any published reference run.
#'
#' \describe{
#'   \item{`andreou2026aci`}{Andreou, M., Chen, N. and Bollt, E. (2026).
#'     Assimilative causal inference. *Nature Communications* **17**, 1854.
#'     \doi{10.1038/s41467-026-68568-0} Code: <https://github.com/marandmath/ACI_code>.}
#'   \item{`andreou2026cir`}{Andreou, M. and Chen, N. (2026). Bridging
#'     prediction and attribution: identifying forward and backward causal
#'     influence ranges using assimilative causal inference. arXiv:2510.21889v2,
#'     4 August 2026. \doi{10.48550/arXiv.2510.21889}. Code: <https://github.com/marandmath/FBCIR_code>.}
#'   \item{`jiang2026enkbs`}{Jiang, Andreou, Reich and Chen (2026). A
#'     continuous-time ensemble Kalman-Bucy smoother for causal inference and
#'     model discovery. arXiv:2604.25157.
#'     \doi{10.48550/arXiv.2604.25157}. Code: <https://github.com/jiangzh67/EnKBS>.}
#'   \item{`moser2026extremes`}{Moser, Chen and Andreou (2026). Mechanisms and
#'     pathways of extreme events in partially-observed stochastic dynamical
#'     systems. arXiv:2605.22692. \doi{10.48550/arXiv.2605.22692}}
#'   \item{`andreou2026smoother`}{Andreou, M., Chen, N. and Li, Y. (2026). An
#'     adaptive online smoother with closed-form solutions and
#'     information-theoretic lag selection for conditional Gaussian nonlinear
#'     systems. *Journal of Nonlinear Science* **36**(4), 71. arXiv:2411.05870.
#'     \doi{10.1007/s00332-026-10271-x}.}
#'   \item{`chen2022enso`}{Chen, N., Fang, X. and Yu, J.-Y. (2022). A
#'     multiscale model for El Nino complexity. *npj Climate and Atmospheric
#'     Science* **5**, 16. arXiv:2104.07174.}
#' }
#'
#' @name aci_references
NULL
