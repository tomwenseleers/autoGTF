#' Validate CP components on an independent replicate tensor
#'
#' Validate each trained component by deleting its fixed contribution.
#' @param object A CP or ordered CP fit from \code{\link{gtf}}.
#' @param y Independent numeric array on the same grid. NA cells are ignored.
#' @param trials Binomial trial totals. Use proportions in y.
#' @param offset Scalar or array replacing the training offset on the link scale.
#' @param alpha Target error rate in (0, 1).
#' @param weights Positive weights summing to one, chosen before validation.
#'   The default is equal allocation over all training-selected hypotheses.
#' @param control \code{"FWER"} uses weighted Bonferroni. \code{"FDR"} uses
#'   weighted e-BH. Control is for this family of hypotheses only.
#' @param null Type of reduced distribution, as detailed below.
#' @param null_loglik For \code{null="bound"}, a vector of certified upper
#'   bounds on the joint null log likelihood on the original response scale,
#'   including normalising constants. Provide one entry per deletion. A
#'   numerically optimised candidate gives a lower bound and is insufficient.
#' @param nuisance For \code{null="subspace"}, optional numeric matrix of
#'   additional nuisance directions on the link scale. One row per cell in
#'   column-major order, before masking. Fix this design independently of y.
#' @details
#' Use independent observations with independent cells under the specified
#' probability law (or the stated conditional row law). Freeze training,
#' tuning, directions, split, offsets, designs and weights before validation.
#' A mask may only be ignored if the law remains valid conditional on it.
#' Retesting the training data or searching splits for favourable evidence
#' invalidates these guarantees.
#'
#' \code{"fixed"} compares the full trained prediction to deletion of just
#' one term, with all other terms and parameters fixed. It tests a simple
#' predictive null. A positive signed deviance gain favours retention.
#' No reference chi-square distribution is used.
#'
#' \code{"scale"} leaves the reduced mean fixed but allows any positive
#' dispersion. Gaussian and inverse Gaussian use the maximised null density.
#' Gamma uses the lower Stirling bound on log Gamma to upper-bound that
#' density. Fitted column dispersions and training-based response
#' standardisation give separate variance profiles by response column.
#'
#' \code{"size"} maximises an upper bound over all positive negative-binomial
#' sizes, keeping the deletion mean fixed. At a given count both the
#' saturated log probability and half the deviance increase with size.
#' On each interval the first at its upper endpoint minus the second at its
#' lower endpoint therefore bounds the log probability throughout. Intervals
#' include both tails. Column-specific sizes are allowed for a column fit.
#'
#' \code{"subspace"} allows unrestricted scalar amplitudes for all
#' remaining trained directions plus optional nuisance columns on the link
#' scale. Other model terms remain frozen. Gaussian identity uses linear
#' projection. With unknown column scales the denominator also allows
#' different amplitudes per column, a conservative enlargement.
#' For log-linked Poisson and negative binomial or logit binomial, a score
#' and curvature bound certifies a global likelihood upper bound. An
#' unknown negative-binomial size uses additional interval bounds. A
#' singular design or failed certificate can give a saturated denominator.
#' With sparse directions, \code{partial saturation} keeps the likelihood
#' contribution of each cell whose mean cannot vary with the free coefficients.
#' For a row-conditioned count, this applies to a whole row of fixed
#' probabilities. The validation vignette gives the argument and examples.
#'
#' \code{"bound"} divides the fixed full density by the supplied upper
#' bound for a user-defined composite null. Validity depends on the bound
#' holding for every possible validation response and every null parameter.
#' An upper bound may be infinite. For binomial data the sample space is
#' that of success counts. For a general Gaussian rank cap with free
#' directions, use \code{\link{validate_rank}}.
#'
#' \code{"auto"} chooses a scale null for estimated continuous dispersion, a size null
#' for estimated negative-binomial size and a fixed null otherwise. Quasi
#' families, unrecognised likelihoods  give
#' descriptive gains with \code{NA} decisions. An invalid deletion does not
#' free its error budget.
#'
#' The ratio of a frozen predictive density to an upper bound on the null
#' density has expectation at most one under every member of that null.
#' For weights w summing to one, FWER rejects if \eqn{w_i E_i \ge 1/\alpha}.
#' FDR orders weighted evidence from largest to smallest and rejects through
#' the last position r with \eqn{w_{(r)} E_{(r)} \ge 1/(\alpha r)}.
#' Neither rule requires independence across the component tests.
#' @return One row per trained component. \code{gain} and
#'   \code{deviance_drop} are signed predictive gains. \code{logLR} is a
#'   fixed or conditional simple log ratio. \code{log_e} and \code{e_value}
#'   give the evidence for the stated null. \code{p_value} is the capped
#'   reciprocal e-value and \code{p_holm} its unweighted Holm adjustment,
#'   provided for comparison. \code{adjusted} is the smallest nominal
#'   level at which the chosen rule rejects, capped at one. For FDR this
#'   is an e-BH decision level. \code{threshold} is the log e-value
#'   threshold at the selected step (step one when no rejection occurs).
#'   \code{confirmed} records the chosen decision, \code{predictive} the
#'   sign of the gain. \code{method} identifies the denominator calculation
#'   or conservative fallback. \code{reason} explains unavailable evidence.
#' @references Wasserman, Ramdas and Balakrishnan (2020), Universal inference,
#'   \doi{10.1073/pnas.1922664117}. Wang and Ramdas (2022), False discovery
#'   rate control with e-values, \doi{10.1111/rssb.12489}.
#' @export
#' @examples
#' set.seed(23)
#' signal <- outer(outer(rnorm(8),rnorm(9)),rnorm(10))
#' fit <- gtf(signal + rnorm(length(signal)), dispersion = 1, ncores = 1)
#' held <- signal + rnorm(length(signal))
#' validate_terms(fit, held, control = "FWER")
#' validate_terms(fit, held, control = "FDR")
validate_terms <- function(object, y, trials = NULL, offset = NULL, alpha = .05,
                           weights = NULL, control = c("FWER", "FDR"),
                           null = "auto", null_loglik = NULL, nuisance = NULL) {
    if (!inherits(object, "autoGTF") || !identical(object$model, "cp"))
        stop("Supply a CP fit from gtf.")
    dims <- object$dims
    if (is.null(trials)) trials <- object$trials
    eta <- as.numeric(predict.autoGTF(object, type = "link"))
    if (!is.null(offset))
        eta <- eta - .ev_array(object$offset, dims, "training offset", 0) +
            .ev_array(offset, dims, "offset")
    term <- function(i) {
        part <- lapply(object$factors, function(U) U[, i, drop = FALSE])
        as.numeric(tensor_reconstruct(part, object$d[i], dims, object$ncores))
    }
    out <- .ev_validate(object, y, eta, term, dims, trials, alpha, control, weights,
                        null, null_loglik, nuisance)
    data.frame(component = seq_len(object$k), weight = object$d, out)
}
