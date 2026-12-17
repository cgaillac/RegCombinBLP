\name{regCombin_BLP}
\alias{regCombin_BLP}
\title{Best linear prediction bounds under data combination}
\usage{
regCombin_BLP(Ldata, Rdata, out_var, nc_var, c_var = NULL, w_var = NULL,
  w_x = NULL, w_y = NULL, nbCores = 1, DP = FALSE, full = FALSE,
  FW = FALSE, discrete = FALSE, pt_est = FALSE, bootstrap = FALSE,
  dK = 2.5, ASN = TRUE, unchanged = FALSE, factor = FALSE, K_sel = 0,
  dataset = 0, O_only = FALSE, exact = 2, direct = FALSE,
  min_cell_size = NULL, alpha = 0.05, pool = TRUE, expo = as.numeric(Sys.getenv("REGCOMBIN_K_EXPONENT", "0.15")),
  n_resamples = 500, keep_fixed_g = FALSE, bound_method = "eq7_original",
  cluster_method = NULL, fixed_g_spec = NULL, fixed_g_capture = NULL)
}
\arguments{
  \item{Ldata}{Outcome-side data containing \code{out_var} and any common variables.}
  \item{Rdata}{Regressor-side data containing \code{nc_var} and any common variables.}
  \item{out_var}{Name of the outcome in \code{Ldata}.}
  \item{nc_var}{Names of outside/non-common regressors in \code{Rdata}.}
  \item{c_var}{Optional common regressors entering the target BLP.}
  \item{w_var}{Optional auxiliary common variables not entering the target BLP.}
  \item{w_x,w_y}{Optional non-negative observation weights.}
  \item{nbCores}{Positive integer number of workers for resampling inference.}
  \item{DP}{Reserved compatibility argument; must be \code{FALSE}.}
  \item{full}{Legacy compatibility option.}
  \item{FW}{Use the legacy crude/outer-bound path.}
  \item{discrete}{Use a finite partition of common variables.}
  \item{pt_est}{Return point estimates only.}
  \item{bootstrap}{With \code{ASN = FALSE}, bootstrap rather than subsample.}
  \item{dK}{Tuning constant used in the cell-count rule.}
  \item{ASN}{Use asymptotic-normal endpoint inference.}
  \item{unchanged}{Legacy support-cell filtering switch.}
  \item{factor}{Treat common variables as factors in relevant discrete paths.}
  \item{K_sel}{Positive value fixes the number of cells; zero uses the package rule.}
  \item{dataset}{Legacy sample-reweighting switch.}
  \item{O_only}{Report only coefficients on \code{nc_var}.}
  \item{exact}{Discretization path. The paper's adaptive path uses \code{exact = 2}.}
  \item{direct}{Use observed natural cells for finite-support common variables.}
  \item{min_cell_size}{Optional minimum cell count for the direct estimator.}
  \item{alpha}{One-sided significance level for endpoint inference.}
  \item{pool}{Pool common-variable moments/cell probabilities across samples.}
  \item{expo}{Exponent in the automatic number-of-cells rule.}
  \item{n_resamples}{Number of replications for non-ASN inference.}
  \item{keep_fixed_g}{Legacy fixed-partition diagnostic option.}
  \item{bound_method}{Estimator path: \code{"eq7_original"} or \code{"eq6_g"}.}
  \item{cluster_method}{Optional index rule for the finite partition.}
  \item{fixed_g_spec}{Optional fixed-partition specification for Eq. (6) diagnostics.}
  \item{fixed_g_capture}{Optional environment receiving the Eq. (6) partition specification.}
}
\value{A list. \code{pt} contains lower/upper point estimates; \code{ci} contains confidence-region endpoints or is \code{NULL} when inference is skipped; \code{influence} contains influence-function components when available. Direct-cell mode also returns standard-error and cell diagnostics.}
\description{Estimates componentwise lower and upper bounds for BLP coefficients in an unlinked two-sample data-combination problem. Common regressors may enter the target BLP and auxiliary common variables may be used to tighten the identified set.}
\details{For continuous or high-cardinality common variables, the paper's main implementation uses \code{discrete = TRUE, exact = 2}. For genuinely finite-support common variables, \code{direct = TRUE} uses natural cells. The direct point estimator integrates weighted empirical step quantiles. Its existing cell cutoff is unchanged: cells below the cutoff contribute zero even though other moments still use the full samples. Set \code{min_cell_size = 1} to include all nonempty cells; verify positive weights and shared cell support. When sample cell probabilities differ, pooled probabilities and exposure moments need not define a single common empirical measure. Weighted direct-cell inference is not validated; use \code{pt_est = TRUE} for nonuniform weights. See the package vignette for the data contract, pooling convention, weighting, and inference choices.}
\examples{
set.seed(1)
Rdata <- data.frame(Xo = rnorm(100))
Ldata <- data.frame(Y = rnorm(120))
fit <- regCombin_BLP(Ldata, Rdata, out_var = "Y", nc_var = "Xo",
                     pt_est = TRUE)
fit$pt
}
