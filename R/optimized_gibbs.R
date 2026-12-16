
#' Perform optimized Gibbs sampling for generalized CER models
#'
#' Performs Gibbs sampling for Bayesian inference under the generalized
#' centered Erdős–Rényi (gCER) model. The algorithm samples the model
#' parameter and network configurations conditional on the observed
#' edge counts. It uses bit-packed adjacency matrices and incremental
#' updates of graph statistics to improve computational efficiency.
#'
#' @param counts Integer vector containing the observed edge counts
#'   for each possible edge across the observed networks or replicates.
#'   Its length must be equal to N(N-1)/2 for some integer N, and each
#'   entry must belong to \eqn{\{0,\ldots,n\}}.
#' @param n Number of Bernoulli trials associated with each possible
#'   edge.
#' @param keep Number of posterior samples to retain. Defaults to 1000.
#' @param burn Number of initial iterations to discard as burn-in.
#'   Defaults to 1000.
#' @param thin Thinning interval between retained posterior samples.
#'   Defaults to 10.
#' @param seed Integer seed used to initialize the C++ random number
#'   generator. Defaults to 123456.
#'
#' @return A list containing the following elements:
#' \describe{
#'   \item{C_mean}{Posterior mean of the network adjacency indicators
#'   for each possible edge.}
#'   \item{alpha_chain}{Retained posterior samples of the model
#'   parameter \eqn{\alpha}.}
#'   \item{ecc_dist}{Posterior samples of the global clustering
#'   coefficient.}
#'   \item{density_dist}{Posterior samples of the network density.}
#'   \item{triangle_count}{Posterior samples of the number of
#'   triangles in the network.}
#'   \item{degree_squared_sum}{Posterior samples of the sum of
#'   squared node degrees.}
#'   \item{center_edge_count}{Posterior samples of the number of
#'   edges in the center network.}
#' }
#'
#' @details
#' The number of nodes is inferred from the length of \code{counts}.
#' The initial network configuration is obtained using the
#' majority-rule criterion, setting an edge indicator to one whenever
#' its corresponding count is at least \eqn{n/2}.
#'
#' The algorithm alternates between updating the model parameter
#' \eqn{\alpha} and sampling network configurations conditional on
#' the observed edge counts. The parameter update uses a truncated
#' Beta distribution, while network configurations are updated through
#' group-wise edge flips.
#'
#' The total number of MCMC iterations is
#' \eqn{\text{burn}+\text{thin}\times\text{keep}}.
#' The first \code{burn} iterations are discarded, and one sample is
#' retained every \code{thin} iterations thereafter.
#'
#' Graph statistics are computed using incremental updates whenever
#' computationally convenient, with a full recomputation of the
#' triangle count otherwise.
#'
#' For reproducibility, set the R random-number generator seed using
#' \code{set.seed()} before calling this function. The \code{seed}
#' argument controls the C++ random-number generator used for
#' network configuration updates.
#'
#' @references
#' Barile, F., Capozio, S., and Nipoti, B.
#' Efficient Bayesian inference for multiple network data.
#' Accepted for publication in Statistics and Probability Letters.
#'
#' @usage optimized_gibbs(counts, n, keep = 1000L, burn = 1000L,
#'   thin = 10L, seed = 123456L)
#' @name optimized_gibbs
NULL
