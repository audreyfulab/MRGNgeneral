
# Keep the function simple for now
# Assume we know (as input) the set of confounding variables for each T node
# Know the type of each confounding variable (actual confounder, or one of intermediate or common child variable)
# Dealing with missing values ???

#' @name MRGN
#'
#' @title Infer a causal network using the MRGN algorithm
#'
#' @description Infer a causal network/graph with directed and undirected edges from observational data.
#'
#' @param data \code{data.frame}
#'
#' @param Qlabels labels indicating columns of \code{data} which are
#' \code{Q}-nodes (common children or intermediate variables).
#'
#' @param n_v,n_t,n_q,n_u integers, numbers of respectively \code{T}-nodes and \code{V}-nodes
#' in \code{data}.
#'
#' @param confounders a list of length \code{n_t} giving the set of known/selected
#' confounders for each phenotype, as returned by \link{get.conf.sets}.
#'
#' @param adjacency input adjacency matrix (binary)
#'
#' @param scale.data Logical, should the data be scaled (standardized) before processing?
#'   Default is TRUE. Only genes and confounders are scaled; variants are not scaled
#'
#' @param is.CNA Logical, indicating if a genetic variant is a copy number alteration (CNA).
#'   Default is FALSE
#'
#' @param alpha Numeric in (0, 0.5), type I error rate for individual tests. Default is 0.01
#'
#' @param use.perm Logical, should permutation tests be used? See \link[MRGN]{infer.trio}.
#'   Default is TRUE
#'
#' @param gamma Numeric, significance level for permutation tests when \code{use.perm = TRUE}.
#'   Default is 0.05
#'
#' @param nperms Integer, number of permutations to use when \code{use.perm = TRUE}.
#'   Default is 10000
#'
#' @param FDRcontrol Character, multiple-testing correction applied to the trio
#'   (and triplet) analyses at each iteration. One of "BH" (Benjamini-Hochberg),
#'   "bonferroni" (or any other method accepted by \link[stats]{p.adjust}),
#'   "qvalue", or "none". Default is "BH" (since 2026-10-22; previously "bonferroni")
#'
#' @param fdr Numeric in (0, 0.5), false discovery rate for all trio analyses at one iteration:
#'   the rejection threshold for q-values (\code{FDRcontrol = "qvalue"}) or for
#'   adjusted p-values (\code{FDRcontrol = "BH"}, \code{"bonferroni"}, etc.).
#'   Not used if \code{FDRcontrol = "none"}. Default is 0.05
#'
#' @param lambda Numeric, tuning parameter for pi0 estimation in q-value calculation.
#'   If NULL (default), initialized using \code{lambda.step}
#'
#' @param lambda.step Numeric in (0, 0.1), step size used to initialize \code{lambda}
#'   when \code{lambda = NULL}. Default is 0.05
#'
#' @param pi0.meth Character, method for pi0 estimation. One of "bootstrap" or "smoother".
#'   Default is "bootstrap"
#'
#' @param analyse.trios Logical, should Step 3 (VTT trios, followed by the
#'   majority vote if \code{VTT.vote = TRUE}; see \link{MRGN.VTT}) be run? Default is TRUE.
#'   With \code{FALSE}, Step 4 (if requested) runs directly on \code{adjacency}.
#'   Added 2026-10-22.
#'
#' @param analyse.triplets Logical, should triplets (trios with no genetic variants) be analyzed
#'   (Step 4; see \link{MRGN.TTT})? Default is TRUE
#'
#' @param solve.conflicts Logical, should conflicts in edge directions be resolved?
#'   Default is TRUE
#'
#' @param method Character, method for resolving conflicts when \code{solve.conflicts = TRUE}.
#'   Default is "conservative". Passed to \link{update.adjacency.matrix}
#'
#' @param maxiter Integer, maximum number of iterations for the iterative algorithm.
#'   If NULL (default), no limit is imposed
#'
#' @param parallel Logical, should computations be parallelized? Default is FALSE
#'
#' @param verbose Integer, verbosity level. 0 (default) for minimal output, higher values
#'   for more detailed progress messages
#'
#' @param seed Integer, random seed for reproducible results in parallel computing.
#'   If NULL (default), no seed is set
#'

#' @param stringent logical, should edges not appearing in \code{'M1'} and
#' \code{'M2'} trio structures be dropped during adjacency matrix update?
#' Passed to \link{update.adjacency.matrix}.
#'
#' @param majority.thresh Numeric in \eqn{[0, 1]}, the threshold of the majority
#'   votes. Default \code{0.3}. \code{0}: no majority vote in Step 3 or Step 4
#'   (the original MRGN algorithm). Values outside \eqn{[0, 1]} trigger a warning
#'   and revert to \code{0.3}. Since 2026-12-18 the Step 3 vote is also switched
#'   by \code{VTT.vote} (default \code{FALSE}: off), so with the defaults only the
#'   Step 4 vote is on.
#'   \itemize{
#'   \item Step 3 (VTT, see \link{MRGN.VTT}; only if \code{VTT.vote = TRUE}): the
#'   T-T block is rebuilt from all VTT trios. A T-T edge is kept only if the fraction of trios supporting it
#'   (models \code{M1.1}, \code{M1.2}, \code{M2.1}, \code{M2.2}, \code{M4},
#'   \code{Other.1}) strictly exceeds \code{majority.thresh}; its direction is
#'   decided by majority among the directional models.
#'   \item Step 4 (TTT, see \link{MRGN.TTT}): the direction of each \code{Tj-Tk}
#'   edge tested by "candidate trio (2)" triplets is re-decided by majority vote.
#'   Never removes an edge.
#'   }
#'   Replaces \code{VTTthresh} and \code{TTTthresh} (merged on 2026-11-09).
#'
#' @param VTT.conflict character, how the \code{T}-\code{T} block is set at the
#'   end of Step 3 (VTT). \code{"weighted"} (default since 2026-12-21): the
#'   conflict-weighted rule. For each \code{T}-\code{T} pair of the input skeleton,
#'   from all its \code{[Vi,Tj,Tk]} trios (all iterations): any independence call
#'   (\code{M0.1}, \code{M0.2}, \code{M3}, \code{Other.2}) removes the pair;
#'   otherwise its direction is decided by a vote of the directional trios
#'   (\code{M1.1}, \code{M2.2}: \code{Tj -> Tk}; \code{M1.2}, \code{M2.1}:
#'   \code{Tk -> Tj}), each weighted by
#'   \eqn{\max(cor(V_i,T_j)^2, cor(V_i,T_k)^2)}{max(cor(Vi,Tj)^2, cor(Vi,Tk)^2)}; a
#'   tie keeps both directions. \code{T}-\code{T} pairs with no trio are removed.
#'   With no \code{[Vi,Tj,Tk]} trio at all, the skeleton is kept unchanged.
#'   \code{"stringent"}: the result of the iterative trio updates is kept as it is
#'   (rule before 2026-12-21).
#'
#' @param VTT.vote logical, apply the Step 3 (VTT) majority vote? Default
#'   \code{FALSE} (since 2026-12-18; it was on before): the T-T block after Step 3
#'   is the one given by the trio updates, as in the original MRGN algorithm. With
#'   \code{TRUE}, the vote described under \code{majority.thresh} is applied
#'   (when \code{majority.thresh > 0}). Does not affect the Step 4 (TTT) vote.
#'
#' @param cl,chunk.size optional arguments for parallel computing, passed to
#' \link[parallel]{parLapply} (when supplied).
#'
#' @param V.trioconfounders.filter logical, should each trio's confounder set be
#' dynamically filtered, right before that trio's analysis, to exclude any
#' candidate confounder correlated with that trio's OWN V-node (instrument)?
#' Unlike the (separate, \link{get.conf.sets}-level) Tcandidates filter, which
#' statically restricts confounder selection per T-node using that T-node's
#' overall set of selected V-confounders, this filter is recomputed fresh for
#' every trio, using the specific V anchoring that one trio. Defaults to
#' \code{TRUE} (since 2026-10-22; previously \code{FALSE}). Set to \code{FALSE}
#' to leave confounder sets completely unchanged. Added 2026-09-17.
#'
#' Since 2026-11-30, all nodes of the trio's confounder set (\code{V}-,
#' \code{T}- and \code{C}-nodes) are tested against the trio's \code{V}-node
#' (from 2026-11-18 to 2026-11-30 only \code{T}- and \code{C}-nodes were tested
#' and \code{V}-nodes were kept). The trio's own \code{V}-node is taken out (it
#' is already a node of the trio).
#'
#' @param V.filter.method character, how a node is judged correlated with the
#' trio's \code{V}-node. \code{"BH"} (default): in each trio (after the trio is
#' formed), t-test of the marginal correlation (\code{cor.test}) of the trio's
#' \code{V}-node with each node of the trio's confounder set,
#' with Benjamini-Hochberg correction over the tests of this trio only; a node is
#' removed when its BH-adjusted p-value is \code{<= V.filter.fdr} (since
#' 2026-11-20; q-values were used from 2026-11-18 to 2026-11-20).
#' \code{"cutoff"}: removed when \code{|cor(Vi, node)| >= V.filter.cutoff}
#' (rule before 2026-11-18).
#'
#' @param V.filter.fdr numeric, the FDR level of the BH correction used when
#' \code{V.filter.method = "BH"}. Defaults to \code{0.05}. Added 2026-11-18.
#'
#' @param V.filter.cutoff numeric, the \code{|cor(Vi, confounder)|} cutoff
#' used when \code{V.trioconfounders.filter = TRUE} and
#' \code{V.filter.method = "cutoff"}. Ignored otherwise. Defaults
#' to \code{0.2} (since 2026-10-22; previously \code{0.35}). Added 2026-09-17.
#'
#' @param trio.conf.combine character, how the confounder sets of the
#' \code{T}-nodes of a trio (Step 3) or triplet (Step 4) are combined into the
#' confounder set used in its regressions. \code{"union"} (default; the rule
#' before 2026-11-30, default again since 2026-12-21): all confounders of these
#' \code{T}-nodes. \code{"Vunion"} (default from 2026-11-30 to 2026-12-20):
#' \code{V}-nodes of the union of the \code{T}-nodes' sets, plus the other nodes
#' (\code{T}, \code{W}, \code{Z}, \code{U}) common to all \code{T}-nodes of the
#' trio/triplet (intersection); it drops the nodes that block a \code{V}-node's
#' indirect path to \code{Tj}/\code{Tk}, which then looks like a parent.
#' \code{"intersect"}: only the confounders common to all \code{T}-nodes. A
#' \code{Q}-node has no confounder set and is ignored, so a
#' \code{[Vi,Tj,Qk]} trio uses the set of \code{Tj} in all cases. In Step 3
#' the per-trio V filter is applied after this combination. Added 2026-11-30.
#'
#' @param trio.fallback character, OLS fallback of the Step 3 trio analysis.
#' \strong{Switched off since 2026-12-04}: the fallback is never used, whatever
#' the values of \code{trio.fallback}, \code{fallback.min.df} and
#' \code{fallback.inference}; a trio whose OLS cannot run gives \code{NA}
#' p-values (model \code{Other.2}). The description below is the behaviour when
#' the branch is on (2026-11-30 to 2026-12-04).
#' \strong{Automatic}: whatever the value (default \code{"none"} included), when
#' a trio has too few samples for OLS to run (residual degrees of freedom, i.e.
#' sample size minus the number of trio nodes and confounders, below 1), its
#' confounder set is reduced by \code{"plasso"} (below) and a message gives the
#' number of such trios. \code{"none"} (default): no other change, OLS as usual.
#' \code{"plasso"} or \code{"cap"}: the fallback is also used when the residual
#' degrees of freedom are below \code{fallback.min.df}. \code{"plasso"}: the
#' confounder set of that trio is reduced by a partial lasso (\pkg{glmnet};
#' \code{V} and the other \code{T}-node not penalized, union of the confounders
#' selected for the two equations at \code{lambda.min}), capped as for
#' \code{"cap"} if still too large. \code{"cap"}: keep the \code{V}-node
#' confounders first, then the others by decreasing
#' \code{max(|cor(C, T1)|, |cor(C, T2)|)}, up to the number allowed. In both
#' cases the same OLS (\code{MRGN::infer.trio}) is then run on the reduced set;
#' trios with enough degrees of freedom are not affected. The output trio tables
#' get the columns \code{fallback} and \code{n.conf.used}. Added 2026-11-30.
#'
#' @param fallback.min.df integer, residual degrees of freedom kept by the
#' fallback (at most \code{n - 3 - fallback.min.df} confounders are kept), and,
#' for \code{trio.fallback = "plasso"} or \code{"cap"}, the threshold below which
#' the fallback is used. Defaults to \code{10}. Added 2026-11-30.
#'
#' @param fallback.inference character, inference of a trio that uses the plasso
#' fallback. \code{"ols"} (default): the confounders selected by plasso
#' (partial lasso of \code{T1 ~ V + T2 + C} and \code{T2 ~ V + T1 + C}) are
#' kept and \link[MRGN]{infer.trio} (OLS) is run on the reduced trio.
#' \code{"debiased"}: no OLS refit, the p-values of the
#' four regression coefficients come from the partial lasso fit with all
#' confounders (de-biased lasso, z-test); same tests and same model
#' classification as \link[MRGN]{infer.trio}. Ignored for
#' \code{trio.fallback = "cap"}. Added 2026-12-02.
#'
#' @details
#' Since 2026-10-22, \code{MRGN} checks its arguments once and then calls the
#' workers behind \link{MRGN.VTT} (Step 3) and \link{MRGN.TTT} (Step 4) in turn.
#' Steps 3 and 4 keep separate iteration counters, each limited by \code{maxiter}.
#' The returned \code{niter} is \code{1 +} (extra Step 3 iterations) \code{+}
#' (extra Step 4 iterations). The output also contains \code{VTT.adjacency.prevote}
#' and \code{VTT.adjacency}, the skeleton after Step 3 before and after the
#' majority vote (\code{NULL} if \code{analyse.trios = FALSE}; the two are identical
#' when \code{VTT.vote = FALSE}, the default since 2026-12-18).
#'
#' @seealso \link{MRGN.VTT}, \link{MRGN.TTT}; \link[MRGN]{infer.trio} for inferring edges in small networks of one
#'  genetic variant and only two genes.

#' @export
#' @import parallel
#' @importFrom MRGN class.vec
#' @importFrom MRGN infer.trio
#' @importFrom MRGN adjust.q
#' @importFrom methods as is
#' @importFrom stats cor cov cov2cor p.adjust.methods pnorm sd
#' @importFrom utils combn installed.packages
#'
#'
#' @examples
#' ## Run MRGN on the 'networkA11' data
#' library (MRGNgeneral)
#' data ('networkA11')  # .rda structure with simulated data
#' data ('confsetsA11') #  obtained from get.conf.sets() on 'networkA11'
#'
#' # Build a graph skeleton
#' Adjacency0 <- get.initial.skeleton (data = networkA11$data,
#'                                     n_v = networkA11$dims$n_v,
#'                                     n_t = networkA11$dims$n_t,
#'                                     threshold_v = 0.2,
#'                                     threshold_m = 0.05,
#'                                     conf.sets = confsetsA11)
#'
#'
#' # Run MRGN: running time ~ 12 minutes on MAC OS Ventura 13.6.3 (16 GB memory, 8 cores).
#' \dontrun{
#' MRGNfit <- MRGN(data = networkA11$data,
#'                 n_v = networkA11$dims$n_v,
#'                 n_t = networkA11$dims$n_t,
#'                 Qlabels = confsetsA11$WZindices,
#'                 n_q = length(confsetsA11$WZindices),
#'                 n_u = networkA11$dims$n_w + networkA11$dims$n_z +
#'                   networkA11$dims$n_u + networkA11$dims$n_k +
#'                   networkA11$dims$n_i - length(confsetsA11$WZindices),
#'                 adjacency = Adjacency0,
#'                 confounders = confsetsA11$confounders,
#'                 alpha = 0.01,
#'                 FDRcontrol = 'bonferroni',
#'                 fdr = 0.05,
#'                 verbose = TRUE)
#' }

# We have four blocks of columns in data: V, T, (I&C) and confounders

# Post filtering based on marginal tests ???


# Keep track of all added edges (directions) so that
# at each iteration, I can check for conflicts with the current adds
# but also previous adds

# Use one 'control' argument, a list of (all?) control arguments (which ones?)

# To do: make dropped.edges and added.edges lists, so as to save the edges dropped/added at each iteration

MRGN <- function (data, # input n-by-m data matrix: 'n_v' Variants, 'n_t' Phenotypes, n_q Intermediate&Common_Child and 'n_u' confounders
                  scale.data = TRUE,
                  Qlabels = NULL, # column number or names of W,Z-nodes in data
                  n_t, n_v, n_q = length(Qlabels),
                  n_u = m - n_t - n_v - n_q,
                  confounders = list(), # a list of length n_t giving the set of confounders for each phenotype
                  adjacency, # a (n_t+n_v+n_q)-by-(n_t+n_v+n_q) adjacency matrix of an undirected acyclic graph (zeros on diagonal).
                  is.CNA = FALSE, # logical indicating if a genetic variant is a copy number alteration.
                  alpha = 0.01, # in (0, .5) type I error rate for individual tests, in the open (0, .5)
                  use.perm = FALSE, # See infer.trio
                  gamma = 0.05, #
                  nperms = 10000, #
                  ## CHANGED (2026-10-22): default is now "BH" (Benjamini-Hochberg via
                  ## stats::p.adjust, rejection at adjusted p <= fdr), previously "bonferroni".
                  FDRcontrol = c("BH", "bonferroni", "qvalue", "none"),
                  fdr = 0.05, # in (0, .5) False discovery rate for all trio analyses at one iteration, in the open (0, .5)
                  lambda = NULL, # The value of the tuning parameter for n_v-value estimation
                  lambda.step = 0.05, # in (0, .1); Used to initialize "lambda" when lambda = NULL
                  pi0.meth = c("bootstrap", "smoother"),
                  stringent = TRUE,
                  analyse.trios = TRUE,      # NEW (2026-10-22): run Step 3 (VTT)?
                  analyse.triplets = TRUE,
                  solve.conflicts = TRUE, # Just used for testing, to be removed?
                  method = "conservative",
                  maxiter = NULL,
                  parallel = FALSE,
                  cl = parallel::getDefaultCluster(),
                  chunk.size = NULL, # scalar number; number of invocations of fun or FUN in one chunk; a chunk is a unit for scheduling.
                  verbose = 0L,
                  majority.thresh = 0.3,   # CHANGED (2026-11-09): replaces VTTthresh (0.3) and TTTthresh (0)
                  VTT.vote = FALSE,        # NEW (2026-12-18): Step 3 (VTT) majority vote off by default
                  VTT.conflict = c("weighted", "stringent"),   # NEW (2026-12-21): conflict-weighted T-T rule (default)
                  ## ---- NEW (2026-09-17): per-trio, dynamic confounder filter.
                  ## For each [Vi,Tj,Tk] (or [Vi,Tj,Qk]) trio, right before it goes
                  ## into trio analysis, excludes from that trio's confounder set
                  ## any candidate confounder correlated with THIS trio's own Vi
                  ## (|cor| >= V.filter.cutoff). Unlike the Tcandidates filter in
                  ## get.conf.sets() (static, per-T-node, based on that T-node's
                  ## OVERALL selected V-confounders), this is computed fresh per
                  ## trio, using the specific Vi anchoring that one trio -- V/T/UWZ
                  ## confounder selection in get.conf.sets() itself is completely
                  ## unaffected. CHANGED (2026-10-22): default TRUE (was FALSE).
                  ## See analyse.trio.i() in R/analyse.trio.R for the actual filter.
                  V.trioconfounders.filter = TRUE,
                  V.filter.cutoff = 0.2,   # CHANGED (2026-10-22): was 0.35
                  V.filter.method = c("BH", "cutoff"), # NEW (2026-11-18); "BH" since 2026-11-20: per-trio marginal correlation test + BH
                  V.filter.fdr = 0.05,     # NEW (2026-11-18): FDR level of the V filter (BH since 2026-11-20)
                  trio.conf.combine = c("union", "Vunion", "intersect"), # NEW (2026-11-30); default "union" since 2026-12-21 (was "Vunion": V-nodes union, other nodes intersection)
                  trio.fallback = c("none", "plasso", "cap"),  # NEW (2026-11-30): reduced confounder set when OLS has < fallback.min.df residual df
                  fallback.min.df = 10,                        # NEW (2026-11-30)
                  fallback.inference = c("ols", "debiased"),     # NEW (2026-12-02): inference of a plasso-fallback trio
                  seed = NULL) { # seed for reproducible results in parallel computing
  # ============================================================================
  # Save the call to MRGN
  # ----------------------------------------------------------------------------
  mrgncl <- match.call()

  par.setup <- .mrgn.setup.parallel(parallel = parallel, cl = cl,
                                    chunk.size = chunk.size, seed = seed)
  cl <- par.setup$cl
  chunk.size <- par.setup$chunk.size

  # ============================================================================
  # Check arguments & Pre-process some inputs (done once for both steps)
  # ----------------------------------------------------------------------------
  eval(check.mrgn.args())
  majority.thresh <- .mrgn.check.majority.thresh(majority.thresh)
  VTT.vote <- .mrgn.check.VTT.vote(VTT.vote)

  # ============================================================================
  # Since 2026-10-22, Step 3 (VTT trios + majority vote) and Step 4
  # (TTT triplets) live in R/MRGN.VTT.R and R/MRGN.TTT.R; MRGN() calls their
  # internal workers in turn. Each step can also be run on its own with the
  # exported MRGN.VTT() / MRGN.TTT().
  # ----------------------------------------------------------------------------
  vtt <- ttt <- NULL
  added.edges <- dropped.edges <- NULL

  ### Step 3: VTT trio analysis (+ majority vote)
  if (analyse.trios) {
    vtt <- .MRGN.VTT.core(data = data, adjacency = adjacency,
                          n_v = n_v, n_t = n_t, n_q = n_q, Qlabels = Qlabels,
                          confounders = confounders,
                          alpha = alpha, FDRcontrol = FDRcontrol, fdr = fdr,
                          lambda = lambda, lambda.step = lambda.step, pi0.meth = pi0.meth,
                          use.perm = use.perm, gamma = gamma, is.CNA = is.CNA, nperms = nperms,
                          stringent = stringent, solve.conflicts = solve.conflicts,
                          method = method, maxiter = maxiter, majority.thresh = majority.thresh,
                          VTT.vote = VTT.vote, VTT.conflict = match.arg(VTT.conflict),
                          V.trioconfounders.filter = V.trioconfounders.filter,
                          V.filter.cutoff = V.filter.cutoff,
                          V.filter.method = match.arg(V.filter.method), V.filter.fdr = V.filter.fdr,
                          trio.conf.combine = match.arg(trio.conf.combine),
                          trio.fallback = match.arg(trio.fallback), fallback.min.df = fallback.min.df, fallback.inference = match.arg(fallback.inference),
                          verbose = verbose, cl = cl, chunk.size = chunk.size)
    adjacency <- vtt$adjacency
    added.edges <- vtt$added.edges
    dropped.edges <- vtt$dropped.edges
  }

  ### Step 4: TTT triplet analysis
  if (analyse.triplets) {
    ttt <- .MRGN.TTT.core(data = data, adjacency = adjacency,
                          n_v = n_v, n_t = n_t, n_q = n_q, Qlabels = Qlabels,
                          confounders = confounders,
                          alpha = alpha, FDRcontrol = FDRcontrol, fdr = fdr,
                          lambda = lambda, lambda.step = lambda.step, pi0.meth = pi0.meth,
                          stringent = stringent, solve.conflicts = solve.conflicts,
                          method = method, maxiter = maxiter,
                          added.edges = added.edges, dropped.edges = dropped.edges,
                          majority.thresh = majority.thresh,
                          trio.conf.combine = match.arg(trio.conf.combine),
                          verbose = verbose, cl = cl, chunk.size = chunk.size)
    adjacency <- ttt$adjacency
    added.edges <- ttt$added.edges
    dropped.edges <- ttt$dropped.edges
  }

  # Indicator of the presence of undirected edges in the final network
  Not.fully.directed <- any(rowSums((adjacency + t(adjacency)) == 2) > 0)

  # Total number of passes, counted as before the split: 1 + extra Step 3
  # iterations + extra Step 4 iterations
  niter <- 1 + (if (!is.null(vtt)) vtt$niter - 1 else 0) +
    (if (!is.null(ttt)) ttt$niter - 1 else 0)

  # Report on the presence of undirected edges in the final network
  if (verbose) {
    if (Not.fully.directed)
      cat("\n      # the final network is not fully directed. \n")
    else
      cat("\n      # the final network is fully directed. \n")
  }

  structure(
    list(adjacency = structure(adjacency, class = 'adjacency.matrix'),
         VTTtrio.set = vtt$trio.set,
         iter.nb.VTTtrios = vtt$iter.nb.trios,
         VTTtrio.analysis = vtt$trio.analysis,
         VTQtrio.set = vtt$Qtrio.set,
         iter.nb.VTQtrios = vtt$iter.nb.Qtrios,
         VTQtrio.analysis = vtt$Qtrio.analysis,
         TTTtrio.set = ttt$triplet.set,
         iter.nb.TTTtrios = ttt$iter.nb.triplets,
         TTTtrio.analysis = ttt$triplet.analysis,
         TTQtrio.set = ttt$Qtriplet.set,
         iter.nb.TTQtrios = ttt$iter.nb.Qtriplets,
         TTQtrio.analysis = ttt$Qtriplet.analysis,
         added.edges = added.edges,
         dropped.edges = dropped.edges,
         input.adjacency = structure(Adj0, class = 'adjacency.matrix'),
         Qlabels = Qlabels, niter = niter,
         VTT.adjacency.prevote = vtt$adjacency.prevote,   # NEW (2026-10-22)
         TTT.adjacency.prevote = ttt$adjacency.prevote,   # NEW (2026-10-29): Step 4 result before the majority vote
         VTT.adjacency = vtt$adjacency,                   # NEW (2026-10-22): skeleton entering Step 4
         cl = cl, chunk.size = chunk.size,
         call = mrgncl),
    class = "MRGN")
}

# A brief print method for MRGN output (class 'MRGN')
# Issue with the count of edges: not consistent with graphNEL result
# when there are some undirected edges
#' @export
print.MRGN <- function (x, TTonly = FALSE, format = "adjacency",
                        digits = max(3, getOption("digits") - 3),
                        ...) {
  n_t <- eval(x$call$n_t)
  n_v <- eval(x$call$n_v)
  n_q <- if (TTonly) 0 else eval(x$call$n_q)
  adjacency <- as.matrix(x$adjacency[1:(n_t+n_v+n_q), 1:(n_t+n_v+n_q)])

  switch(format,
         graphNEL = {
           print(as(adjacency, "graphNEL"), digits = digits, ...)
         },
         igraph = { # igraph object
           print(igraph::graph_from_adjacency_matrix(adjacency), digits = digits, ...)
         },
         {
           cat("\nCall:  ", paste(deparse(x$call), sep = "\n", collapse = "\n"),
               "\n\n", sep = "")

           #AugAdj <- adjacency + t(adjacency)
           #AugAdj[upper.tri(AugAdj)] <- 0

           #DirEdges <- which(AugAdj == 1, arr.ind = TRUE)
           #UndirEdges <- which(AugAdj == 2, arr.ind = TRUE)

           #NROW(DirEdges)
           #NROW(UndirEdges)

           EdgeDirCount <- adjacency[lower.tri(adjacency)] + adjacency[upper.tri(adjacency)]
           unidir <- EdgeDirCount == 1
           nb.uni <- sum(unidir)
           bidir <- EdgeDirCount == 2
           nb.bi <- sum(bidir)
           nb.edges <- nb.uni + nb.bi
           cat(paste0(" MRGN Inferred a Direct Acyclic Graph with: \n"))
           cat(paste0("    ", n_t+n_v+n_q, " nodes \n"))
           cat(paste0("        ", n_v, " variants (V-nodes) \n"))
           cat(paste0("        ", n_t, " genes (T-nodes) \n"))
           if (n_q > 0)
             cat(paste0("        ", n_q, " intermadiate variables or common children (Q-nodes) \n"))
           if (nb.uni > 0 & nb.bi > 0)
             cat(paste0("    ", nb.edges, " edges \n"))
           if (nb.uni > 0) {
             if (nb.bi > 0)
               cat(paste0("        ", nb.uni, " directed edges \n"))
             else
               cat(paste0("    ", nb.uni, " directed edges \n"))
           }
           if (nb.bi > 0) {
             if (nb.uni > 0)
               cat(paste0("        ", nb.bi, " undirected edges \n"))
             else
               cat(paste0("    ", nb.bi, " undirected edges \n"))
           }

         })
}
