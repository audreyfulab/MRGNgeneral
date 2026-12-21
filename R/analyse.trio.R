#'
#' Infer the causal networks for a set trios
#'
#' This function takes a set of trios including each a genetic variant,
#' phenotypes, and optionally confounding variables, and performs the MRGN inference.
#' This a wrapper for the function \link[MRGN]{infer.trio} of the package \code{MRGN}.
#' \code{analyse.trio.set} returns a \code{data.frame} object with one row for each input trio.
#'
#' @param trio.set numeric matrix with three column, each row giving the numbers
#' of the columns of \code{data} defining a target trio.
#'
#' @param nb.trios number of trios to analyse. If \code{nb.trios} is less than
#' the number of rows of \code{trio.set}, only the first \code{nb.trios} trios are
#' analysed.
#'
#' @param Qlabels numeric vector of column numbers indicating the columns of \code{data}
#' that correspond to common children or intermediate variables in the general network
#' from which trios are formed.
#'
#' @param alpha significance level for individual tests, i.e. the rejection threshold
#' for each Wald tests. Passed to \link[MRGN]{infer.trio}
#'
#' @param FDRcontrol character, method for p-value adjustment for multiple
#' comparisons. Either \code{'qvalue'}, or any method accepted by \link[stats]{p.adjust}.
#'
#' @param fdr,lambda,pi0.meth arguments passed to \link[MRGN]{adjust.q}.
#'
#' @param lambda.step used to define the default value of \code{lambda} when the latter is \code{NULL}.
#'
#' @param use.perm,gamma,is.CNA,nperms,verbose arguments passed to \link[MRGN]{infer.trio}.
#'
#' @param data \code{data.frame} object where columns indexed in \code{trio.set},
#' \code{Qlabels}, \code{confounders} are taken from for trio analysis.
#' The first \code{n_t} columns are \code{V}-nodes (variants), the next \code{n_t}
#' columns are \code{T}-nodes (genes), and the remaining columns are
#' \code{Q}-nodes (common children and intermediate variables), and
#' \code{U}-nodes (confounders).
#'
#' @param confounders \code{n_t}-list of column numbers indexing confounders for each \code{T}-node in \code{data}.
#'
#' @param n_v,n_t integers, numbers of respectively \code{T}-nodes and \code{V}-nodes
#' in \code{data}.
#'
#' @param cl,chunk.size optional arguments for parallel computing, passed to
#' \link[parallel]{parLapply} (when supplied).
#'
#' @importFrom MRGN infer.trio
#' @importFrom MRGN adjust.q
#'
#' @export analyse.trio.set
#'
#'
# Wrap 'analyse.trio.i' over a set of trios
analyse.trio.set <- function(trio.set, nb.trios = NROW(trio.set), Qlabels = NULL,
                             alpha, FDRcontrol, fdr, lambda, lambda.step,
                             pi0.meth = "bootstrap",
                             data, confounders, n_v,n_t,
                             use.perm = FALSE, gamma, is.CNA,   # default FALSE added 2026-11-11
                             nperms, verbose, cl = NULL, chunk.size = NULL,
                             ## ---- NEW (2026-09-17): threaded through to
                             ## analyse.trio.i() -- see there for details.
                             ## Default TRUE since 2026-10-22 (matches MRGN()).
                             V.trioconfounders.filter = TRUE,
                             V.filter.cutoff = 0.2,   # was 0.35 before 2026-10-22
                             V.filter.method = "BH", V.filter.fdr = 0.05,   # NEW (2026-11-20): see trio.conf.set()
                            trio.conf.combine = "union",   # NEW (2026-11-30): see combine.conf.sets()
                            trio.fallback = "none", fallback.min.df = 10,   # NEW (2026-11-30): see trio.fallback.conf()
                            fallback.inference = "ols") {                     # NEW (2026-12-02): "ols" or "debiased"
  ## CHANGE (2026-11-11): the separate 'none' branch is removed; "none" now goes
  ## through the p.adjust branch below (p.adjust(method = "none") leaves the
  ## p-values unchanged, threshold alpha). The old branch used the model computed
  ## inside MRGN::infer.trio() (no NA guard) and crashed in rbind() as soon as one
  ## trio failed (fallback row had fewer columns).
  switch(FDRcontrol,
         qvalue = { # qvalue method
           # Half trio analysis
           all.stats <- matteApply(trio.set,
                                   MARGIN = 1,
                                   FUN = analyse.trio.i,
                                   Qlabels = Qlabels,
                                   data = data, confounders = confounders, n_t = n_t, n_v = n_v,
                                   use.perm = use.perm, gamma = gamma, is.CNA = is.CNA,
                                   nperms = nperms, half1 = TRUE, verbose = verbose > 1,
                                   V.trioconfounders.filter = V.trioconfounders.filter, V.filter.cutoff = V.filter.cutoff,
                                   V.filter.method = V.filter.method, V.filter.fdr = V.filter.fdr,
                                   trio.conf.combine = trio.conf.combine,
                                   trio.fallback = trio.fallback, fallback.min.df = fallback.min.df, fallback.inference = fallback.inference,
                                   cl = cl, chunk.size = chunk.size)
           all.stats <- do.call('rbind', all.stats)
           fb.info <- all.stats[, c("fallback", "n.conf.used")]  # NEW (2026-11-30)
           ## FIX (2026-10-07): select by name, not position 8 -- MRGN >= 1.3.9's
           ## infer.trio() inserted coef11/coef12/coef21/coef22 columns before
           ## Inferred.Model, which silently shifted what a fixed numeric index
           ## pointed to. See R/analyse.trio.i()'s half1 extraction below for the
           ## matching fix on the upstream side.
           Inferred.Model0 <- all.stats[,"Inferred.Model"]

           # FDR control: apply qvalue correction
           ## CHANGE (2026-11-11): q-value correction is done separately for three
           ## groups of tests, each pooled over all trios (see trio.fdr.groups):
           ## (pb11, pb12, pb21), pV1:T1, pV1:T2. pb22 has the same p-value as pb12
           ## (see the BH branch below), so it is left out and gets pb12's result.
           sig <- q.val <- matrix(NA_real_, nrow = nb.trios, ncol = 6)
           for (g in trio.fdr.groups) {
             Qvalues <- trio.qvalue(as.vector(as.matrix(all.stats[, g])), fdr = fdr,
                                    lambda = lambda, lambda.step = lambda.step,
                                    pi0.meth = pi0.meth, alpha = alpha, verbose = verbose)
             sig[, g] <- Qvalues$significant
             q.val[, g] <- Qvalues$qvalue
           }
           sig[, 4] <- sig[, 2]
           q.val[, 4] <- q.val[, 2]
           all.stats <- cbind(sig, q.val,
                              Minor.freq = all.stats[,7])
           all.stats = as.data.frame(all.stats)
           colnames(all.stats) <- c("b11","b12", "b21","b22", "V1:T1", "V1:T2", "pb11",
                                    "pb12", "pb21","pb22","pV1:T1","pV1:T2", "Minor.freq")

           # Infer model structure (Second half trio analysis)
           ## CHANGE (2026-11-11): NAs are kept (no longer replaced by FALSE), as in
           ## the BH branch below; safe.class.vec() guards the class.vec() NA crash.
           all.stats$Inferred.Model <- c(matteApply(all.stats, MARGIN = 1, FUN = safe.class.vec,
                                                    cl = cl, chunk.size = chunk.size))

           # Also return the inferred model with no correction
           all.stats$Inferred.Model0 <- Inferred.Model0

         },
         { # BH (MRGN() default since 2026-10-22), Bonferroni, "none" and all other stats::p.adjust methods
           # Half trio analysis
           all.stats <- matteApply(trio.set,
                                   MARGIN = 1,
                                   FUN = analyse.trio.i,
                                   Qlabels = Qlabels,
                                   data = data, confounders = confounders, n_t = n_t, n_v = n_v,
                                   use.perm = use.perm, gamma = gamma, is.CNA = is.CNA,
                                   nperms = nperms, half1 = TRUE, verbose = verbose > 1,
                                   V.trioconfounders.filter = V.trioconfounders.filter, V.filter.cutoff = V.filter.cutoff,
                                   V.filter.method = V.filter.method, V.filter.fdr = V.filter.fdr,
                                   trio.conf.combine = trio.conf.combine,
                                   trio.fallback = trio.fallback, fallback.min.df = fallback.min.df, fallback.inference = fallback.inference,
                                   cl = cl, chunk.size = chunk.size)
           all.stats <- do.call('rbind', all.stats)
           fb.info <- all.stats[, c("fallback", "n.conf.used")]  # NEW (2026-11-30)
           ## FIX (2026-10-07): select by name, not position 8 -- see matching
           ## fix in the qvalue branch above for the full explanation.
           Inferred.Model0 <- all.stats[,"Inferred.Model"]

           # p.adjust correction (BH, Bonferroni, ...)
           ## CHANGE (2026-11-11): the correction is done separately for three groups
           ## of tests, each pooled over all trios (see trio.fdr.groups):
           ## (pb11, pb12, pb21), pV1:T1, pV1:T2.
           ## pb12 (T2 in T1 ~ V + T2 + conf) and pb22 (T1 in T2 ~ V + T1 + conf)
           ## test the same partial correlation of T1 and T2, so they have the same
           ## t statistic and p-value: pb22 is left out and gets adjusted pb12.
           ## (Exact only without permutation; use.perm = FALSE is the default.)
           p.raw <- as.matrix(all.stats[, 1:6])
           p.adj <- matrix(NA_real_, nrow = nb.trios, ncol = 6)
           for (g in trio.fdr.groups) {
             p.adj[, g] <- stats::p.adjust(as.vector(p.raw[, g]), method = FDRcontrol)
           }
           p.adj[, 4] <- p.adj[, 2]
           # "none": no correction, significant if p < alpha (as inside MRGN::infer.trio)
           sig <- if (identical(FDRcontrol, "none")) p.adj < alpha else p.adj <= fdr
           all.stats <- cbind(sig, p.adj,
                              Minor.freq = all.stats[,7])
           all.stats = as.data.frame(all.stats)
           colnames(all.stats) <- c("b11","b12", "b21","b22", "V1:T1", "V1:T2", "pb11",
                                    "pb12", "pb21","pb22","pV1:T1","pV1:T2", "Minor.freq")

           # Infer model structure (Second half trio analysis)
           ## CHANGE (2026-11-11): NAs are kept (no longer replaced by FALSE). A trio
           ## with NA tests gives 'Other'; class.other() then gives 'Other.1' if b12
           ## or b22 is significant, else 'Other.2' (an NA b12/b22 drops the edge).
           ## safe.class.vec() guards the one case where class.vec() would crash.
           all.stats$Inferred.Model <- c(matteApply(all.stats, MARGIN = 1, FUN = safe.class.vec,
                                                    cl = cl, chunk.size = chunk.size))

           # Also return the inferred model with no correction
           all.stats$Inferred.Model0 <- Inferred.Model0

         })

  ### Distinguish 'Other.1' and 'Other.2' trio structures
  ## FIX (2026-10-07): select/assign by name, not position 14. Under the
  ## "none" branch, all.stats keeps the FULL width returned by MRGN::infer.trio()
  ## (no half1 truncation), so with MRGN >= 1.3.9 (which inserts coef11/coef12/
  ## coef21/coef22 before Inferred.Model), column 14 there is "coef11" (numeric),
  ## not "Inferred.Model" (character) -- the old position-based check/assignment
  ## silently compared/wrote the wrong column and this reclassification never
  ## fired. Columns 1:13 (b11..Minor.freq) are unaffected by the new columns and
  ## still safe to pass to class.other() positionally.
  ## (2026-11-11: the "none" branch no longer exists -- all branches now return
  ## columns 1:13 + Inferred.Model + Inferred.Model0; %in% guards against NA models.)
  Others <- all.stats[, "Inferred.Model"] %in% "Other"
  if (any(Others)) {
    all.stats[Others, "Inferred.Model"] <- c(matteApply(all.stats[Others, 1:13, drop = FALSE],
                                          MARGIN = 1, FUN = class.other,
                                          cl = cl, chunk.size = chunk.size))
  }

  ## NEW (2026-11-30): which trios used the OLS fallback. The columns are added
  ## only if trio.fallback != "none" or at least one trio used it (automatic
  ## plasso when OLS cannot run), so the default output is unchanged otherwise.
  n.fb <- sum(fb.info$fallback != "none")
  if (!identical(trio.fallback, "none") || n.fb > 0) {
    all.stats$fallback    <- fb.info$fallback
    all.stats$n.conf.used <- fb.info$n.conf.used
  }
  if (n.fb > 0 && identical(trio.fallback, "none"))
    message("      # ", n.fb, " of ", NROW(all.stats), " trio(s): too few samples for OLS ",
            "(residual df < 1); confounder set reduced by plasso (trio.fallback). \n")

  return(all.stats)

}

# Extract the correct confounder set for a trio and Call infer.trio for trio analysis
analyse.trio.i <- function (col.indices, # indicate column number in the adjacency matrix
                            data, n_v, n_t,
                            confounders, # indicate column number in the data fame
                            Qlabels = NULL, # NULL means that 'col.indices' also indicate positions in data (not just in the Adj matrix, i.e. columns of data are ordered so that they match those of Adj)
                            use.perm = FALSE, gamma = 0.05, is.CNA = FALSE,   # use.perm default TRUE -> FALSE (2026-11-11), as in MRGN()
                            alpha = 0.01, nperms = 10000, half1 = FALSE, verbose = FALSE,
                            ## ---- NEW (2026-09-17): per-trio, dynamic confounder
                            ## filter by correlation with THIS trio's own Vi. Default
                            ## TRUE since 2026-10-22 (was FALSE; matches MRGN()).
                            V.trioconfounders.filter = TRUE,
                            V.filter.cutoff = 0.2,   # was 0.35 before 2026-10-22
                            V.filter.method = "BH", V.filter.fdr = 0.05,   # NEW (2026-11-20): see trio.conf.set()
                            trio.conf.combine = "union",   # NEW (2026-11-30): see combine.conf.sets()
                            trio.fallback = "none", fallback.min.df = 10,   # NEW (2026-11-30): see trio.fallback.conf()
                            fallback.inference = "ols") {                     # NEW (2026-12-02): "ols" or "debiased"

  # Replace Adj column index by data column index if any of the two T-nodes is a Q-node
  n_vt <- n_t + n_v
  if (!is.null(Qlabels)) {
    if (col.indices[2] > n_vt) {
      col.indices[2] <- Qlabels[col.indices[2] - n_vt]
    }
    if (col.indices[3] > n_vt) {
      col.indices[3] <- Qlabels[col.indices[3] - n_vt]
    }
  }

  # Confounder set of the trio (intersection, or union, of the two T-nodes' sets) after the per-trio V filter
  ## CHANGE (2026-11-16): moved into trio.conf.set() (below).
  conf.set.trio <- trio.conf.set(col.indices, data = data, n_v = n_v, n_t = n_t,
                                 confounders = confounders,
                                 V.trioconfounders.filter = V.trioconfounders.filter,
                                 V.filter.cutoff = V.filter.cutoff, V.filter.method = V.filter.method, V.filter.fdr = V.filter.fdr,
                                 trio.conf.combine = trio.conf.combine)$keep

  # All indices of variables in the trio (including counfounders)
  all_indices <- unique(c(col.indices, conf.set.trio))

  # Data of the trio (drop rows with any NA in this trio's columns)
  dat.trio <- na.omit(data[, all_indices, drop = FALSE])

  ## NEW (2026-11-30): OLS fallback. The confounder set is reduced
  ## (trio.fallback.conf()) and the SAME infer.trio() OLS is run on the reduced set:
  ##  - AUTOMATICALLY (any trio.fallback, default "none" included) when OLS cannot
  ##    run: residual df = n - number of columns < 1. "plasso" is used then.
  ##  - when trio.fallback = "plasso" or "cap" is chosen: also when the residual
  ##    df < fallback.min.df.
  ## All other trios: OLS exactly as before.
  ## NEW (2026-12-02): fallback.inference, for a trio that uses the plasso fallback:
  ##  - "ols" (default): confounders selected by trio.fallback.conf(), then infer.trio().
  ##  - "debiased": infer.trio.plasso(): no OLS refit, p-values of the four
  ##    regression coefficients from the lasso fit (de-biased lasso).
  ## If "debiased" fails: "ols".
  ## CHANGE (2026-12-04): the fallback branch is SWITCHED OFF (pending a decision on
  ## the plasso versions). No trio uses it, whatever trio.fallback / fallback.inference:
  ## a trio whose OLS cannot run gives NA p-values -> Other.2, as before 2026-11-30.
  ## The arguments are kept; set fallback.active <- TRUE to switch the branch on again.
  fallback.active <- FALSE
  fb.used <- "none"
  plasso.res <- NULL
  df.res  <- NROW(dat.trio) - NCOL(dat.trio)
  if (fallback.active && NCOL(dat.trio) > 3 &&
      (df.res < 1 || (!identical(trio.fallback, "none") && df.res < fallback.min.df))) {
    fb.method <- if (identical(trio.fallback, "none")) "plasso" else trio.fallback
    if (identical(fb.method, "plasso") && identical(fallback.inference, "debiased"))
      plasso.res <- tryCatch(infer.trio.plasso(dat.trio, alpha = alpha, is.CNA = is.CNA),
                             error = function(e) NULL)
    if (is.null(plasso.res)) {
      fb <- trio.fallback.conf(dat.trio, is.V = all_indices[-(1:3)] <= n_v,
                               method = fb.method, min.df = fallback.min.df)
      dat.trio <- dat.trio[, c(1:3, 3 + fb$keep), drop = FALSE]
      fb.used  <- fb$method
    } else {
      fb.used  <- "debiased"
    }
  }

  # Call infer.trio (or use the plasso inference)
  trio.res <- if (!is.null(plasso.res)) plasso.res else tryCatch({
    infer.trio(dat.trio,
               use.perm = use.perm, gamma = gamma, is.CNA = is.CNA,
               alpha = alpha, nperms = nperms, verbose = verbose)
  }, error = function(e) {
    out <- data.frame(matrix(NA_real_, nrow = 1L, ncol = 13L))
    names(out) <- c("b11", "b12", "b21", "b22", "V1:T1", "V1:T2",
                    "pb11", "pb12", "pb21", "pb22", "pV1:T1", "pV1:T2", "Minor.freq")
    out$Inferred.Model <- NA_character_
    out
  })
  ## NEW (2026-11-30): record the fallback (always in half1 mode; analyse.trio.set()
  ## keeps these columns only if at least one trio used the fallback)
  if (half1 || !identical(trio.fallback, "none") || !identical(fb.used, "none")) {
    trio.res$fallback    <- fb.used
    trio.res$n.conf.used <- if (!is.null(plasso.res)) attr(plasso.res, "n.conf.selected") else NCOL(dat.trio) - 3L
  }

  # If half1 = TRUE, only return the 8 columns required to correct p-values (and re-infer trio model)
  ## FIX (2026-10-07): select by name, not position 7:14. MRGN >= 1.3.9's
  ## infer.trio() inserts coef11/coef12/coef21/coef22 between Minor.freq and
  ## Inferred.Model, so trio.res now has 18 columns instead of 14 -- a fixed
  ## 7:14 slice silently grabbed pb11..Minor.freq+coef11 instead of
  ## pb11..Minor.freq+Inferred.Model, dropping Inferred.Model entirely from
  ## the qvalue/bonferroni branches' pooled correction step.
  if (half1)
    trio.res[, c("pb11", "pb12", "pb21", "pb22", "pV1:T1", "pV1:T2",
                 "Minor.freq", "Inferred.Model", "fallback", "n.conf.used")]
  else
    trio.res
}

### Confounder set of one trio, with the per-trio V filter
## (moved out of analyse.trio.i() on 2026-11-16)
## col.indices: data column numbers of (Vi, node2, node3); a Q-node (column
## number > n_v + n_t) has no confounder set of its own.
## Returns list(keep = confounders used in the regression,
##              removed = confounders dropped by the V filter,
##              test = per-trio V filter test table (NULL if not done)).
trio.conf.set <- function (col.indices, data, n_v, n_t, confounders,
                           V.trioconfounders.filter = TRUE, V.filter.cutoff = 0.2,
                           V.filter.method = "BH", V.filter.fdr = 0.05,  # NEW (2026-11-20)
                           trio.conf.combine = "union") {                # NEW (2026-11-30)
  n_vt <- n_t + n_v

  # For each trio, combine the confounder sets of the T nodes (a Q-node has none)
  ## CHANGE (2026-11-30): with trio.conf.combine = "Vunion" (default 2026-11-30 to 2026-12-20; "union" since 2026-12-21) V-nodes from the
  ## union and all other nodes from the intersection of the T nodes' sets;
  ## "intersect" = intersection only; "union" = rule before 2026-11-30.
  ## A VTQ trio has one T node, so its set is that T node's set in both cases.
  conf.set.trio <- combine.conf.sets(list(if (col.indices[2] <= n_vt) confounders[[col.indices[2] - n_v]], # Take confounder index for T-node
                                          if (col.indices[3] <= n_vt) confounders[[col.indices[3] - n_v]]), # NULL if Q-node
                                     n.T = sum(col.indices[2:3] <= n_vt),
                                     method = trio.conf.combine, n_v = n_v)

  #conf.set.trio <- unique(conf.set.trio)

  # Find and remove duplicates (V-nodes, T-nodes), if any
  #VTduplicates <- conf.set.trio %in% col.indices
  #if (any(VTduplicates))
  #  conf.set.trio <- conf.set.trio[!VTduplicates]

  ### ---- BEGIN NEW STEP (2026-09-17): dynamic, per-trio confounder filter ----
  ## Unlike the Tcandidates filter (get.conf.sets.R, 2026-09-08, which restricts
  ## the T-T confounder POOL once, statically, per T-node, based on that T-node's
  ## own OVERALL set of selected V-confounders), this filters the confounder set
  ## ALREADY ASSEMBLED for THIS SPECIFIC trio (conf.set.trio, the union of Tj's
  ## and Tk's selected confounders as usual -- confounder selection in
  ## get.conf.sets() itself is completely untouched), based on correlation with
  ## col.indices[1] = Vi, the ACTUAL V-node anchoring this one trio -- not Tj's
  ## or Tk's V-confounders in general, which may differ from Vi. A candidate
  ## confounder correlated with this trio's own instrument (Vi) is excluded from
  ## THIS trio's regression only; other trios sharing the same Tj/Tk but a
  ## different Vi are filtered independently, using their own Vi.
  ## CHANGE (2026-11-18): Vi itself is taken out (it is already a node of the trio).
  ## CHANGE (2026-11-30): ALL nodes of the set are tested against Vi (V-, T- and
  ## C-nodes); from 2026-11-18 to 2026-11-30 only T- and C-nodes (column > n_v)
  ## were tested and V-nodes were always kept.
  ## CHANGE (2026-11-20): V.filter.method = "BH" (default) tests, in THIS trio
  ## (after the trio is formed), the marginal correlation of Vi with each
  ## T-/C-node of the trio's confounder set (cor.test(), t-test on complete
  ## pairs), and applies the Benjamini-Hochberg correction over these tests only
  ## (one family per trio). A node is dropped when its BH-adjusted p-value is
  ## <= V.filter.fdr.
  ## (Earlier 2026-11-20 version: q-values (adjust.q) per trio, replaced by BH.
  ## 2026-11-18 version: q-values over all C-nodes of Vi, computed once before
  ## the trios; replaced.)
  ## V.filter.method = "cutoff": dropped when |cor(Vi, node)| >= V.filter.cutoff
  ## (rule before 2026-11-18).
  removed <- NULL
  test <- NULL
  Vi_col <- col.indices[1]
  conf.set.trio <- conf.set.trio[conf.set.trio != Vi_col]
  if (V.trioconfounders.filter && length(conf.set.trio) > 0) {
    tested <- rep(TRUE, length(conf.set.trio))   # CHANGE (2026-11-30): all nodes (was: conf.set.trio > n_v)
    if (any(tested)) {
      nodes <- unique(conf.set.trio[tested])   # each node tested once
      r <- sapply(nodes, function(cidx) {
        cor(data[, Vi_col], data[, cidx], use = "pairwise.complete.obs")
      })
      if (identical(V.filter.method, "BH")) {
        pv <- sapply(nodes, function(cidx) {
          tryCatch(stats::cor.test(data[, Vi_col], data[, cidx])$p.value,  # t-test, complete pairs
                   error = function(e) NA_real_)                           # < 3 complete pairs
        })
        padj <- stats::p.adjust(pv, method = "BH")   # NA p-values are left out of the family
        sig <- !is.na(padj) & padj <= V.filter.fdr
        test <- data.frame(node = nodes, cor = r, pvalue = pv, p.BH = padj,
                           removed = sig)
        drop.nodes <- nodes[sig]
      } else if (identical(V.filter.method, "cutoff")) {
        r[is.na(r)] <- 0  # guard: zero-variance confounder -> NA correlation
        drop.nodes <- nodes[abs(r) >= V.filter.cutoff]
      } else {
        stop("'V.filter.method' must be \"BH\" or \"cutoff\".")
      }
      dropped <- conf.set.trio %in% drop.nodes
      removed <- conf.set.trio[dropped]
      conf.set.trio <- conf.set.trio[!dropped]
    }
  }
  ### ---- END NEW STEP (2026-09-17) ----

  list(keep = conf.set.trio, removed = removed, test = test)
}

### Combine the confounder sets of the T nodes of one trio / triplet (added 2026-11-30)
## sets  : list of confounder vectors, one per node (NULL for a Q-node)
## n.T   : number of T nodes in the trio / triplet (Q-nodes are not counted)
## method: "intersect" -> confounders common to all T nodes
##         "union"     -> all confounders of the T nodes, as before (duplicates kept) (default again since 2026-12-21)
##         "Vunion"    -> V-nodes (column <= n_v): union; other nodes: intersection (default 2026-11-30 to 2026-12-20)
## n_v   : number of V-nodes (needed for "Vunion" only)
combine.conf.sets <- function (sets, n.T, method = "union", n_v = 0) {
  sets <- sets[!vapply(sets, is.null, logical(1))]   # drop Q-nodes (no set)
  if (identical(method, "union"))
    return(do.call(c, unname(sets)))
  if (identical(method, "Vunion")) {
    allc <- do.call(c, unname(sets))
    Vpart <- unique(allc[allc <= n_v])                # V-nodes of any T node
    nonV <- if (n.T == 0L || length(sets) < n.T) NULL else
      Reduce(intersect, lapply(sets, function(s) s[s > n_v]))   # other nodes common to all T nodes
    out <- c(Vpart, nonV)
    return(if (length(out)) out)
  }
  if (!identical(method, "intersect"))
    stop("'trio.conf.combine' must be \"intersect\", \"union\" or \"Vunion\".")
  if (n.T == 0L || length(sets) < n.T)               # a T node with an empty set -> empty intersection
    return(NULL)
  out <- Reduce(intersect, sets)
  if (length(out)) out
}

### Reduced confounder set for the OLS fallback of one trio (added 2026-11-30)
## dat.trio: data of the trio, columns V, T1, T2, then the confounders.
## is.V    : logical, which confounder columns are V-nodes.
## Keeps at most max.conf = n - 3 - min.df confounders, so that the regressions
## of infer.trio() keep >= min.df residual df.
## method "plasso": partial lasso (glmnet, alpha = 1), run for T1 ~ V + T2 + C and
##   for T2 ~ V + T1 + C; V and the other T are not penalized; confounders with a
##   non-zero coefficient at lambda.min in EITHER equation are kept (union), then
##   capped as below if still more than max.conf. Deterministic folds. If glmnet
##   is not installed or cv.glmnet fails, "cap" is used.
## method "cap": V-node confounders first, then the others by
##   max(|cor(C, T1)|, |cor(C, T2)|), decreasing; the first max.conf are kept.
## Returns list(keep = kept confounder positions (1 = column 4), method = method used).
trio.fallback.conf <- function (dat.trio, is.V, method = "plasso", min.df = 10) {
  n <- NROW(dat.trio)
  k <- NCOL(dat.trio) - 3L
  max.conf <- max(0L, n - 3L - min.df)
  C <- as.matrix(dat.trio[, -(1:3), drop = FALSE])

  ## ranking used by "cap" (and to cap the plasso selection)
  r <- suppressWarnings(abs(cor(C, as.matrix(dat.trio[, 2:3]))))
  r[is.na(r)] <- 0
  score <- apply(r, 1, max) + 2 * is.V              # V-nodes first (|cor| <= 1)
  cap <- function(idx) {
    if (length(idx) <= max.conf) return(idx)
    idx[order(score[idx], decreasing = TRUE)][seq_len(max.conf)]
  }

  if (identical(method, "plasso")) {
    if (!requireNamespace("glmnet", quietly = TRUE)) {
      method <- "cap"
    } else {
      sel <- tryCatch({
        nfolds <- min(5L, max(3L, floor(n / 5L)))
        foldid <- rep_len(seq_len(nfolds), n)          # deterministic folds
        pf     <- c(0, 0, rep(1, k))                   # V and the other T not penalized
        out <- integer(0)
        for (eq in list(c(2L, 1L, 3L), c(3L, 1L, 2L))) {   # (response, V, other T)
          X  <- cbind(as.matrix(dat.trio[, eq[2:3]]), C)
          cv <- glmnet::cv.glmnet(X, dat.trio[, eq[1]], alpha = 1, penalty.factor = pf,
                                  foldid = foldid, standardize = TRUE)
          b  <- as.vector(stats::coef(cv, s = "lambda.min"))[-(1:3)]   # drop intercept, V, other T
          out <- union(out, which(b != 0))
        }
        sort(out)
      }, error = function(e) NULL)
      if (is.null(sel)) method <- "cap" else return(list(keep = cap(sel), method = "plasso"))
    }
  }
  if (!identical(method, "cap"))
    stop("'trio.fallback' must be \"none\", \"plasso\" or \"cap\".")
  list(keep = sort(cap(seq_len(k))), method = "cap")
}

### Trio inference directly from the partial lasso (added 2026-12-02)
## Used for a plasso-fallback trio when fallback.inference = "debiased".
## Same tests and same output as infer.trio() (MRGN):
##   b11: V  in T1 ~ V + T2 + C      b12: T2 in T1 ~ V + T2 + C
##   b21: V  in T2 ~ V + T1 + C      b22: T1 in T2 ~ V + T1 + C
##   V1:T1, V1:T2: marginal cor.test (no confounders), as in infer.trio()
##   indicator = p < alpha; model = MRGN::class.vec(), as in infer.trio()
## but the p-values of b11..b22 come from the lasso fit with ALL confounders (no
## OLS refit): de-biased (desparsified) lasso, z-test.
##   1. y ~ (V, other T, C) by cv.glmnet: V and other T not penalized, C penalized,
##      lambda.min, fixed folds (as trio.fallback.conf()).
##   2. sigma^2 = RSS / (n - s - 1), s = number of non-zero coefficients.
##   3. for each tested variable x_j (V or other T): nodewise lasso x_j ~ (the other
##      one, C), same penalty rule; z_j = its residual.
##   4. b_j = b_j(lasso) + sum(z_j * residual) / sum(z_j * x_j);
##      se_j = sigma * ||z_j|| / |sum(z_j * x_j)|; p = 2 * pnorm(-|b_j / se_j|).
## In OLS pb22 = pb12 exactly (same partial-correlation test); here pb22 is set to
## pb12 for the same reason (the FDR step also gives pb22 the result of pb12).
## Permutation (use.perm) is not used. attr "n.conf.selected": number of
## confounders with a non-zero coefficient in either equation.
infer.trio.plasso <- function (dat.trio, alpha = 0.01, is.CNA = FALSE) {
  dat.trio <- as.data.frame(dat.trio)
  n <- NROW(dat.trio)
  k <- NCOL(dat.trio) - 3L
  C <- as.matrix(dat.trio[, -(1:3), drop = FALSE])
  nfolds <- min(5L, max(3L, floor(n / 5L)))
  foldid <- rep_len(seq_len(nfolds), n)                 # deterministic folds
  lasso.fit <- function(X, y, pf) {
    cv <- glmnet::cv.glmnet(X, y, alpha = 1, penalty.factor = pf,
                            foldid = foldid, standardize = TRUE)
    b <- as.vector(stats::coef(cv, s = "lambda.min"))
    list(b = b[-1], fitted = as.vector(b[1] + X %*% b[-1]))
  }
  pvals <- tvals <- numeric(4)
  sel <- integer(0)
  for (e in 1:2) {                                       # e = 1: T1 equation; e = 2: T2 equation
    y <- dat.trio[, e + 1]
    X <- cbind(as.matrix(dat.trio[, c(1, if (e == 1) 3 else 2)]), C)   # V, other T, C
    fit <- lasso.fit(X, y, pf = c(0, 0, rep(1, k)))
    res <- y - fit$fitted
    sigma <- sqrt(sum(res^2) / max(1, n - sum(fit$b != 0) - 1))
    sel <- union(sel, which(fit$b[-(1:2)] != 0))
    for (j in 1:2) {                                     # j = 1: V; j = 2: other T
      xj <- X[, j]
      nw <- lasso.fit(X[, -j, drop = FALSE], xj, pf = c(0, rep(1, k)))
      z  <- xj - nw$fitted
      denom <- sum(z * xj)
      bj <- fit$b[j] + sum(z * res) / denom
      se <- sigma * sqrt(sum(z^2)) / abs(denom)
      tvals[2 * (e - 1) + j] <- bj / se
      pvals[2 * (e - 1) + j] <- 2 * stats::pnorm(-abs(bj / se))
    }
  }
  pvals[4] <- pvals[2]; tvals[4] <- tvals[2]              # pb22 = pb12 (see above)
  xp   <- ifelse(pvals < alpha, 1, 0)
  cors <- c(stats::cor.test(dat.trio[, 1], dat.trio[, 2], use = "pairwise.complete.obs")$p.value,
            stats::cor.test(dat.trio[, 1], dat.trio[, 3], use = "pairwise.complete.obs")$p.value)
  rp   <- ifelse(cors < alpha, 1, 0)
  all.stats <- c(append(xp, rp), append(pvals, cors),
                 MRGN::get.freq(V = dat.trio[, 1], is.CNA = is.CNA), tvals)
  names(all.stats) <- c("b11", "b12", "b21", "b22", "V1:T1", "V1:T2",
                        "pb11", "pb12", "pb21", "pb22", "pV1:T1", "pV1:T2",
                        "Minor.freq", "coef11", "coef12", "coef21", "coef22")
  all.stats <- as.data.frame(t(all.stats))
  all.stats$Inferred.Model <- MRGN::class.vec(all.stats)
  attr(all.stats, "n.conf.selected") <- length(sel)
  all.stats
}

### Groups of trio tests corrected separately for multiple testing (added 2026-11-11).
## Columns of the half-trio p-values: 1 pb11, 2 pb12, 3 pb21, 4 pb22, 5 pV1:T1, 6 pV1:T2.
## Each group is pooled over all trios of the iteration. pb22 (= pb12) is in no group.
trio.fdr.groups <- list(c(1, 2, 3), 5, 6)

### q-value correction of one vector of p-values, with the fall-backs used before
## 2026-11-11 (moved here from analyse.trio.set so it can be run for each group)
trio.qvalue <- function (pv, fdr, lambda, lambda.step, pi0.meth, alpha, verbose) {
  if (is.null(lambda)) {
    lambda <- seq(min(c(pv, lambda.step), na.rm = T),
                  max(c(pv, lambda.step), na.rm = T), lambda.step)
  }

  Qvalues <- catch.conditions (adjust.q (pv, fdr = fdr,
                                         lambda = lambda, pi0.meth = pi0.meth))$value
  if (any(class(Qvalues) %in% c("simpleError", "error", "condition"))) {
    if (identical(pi0.meth, "smoother")) {
      if (verbose) {
        cat("      #         * q value correction with 'pi0.meth = smoother' failled, trying 'pi0.meth = bootstrap'  \n")
      }
      Qvalues <- catch.conditions (adjust.q (pv, fdr = fdr,
                                             lambda = lambda, pi0.meth = "bootstrap"))$value
    }
    if (any(class(Qvalues) %in% c("simpleError", "error", "condition"))) {
      if ((ll <- length(lambda)) > 1) {
        Qvalues <- catch.conditions (adjust.q (pv,
                                               fdr = fdr, lambda = lambda[ll],
                                               pi0.meth = pi0.meth))$value
        if (any(class(Qvalues) %in% c("simpleError", "error", "condition"))) {
          Qvalues <- catch.conditions (adjust.q (pv,
                                                 fdr = fdr, lambda = lambda[1],
                                                 pi0.meth = pi0.meth))$value
        }
      }

      if (any(class(Qvalues) %in% c("simpleError", "error", "condition"))) {
        if (verbose) {
          cat("            -- 'qvalue::qvalue' failed. q value correction skiped. \n")
        }
        Qvalues <- list(qvalue = pv,
                        significant = pv <= alpha)
      }
    }
  }
  Qvalues
}

### NA-safe wrapper of MRGN::class.vec (added 2026-11-11)
## class.vec() crashes ("missing value where TRUE/FALSE needed") when b11..b22 are
## all significant and a marginal test (V1:T1 or V1:T2) is NA. Return 'Other' there
## instead; class.other() then gives 'Other.1' (b12, b22 significant -> edge kept).
safe.class.vec <- function (vec) {
  if (all(vec[1:4] %in% 1) && anyNA(vec[5:6]))
    return("Other")
  class.vec(vec)
}

### Distinguish 'Other.1' and 'Other.2' trio structures
## CHANGE (2026-11-11): an undetermined (NA) b12/b22 no longer gives 'Other.1'.
## Before: Other.1 if b12 or b22 was significant OR NA. Now: Other.1 only if at
## least one of them is significant (NA ignored); anything else is Other.2.
class.other <- function (vec) {
  # Look at b12 and b22 (significance of the T1-T2 partial correlation)
  if (any(vec[c(2,4)] == 1, na.rm = TRUE)) {
    return("Other.1") # We keep an edge ("Other.1") if the partial correlation is significant
  }
  else {
    return("Other.2") # not significant, or undetermined (NA): the edge is dropped
  }
}
