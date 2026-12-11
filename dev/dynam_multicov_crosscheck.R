# nwdynam: several variables in one covariate option (alter(x y), same(g h), ego(x y), tertius(x y z), ...) against goldfish
# (R 4.x, goldfish 1.6.12). One effect per variable with its own coefficient: goldfish repeats the effect with another variable.
# Usage: Rscript dev/dynam_multicov_crosscheck.R <output directory>      (about one minute)
# Writes events_<case>.csv (time, sender, receiver), nodes_<case>.csv (label, x, y, z, g, h; for two-mode cases mode, label, x, y),
# changes_<var>_<case>.csv (time, node, value), results.csv (case, term, estimate, se; the last row of a case is ll) and cases.csv
# (id, sub, opts, directed, inc, tolb, tolse, twomode, n1). The Stata side (dev/dynam_multicov_crosscheck.do) reads them.
# The terms of a formula are written in the order of nwdynam's coefficients: the effect slots in nwdynam's order first, then the
# additional variables of the covariate options (same, diff, sim, alter, ego, tertius), each in the order of the variable list.
suppressMessages(library(goldfish))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "."
dir.create(out, showWarnings = FALSE, recursive = TRUE)

mkcase <- function(seed, n, N, chg, inc = FALSE, directed = TRUE, nchg = 15) {
  set.seed(seed)
  lab <- paste0("A", 1:n)
  snd <- integer(N); rcv <- integer(N)
  for (k in 1:N) { s <- sample(1:n, 1); r <- sample(setdiff(1:n, s), 1); snd[k] <- s; rcv[k] <- r }
  for (k in seq(5, N, by = 4)) { snd[k] <- snd[k - 3]; rcv[k] <- rcv[k - 3] }
  tm <- round(cumsum(runif(N, 0.3, 3)), 2)
  for (k in seq(7, N, by = 9)) tm[k] <- tm[k - 1]
  tm <- sort(tm)
  ev <- data.frame(time = tm, sender = lab[snd], receiver = lab[rcv], increment = 1, stringsAsFactors = FALSE)
  nodes <- data.frame(label = lab, present = TRUE, x = round(rnorm(n), 2), y = round(runif(n, 0, 2), 2), z = round(rnorm(n, 1, 0.5), 2),
                      g = sample(1:3, n, replace = TRUE), h = sample(1:2, n, replace = TRUE), stringsAsFactors = FALSE)
  chl <- list()
  for (v in chg) {
    ct <- sort(round(runif(nchg, min(tm) - 2, max(tm) + 2), 2))
    ct[2:4] <- tm[c(3, 10, 20)]
    ct[5:6] <- tm[15]
    ct <- sort(ct)
    cn <- sample(lab, nchg, replace = TRUE)
    if (v == "g") cv <- sample(1:3, nchg, replace = TRUE) else if (v == "h") cv <- sample(1:2, nchg, replace = TRUE) else cv <- round(rnorm(nchg), 2)
    if (inc && !(v %in% c("g", "h"))) cv <- round(rnorm(nchg, 0, 0.5), 2)
    chl[[v]] <- data.frame(time = ct, node = cn, value = cv, stringsAsFactors = FALSE)
  }
  list(lab = lab, ev = ev, nodes = nodes, chl = chl, inc = inc, directed = directed)
}

fitgf <- function(cs, form, sub) {
  nodes <- defineNodes(cs$nodes)
  assign("ev", cs$ev, globalenv())
  for (v in names(cs$chl)) {
    d <- cs$chl[[v]]
    if (cs$inc) names(d)[3] <- "increment" else names(d)[3] <- "replace"
    nm <- paste0("chg_", v)
    assign(nm, d, globalenv())
    nodes <- eval(substitute(linkEvents(nodes, changeEvents = CH, attribute = V), list(CH = as.name(nm), V = v)))
  }
  assign("nodes", nodes, globalenv())
  net <- defineNetwork(nodes = nodes, directed = cs$directed)
  net <- linkEvents(net, changeEvent = ev, nodes = nodes)
  assign("net", net, globalenv())
  dep <- defineDependentEvents(events = ev, nodes = nodes, defaultNetwork = net)
  assign("dep", dep, globalenv())
  m <- suppressWarnings(estimate(as.formula(paste("dep ~", form)), model = "DyNAM", subModel = sub,
          estimationInit = list(maxIterations = 200, initialDamping = 10, maxScoreStopCriterion = 1e-9)))
  list(b = coef(m), se = m$standardErrors, ll = as.numeric(m$logLikelihood))
}

# two-mode: n1 people send to n2 organisations
mktwo <- function(seed, n1, n2, N) {
  set.seed(seed)
  pl <- paste0("P", 1:n1); ol <- paste0("O", 1:n2)
  snd <- sample(1:n1, N, replace = TRUE); rcv <- sample(1:n2, N, replace = TRUE)
  ev <- data.frame(time = round(cumsum(runif(N, 0.3, 3)), 2), sender = pl[snd], receiver = ol[rcv], increment = 1, stringsAsFactors = FALSE)
  p <- data.frame(label = pl, present = TRUE, x = round(rnorm(n1), 2), y = round(runif(n1, 0, 2), 2), stringsAsFactors = FALSE)
  o <- data.frame(label = ol, present = TRUE, x = round(rnorm(n2), 2), y = round(runif(n2, 0, 2), 2), stringsAsFactors = FALSE)
  list(ev = ev, p = p, o = o, n1 = n1)
}
fittwo <- function(cs, form, sub) {
  nodes <- defineNodes(cs$p); nodes2 <- defineNodes(cs$o)
  assign("nodes", nodes, globalenv()); assign("nodes2", nodes2, globalenv())
  assign("ev", cs$ev, globalenv())
  net <- defineNetwork(nodes = nodes, nodes2 = nodes2, directed = TRUE)
  net <- linkEvents(x = net, changeEvent = ev, nodes = nodes, nodes2 = nodes2)
  assign("net", net, globalenv())
  dep <- defineDependentEvents(events = ev, nodes = nodes, nodes2 = nodes2, defaultNetwork = net)
  assign("dep", dep, globalenv())
  m <- suppressWarnings(estimate(as.formula(paste("dep ~", form)), model = "DyNAM", subModel = sub,
          estimationInit = list(maxIterations = 200, initialDamping = 10, maxScoreStopCriterion = 1e-9)))
  list(b = coef(m), se = m$standardErrors, ll = as.numeric(m$logLikelihood))
}

cases <- list(
  list(id = "m01", seed = 31, n = 12, N = 160, sub = "choice", opts = "inertia same(g h) alter(x y)",
       form = "inertia(net) + same(nodes$g) + alter(nodes$x) + same(nodes$h) + alter(nodes$y)"),
  list(id = "m02", seed = 32, n = 12, N = 160, sub = "choice", opts = "inertia diff(x z) sim(y)",
       form = "inertia(net) + diff(nodes$x) + sim(nodes$y) + diff(nodes$z)"),
  list(id = "m03", seed = 33, n = 12, N = 160, sub = "choice", opts = "inertia indeg tertius(x y z)",
       form = "inertia(net) + indeg(net) + tertius(net, nodes$x) + tertius(net, nodes$y) + tertius(net, nodes$z)"),
  list(id = "m04", seed = 34, n = 12, N = 160, sub = "rate", opts = "indeg ego(x y) tertius(x z)",
       form = "indeg(net) + ego(nodes$x) + tertius(net, nodes$x) + ego(nodes$y) + tertius(net, nodes$z)"),
  list(id = "m05", seed = 35, n = 12, N = 160, sub = "rate", opts = "indeg ego(x y z) intercept",
       form = "1 + indeg(net) + ego(nodes$x) + ego(nodes$y) + ego(nodes$z)"),
  list(id = "m06", seed = 36, n = 12, N = 120, sub = "choice_coordination", directed = FALSE, opts = "inertia same(g h) alter(x y) sim(x y)",
       form = "inertia(net) + same(nodes$g) + sim(nodes$x) + alter(nodes$x) + same(nodes$h) + sim(nodes$y) + alter(nodes$y)"),
  list(id = "m07", seed = 37, n = 12, N = 160, sub = "choice", chg = c("x", "y", "g", "h"), nchg = 30, opts = "inertia same(g h) alter(x y)",
       form = "inertia(net) + same(nodes$g) + alter(nodes$x) + same(nodes$h) + alter(nodes$y)"),
  list(id = "m08", seed = 38, n = 12, N = 160, sub = "rate", chg = "x", inc = TRUE, nchg = 30, opts = "indeg ego(x y)",
       form = "indeg(net) + ego(nodes$x) + ego(nodes$y)"),
  list(id = "m09", seed = 39, n = 12, N = 160, sub = "rate", chg = c("x", "y"), nchg = 30, opts = "indeg ego(x y) intercept",
       form = "1 + indeg(net) + ego(nodes$x) + ego(nodes$y)"),
  list(id = "m10", seed = 40, n = 12, N = 160, sub = "choice", opts = "inertia tertius(x y) tertiusagg(sum)",
       form = "inertia(net) + tertius(net, nodes$x, aggregateFun = sum) + tertius(net, nodes$y, aggregateFun = sum)"),
  list(id = "m12", seed = 42, n = 12, N = 160, sub = "choice", chg = c("x", "y"), nchg = 30, opts = "inertia alter(x y) egoalterint(x y)",
       form = "inertia(net) + alter(nodes$x) + egoAlterInt(nodes$x, nodes$y) + alter(nodes$y)"),
  list(id = "m13", seed = 43, n = 12, N = 160, sub = "choice", opts = "inertiawindow(8) recip same(g h) sim(x y)",
       form = "inertia(net, window = 8) + recip(net) + same(nodes$g) + sim(nodes$x) + same(nodes$h) + sim(nodes$y)"),
  list(id = "m14", seed = 44, n = 12, N = 160, sub = "choice_coordination", directed = FALSE, chg = c("x", "y"), nchg = 30, opts = "inertia alter(x y) tertius(x y)",
       form = "inertia(net) + alter(nodes$x) + tertius(net, nodes$x) + alter(nodes$y) + tertius(net, nodes$y)"),
  list(id = "m15", seed = 45, n = 12, N = 160, sub = "choice", chg = c("x", "y"), nchg = 30, opts = "inertia diff(g x) alter(y x)",
       form = "inertia(net) + diff(nodes$g) + alter(nodes$y) + diff(nodes$x) + alter(nodes$x)"),
  list(id = "m16", seed = 46, n = 12, N = 160, sub = "rate", chg = c("x", "y", "z"), nchg = 30, opts = "indeg ego(y x) tertius(x z)",
       form = "indeg(net) + ego(nodes$y) + tertius(net, nodes$x) + ego(nodes$x) + tertius(net, nodes$z)"),
  list(id = "m17", seed = 47, n = 12, N = 160, sub = "choice", chg = "x", nchg = 30, opts = "inertia alter(x y) tertius(x) tertiuswindow(6)",
       form = "inertia(net) + alter(nodes$x) + tertius(net, nodes$x, window = 6) + alter(nodes$y)")
)

res <- NULL; cdf <- NULL
for (cc in cases) {
  cs <- mkcase(cc$seed, cc$n, cc$N, if (is.null(cc$chg)) character(0) else cc$chg, inc = isTRUE(cc$inc),
               directed = !isFALSE(cc$directed), nchg = if (is.null(cc$nchg)) 15 else cc$nchg)
  f <- tryCatch(fitgf(cs, cc$form, cc$sub), error = function(e) { cat(cc$id, "SKIPPED", conditionMessage(e), "\n"); NULL })
  if (is.null(f) || any(!is.finite(f$se))) { cat(cc$id, "SKIPPED (unstable)\n"); next }
  write.csv(cs$ev[, c("time", "sender", "receiver")], file.path(out, paste0("events_", cc$id, ".csv")), row.names = FALSE)
  write.csv(cs$nodes[, c("label", "x", "y", "z", "g", "h")], file.path(out, paste0("nodes_", cc$id, ".csv")), row.names = FALSE)
  for (v in names(cs$chl)) write.csv(cs$chl[[v]], file.path(out, paste0("changes_", v, "_", cc$id, ".csv")), row.names = FALSE)
  cat(cc$id, ":", paste(sprintf("%.8f", c(f$b, f$ll)), collapse = " "), "\n")
  res <- rbind(res, data.frame(case = cc$id, term = c(names(f$b), "ll"), estimate = c(f$b, f$ll), se = c(f$se, NA)))
  cdf <- rbind(cdf, data.frame(id = cc$id, sub = cc$sub, opts = cc$opts, directed = as.integer(!isFALSE(cc$directed)),
    inc = as.integer(isTRUE(cc$inc)), tolb = if (cc$sub == "choice_coordination") 1e-5 else 1e-6,
    tolse = if (cc$sub == "choice_coordination") 0.1 else 1e-6, twomode = 0, n1 = 0))
}

tcases <- list(
  list(id = "t01", seed = 51, n1 = 7, n2 = 5, N = 120, sub = "choice", opts = "inertia alter(x y)",
       form = "inertia(net) + alter(nodes2$x, isTwoMode = TRUE) + alter(nodes2$y, isTwoMode = TRUE)"),
  list(id = "t02", seed = 52, n1 = 7, n2 = 5, N = 120, sub = "rate", opts = "outdeg ego(x y)",
       form = "outdeg(net) + ego(nodes$x, isTwoMode = TRUE) + ego(nodes$y, isTwoMode = TRUE)"),
  list(id = "t03", seed = 53, n1 = 7, n2 = 5, N = 120, sub = "rate", opts = "outdeg ego(x y) intercept",
       form = "1 + outdeg(net) + ego(nodes$x, isTwoMode = TRUE) + ego(nodes$y, isTwoMode = TRUE)"))
for (cc in tcases) {
  cs <- mktwo(cc$seed, cc$n1, cc$n2, cc$N)
  f <- tryCatch(fittwo(cs, cc$form, cc$sub), error = function(e) { cat(cc$id, "SKIPPED", conditionMessage(e), "\n"); NULL })
  if (is.null(f) || any(!is.finite(f$se))) { cat(cc$id, "SKIPPED (unstable)\n"); next }
  write.csv(cs$ev[, c("time", "sender", "receiver")], file.path(out, paste0("events_", cc$id, ".csv")), row.names = FALSE)
  nd <- rbind(data.frame(label = cs$p$label, x = cs$p$x, y = cs$p$y), data.frame(label = cs$o$label, x = cs$o$x, y = cs$o$y))
  write.csv(nd, file.path(out, paste0("nodes_", cc$id, ".csv")), row.names = FALSE)
  cat(cc$id, ":", paste(sprintf("%.8f", c(f$b, f$ll)), collapse = " "), "\n")
  res <- rbind(res, data.frame(case = cc$id, term = c(names(f$b), "ll"), estimate = c(f$b, f$ll), se = c(f$se, NA)))
  cdf <- rbind(cdf, data.frame(id = cc$id, sub = cc$sub, opts = cc$opts, directed = 1, inc = 0, tolb = 1e-6, tolse = 1e-6, twomode = 1, n1 = cc$n1))
}
write.csv(res, file.path(out, "results.csv"), row.names = FALSE)
write.csv(cdf, file.path(out, "cases.csv"), row.names = FALSE)
