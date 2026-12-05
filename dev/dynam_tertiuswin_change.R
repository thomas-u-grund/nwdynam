# dynam_tertiuswin_change.R <outdir>: goldfish estimates of a rate model with intercept and a windowed tertius whose variable changes (12 random logs)
suppressMessages(library(goldfish))

# ---- one random log. kind: "one" (directed), "und" (undirected), "two" (two-mode: n1 senders, n2 receivers)
mkcase <- function(seed, n = 8, N = 60, kind = "one", n1 = 6, n2 = 5, weights = FALSE, inttime = FALSE, ties = TRUE,
                   chg = character(0), nchg = 15, inc = FALSE, opp = FALSE, oppsize = 0.6, canon = FALSE) {
  set.seed(seed)
  if (kind == "two") {
    l1 <- paste0("P", 1:n1); l2 <- paste0("O", 1:n2); lab <- c(l1, l2); n <- n1 + n2
  } else { lab <- paste0("A", 1:n); l1 <- lab; l2 <- lab }
  snd <- character(N); rcv <- character(N)
  for (k in 1:N) {
    if (kind == "two") { snd[k] <- sample(l1, 1); rcv[k] <- sample(l2, 1) }
    else { s <- sample(lab, 1); snd[k] <- s; rcv[k] <- sample(setdiff(lab, s), 1) }
  }
  for (k in seq(5, N, by = 4)) { snd[k] <- snd[k - 3]; rcv[k] <- rcv[k - 3] }   # repetitions
  if (inttime) { tm <- cumsum(sample(0:3, N, TRUE, prob = c(.15, .35, .3, .2))); tm <- tm + 1 }
  else {
    tm <- round(cumsum(runif(N, 0.3, 3)) * 4) / 4   # multiples of 0.25: the event times of the core are float, so only such times are exact
    if (ties) for (k in seq(7, N, by = 9)) tm[k] <- tm[k - 1]
  }
  tm <- sort(tm)
  val <- if (weights) sample(1:3, N, TRUE, prob = c(.6, .25, .15)) else rep(1, N)
  if (kind == "und" && canon) { # undirected, every pair in one orientation only (lower index sends)
    sw <- match(snd, lab) > match(rcv, lab); tmp <- snd[sw]; snd[sw] <- rcv[sw]; rcv[sw] <- tmp
  }
  if (kind == "und") { # undirected: orientation arbitrary unless canon
    ev <- data.frame(time = tm, sender = snd, receiver = rcv, increment = val, stringsAsFactors = FALSE)
  } else ev <- data.frame(time = tm, sender = snd, receiver = rcv, increment = val, stringsAsFactors = FALSE)
  nodes <- data.frame(label = lab, present = TRUE, x = round(rnorm(n), 2), y = round(runif(n, 0, 2), 2),
                      g = sample(1:3, n, replace = TRUE), stringsAsFactors = FALSE)
  chl <- list()
  for (v in chg) {
    ct <- sort(round(runif(nchg, min(tm) - 2, max(tm) + 2) * 4) / 4)
    ct[2:4] <- tm[c(3, 10, 20)]; ct[5:6] <- tm[15]; ct <- sort(ct)
    pool <- lab
    cn <- sample(pool, nchg, replace = TRUE)
    if (v == "g") cv <- sample(1:3, nchg, replace = TRUE) else cv <- round(rnorm(nchg), 2)
    if (inc && v != "g") cv <- round(rnorm(nchg, 0, 0.5), 2)
    chl[[v]] <- data.frame(time = ct, node = cn, value = cv, stringsAsFactors = FALSE)
  }
  oppdf <- NULL
  if (opp) {
    rows <- list()
    for (k in 1:N) {
      cand <- if (kind == "two") match(l2, lab) else setdiff(seq_len(n), match(snd[k], lab))
      rr <- match(rcv[k], lab)
      av <- unique(c(rr, cand[runif(length(cand)) < oppsize]))
      rows[[k]] <- data.frame(event = k, actor = av)
    }
    oppdf <- do.call(rbind, rows)
  }
  list(lab = lab, l1 = l1, l2 = l2, n1 = n1, n2 = n2, kind = kind, ev = ev, nodes = nodes, chl = chl, inc = inc, opp = oppdf)
}

# ---- fit in goldfish. form: formula with objects net, nd (one-mode nodes) or nd1, nd2 (two-mode), dep is the dependent object
fitgf <- function(cs, form, sub, intercept = FALSE) {
  ev <- cs$ev
  assign("ev", ev, globalenv())
  mkn <- function(df, labs, extra = NULL) {
    d <- df[df$label %in% labs, ]
    nd <- defineNodes(d)
    for (v in names(cs$chl)) {
      ch <- cs$chl[[v]]; ch <- ch[ch$node %in% labs, ]
      if (nrow(ch) == 0) next
      names(ch)[3] <- if (cs$inc) "increment" else "replace"
      nm <- paste0("chg_", v, "_", labs[1])
      assign(nm, ch, globalenv())
      nd <- eval(substitute(linkEvents(nd, changeEvents = CH, attribute = V), list(CH = as.name(nm), V = v)))
    }
    nd
  }
  if (cs$kind == "two") {
    nd1 <- mkn(cs$nodes, cs$l1); nd2 <- mkn(cs$nodes, cs$l2)
    assign("nd1", nd1, globalenv()); assign("nd2", nd2, globalenv())
    net <- defineNetwork(nodes = nd1, nodes2 = nd2, directed = TRUE)
    net <- linkEvents(net, changeEvent = ev, nodes = nd1, nodes2 = nd2)
    dep <- defineDependentEvents(events = ev, nodes = nd1, nodes2 = nd2, defaultNetwork = net)
  } else {
    nd <- mkn(cs$nodes, cs$lab)
    assign("nd", nd, globalenv())
    net <- defineNetwork(nodes = nd, directed = (cs$kind == "one"))
    net <- linkEvents(net, changeEvent = ev, nodes = nd)
    dep <- defineDependentEvents(events = ev, nodes = nd, defaultNetwork = net)
  }
  assign("net", net, globalenv()); assign("dep", dep, globalenv())
  ei <- list(maxIterations = 200, initialDamping = 10, maxScoreStopCriterion = 1e-9)
  if (!is.null(cs$opp)) {
    # opportunities: a list with, for every event (in order), the available actors (indices)
    ol <- split(cs$opp$actor, cs$opp$event)
    ol <- lapply(1:nrow(ev), function(k) as.numeric(ol[[as.character(k)]]))
    ei$opportunitiesList <- ol
  }
  m <- suppressWarnings(estimate(as.formula(paste("dep ~", form), env = globalenv()), model = "DyNAM", subModel = sub, estimationInit = ei))
  list(b = coef(m), se = m$standardErrors, ll = as.numeric(m$logLikelihood))
}


out <- commandArgs(TRUE)[1]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
rows <- list()
for (k in 1:12) {
  cs <- mkcase(seed = 100 + k, n = 7, N = 60, chg = "x", nchg = 12)
  f <- tryCatch(fitgf(cs, "1 + tertius(net, nd$x, window = 6)", "rate"), error = function(e) NULL)
  if (is.null(f)) next
  id <- sprintf("w%02d", k)
  write.csv(cs$ev[, c("time","sender","receiver","increment")], file.path(out, paste0("events_", id, ".csv")), row.names = FALSE)
  write.csv(cs$nodes[, c("label","x","y","g")], file.path(out, paste0("nodes_", id, ".csv")), row.names = FALSE)
  write.csv(cs$chl[["x"]], file.path(out, paste0("changes_x_", id, ".csv")), row.names = FALSE)
  rows[[length(rows)+1]] <- data.frame(id = id, term = c(names(f$b), "ll"), est = c(f$b, f$ll))
  cat(id, paste(sprintf("%.8f", c(f$b, f$ll)), collapse = " "), "\n")
}
write.csv(do.call(rbind, rows), file.path(out, "results.csv"), row.names = FALSE)
