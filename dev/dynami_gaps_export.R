# Exports the goldfish DyNAM-i data preparation and the estimates of several models with the effects dyad (rate), dyadXdiff, dyadXego, sizeXdiff,
# sizeXego (rate and choice) and inertia (rate), for cscripts/test_nwdynami_gaps.do
# usage: Rscript dev/dynami_gaps_export.R <output directory>
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
suppressMessages(library(goldfish))
data("RFID_Validity_Study")
prep <- defineGroups_interaction(video, participants, seed.randomization = 1)
groups <- defineNodes(prep$groups)
participants$label <- as.character(participants$label)
actors <- defineNodes(participants)
interaction.updates <- prep$interaction.updates
dependent.events <- prep$dependent.events
exogenous.events <- prep$exogenous.events
init.network <- diag(x = 1, nrow(actors), nrow(groups))
network.interactions <- defineNetwork(matrix = init.network, nodes = actors, nodes2 = groups, directed = TRUE)
network.interactions <- linkEvents(x = network.interactions, changeEvent = dependent.events, nodes = actors, nodes2 = groups)
network.interactions <- linkEvents(x = network.interactions, changeEvent = exogenous.events, nodes = actors, nodes2 = groups)
network.past <- defineNetwork(nodes = actors, directed = FALSE)
network.past <- linkEvents(x = network.past, changeEvents = interaction.updates, nodes = actors)
dependent.events <- defineDependentEvents(events = dependent.events, nodes = actors, nodes2 = groups, defaultNetwork = network.interactions)
known.before <- as.matrix(known.before)
opportunities <- prep$opportunities
rate <- list(
  r1 = dependent.events ~ 1 + dyad(network.interactions, joining = -1) + dyadXdiff(actors$age, joining = -1) +
    dyadXego(actors$age, joining = -1, subType = "centered"),
  r2 = dependent.events ~ 1 + sizeXdiff(actors$age, joining = -1, subType = "mean") + sizeXego(actors$age, joining = -1, subType = "normalized") +
    size(network.interactions, joining = -1),
  r3 = dependent.events ~ 1 + inertia(network.past, joining = -1, subType = "mean") + inertia(network.past, joining = -1, subType = "proportion", window = 60) +
    ego(actors$age, joining = 1, subType = "centered"),
  r4 = dependent.events ~ 1 + dyadXdiff(actors$level, joining = -1, subType = "max") + dyadXego(actors$age, joining = -1, subType = "identity") +
    sizeXdiff(actors$level, joining = -1, subType = "min") + sizeXego(actors$level, joining = -1, subType = "squared"),
  r5 = dependent.events ~ 1 + dyadXdiff(actors$age, joining = -1, subType = "min") + sizeXdiff(actors$age, joining = -1, subType = "mean") +
    sizeXdiff(actors$level, joining = -1, subType = "max") + inertia(network.past, joining = -1, subType = "count") +
    inertia(network.past, joining = -1, subType = "presence"),
  r6 = dependent.events ~ 1 + dyadXego(actors$level, joining = -1, subType = "squared") + sizeXego(actors$age, joining = -1, subType = "centered") +
    sizeXdiff(actors$age, joining = -1, subType = "averaged_sum") + dyad(network.interactions, joining = -1),
  r7 = dependent.events ~ 1 + egopop(network.past, joining = 1, subType = "normalized", window = 60) +
    alterpop(network.past, joining = -1, subType = "mean", window = 120) + egodeg(network.past, joining = -1, subType = "identity", window = 60)
)
choice <- list(
  c1 = dependent.events ~ dyadXdiff(actors$age) + dyadXego(actors$age, subType = "centered") + size(network.interactions),
  c2 = dependent.events ~ sizeXdiff(actors$age, subType = "mean") + sizeXego(actors$age, subType = "normalized") + same(actors$gender),
  c3 = dependent.events ~ dyadXdiff(actors$level, subType = "max") + dyadXego(actors$age, subType = "identity") +
    sizeXdiff(actors$level, subType = "min") + sizeXego(actors$level, subType = "squared"),
  c4 = dependent.events ~ dyadXdiff(actors$age, subType = "min") + sizeXdiff(actors$age, subType = "mean") + sizeXdiff(actors$level, subType = "max") +
    dyadXego(actors$level, subType = "squared") + sizeXego(actors$age, subType = "centered"),
  c5 = dependent.events ~ sizeXdiff(actors$age) + dyadXego(actors$age, subType = "normalized") + dyad(network.interactions) + diff(actors$age)
)
res <- NULL
for (nm in names(rate)) {
  e <- tryCatch(estimate(rate[[nm]], model = "DyNAMi", subModel = "rate"), error = function(z) {message("FAILED ", nm, ": ", conditionMessage(z)); NULL})
  if (is.null(e)) next
  res <- rbind(res, data.frame(model = nm, k = seq_along(coef(e)), coef = coef(e), se = e$standardErrors, ll = e$logLik))
}
for (nm in names(choice)) {
  e <- tryCatch(estimate(choice[[nm]], model = "DyNAMi", subModel = "choice", estimationInit = list(opportunitiesList = opportunities)), error = function(z) {message("FAILED ", nm, ": ", conditionMessage(z)); NULL})
  if (is.null(e)) next
  res <- rbind(res, data.frame(model = nm, k = seq_along(coef(e)), coef = coef(e), se = e$standardErrors, ll = e$logLik))
}
write.csv(res, file.path(out, "gaps.csv"), row.names = FALSE)
write.csv(participants, file.path(out, "participants.csv"), row.names = FALSE)
write.csv(known.before, file.path(out, "known.csv"), row.names = FALSE)
for (nm in c("dependent.events", "exogenous.events", "interaction.updates")) {
  x <- get(nm)
  x$order <- attr(prep[[nm]], "order")
  write.csv(x, file.path(out, paste0(nm, ".csv")), row.names = FALSE)
}
writeLines(sapply(opportunities, paste, collapse = " "), file.path(out, "opp.txt"))
