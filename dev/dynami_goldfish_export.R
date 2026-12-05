# Exports the goldfish DyNAM-i data preparation and the estimates of two models, for cscripts/test_nwdynami_goldfish.do
# usage: Rscript dev/dynami_goldfish_export.R <output directory>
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
f.rate <- dependent.events ~ 1 + intercept(network.interactions, joining = 1) +
  ego(actors$age, joining = 1, subType = "centered") + ego(actors$age, joining = -1, subType = "centered") +
  diff(actors$age, joining = -1, subType = "averaged_sum") + diff(actors$level, joining = -1, subType = "averaged_sum") +
  same(actors$gender, joining = -1, subType = "proportion") + same(actors$group, joining = -1, subType = "proportion") +
  tie(known.before, joining = -1, subType = "proportion") + size(network.interactions, joining = -1, subType = "identity") +
  egopop(network.past, joining = 1, subType = "normalized") + egopop(network.past, joining = -1, subType = "normalized")
f.choice <- dependent.events ~ diff(actors$age, subType = "averaged_sum") + diff(actors$level, subType = "averaged_sum") +
  same(actors$gender, subType = "proportion") + same(actors$group, subType = "proportion") + alter(actors$age, subType = "mean") +
  tie(known.before, subType = "proportion") + size(network.interactions, subType = "identity") + alterpop(network.past, subType = "mean_normalized") +
  inertia(network.past, window = 60, subType = "mean") + inertia(network.past, window = 300, subType = "mean")
er <- estimate(f.rate, model = "DyNAMi", subModel = "rate")
ec <- estimate(f.choice, model = "DyNAMi", subModel = "choice", estimationInit = list(opportunitiesList = opportunities))
write.csv(participants, file.path(out, "participants.csv"), row.names = FALSE)
write.csv(known.before, file.path(out, "known.csv"), row.names = FALSE)
for (nm in c("dependent.events", "exogenous.events", "interaction.updates")) {
  x <- get(nm)
  x$order <- attr(prep[[nm]], "order")
  write.csv(x, file.path(out, paste0(nm, ".csv")), row.names = FALSE)
}
writeLines(sapply(opportunities, paste, collapse = " "), file.path(out, "opp.txt"))
write.csv(data.frame(model = c(rep("rate", length(coef(er))), rep("choice", length(coef(ec)))),
  coef = c(coef(er), coef(ec)), ll = c(rep(er$logLik, length(coef(er))), rep(ec$logLik, length(coef(ec))))), file.path(out, "estimates.csv"), row.names = FALSE)
write.csv(video, file.path(out, "video.csv"), row.names = FALSE)
