args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
lines <- readLines("scripts/run_unified_ridge.R")
eval(parse(text = lines[seq_len(grep("^mode <-", lines)[1] - 1L)]))
warning_log <- list()
estimate <- analyse_cod(dat, 75)$contrasts[
    definition == "Common_biliary_minus_SEER" & state == "cancer" & contrast == "RD_age75"
]
stopifnot(nrow(estimate) == 1L, is.finite(estimate$estimate))
fwrite(estimate, args[1])
