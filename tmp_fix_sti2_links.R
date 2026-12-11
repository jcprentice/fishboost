# Looking at sim-test-inf2 and seeing if any link parameters need fixing

{
    library(data.table)
    library(stringr)
    library(purrr)
}

dataset <- "sim-test-inf2"

files <- list.files(str_glue("datasets/{dataset}/results"),
                    full.names = TRUE) |>
    # str_subset("scen-[1-6]-") |>
    str_sort(numeric = TRUE)
files

# to_remove <- setdiff(names(x$params), names(params)) |> str_subset("tmax", negate = TRUE)
to_remove <- c("sim_link_traits", "sim_link_trial", "sim_link_donor", "sim_link_txd",  "sim_link_weight", "sim_link_shapes", "link_traits", "link_trial",  "link_donor", "link_txd", "link_weight", "link_shapes", "trial_fe",  "donor_fe", "txd_fe", "sim_trial_fe", "sim_donor_fe", "sim_txd_fe",  "weight_fe", "sim_weight_fe", "anneal", "anneal_power")


walk(files, \(f) {
    x <- readRDS(f)
    x$params$IEs <- "sittt"
    x$params$FEs <- list(trial = "_ittt",
                         donor = "_ittt",
                         txd = "_ittt",
                         weight = "sittt")
    x$params[to_remove] <- NULL
    saveRDS(x, f)
})

readRDS(files[[61]])$params[c("IEs", "FEs")] |> dput()
