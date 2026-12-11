{
    library(stringr)
    library(purrr)
    source("flatten_bici_states.R")
}

datasets <- c("sim-n-inf", "sim-test-inf1", "sim-test-inf2")

walk(datasets, \(dataset) {
    names <- list.files(str_glue("datasets/{dataset}/data"), "bici") |>
        str_remove("\\.bici") |>
        str_sort(numeric = TRUE)

    walk(names, \(name) {
        params <- list(dataset = dataset,
                       name = name,
                       bici_cmd = "inf")
        try(flatten_bici_states(params))
    })
})
