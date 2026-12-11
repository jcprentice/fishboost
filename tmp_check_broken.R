{
    library(data.table)
    library(stringr)
    library(purrr)
}

files <- list.files("datasets",
                    full.names = TRUE,
                    recursive = TRUE) |>
    str_subset("summary") |>
    str_sort(numeric = TRUE)

broken <- map_chr(files, \(f) {
    x <- readRDS(f)$popn
    if (x$id[[1]] == 0) f else "fine"
}) |>
    str_subset("fine", negate = TRUE)

print(broken)

walk(broken, \(f) {
    fs <- str_split_1(f, "/")

    # 1        2       3    4            5
    # datasets/dataset/data/scen-x-y-out/summary-xyz.rds

    params <- list(
        dataset = fs[[2]],
        name = str_remove(fs[[4]], "-out"),
        bici_cmd = str_extract(fs[[5]], "_(.*)\\.rds", 1)
    )

    flatten_bici_states(params)
})
