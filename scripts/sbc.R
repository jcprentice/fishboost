{
    library(data.table)
    library(purrr)
    library(stringr)
    library(xtable)

    safe_source("rename_pars.R")
}

# Simulation-Based Calibration

sbc <- function(dataset = "sim-test-inf1", scen = 2) {
    if (FALSE) {
        dataset <- "sim-test-inf1"; scen <- 2
        dataset <- "sim-test-inf2"; scen <- 2
    }

    {
        base_dir <- str_glue("datasets/{dataset}")
        data_dir <- str_glue("{base_dir}/data")
        res_dir  <- str_glue("{base_dir}/results")
    }

    res_files <- list.files(res_dir,
                            full.names = TRUE) |>
        str_subset(str_glue("scen-{scen}-")) |>
        str_sort(numeric = TRUE)

    x <- res_files |>
        map(readRDS) |>
        map("parameter_estimates") |>
        rbindlist(idcol = "id") |>
        _[!str_starts(parameter, "G_"),
          .(id, parameter, true_val, mean, median, sd, hdi95min, hdi95max)]

    true_vals <- x[id == first(id) & !is.na(true_val), .(parameter, true_val)]

    inv_var <- function(a, b) {
        c1 <- (b^2 - a^2) / (2 * log(b / a))
        c2 <- ((b - a) / log(b / a))^2
        c1 - c2
    }

    {
        priors <- readRDS(res_files[[1]])$params$priors
        priors <- priors[parameter %in% x[, unique(parameter)]]
        priors[type == "uniform", prior_var := (val2 - val1)^2 / 12]
        priors[type == "inverse", prior_var := inv_var(val1, val2), .I]
        priors[str_starts(parameter, "cov_"), prior_var := 4 * (1 - 2 / pi)]
        priors[str_starts(parameter, "r_"), prior_var := 1 / (2 * 1.2 + 1)]
    }


    if (FALSE) {
        tc_files <- list.files(data_dir,
                               full.names = TRUE,
                               recursive = TRUE) |>
            str_subset(str_glue("scen-{scen}-.*trace_combine")) |>
            str_sort(numeric = TRUE)

        tc <- tc_files |>
            map(fread) |>
            rbindlist(idcol = "id") |>
            _[, str_subset(names(.SD), "^G_") := NULL]

        params <- intersect(param_order, priors$parameter)
        out <- map(params, \(par) {
            tv <- priors[parameter == par, true_val]
            out <- tc[, mean(get(par) - tv), id][, .(id, rank = sort(V1))]
            ggplot(out) +
                aes(x = id, y = rank) +
                # stat_ecdf() +
                geom_point() +
                geom_smooth(method = "lm",
                            se = FALSE) +
                labs(x = "ID",
                     y = "Rank",
                     title = pretty_names(par)) +
                theme_bw()
        }) |> setNames(params)
        plot_grid(plotlist = out)
    }


    x[, Param := pretty_names(parameter)]

    x1 <- merge(x, priors[, .(parameter, prior_var)], by = "parameter", all.x = TRUE)

    # Put parameters back into correct order after merge
    x1[, tmp := match(parameter, param_order)]
    setorder(x1, tmp)
    x1[, tmp := NULL]

    # Nudge the HDI down by 1% to capture 0 when true_val = 0
    x1[true_val == 0, hdi95min := hdi95min - (hdi95max - hdi95min) / 100]

    pb <- x1[!is.na(true_val),
             .(coverage    = between(true_val, hdi95min, hdi95max),
               rel_bias    = (median - true_val) / sd,
               contraction = 1 - sd^2 / prior_var),
             .(parameter, Param)]

    pbm <- pb[, .SD |> map(mean) |> map(round, 2), .(parameter, Param)]

    pbm
}


if (FALSE) {
    out <- sbc("sim-test-inf1", 1)
    out <- sbc("sim-test-inf1", 2)
    out <- map(1:8, \(i) sbc("sim-test-inf2", i)) |>
        rbindlist(idcol = "scen")

    out[, `:=`(scen = str_c("s", scen),
               Param := NULL)]

    out2 <- out |>
        melt(id.vars = c("scen", "parameter"),
             variable.factor = FALSE) |>
        dcast(... ~ scen, measure.var = "value")

    par_order <- out[, unique(parameter)]
    out2[, rank := match(parameter, par_order)]
    setorder(out2, rank)
    out2[, rank := NULL]
    out2[, variable := fcase(variable == "coverage", "Coverage",
                             variable == "rel_bias", "Rel. Bias",
                             variable == "contraction", "Contraction")]


    xout <- xtable(out2,
                   align = c("r", "l", "l", rep("S", ncol(out2) - 2)))
    align(xout) <- align(xout) |> str_replace("r", "S")
    print(xout,
          comment = FALSE,
          include.rownames = FALSE,
          booktabs = TRUE,
          hline.after = c(-1, 0, 9, 18, 27, 36, 45, 63, nrow(out2)))
}

if (FALSE) {
    ggplot(pb) +
        aes(x = z_score, y = contraction) +
        geom_point() +
        geom_vline(xintercept = 0,
                   linetype = "dashed") +
        facet_wrap(. ~ Param) +
        theme_bw()
}
