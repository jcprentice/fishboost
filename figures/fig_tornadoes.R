{
    library(data.table)
    library(purrr)
    library(stringr)
    library(HDInterval)
    library(ggplot2)
    library(ggtext)
    library(ggeasy)
    library(cowplot)

    safe_source("rename_pars.R",
                "figures/theme_natcom.R",
                "scripts/sbc.R")
}

fig_tornadoes <- function(dataset = "sim-test-inf1",
                          scen = 1,
                          split_plots = TRUE) {
    if (FALSE) {
        dataset <- "sim-test-inf1"
        scen <- 2
        split_plots <- TRUE
    }

    message(str_glue("Generating tornado plots for {dataset} / s{scen} ..."))

    # Directories and list of files to scan
    {
        base_dir <-str_glue("datasets/{dataset}")
        data_dir <- str_glue("{base_dir}/data")
        res_dir  <- str_glue("{base_dir}/results")
    }

    res_files <- list.files(res_dir,
                            full.names = TRUE) |>
        str_subset(str_glue("scen-{scen}-")) |>
        str_sort(numeric = TRUE)

    nres <- length(res_files)
    if (nres == 0) {
        message(str_glue("No results files available for Scenario {scen}!"))
        return(NULL)
    }
    message(str_glue("Found {nres} results file{s}",
                     s = if (nres != 1) "s" else ""))

    params <- readRDS(res_files[[1]])$params

    # Get list of parameters ----

    pars <- readRDS(res_files[[1]])$parameter_estimates$parameter |>
        str_subset("^G", negate = TRUE)

    # May need to rename weights if only 1 trial
    trials <- str_extract(pars, "beta_Tr(.)", 1) |>
        discard(is.na) |> unique() |> as.integer() |> sort()

    # Combine trace files into X ----

    trace_files <- list.files(data_dir,
                              full.names = TRUE,
                              recursive = TRUE) |>
        str_subset(str_glue("scen-{scen}-.*trace_combine")) |>
        str_sort(numeric = TRUE)

    if (is_empty(trace_files)) {
        message(str_glue("No trace files available for Scenario {scen}!"))
        return(NULL)
    }

    X <- map(trace_files, \(f) {
        if (FALSE) {
            f <- trace_files[[1]]
        }
        tmp <- fread(f)[, .SD, .SDcols = !patterns("state|^G")]

        tmpx = data.table(parameter = names(tmp),
                          mean   = tmp[, map(.SD, mean)]   |> unlist(),
                          median = tmp[, map(.SD, median)] |> unlist(),
                          sd     = tmp[, map(.SD, sd)]     |> unlist())

        # 95% Highest Density Posterior Interval
        HDIs <- tmp[, map(.SD, hdi, credMass = 0.95)]
        tmpx[, `:=`(hdi_min = HDIs[1] |> unlist(),
                    hdi_max = HDIs[2] |> unlist())]
        tmpx
    }) |>
        rbindlist() |>
        setorder(parameter, median)

    X[, id := seq_len(.N), parameter]

    # Get true and posterior means ----

    Xtab <- data.table(parameter = pars, xmin = NA_real_, xmax = NA_real_,
                       true_val = NA_real_, est_val = NA_real_,
                       hdi1 = NA_real_, hdi2 = NA_real_)

    iwalk(pars, \(par, i) {
        # html_par <- str_remove_all(par, "_Tr.*")
        X_mu <- X[parameter == par, mean(mean)]
        X_hdi <-  X[parameter == par, hdi(mean)][c("lower", "upper")] |> unname()
        if (par %in% params$priors$parameter) {
            set(Xtab, i, c("xmin", "xmax", "true_val", "est_val", "hdi1", "hdi2"),
                c(params$priors[parameter == par, .(val1, val2, true_val)], X_mu, X_hdi))
        } else {
            set(Xtab, i, c("est_val", "hdi1", "hdi2"),
                as.list(c(X_mu, X_hdi)))
        }
    })

    checks <- sbc(dataset, scen)

    rename_weights <- function(x) {
        str_replace(x, "weight_", str_c("weight", trials, "_"))
    }

    if (length(trials == 1)) {
        pars <- rename_weights(pars)
        X[, parameter := rename_weights(parameter)]
        Xtab[, parameter := rename_weights(parameter)]
        checks[, parameter := rename_weights(parameter)]
    }

    # Set X-axis limits ----
    Xtab[str_starts(parameter, "cov_"), `:=`(xmin = 0, xmax = pmax(1, xmax))]
    Xtab[str_starts(parameter, "r_"), `:=`(xmin = -1, xmax = 1)]
    Xtab[str_detect(parameter, "beta|[LDR]P|shape"), xmin := 0]

    # print(Xtab)

    # Prevent drawing green "true" line if using experimental data
    if (str_detect(dataset, "fb")) Xtab[, true_val := NA_real_]

    # Make these nice to read when plotted
    html_pars <- setNames(html_names(pars), pars)

    l2p <- 1 / ggplot2::.pt

    # Plot parameters ----

    plts <- map(pars, \(par) {
        if (FALSE) {
            par <- pars[[1]]
        }
        html_par <- html_pars[[par]]
        x1 <- Xtab[parameter == par, .SD, .SDcols = -1] |> unlist()
        Xpar = X[parameter == par]

        check <- checks[parameter == par,
                        str_glue("Coverage = {x}, Relative Bias = {y}, Contraction = {z}",
                                 x = coverage, y = rel_bias, z = contraction)]

        ggplot(data = Xpar) +
            geom_segment(aes(x = hdi_min, xend = hdi_max, y = id, yend = id,
                             colour = par)) +
            geom_point(aes(x = mean, y = id),
                       colour = "red", size = 1 * l2p) +
            geom_vline(xintercept = x1[c("true_val", "est_val", "hdi1", "hdi2")],
                       colour = c("green", "blue", "blue", "blue"),
                       linewidth = c(1, 1, 0.5, 0.5) * l2p,
                       linetype = c("solid", "solid", "dashed", "dashed")) +
            # geom_label(aes(x, y, label = s),
            #            hjust = "inward", vjust = "inward",
            #            size = 2, family = "sans",
            #            data = check) +
            scale_x_continuous(limits = ~ range(.x, 0, x1[c("true_val", "xmin", "xmax")])) +
            labs(x = "Value",
                 y = NULL,
                 title = html_par,
                 subtitle = check) +
            theme_natcom() +
            easy_remove_y_axis()
    }) |>
        setNames(pars)

    if (split_plots) {
        cov_plts <-  c(
            "cov_G_ss", "cov_G_ii", "cov_G_tt",
            "r_G_si",   "r_G_st",   "r_G_it",
            "cov_E_ss", "cov_E_ii", "cov_E_tt",
            "r_E_si",   "r_E_st",   "r_E_it"
        )
        non_cov_plts <- if (identical(trials, 1L)) {
            c("LP_Tr1,Don", "DP_Tr1,Don", "RP_Tr1,Don",
              "LP_Tr1,Rec", "DP_Tr1,Rec", "RP_Tr1,Rec",
              "weight1_s",  "weight1_i",  "weight1_t",
              "beta_Tr1",   "infrat",     "sigma")
        } else if (identical(trials, 2L)) {
            c("LP_Tr2,Don", "DP_Tr2,Don", "RP_Tr2,Don",
              "LP_Tr2,Rec", "DP_Tr2,Rec", "RP_Tr2,Rec",
              "weight2_s",  "weight2_i",  "weight2_t",
              "beta_Tr2",   "infrat",     "sigma")
        } else {
            c("LP_Tr1,Don", "DP_Tr1,Don", "RP_Tr1,Don",
              "LP_Tr1,Rec", "DP_Tr1,Rec", "RP_Tr1,Rec",
              "LP_Tr2,Don", "DP_Tr2,Don", "RP_Tr2,Don",
              "LP_Tr2,Rec", "DP_Tr2,Rec", "RP_Tr2,Rec",
              "weight1_s",  "weight1_i",  "weight1_t",
              "weight2_s",  "weight2_i",  "weight2_t",
              "beta_Tr1",   "beta_Tr2" ,  "infrat",
              "sigma")
        }
        cov_plts <- intersect(cov_plts, pars)
        plt1 <- plot_grid(plotlist = plts[intersect(cov_plts, pars)],
                          ncol = 3, align = "hv")
        plt1
        non_cov_plts <- intersect(non_cov_plts, pars)
        plt2 <- plot_grid(plotlist = plts[intersect(non_cov_plts, pars)],
                          ncol = 3, align = "hv")
        plt2

        ht1 <- 17
        ht2 <- if (length(trials) == 1) 17 / 2 else 17

        plt1_str <- str_glue("gfx/{dataset}-s{scen}-tornados-cov")
        ggsave(str_glue(plt1_str, ".pdf"), plt1,
               width = 18.3, height = ht1, units = "cm")
        ggsave(str_glue(plt1_str, ".png"), plt1,
               width = 18.3, height = ht2, units = "cm", dpi = "print")

        plt2_str <- str_glue("gfx/{dataset}-s{scen}-tornados-ncov")
        ggsave(str_glue(plt2_str, ".pdf"), plt2,
               width = 18.3, height = ht1, units = "cm")
        ggsave(str_glue(plt2_str, ".png"), plt2,
               width = 18.3, height = ht2, units = "cm", dpi = "print")

        list(plt1 = plt1, plt2 = plt2)
    } else {
        plot_names <-  c(
            "cov_G_ss", "cov_G_ii", "cov_G_tt", "r_G_si", "r_G_st", "r_G_it",
            "cov_E_ss", "cov_E_ii", "cov_E_tt", "r_E_si", "r_E_st", "r_E_it",
            if (identical(trials, 1L)) {
                c("LP_Tr1,Don", "DP_Tr1,Don", "RP_Tr1,Don", "weight1_s", "weight1_i", "weight1_t",
                  "LP_Tr1,Rec", "DP_Tr1,Rec", "RP_Tr1,Rec", "beta_Tr1",  "infrat",    "sigma")
            } else if (identical(trials, 2L)) {
                c("LP_Tr2,Don", "DP_Tr2,Don", "RP_Tr2,Don", "weight2_s", "weight2_i", "weight2_t",
                  "LP_Tr2,Rec", "DP_Tr2,Rec", "RP_Tr2,Rec", "beta_Tr2",  "infrat",    "sigma")
            } else {
                c("LP_Tr1,Don", "DP_Tr1,Don", "RP_Tr1,Don", "weight1_s", "weight1_i", "weight1_t",
                  "LP_Tr1,Rec", "DP_Tr1,Rec", "RP_Tr1,Rec", "weight2_s", "weight2_i", "weight2_t",
                  "LP_Tr2,Don", "DP_Tr2,Don", "RP_Tr2,Don", "beta_Tr1",  "beta_Tr2",  "infrat",
                  "LP_Tr2,Rec", "DP_Tr2,Rec", "RP_Tr2,Rec", "sigma")
            }
        )
        plt_names <- intersect(plt_names, pars)
        plt <- plot_grid(plotlist = plts[plt_names],
                         ncol = 6, align = "hv")
        plt

        ht <- if (length(trials) == 1) 17 * 2 / 3 else 17

        plt_str <- str_glue("gfx/{dataset}-s{scen}-tornados")
        ggsave(str_glue(plt_str, ".pdf"), plt,
               width = 18.3, height = ht, units = "cm")
        ggsave(str_glue(plt_str, ".png"), plt,
               width = 18.3, height = ht, units = "cm", dpi = "print")

        list(plt = plt)
    }
}

if (FALSE) {
    plt <- fig_tornadoes("sim-test-inf1", 2, TRUE)
    plt <- fig_tornadoes("sim-test-inf1", 4, TRUE)
    plt
}

