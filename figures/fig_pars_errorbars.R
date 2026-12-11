{
    library(data.table)
    library(stringr)
    library(purrr)
    library(ggplot2)
    library(cowplot)
    library(ggtext)

    source("rename_pars.R")
    source("get_plot_matrix.R")
    source("figures/theme_natcom.R")
}

fig_pars_errorbars <- function(dataset = "fb-test",
                               scens = 0,
                               split_plots = TRUE) {
    if (FALSE) {
        dataset <- "fb-test"; scens <- c(1, 2, 7, 8)
        dataset <- "sim-test-inf2"; scens <- 0
        dataset <- "sim-n-inf"; scens <- 0
        split_plots <- TRUE
    }

    {
        base_dir <- str_glue("datasets/{dataset}")
        res_dir  <- str_glue("{base_dir}/results")
        gfx_dir  <- str_glue("{base_dir}/gfx")

        c(res_dir, gfx_dir) |>
            discard(dir.exists) |>
            walk(~ message(" - mkdir ", .x)) |>
            walk(dir.create)
    }

    is_sim <- str_detect(dataset, "sim")

    scens_str <- list.files(res_dir) |>
        str_remove("\\.rds") |>
        str_sort(numeric = TRUE)

    if (any(scens == 0)) {
        scens <- scens_str |> str_split_i("-", 2) |> unique()
    } else {
        scens_str <- scens_str |>
            keep(~ .x |> str_split_i("-", 2) |> as.integer() |> is.element(scens))
    }
    scens <- as.integer(scens)

    # Put scens_str back into the order specified by scens
    tmp <- data.table(str = scens_str)
    tmp[, scen := str_split_i(str, "-", 2) |> as.integer(), .I]
    tmp[, pos := match(scen, scens)]
    scens_str <- tmp[order(pos), str]
    rm(tmp)

    x <- map(scens_str, \(ss) {
        if (FALSE) {
            ss <- scens_str[[21]]
        }
        rf <- str_glue("{res_dir}/{ss}.rds")
        res <- readRDS(rf)
        pe <- res$parameter_estimates
        setup <- res$params$setup |> str_extract("_(\\d+)_", 1) |> as.integer()
        pe[str_starts(parameter, "weight_"),
           parameter := str_replace(parameter, "weight_", str_c("weight", setup, "_"))]
        pe[!str_starts(parameter, "G_|Group"),
           .(parameter, true_val, median, hdi95min, hdi95max, convergence)]
    }) |>
        rbindlist(idcol = "scen", fill = TRUE) |>
        _[, scen := scens_str[scen] |> str_split_i("-", 2) |> as.integer()]

    x[, parameter := rename_bici_pars(parameter)]

    # Extract parameters
    pars <- x[, unique(parameter)]
    html_pars <- html_names(pars) |>
        setNames(pars)

    # Extract the widest priors for all parameters
    priors <- map(scens, \(scen) {
        if (FALSE) {
            scen <- 1
        }
        files <- list.files(res_dir, str_glue("scen-{scen}-"), full.names = TRUE) |>
            str_sort(numeric = TRUE)
        if (is_empty(files)) return(NULL)
        tmp <- readRDS(files[[1]])$params$priors[, .(parameter, type, val1, val2, true_val)]
        tmp[parameter %in% pars]
    }) |>
        rbindlist(idcol = "scen") |>
        _[, scen := scens[scen]]

    # Make scenario a factor
    priors[, scen := factor(scen)]
    x[, scen := factor(scen)]

    # Remove priors for non-existing parameters
    priors <- merge(priors,
                    unique(x[, .(scen, parameter)]),
                    by = c("scen", "parameter"),
                    all.y = TRUE)

    priors[, `:=`(val1 = min(val1, true_val),
                  val2 = max(val2, true_val)),
           parameter]

    x1 <- merge(x, priors[, .(scen, parameter, type)],
                by = c("scen", "parameter"))

    if ("type" %notin% names(x1)) {
        x1[, type := "uniform"]
    }

    setorder(x1, parameter, scen, median)

    # Set lvl names
    lvls <- if ((dataset == "fb-test" && identical(scens, c(1L, 2L, 7L, 8L))) ||
                dataset == "sim-test-inf1") {
        c("SS\nTr1", "MS\nTr1", "SS\nTr1+2", "MS\nTr1+2")
    } else {
        str_c("s", scens)
    }
    setattr(x1$scen, "levels" , lvls)
    setattr(priors$scen, "levels" , lvls)

    plts <- map(pars, \(par) {
        if (FALSE) {
            i <- 1
            par <- pars[[i]]
        }
        y_rng <- priors[parameter == par, c(min(val1), max(val2))]
        y_true <- priors[parameter == par, true_val]
        ymin <- x1[parameter == par, min(hdi95min)]
        ymin <- ymin - 0.1 * abs(ymin)
        ymax <- x1[parameter == par, max(hdi95max)]
        ymax <- ymax + 0.1 * abs(ymax)
        ymean <- x1[parameter == par,
                    .(est_val = mean(median)),
                    .(scen = as.integer(scen))]

        priors2 <- priors[parameter == par,
                          .(scen = as.integer(scen),
                            true_val)]

        # Colour = type vs colour = convergence

        conv_breaks <- c("", "*", "**", "***")
        # conv_cols <- c("blue3", "green4", "yellow3","red2")
        conv_values <- c("blue3", "blue3", "red2","red2")

        # For simulations show true input parameter as a horizontal green line
        true_line <- if (is_sim) {
            geom_segment(aes(x = scen - 0.5, xend = scen + 0.5,
                             y = true_val, yend = true_val),
                         priors2,
                         colour = "green",
                         # linetype = "dotted",
                         linewidth = 0.25)
        }

        # For multiple replicates show the mean median as a horizontal blue line
        mean_median_line <- if (is_sim) {
            geom_segment(aes(x = scen - 0.5, xend = scen + 0.5,
                             y = est_val, yend = est_val),
                         ymean,
                         colour = "blue",
                         # linetype = "dotted",
                         linewidth = 0.25)
        }


        l2p <- 1 / ggplot2::.pt

        my_width <- 0.75

        drop_plts <- !split_plots || str_detect(par, "_[GE]_")

        ggplot(x1[parameter == par],
                    aes(x = scen, y = median,
                        group = scen, colour = convergence)) +
            geom_errorbar(aes(ymin = hdi95min, ymax = hdi95max),
                          position = position_dodge2(),
                          width = my_width,
                          linewidth = 0.5 * l2p) +
            geom_point(position = position_dodge2(width = my_width),
                       size = 0.1,
                       colour = "black") +
            mean_median_line +
            true_line +
            scale_colour_manual(breaks = conv_breaks,
                                values = conv_values) +
            scale_x_discrete(drop = drop_plts) +
            scale_y_continuous(limits = ~ range(0, ymin, ymax)) +
            labs(x = NULL,
                 y = NULL,
                 title = html_pars[[par]]) +
            theme_natcom()
                  # axis.text.x = element_text(angle = 0, hjust = 1))
    }) |> setNames(pars)


    pmat <- get_plot_matrix(pars, "compact", split_plots)

    if (split_plots) {
        plt_cov <- plot_grid(plotlist = plts[pmat$cov_names],
                             nrow = pmat$nr_cov,
                             ncol = pmat$nc,
                             align = "v")
        plt_cov

        plt_ncov <- plot_grid(plotlist = plts[pmat$ncov_names],
                             nrow = pmat$nr_ncov,
                             ncol = pmat$nc,
                             align = "v")
        plt_ncov

        # Need height <= 170 mm when there are 4 rows, and proportional with 8 rows
        width <- 18.3
        height_cov  <- 17 / 4 * pmat$nr_cov
        height_ncov <- 17

        plot_cov_str <- str_glue("gfx/{dataset}-pars-errorbars-cov")
        plot_ncov_str <- str_glue("gfx/{dataset}-pars-errorbars-ncov")

        ggsave(str_glue("{plot_cov_str}.pdf"), plt_cov,
               width = width, height = height_cov, units = "cm")
        ggsave(str_glue("{plot_cov_str}.png"), plt_cov,
               width = width, height = height_cov, units = "cm")

        ggsave(str_glue("{plot_ncov_str}.pdf"), plt_ncov,
               width = width, height = height_ncov, units = "cm")
        ggsave(str_glue("{plot_ncov_str}.png"), plt_ncov,
               width = width, height = height_ncov, units = "cm")

        list(plt_cov = plt_cov,
             plt_ncov = plt_ncov)

    } else {
        plt <- plot_grid(plotlist = plts[pmat$plt_names],
                         nrow = pmat$nr,
                         ncol = pmat$nc,
                         align = "v")
        plt

        # Need height <= 170 mm when there are 6 rows, and proportional with 4 rows
        width <- 18.3
        height <- 17 / 6 * pmat$nr

        plot_str <- str_glue("gfx/{dataset}-pars-errorbars")
        ggsave(str_glue("{plot_str}.pdf"), plt,
               width = width, height = height, units = "cm")
        ggsave(str_glue("{plot_str}.png"), plt,
               width = width, height = height, units = "cm")

        plt

    }
}

if (FALSE) {
    plt <- fig_pars_errorbars("fb-test", c(1, 2, 7, 8))
    plt <- fig_pars_errorbars("sim-test-inf2", 0, split_plots = TRUE)
    plt <- fig_pars_errorbars("sim-n-inf", 0, split_plots = TRUE)
    plt
}
