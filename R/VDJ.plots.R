#### Plotting function for QC graph (flagVDJdoublets and flagNonBdoublets) ####
#' plot QC graph
#'
#' \code{vdjQCplot} plot QC graph
#'
#' @param db            a data table
#' @param seq_type      type of sequences to be plotted: 'Ig' or 'TCR' [default = "Ig"].
#' @param use_chains    which chain(s) to use between "all" or "heavy" only
#' @param heavy         heavy chains to be used. if set to NULL, will default to IGH for Ig and TRB/TRD for TCR.
#' @param light         light chains to be used. if set to NULL, will default to IGL/IGK for Ig and TRA/TRG for TCR.
#' @param split.by      name of the column to use to group cells and learn dataset-specific distributions
#' @param type          whether to plot graphs related to B/B doublets or B/non-B doublets
#' @param output_folder name of the folder in which graph and recap excel workbooks will be saved [default = "VDJ_QC"].
#' @param plot_cutoff   whether to plot cut_off on graph
#' @param variable_cutoff   whether to use dataset-specific cut-offs
#' @param high_cutoff   if fixed cutoffs, value to use to mark high probability heavy chain doublets.
#' @param low_cutfoff   if fixed cutoffs, value to use to mark low-probability doublets
#' @param analysis_name suffix for final plot(s) name
#' @param na_name       name to use for NA values in colour.by
#' @param colour.by     parameter to use for coloring of dots
#' @param colour_code   colors to use for coloring of dots
#' @param locus         name of the column containing locus informations
#' @param heavy         locus value to use for heavy chain identification
#' @param cell_id       name of the column containing cell_ids
#' @param umi_count     name of the column containing umi_count informations
#' @param second_umi_count name of the column containing second_umi_count informations
#' @param save_plot     format to save the final ggplot2 object. "pdf" or "png". if set to any other value, no plot will be saved.
#' @param return_plot   whether to return the ggplot2 object
#'
#' @return   a pdf plot in the output folder if export = "pdf" and/or a ggplot object if export = "graph"
#'
#' @keywords internal
#'
#' @import dplyr

vdjQCplot <- function(db,
                      use_chains = "all",
                      seq_type = c("Ig", "TCR"),
                      heavy = NULL,
                      light = NULL,
                      split.by = NULL,
                      type = c("vdj_doublet", "nonB_vdj_doublet", "nonT_vdj_doublet"),
                      output_folder = NULL,
                      analysis_name = "All_sequences",
                      plot_cutoff = FALSE,
                      variable_cutoff = TRUE,
                      low_cutfoff = 10,
                      high_cutoff = 250,
                      na_name = "unknown",
                      colour.by = list(
                        "vdj_doublet" = "is.VDJ_doublet.confidence",
                        "nonB_vdj_doublet" = "is.nonB_VDJ_doublet.confidence",
                        "nonT_vdj_doublet" = "is.nonT_VDJ_doublet.confidence"
                      ),
                      colour_code = list(
                        "vdj_doublet" = c("high" = "darkred", "low" = "darkorange", "not a doublet" = "darkgreen"),
                        "nonB_vdj_doublet" = c("high" = "darkred", "low" = "darkorange", "ambient RNA" = "darkgreen", "B cell" = "grey"),
                        "nonT_vdj_doublet" = c("high" = "darkred", "low" = "darkorange", "ambient RNA" = "darkgreen", "T cell" = "grey")
                      ),
                      locus = "locus",
                      cell_id = "cell_id",
                      umi_count = "umi_count",
                      second_umi_count = "second_umi_count",
                      save_plot = c("pdf", "png"),
                      return_plot = FALSE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("Optional: 'ggplot2' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(ggplot2))

  if (!requireNamespace("patchwork", quietly = TRUE)) {
    message("Optional: 'patchwork' not installed — skipping plot.")
    return(invisible(NULL))
  }
  save_plot <- match.arg(save_plot)
  seq_type <- match.arg(seq_type)

  if (is.null(heavy)) {
    if (seq_type == "Ig") {
      heavy <- "IGH"
    }
    if (seq_type == "TCR") {
      heavy <- c("TRB", "TRD")
    }
  }

  if (is.null(light)) {
    if (seq_type == "Ig") {
      light <- c("IGK", "IGL")
    }
    if (seq_type == "TCR") {
      light <- c("TRA", "TRG")
    }
  }

  if (!use_chains %in% c("all", "heavy")) {
    stop("use_chains argument must be one of 'all' or 'heavy'")
  } else {
    if (use_chains == "all") {
      chains <- c("heavy", "light")
    } else {
      chains <- "heavy"
    }
  }

  if (!is.null(split.by)) {
    groups <- levels(as.factor(db[[split.by]]))
  } else {
    db <- db %>%
      dplyr::mutate(
        split.by = "all_sequences"
      )
    split.by <- "split.by"
    groups <- "all_sequences"
  }

  colour.group <- colour.by[[type]]
  col <- c(colour_code[[type]], na_name = "blue")

  db <- db %>%
    dplyr::mutate(
      locus_simplified <- ifelse(locus %in% heavy, "heavy", ifelse(locus %in% heavy, "light", "other"))
    ) %>%
    dplyr::filter(locus_simplified %in% chains)

  table(db$locus_simplified)

  # generate recap plots for each sample:
  combined.plots <- lapply(groups, FUN = function(group) {
    # check color groups are well defined
    group_db <- db %>%
      dplyr::filter(!!rlang::sym(split.by) == group) %>%
      dplyr::mutate(
        !!rlang::sym(colour.group) := forcats::fct_na_value_to_level(!!rlang::sym(colour.group), level = na_name),
      )
    group_db[[colour.group]] <- factor(group_db[[colour.group]], levels = names(col))
    group_db <- group_db %>%
      dplyr::arrange(desc(!!rlang::sym(colour.group)))
    
    if(nrow(group_db) > 1){
      # generate dominant versus second umi plots for each chain
      if (type == "vdj_doublet") {
        if (plot_cutoff) {
          if (variable_cutoff) {
            # if not already in the dataframe, learn dataset (split.by) and locus specific cutoffs (adapted to library depth):
            # 1st quartile of dominant VDJ umi_count (in 75% of doublets the second VDJ should be above this value) and minimum of 10 and 1/10 of Median (below could be considered ambient RNA, i.e; 1/10 of an average cell).
            if (!(all(c("upper_cutoff", "lower_cutoff") %in% colnames(group_db)))) {
              group_db <- group_db %>%
                dplyr::group_by(locus_simplified) %>%
                dplyr::mutate(
                  upper_cutoff = quantile(!!rlang::sym(umi_count), 0.25, na.rm = TRUE),
                  lower_cutoff = ceiling(median(!!rlang::sym(umi_count), na.rm = TRUE) / 10)
                ) %>%
                dplyr::ungroup()
            }
          } else { # otherwise, use provided cutoffs
            group_db <- group_db %>%
              dplyr::mutate(
                upper_cutoff = high_cutoff,
                lower_cutoff = low_cutoff
              )
          }
          
          plots.list <- lapply(chains, FUN = function(chain) {
            plot_data <- group_db %>%
              dplyr::filter(locus_simplified %in% chain) %>%
              dplyr::mutate(
                !!rlang::sym(second_umi_count) := ifelse(is.na(!!rlang::sym(second_umi_count)), 0.1, !!rlang::sym(second_umi_count))
              )
            
            max <- max(plot_data[[umi_count]])
            upper_cutoff <- max(na.omit(plot_data[["upper_cutoff"]]))
            lower_cutoff <- max(na.omit(plot_data[["lower_cutoff"]]))
            
            line1 <- data.frame(x = seq(0.1, 3 * upper_cutoff))
            line1$y <- line1$x / 3
            line2 <- data.frame(x = seq(3 * lower_cutoff, max))
            line2$y <- lower_cutoff
            line3 <- data.frame(x = seq(3 * upper_cutoff, max))
            line3$y <- upper_cutoff
            
            if (chain == "heavy") {
              full_chain_list <- paste(heavy, collapse = "-")
            } else {
              full_chain_list <- paste(light, collapse = "-")
            }
            
            p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = !!rlang::sym(umi_count), y = !!rlang::sym(second_umi_count), colour = !!rlang::sym(colour.group))) +
              ggplot2::geom_point() +
              ggplot2::geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed") +
              ggplot2::geom_line(data = line1, aes(x = x, y = y), color = "black", linetype = "dashed") +
              ggplot2::geom_line(data = line2, aes(x = x, y = y), color = "black", linetype = "dashed") +
              ggplot2::geom_line(data = line3, aes(x = x, y = y), color = "black", linetype = "dashed") +
              ggplot2::scale_color_manual(values = col) +
              ggplot2::labs(
                title = paste0(group, " - ", analysis_name),
                x = paste0(full_chain_list, " Dominant contig"),
                y = paste0(full_chain_list, " Secondary contig")
              ) +
              scale_x_log10() +
              scale_y_log10()
            
            return(p)
          })
          names(plots.list) <- chains
        } else {
          plots.list <- lapply(chains, FUN = function(chain) {
            plot_data <- group_db %>%
              dplyr::filter(locus_simplified %in% chain) %>%
              dplyr::mutate(
                !!rlang::sym(second_umi_count) := ifelse(is.na(!!rlang::sym(second_umi_count)), 0.1, !!rlang::sym(second_umi_count))
              )
            p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = !!rlang::sym(umi_count), y = !!rlang::sym(second_umi_count), colour = !!rlang::sym(colour.group))) +
              ggplot2::geom_point() +
              ggplot2::geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed") +
              ggplot2::scale_color_manual(values = col) +
              ggplot2::labs(
                title = paste0(group, " - ", analysis_name),
                x = paste0(paste(unlist(mget(chain)), collapse = "-"), " Dominant contig"),
                y = paste0(paste(unlist(mget(chain)), collapse = "-"), " Secondary contig")
              ) +
              scale_x_log10() +
              scale_y_log10()
            return(p)
          })
          names(plots.list) <- chains
        }
      }
      
      # generate heavy versus light plots
      HvsL_plot_db <- group_db %>%
        dplyr::select(!!rlang::sym(cell_id), locus_simplified, !!rlang::sym(umi_count), !!rlang::sym(colour.group)) %>%
        tidyr::pivot_wider(names_from = locus_simplified, values_from = !!rlang::sym(umi_count))
      
      if ("heavy" %in% colnames(HvsL_plot_db)) {
        HvsL_plot_db <- HvsL_plot_db %>%
          dplyr::mutate(
            heavy = ifelse(is.na(heavy), 0.1, heavy)
          )
      }
      if ("light" %in% colnames(HvsL_plot_db)) {
        HvsL_plot_db <- HvsL_plot_db %>%
          dplyr::mutate(
            light = ifelse(is.na(light), 0.1, light)
          )
      }
      
      if (type == "vdj_doublet") {
        secondary_plot_db <- group_db %>%
          dplyr::filter(!is.na(!!rlang::sym(second_umi_count))) %>%
          dplyr::select(!!rlang::sym(cell_id), locus_simplified, !!rlang::sym(second_umi_count), !!rlang::sym(colour.group)) %>%
          tidyr::pivot_wider(names_from = locus_simplified, values_from = !!rlang::sym(second_umi_count))
        
        if ("heavy" %in% colnames(secondary_plot_db)) {
          secondary_plot_db <- secondary_plot_db %>%
            dplyr::mutate(
              heavy = ifelse(is.na(heavy), 0.1, heavy)
            )
        }
        if ("light" %in% colnames(secondary_plot_db)) {
          secondary_plot_db <- secondary_plot_db %>%
            dplyr::mutate(
              light = ifelse(is.na(light), 0.1, light)
            )
        }
        
        col <- c(col, "primary_umi_counts" = "grey")
        HvsL_plot_db <- HvsL_plot_db %>%
          dplyr::mutate(
            !!rlang::sym(colour.group) := "primary_umi_counts"
          ) %>%
          dplyr::bind_rows(secondary_plot_db)
      }
      
      p2 <- ggplot2::ggplot(HvsL_plot_db, ggplot2::aes(x = heavy, y = light, colour = !!rlang::sym(colour.group))) +
        ggplot2::geom_point() +
        ggplot2::scale_color_manual(values = col) +
        ggplot2::labs(
          title = paste0(group, " - ", analysis_name),
          x = paste0(paste(heavy, collapse = "-"), " - UMI Count"),
          y = paste0(paste(light, collapse = "-"), " - UMI Count")
        ) +
        scale_x_log10() +
        scale_y_log10()
      
      if (type == "vdj_doublet") {
        plots.list[[length(chains) + 1]] <- p2
        # organize final page
        combined_plot <- plots.list[[1]] + plots.list[[2]]
        if (length(chains) > 1) {
          for (i in 3:(length(chains) + 1)) {
            combined_plot <- combined_plot + plots.list[[i]]
          }
          combined_plot <- combined_plot + patchwork::plot_layout(ncol = 2)
        } else {
          combined_plot <- combined_plot + patchwork::plot_layout(ncol = 1)
        }
      } else {
        combined_plot <- p2 + patchwork::plot_layout(ncol = 1)
      }
      return(combined_plot)
    } else {
      message("not enough values for group: ", group, ", skipping QC plots")
      return(NULL)
      }
  })
  names(combined.plots) <- groups

  if (save_plot %in% c("pdf", "png")) {
    if (!is.null(output_folder)) {
      if (!stringr::str_ends(output_folder, "/")) {
        output_folder <- paste0(output_folder, "/")
      }
      if (!dir.exists(output_folder)) {
        dir.create(output_folder)
      }
    }
    if (type == "vdj_doublet") {
      filename <- paste0(output_folder, analysis_name, "_VDJ_doublets_QC_plots.pdf")
    }
    if (type == "nonB_vdj_doublet") {
      filename <- paste0(output_folder, analysis_name, "_nonB_VDJ_doublets_QC_plots.pdf")
    }
    if (type == "nonT_vdj_doublet") {
      filename <- paste0(output_folder, analysis_name, "_nonT_VDJ_doublets_QC_plots.pdf")
    }

    if (save_plot == "pdf") {
      pdf(filename, width = 11.69, height = 8.27)
      for (group in groups) {
        if(!is.null(combined.plots[[group]])){
          print(combined.plots[[group]])
        }
      }
      dev.off()
    }

    if (save_plot == "png") {
      png(filename, width = 11.69, height = 8.27)
      for (group in groups) {
        if(!is.null(combined.plots[[group]])){
          print(combined.plots[[group]])
        }
      }
      dev.off()
    }
  }
  if (return_plot) {
    return(combined.plots)
  }
}

#### Rapid function to plot histogram (with or without density) ####
#' Plot a basic histogram
#'
#' \code{plotHistogram}
#' @param df        a data frame with at least the feature column
#' @param feature   which column to use for plotting
#' @param density   whether to add a density curve
#' @param label_column column used for fill color
#' @param vline     value for added vline
#'
#' @return  a simple histogram
#'
#' @details
#' returns a simple histogram
#'
#' @export

plotHistogram <- function(df, density = TRUE, feature, bins = 30, label_column, vline) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("Optional: 'ggplot2' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(ggplot2))
  plt <- ggplot(
    df,
    aes(
      x = .data[[feature]],
      fill = .data[[label_column]]
    )
  ) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = bins,
      alpha = 0.7,
      position = "identity",
      color = "black",
      na.rm = TRUE
    )
  
  if (isTRUE(density)) {
    plt <- plt +
      geom_density(
        alpha = 0.7,
        na.rm = TRUE
      ) 
  }
  
  plt <- plt +
      geom_vline(
        xintercept = vline,
        color = "black",
        linetype = "dashed",
        linewidth = 1
      ) +
      labs(
        x = feature,
        y = "Density"
      ) +
      guides(fill = guide_legend(title = label_column))
  
  return(plt)
}

#### Function to plot Donut Plots  ####
#' Plots multiple donut plots and save them as pdf
#'
#' \code{DonutPlotClonotypes} Plots multiple donut plots and save them as pdf
#' @param db        an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param prefix    prefix to use for saved files
#' @param split.by  name of column to use to group sequence when calculating clone size and frequencies.
#' @param ...       arguments to be passed to SingleDonutPlotClonotypes()
#'
#' @return
#' saved pdf for as many donut plots as there are groups in the dataframe as defined by the split.by argument.
#' if the split.by argument points to more than one column, will group the dataset based on the first element(s) of the split.by argument
#' and keep only the last as split.by argument of the SingleDonutPlotClonotypes function.
#'
#' @import dplyr
#' @importFrom purrr map
#'
#' @export

DonutPlotClonotypes <- function(db,
                                split.by = NULL,
                                prefix = NULL,
                                return_plot = FALSE,
                                ...) {
  # library(dplyr, quiet = TRUE)

  if (is.null(split.by)) {
    db$origin <- "all"
    if (!return_plot) {
      SingleDonutPlotClonotypes(db,
                                split.by = "origin",
                                prefix = prefix,
                                return_plot = FALSE,
                                ...
      )
    } else {
      grob <- SingleDonutPlotClonotypes(db,
                                        split.by = "origin",
                                        prefix = prefix,
                                        return_plot = TRUE,
                                        ...
      )
      return(grob)
    }
  }
  if (length(split.by) == 1) {
    if (!split.by %in% colnames(db)) {
      stop("split.by column does not exist in provided dataframe")
    }
    if (!return_plot) {
      SingleDonutPlotClonotypes(db,
                                split.by = split.by,
                                prefix = prefix,
                                return_plot = FALSE,
                                ...
      )
    } else {
      grob <- SingleDonutPlotClonotypes(db,
                                        split.by = split.by,
                                        prefix = prefix,
                                        return_plot = TRUE,
                                        ...
      )
      return(grob)
    }
  }
  if (length(split.by) > 1) {
    if (any(!split.by %in% colnames(db))) {
      stop("not all split.by columns exist in the provided dataframe, missing: ", paste(split.by[!split.by %in% colnames(db)], collapse = ", "))
    }
    origin <- split.by[length(split.by)]
    split.by <- split.by[-length(split.by)]

    if (any(is.na(db[[origin]]))) {
      warning("missing values for '", origin, "' for some samples, will be set to 'unknown'")
      db <- db %>%
        dplyr::mutate(
          !!rlang::sym(origin) := ifelse(is.na(!!rlang::sym(origin)), "unknown", !!rlang::sym(origin))
        )
    }

    plot_group <- function(data) {
      # Extract group name
      group_name <- as.character(unique(data[[split.by[1]]]))
      if (length(split.by) > 1) {
        for (i in seq(2, length(split.by))) {
          group_name <- paste0(group_name, "_", as.character(unique(data[[split.by[i]]])))
        }
      }

      # Plot data
      if (!return_plot) {
        SingleDonutPlotClonotypes(data,
          split.by = origin,
          prefix = paste(c(prefix, group_name), collapse = "_"),
          return_plot = FALSE,
          ...
        )
      } else {
        grobs <- SingleDonutPlotClonotypes(data,
          split.by = origin,
          prefix = paste(c(prefix, group_name), collapse = "_"),
          return_plot = TRUE,
          ...
        )
        return(grobs)
      }
    }

    grouped <- db %>%
      dplyr::group_by(!!!rlang::syms(split.by))

    split_data <- grouped %>%
      dplyr::group_split(.keep = TRUE)

    group_names <- grouped %>%
      dplyr::group_keys() %>%
      tidyr::unite("group_label", everything(), sep = "_") %>%
      dplyr::pull(group_label)

    grobs.list <- purrr::map(split_data, plot_group)
    names(grobs.list) <- group_names

    # grobs.list <- db %>%
    #  dplyr::group_by(!!!rlang::syms(split.by)) %>%
    #  dplyr::group_split() %>%
    #  purrr::map(plot_group)

    if (return_plot) {
      return(grobs.list)
    }
  }
}

#### Function to plot Donut Plots  ####
#' Plots individual donut plots and save as pdf
#'
#' \code{SingleDonutPlotClonotypes} Plots individual donut plots and save as pdf
#' @param db        an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param split.by  name of column to use to group sequence when calculating clone size and frequencies.
#' @param prefix    prefix to use for saved files
#' @param use_chain which chain to use [default: "IGH"], each cell should only have one contig for this chain
#' @param locus     name of column containing locus values.
#' @param cell_id   name of the column containing cell identifier.
#' @param clone_id  name of the column containing cell identifier.
#' @param groups_to_plot which groups to plot
#' @param col.line  color for lines in donut plot
#' @param plots_folder name for export folder [default: "Donut_plots"]
#' @param highlight whether to highlight shared clones or clones based on clone_size or clone_rank or use a user_provided coloring scheme.
#' @param highlight_col color scheme to use for highlighed clones (a color vector of the length of clones to color, needs to be named if using highlight = 'user_provided': c(clone1='color1', clone2='color2',...))
#' @param external_bar whether to add an external bar for "expanded" or "top5" clones.
#' @param productive  name of column containing productive calls.
#' @param productive_only whether to exclude non productive sequences [default: TRUE]
#' @param height    height of saved plot
#' @param width     width of saved plot
#' @param save_plot whether to save the plot.
#' @param save_as   options for plot saving format (pdf or png)
#' @param return_plot whether to return the plot as a ggplot object
#'
#' @return saved pdf for as many donut plots as there are groups in the dataframe as defined by the split.by argument
#'
#' @import dplyr
#'
#' @export

SingleDonutPlotClonotypes <- function(db,
                                      split.by = NULL,
                                      prefix = NULL,
                                      use_chain = "IGH",
                                      locus = "locus",
                                      cell_id = "cell_id",
                                      clone_id = "clone_id",
                                      groups_to_plot = "all",
                                      col.line = "black",
                                      plots_folder = "Donut_plots",
                                      highlight = c("shared", "clone_size", "clone_rank", "user_provided"),
                                      highlight_col = NULL,
                                      external_bar = c("expanded", "top5", "none"),
                                      productive = "productive",
                                      productive_only = TRUE,
                                      height = 3,
                                      width = 3,
                                      save_plot = TRUE,
                                      save_as = c("pdf", "png"),
                                      return_plot = FALSE) {
  if (!requireNamespace("circlize", quietly = TRUE)) {
    message("'circlize' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(circlize))
  
  #if( !save_plot & return_plot){
  #  save_plot <- TRUE
  #  save_as <- TRUE
  #  tmp_file_only <- TRUE
  #} else {
  #  tmp_file_only <- FALSE
  #}
  
  save_as <- match.arg(save_as)
  if (save_plot) {
    if (!save_as %in% c("pdf", "png")) {
      warning("The only saving option are 'pdf' and 'png', defaulting to 'pdf'.")
      save_as <- "pdf"
    }
    if (!stringr::str_ends(plots_folder, "/")) {
      plots_folder <- paste0(plots_folder, "/")
    }
    if (isFALSE(dir.exists(plots_folder))) {
      dir.create(plots_folder)
    }
  }

  if (!any(use_chain %in% c("IGH", "IGL", "IGK", "TRB", "TRA", "TRD", "TRG"))) {
    stop("use_chain should be one or a combinaison of IGH, IGL and IGK, TRB and TRD, TRA and TRG")
  }

  if (!clone_id %in% colnames(db)) {
    stop(paste0("missing", clone_id, "collumn"))
  }

  if (!is.null(prefix)) {
    if (isFALSE(dir.exists(paste0(plots_folder, prefix)))) {
      dir.create(paste0(plots_folder, prefix))
    }
  }

  highlight <- match.arg(highlight)
  if (!highlight %in% c("shared", "clone_size", "clone_rank", "user_provided")) {
    stop("highlight not properly defined :should be one of 'shared', 'clone_size', 'clone_rank', 'user_provided'")
  }
  # default color scheme:
  if (is.null(highlight_col)) {
    if (highlight == "user_provided") {
      stop("when highlight is set to 'user_provided', highlight_col must be provided either as a named color vector c(clone1='color1', clone2='color2',...)")
    } 
    if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
      message("'RColorBrewer' not installed — please provide your own palette using the 'highlight_col' argument.")
      return(invisible(NULL))
    }
    if (!requireNamespace("grDevices", quietly = TRUE)) {
      message("'grDevices' not installed — please provide your own palette using the 'highlight_col' argument.")
      return(invisible(NULL))
    }
    pallettes <- list(
      "shared" = RColorBrewer::brewer.pal(n = 9, name = "Paired"),
      "clone_size" = grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 5, name = "Set1"))(10),
      "clone_rank" = grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 5, name = "Set1"))(25)
    )
    if (highlight %in% c("shared", "clone_size", "clone_rank")) {
      highlight_col <- pallettes[[highlight]]
    } else {
      warning("no provided color palette: defaulting to 'Set1'")
      highlight_col <- RColorBrewer::brewer.pal(n = 9, name = "Paired")
    }
  }
  
  external_bar <- match.arg(external_bar)
  if (!external_bar %in% c("expanded", "top5", "none")) {
    warning("external_bar parameter not properly defined, should be one of expanded, top5 or none, defaulting to none")
    external_bar <- "none"
  }

  if (is.null(split.by)) {
    Plot_db$origin <- "all"
    origin <- "origin"
  }
  if (length(split.by) > 1) {
    stop("if grouping on more than one parameter, use DonutPlotClonotypes3D")
  }
  if (length(split.by) == 1) {
    origin <- split.by
  }

  Plot_db <- db %>%
    dplyr::filter(!!rlang::sym(locus) %in% use_chain)
  
  if(!groups_to_plot == "all"){
    if(any(groups_to_plot %in% levels(as.factor(Plot_db[[origin]])))){
      Plot_db <- Plot_db %>%
        dplyr::filter(!!rlang::sym(origin) %in% groups_to_plot)
    }
  }
  if(productive_only){
    Plot_db <- Plot_db %>%
      dplyr::filter(!!rlang::sym(productive))
  }

  if (any(duplicated(Plot_db[[cell_id]]))) {
    stop("duplicated cell_id: ", paste(Plot_db[duplicated(Plot_db[[cell_id]]), cell_id], collapse = ", "))
  }

  ## Generate clone repartition table (based on origin and clone_id columns):
  Clones_by_groups_to_plot <- as.data.frame.matrix(table(Plot_db[[clone_id]], Plot_db[[origin]]))
  Clones_by_groups_to_plot <- Clones_by_groups_to_plot %>%
    dplyr::mutate(
      shared = rowSums(dplyr::select(., 1:length(levels(as.factor(Plot_db[[origin]])))) != 0) > 1,
      overall_clone_size = rowSums(dplyr::select(., where(is.numeric))),
      clone_id = rownames(.)
    ) %>%
    dplyr::arrange(desc(overall_clone_size))

  ## Define color for plotting shared clones:
  if (highlight == "shared") {
    # each shared clone gets its own color
    shared_clones <- Clones_by_groups_to_plot[Clones_by_groups_to_plot$shared, clone_id]
    if(length(shared_clones) > length(highlight_col)){
      if (!requireNamespace("RColorBrewer", quietly = TRUE) | (!requireNamespace("grDevices", quietly = TRUE))) {
        if (requireNamespace("randomcoloR", quietly = TRUE)) {
          message("'RColorBrewer' or 'grDevices' not installed — switching to randomcoloR.")
          col_shared <- randomcoloR::randomColor(length(Shared_clones))
        } else {
          message("'RColorBrewer' or 'grDevices' and 'randomcoloR' not installed — please provide your own palette using the 'highlight_col' argument.")
          return(invisible(NULL))
          }
      } else {
        col_shared <- grDevices::colorRampPalette(highlight_col)(length(shared_clones))
      }
    } else {
      col_shared <- highlight_col[1:length(shared_clones)]
    }
    names(col_shared) <- shared_clones
  }
  
  if (highlight == "user_provided") {
    # color is here provided as a named vector c(clone1='color1', clone2='color2',...)
    # we first update Clones_by_groups_to_plot to ensure all clones listed in highlight_col are labeled as "shared" for optimal plotting
    # this way we can use the rest fo the "shared" code for plotting
    Clones_by_groups_to_plot <- Clones_by_groups_to_plot %>%
      dplyr::mutate(
        shared = dplyr::case_when(
          clone_id %in% names(highlight_col) ~ TRUE,
          .default = FALSE
        )
      ) 
    
    # and since highlight_col is already named and of the correct length, the rest is easy
    col_shared <- highlight_col
  }

  ## create list of dataframes for plotting of circosplots for each time points:
  origins <- levels(droplevels(as.factor(Plot_db[[origin]])))
  Clones_by_groups_to_plot.list <- lapply(origins, FUN = function(y) {
    data <- Clones_by_groups_to_plot %>%
      dplyr::select(all_of(c(y, "shared", "overall_clone_size", "clone_id"))) %>%
      dplyr::rename_with(~"clone_size_in_group", .cols = 1) %>% # rename first column (y)
      dplyr::filter(clone_size_in_group > 0) %>%
      dplyr::arrange(desc(clone_size_in_group)) %>%
      dplyr::mutate(
        expanded = clone_size_in_group > 1,
        clone_rank = row_number()
      )

    if (highlight %in% c("shared", "user_provided")) {
      n_unique_seq <- nrow(dplyr::filter(data, !expanded & !shared))
      if (n_unique_seq > 0) {
        data <- data %>%
          dplyr::filter(expanded | shared) %>%
          dplyr::bind_rows(tibble(
            clone_id = "unique",
            clone_size_in_group = n_unique_seq,
            expanded = FALSE,
            shared = FALSE
          ))
      }
      data <- data %>%
        dplyr::mutate(
          color = ifelse(shared == TRUE, col_shared[clone_id],
            ifelse(expanded == TRUE, "grey", "white")
          )
        )
    }
    
    if (!highlight %in% c("shared", "user_provided")) {
      n_unique_seq <- nrow(dplyr::filter(data, !expanded))
      if (n_unique_seq > 0) {
        data <- data %>%
          dplyr::filter(expanded) %>%
          dplyr::bind_rows(tibble(
            clone_id = "unique",
            clone_size_in_group = n_unique_seq,
            expanded = FALSE
          ))
      }
      if (highlight == "clone_rank") {
        # each expanded clone gets its own color
        expanded_clones <- data[data$expanded, clone_id]
        if (length(expanded_clones) > length(highlight_col)) {
          if (!requireNamespace("RColorBrewer", quietly = TRUE) | (!requireNamespace("grDevices", quietly = TRUE))) {
            if (requireNamespace("randomcoloR", quietly = TRUE)) {
              message("'RColorBrewer' or 'grDevices' not installed — switching to randomcoloR.")
              col_expanded <- randomcoloR::randomColor(length(expanded_clones))
            } else {
              message("'RColorBrewer' or 'grDevices' and 'randomcoloR' not installed — please provide your own palette using the 'highlight_col' argument.")
              return(invisible(NULL))
            }
          } else {
            extra_basic_color <- RColorBrewer::brewer.pal(n = ceiling(length(expanded_clones) / 5), name = "Set1")[-(1:5)]
            highlight_col <- c(highlight_col, grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = extra_basic_color, name = "Set1"))(length(extra_basic_color) * 5))
            col_expanded <- highlight_col[1:(length(expanded_clones))]
          }
        } else {
          col_expanded <- highlight_col[1:(length(expanded_clones))]
        }
        names(col_expanded) <- expanded_clones
        data <- data %>%
          dplyr::mutate(
            color = ifelse(expanded == TRUE, col_expanded[clone_id], "white")
          )
      }
      if (highlight == "clone_size") {
        # color is defined based on clone size
        diff_sizes <- unique(data[data$expanded, ]$clone_size_in_group)
        diff_sizes <- rev(diff_sizes[order(diff_sizes)])
        if (length(diff_sizes) > length(highlight_col)) {
          if (!requireNamespace("RColorBrewer", quietly = TRUE) | (!requireNamespace("grDevices", quietly = TRUE))) {
            if (requireNamespace("randomcoloR", quietly = TRUE)) {
              message("'RColorBrewer' or 'grDevices' not installed — switching to randomcoloR.")
              col_expanded <- randomcoloR::randomColor(length(diff_sizes))
            } else {
              message("'RColorBrewer' or 'grDevices' and 'randomcoloR' not installed — please provide your own palette using the 'highlight_col' argument.")
              return(invisible(NULL))
            }
          } else {
            extra_basic_color <- RColorBrewer::brewer.pal(n = ceiling(length(diff_sizes) / 5), name = "Set1")[-(1:5)]
            highlight_col <- c(highlight_col, grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = extra_basic_color, name = "Set1"))(length(extra_basic_color) * 5))
            col_expanded <- highlight_col[1:(length(diff_sizes))]
          }
        } else {
          col_expanded <- highlight_col[1:(length(diff_sizes))]
        }
        names(col_expanded) <- as.character(diff_sizes)
        data <- data %>%
          dplyr::mutate(
            color = ifelse(expanded == TRUE, col_expanded[as.character(clone_size_in_group)], "white")
          )
      }
    }
    return(data)
  })
  names(Clones_by_groups_to_plot.list) <- unlist(origins)

  ## Plot Circosplots:
  if (save_plot) {
    for (i in seq_along(Clones_by_groups_to_plot.list)) {
      Clones <- Clones_by_groups_to_plot.list[[i]]
      df_name <- names(Clones_by_groups_to_plot.list)[i]
      nb_seq <- sum(as.numeric(Clones$clone_size_in_group))

      # df for sectors to plot
      df1 <- as.data.frame(Clones$clone_size_in_group)
      names(df1) <- "nb_cells"
      df1$xmin <- 0
      df1$xmax <- df1$nb_cells
      df1$color <- Clones$color

      # Plot Circosplot
      if (!is.null(prefix)) {
        filename <- paste0(plots_folder, prefix, "/", prefix, "_", names(Clones_by_groups_to_plot.list)[i], "_", highlight, ".pdf")
      } else {
        filename <- paste0(plots_folder, names(Clones_by_groups_to_plot.list)[i], "_", highlight, ".pdf")
      }

      if (save_as == "pdf") {
        pdf(file = filename, height = height, width = width)
      }
      if (save_as == "png") {
        png(file = filename, height = height, width = width)
      }

      par(mar = rep(0, 4))

      circos.clear()

      circos.par(
        cell.padding = c(0, 0, 0, 0), track.margin = c(0, 0.02),
        start.degree = 90, gap.degree = 0,
        canvas.xlim = c(-1.5, 1.5),
        canvas.ylim = c(-1.5, 1.5)
      )

      circos.initialize(factors = rownames(df1), x = df1$nb_cells, xlim = cbind(df1$xmin, df1$xmax))

      # plot track with clone sizes:
      circos.trackPlotRegion(
        ylim = c(0, 1), factors = rownames(df1), track.height = 0.6,
        # panel.fun for each sector
        panel.fun = function(x, y) {
          name <- get.cell.meta.data("sector.index")
          i <- get.cell.meta.data("sector.numeric.index")
          xlim <- get.cell.meta.data("xlim")
          ylim <- get.cell.meta.data("ylim")
          circos.rect(
            xleft = xlim[1], ybottom = ylim[1], xright = xlim[2], ytop = ylim[2],
            col = df1$color[i], border = "black", lty = 0.5
          )
        }
      )

      # add nb sequences in the center:
      text(0, 0, nb_seq)

      # add title:
      title(names(Clones_by_groups_to_plot.list)[i], line = -1, cex.main = 1.5)

      # highlight expanded or top_5 clones:
      if (external_bar == "expanded") {
        # add outside track highlighting expanded clones:
        expanded_clones <- Clones[Clones$expanded == TRUE, ]
        nb_expanded_clones <- length(expanded_clones$clone_id)
        size_of_last_expanded_clone <- as.numeric(expanded_clones[nb_expanded_clones, ]$clone_size_in_group)
        pct_expanded <- round((sum(as.numeric(expanded_clones$clone_size_in_group)) / nb_seq * 100), digits = 0)
        if (!nb_expanded_clones == 0) {
          start_theta <- circlize(0, 0, sector.index = 1, track.index = 1)[1, "theta"]
          end_theta <- circlize(size_of_last_expanded_clone, 0, sector.index = nb_expanded_clones, track.index = 1)[1, "theta"]
          draw.sector(end_theta, max(start_theta), rou1 = 1.01, rou2 = 1.06, clock.wise = FALSE, col = "black")
        }
        # add text:
        text(0.45, 1.15, paste0(pct_expanded, "%"))
      }

      if (external_bar == "top5") {
        # add outside track highlighting top5 clones:
        # accounts for cases with less than five clones (excluding unique sequences of course), no unique sequences or only unique sequences
        if ("unique" %in% Clones$expanded) {
          nb_top5_clones <- min(5, (length(Clones$clone_id) - 1))
        } else {
          nb_top5_clones <- min(5, (length(Clones$clone_id)))
        }

        if (nb_top5_clones > 0) {
          top5_clones <- Clones[1:nb_top5_clones, ]
          size_of_last_top5_clone <- as.numeric(top5_clones[nb_top5_clones, ]$clone_size_in_group)
          pct_top5 <- round((sum(as.numeric(top5_clones$clone_size_in_group)) / nb_seq * 100), digits = 0)
          start_theta <- circlize(0, 0, sector.index = 1, track.index = 1)[1, "theta"]
          end_theta <- circlize(size_of_last_top5_clone, 0, sector.index = nb_top5_clones, track.index = 1)[1, "theta"]
          draw.sector(end_theta, max(start_theta), rou1 = 1.01, rou2 = 1.06, clock.wise = FALSE, col = "#002147", border = "#002147")
          # add text:
          text(0.45, 1.15, paste0(pct_top5, "%"), col = "#002147")
        } else {
          text(0.45, 1.15, paste0("0%"), col = "#002147")
        }
      }

      ## draw legend
      if (highlight == "clone_size") {
        if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
          message("Optional: 'ComplexHeatmap' not installed — skipping legend.")
        } else {
          if (nrow(Clones[!duplicated(Clones$clone_size_in_group) & Clones$expanded == TRUE, ]) == 0) {
            unique <- Clones[!duplicated(Clones$clone_size_in_group), ]
            unique$clone_size_in_group <- 1
          } else {
            unique <- Clones[!duplicated(Clones$clone_size_in_group) & Clones$expanded == TRUE, ]
            if (isTRUE("unique" %in% Clones$expanded)) {
              unique <- rbind(unique, c("1", "FALSE", "1", "unique", "FALSE", "white"))
            }
          }
          lgd_clone <- ComplexHeatmap::Legend(
            labels = unique$clone_size_in_group,
            legend_gp = grid::gpar(fill = unique$color),
            title = "clone size",
            border = "black"
          )
          
          ComplexHeatmap::draw(lgd_clone, x = unit(0.2, "in"), y = unit(2.4, "in"), just = "left")
        }
      }
      dev.off()
    }
  }

  if (return_plot) {
    # for visualisation only as it is currently impossible to directly export a circlize plot
    # TODO check circlizePlus package to plot circos plots directly in ggplot2

    if (!requireNamespace("magick", quietly = TRUE)) {
      message("Optional: 'magick' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (!requireNamespace("pdftools", quietly = TRUE)) {
      message("Optional: 'pdftools' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (!requireNamespace("gridExtra", quietly = TRUE)) {
      message("Optional: 'gridExtra' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (!requireNamespace("grid", quietly = TRUE)) {
      message("Optional: 'grid' not installed — skipping plot.")
      return(invisible(NULL))
    }

    grobs.list <- list()
    for (i in seq_along(Clones_by_groups_to_plot.list)) {
      if (!is.null(prefix)) {
        filename <- paste0(plots_folder, prefix, "/", prefix, "_", names(Clones_by_groups_to_plot.list)[i], "_", highlight, ".pdf")
      } else {
        filename <- paste0(plots_folder, names(Clones_by_groups_to_plot.list)[i], "_", highlight, ".pdf")
      }

      if (save_as == "pdf") {
        img <- magick::image_read_pdf(filename, density = 150)
        tmp_png <- tempfile(fileext = ".png")
        magick::image_write(img, tmp_png)
        img_raster <- png::readPNG(tmp_png)
      }
      if (save_as == "png") {
        img_raster <- png::readPNG(filename)
      }
      if (!save_plot){
        unlink(filename)
      }
      grob <- grid::rasterGrob(img_raster, interpolate = TRUE)
      grobs.list[[i]] <- grob
    }
    names(grobs.list) <- names(Clones_by_groups_to_plot.list)
    full_combined_grob <- gridExtra::arrangeGrob(grobs = grobs.list, ncol = length(grobs.list))
    return(full_combined_grob)
  }
}

#### Function to plot hexmap from repertoire data ####
#' Plots multiple hexmap plots and save as pdf
#'
#' \code{HexmapClonotypes} Plots multiple donut plots and save as pdf
#' @param db        an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param split.by  name of column(s) to use to group sequence when calculating clone size and frequencies.
#' @param order.by  name of the column use to order each clone
#' @param color.by  name of the column use to color each clone [default: order.by].
#' @param palette   color scheme to use for coloring clones
#' @param prefix    prefix to use for saved files
#' @param plots_folder name for export folder [default: "Donut_plots"]
#' @param cell_id   name of the column containing cell identifier.
#' @param clone_id  name of the column containing cell identifier.
#' @param use_chain which chain to use [default: "IGH"], each cell should only have one contig for this chain
#' @param locus     name of column containing locus values.
#' @param productive  name of column containing productive calls.
#' @param productive_only whether to exclude non productive sequences [default: TRUE]
#' @param save_plot whether to save the plots [default: TRUE]
#' @param save_as   format to save the plot ("pdf", or "png") [default: pdf]
#' @param height    height of saved plot
#' @param width     width of saved plot
#' @param return_plot whether to return the plots [default: FALSE]
#' @param return_coords whether to return the plots coordinates [default: FALSE]
#' @param ...       additionaly arguments to pass to SingleHexmapClonotypes
#'
#' @return a serie of hexmap plots
#'
#' @export

HexmapClonotypes <- function(db,
                             split.by = NULL,
                             order.by = NULL,
                             color.by = NULL,
                             palette = NULL,
                             prefix = NULL,
                             plots_folder = "Hexbin_plots",
                             cell_id = "cell_id",
                             clone_id = "clone_id",
                             use_chain = "IGH",
                             locus = "locus",
                             productive = "productive",
                             productive_only = TRUE,
                             save_plot = TRUE,
                             save_as = c("pdf", "png"),
                             height = 6,
                             width = 6,
                             return_plot = FALSE,
                             return_coords = FALSE,
                             ...) {

  save_as <- match.arg(save_as)

  stopifnot(all(c(cell_id, clone_id) %in% colnames(db)))
  
  #filter on particular sequences
  if(!is.null(use_chain)){
    stopifnot(locus %in% colnames(db))
    if (!any(use_chain %in% c("IGH", "IGL", "IGK"))) {
      stop("use_chain should be one of IGH, IGL or IGK")
    }
    Plot_db <- db %>%
      dplyr::filter(!!rlang::sym(locus) %in% use_chain)
    
    if(nrow(Plot_db) == 0){
      stop("no cell with an ", paste(use_chain, collapse = " or "), " contig; consider updating the use_chain argument [default = IGH]")
    }
  } else {
    Plot_db <- db
  }
  
  if(productive_only){
    stopifnot(productive %in% colnames(Plot_db))
    Plot_db <- Plot_db %>%
      dplyr::filter(!!rlang::sym(productive))
  }
  
  #filter missing clone_id
  if(any(is.na(Plot_db[[clone_id]]))){
    warning("some cell_ids are not associated with a clone_id (clone_id == NA), will be removed")
    Plot_db <- Plot_db %>%
      dplyr::filter(!is.na(!!rlang::sym(clone_id)))
  }
  
  if(!is.null(color.by)){
    stopifnot(color.by %in% colnames(Plot_db))
  } else {
    color.by <- order.by
  }
  
  if(is.list(palette)){
    warning("use of lists for palette is deprecated, pass a simple named vector next time")
    if (color.by %in% names(palette)) {
      palette <- palette[[color.by]]
    } else {
      palette <- palette[[1]]
    }
  } 

  if (!stringr::str_ends(plots_folder, "/")) {
    plots_folder <- paste0(plots_folder, "/")
  }
  if (save_plot) {
    if (isFALSE(dir.exists(plots_folder))) {
      dir.create(plots_folder)
    }
    if (!is.null(prefix)) {
      if (isFALSE(dir.exists(paste0(plots_folder, prefix)))) {
        dir.create(paste0(plots_folder, prefix))
      }
    }
  }

  if (is.null(split.by)) {
    if (!is.null(prefix)) {
      title <- paste0(prefix, "_all_sequences\n (n=", nrow(Plot_db), ")")
      filename <- paste0(plots_folder, prefix, "/", prefix, "_all_sequences_by_", color.by, ".pdf")
    } else {
      title <- paste("All_sequences\n (n=", nrow(Plot_db), ")")
      filename <- paste0(plots_folder, "All_sequences_by_", color.by, ".pdf")
    }
    p <- SingleHexmapClonotypes(Plot_db,
                                order.by = order.by,
                                color.by = color.by,
                                palette = palette,
                                cell_id = cell_id,
                                clone_id = clone_id,
                                locus = NULL,
                                use_chain = NULL,
                                productive_only = FALSE,
                                title = title,
                                return_coords = FALSE,
                                ...)

    if (save_plot) {
      if (save_as == "pdf") {
        pdf(file = filename, height = height, width = width)
        plot(p)
        dev.off()
      }
      if (save_as == "png") {
        png(filename = filename, height = height, width = width)
        plot(p)
        dev.off()
      }
    }
    
    plots <- p
    
  } else {
    if (any(!split.by %in% colnames(db))) {
      stop("not all split.by columns exist in the provided dataframe, missing: ", paste(split.by[!split.by %in% colnames(db)], collapse = ", "))
    }

    groups <- Plot_db %>%
      dplyr::group_by(!!!rlang::syms(split.by)) %>%
      dplyr::group_nest()

    groups$group_name <- groups[[split.by[1]]]
    if (length(split.by) > 1) {
      for (i in seq(2, length(split.by))) {
        groups$group_name <- paste0(groups$group_name, "_", groups[[split.by[i]]])
      }
    }

    plots <- list()

    for (i in 1:length(groups$group_name)) {
      group_name <- groups$group_name[i]
      data <- groups$data[[i]]
      if (!is.null(prefix)) {
        title <- paste0(prefix, "_", group_name, "\n (n=", nrow(data), ")")
        filename <- paste0(plots_folder, prefix, "/", prefix, "_", group_name, "_by_", color.by, ".pdf")
      } else {
        title <- paste(group_name, "\n (n=", nrow(data), ")")
        filename <- paste0(plots_folder, group_name, "_by_", color.by, ".pdf")
      }
      # Plot data
      p <- SingleHexmapClonotypes(data,
                                  order.by = order.by,
                                  color.by = color.by,
                                  palette = palette,
                                  cell_id = cell_id,
                                  clone_id = clone_id,
                                  locus = NULL,
                                  use_chain = NULL,
                                  productive_only = FALSE,
                                  title = title,
                                  return_coords = FALSE,
                                  ...)
      
      if (save_plot) {
        if (save_as == "pdf") {
          pdf(file = filename, height = height, width = width)
          plot(p)
          dev.off()
        }
        if (save_as == "png") {
          png(filename = filename, height = height, width = width)
          plot(p)
          dev.off()
        }
      }
      plots[[i]] <- p
    }
    names(plots) <- groups$group_name

    if (return_plot) {
      return(plots)
    }
  }
}

#### Function to plot hexmap from repertoire data ####
#' Plots individual hexmap plots and save as pdf
#'
#' \code{SingleHexmapClonotypes} Plots individual hexmap plots and save as pdf
#' @param db         an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param order_type whether to order clones radially ("pie" chart style) or as concentric circle ("circle")
#' @param order.by  name of the column use to order each clone.
#' @param max_size_order maximum size of clones to reorder [default: max size of clones if set to NULL]
#' @param color.by  name of the column use to color each clone [default: order.by].
#' @param palette   a named color palette to use for plotting (should be the same size as the number of levels in color.by)
#' @param highlight_sizes whether to overlay circles on the graph showing limits between provided size [default: c(1, 5)], set to NULL to prevent adding these circles.
#' @param size_labels names for highlighed sizes region [default: 1, 2-5, >5]
#' @param size_line_type passed to ggplot2, any of ggplot2 lyne type [default: dashed] 
#' @param title     title for plot [default: "All sequences"]
#' @param use_chain which chain to use [default: "IGH"], each cell should only have one contig for this chain
#' @param locus     name of column containing locus values.
#' @param cell_id   name of the column containing cell identifier.
#' @param clone_id  name of the column containing cell identifier.
#' @param productive  name of column containing productive calls.
#' @param productive_only whether to exclude non productive sequences [default: TRUE]
#' @param radius    radius size, passed to packcircles
#' @param padding   padding, passed to packcircles
#' @param cell_shape shape to use for cells inside clones [default: hex]
#' @param clone_shape shape to use for clones [default: hex]
#' @param seed      random seed for plotting
#' @param return_coords whether to return the plots coordinates [default: FALSE]
#'
#' @return a hexmap plot
#'
#' @keywords internal
#' 

SingleHexmapClonotypes <- function(db,
                                   order_type = c("pie", "circle"),
                                   order.by = NULL,
                                   color.by = NULL,
                                   palette = NULL,
                                   #max_colors = 10,
                                   highlight_sizes = c(1, 5),
                                   size_labels = NULL,
                                   size_line_type = "dashed",
                                   max_size_order = NULL,
                                   cell_id = "cell_id",
                                   clone_id = "clone_id",
                                   use_chain = "IGH",
                                   locus = "locus",
                                   productive = "productive",
                                   productive_only = TRUE,
                                   title = "All_sequences",
                                   radius = 1,
                                   padding = 0.2,
                                   cell_shape = c("hex", "circle"),
                                   clone_shape = c("hex", "circle", "square"),
                                   seed = 42,
                                   return_coords = FALSE
                                   ) {
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("Optional: 'ggplot2' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(ggplot2))

  if (!requireNamespace("ggforce", quietly = TRUE)) {
    message("Optional: 'ggforce' not installed — skipping plot.")
    return(invisible(NULL))
  }

  if (!requireNamespace("packcircles", quietly = TRUE)) {
    message("Optional: 'packcircles' not installed — skipping plot.")
    return(invisible(NULL))
  }

  #if (!requireNamespace("scales", quietly = TRUE)) {
  #  message("Optional: 'scales' not installed — skipping plot.")
  #  return(invisible(NULL))
  #}

  cell_shape <- match.arg(cell_shape)
  clone_shape <- match.arg(clone_shape)

  stopifnot(all(c(cell_id, clone_id) %in% colnames(db)))
  set.seed(seed)

  #filter on particular sequences
  if(!is.null(use_chain)){
    if (!any(use_chain %in% c("IGH", "IGL", "IGK"))) {
      stop("use_chain should be one of IGH, IGL or IGK")
    }
    Plot_db <- db %>%
      dplyr::filter(!!rlang::sym(locus) %in% use_chain)
    
    if(nrow(Plot_db) == 0){
      stop("no cell with an ", paste(use_chain, collapse = " or "), " contig; consider updating the use_chain argument [default = IGH]")
    }
  } else {
    Plot_db <- db
  }
  
  if(productive_only){
    stopifnot(productive %in% colnames(Plot_db))
    Plot_db <- Plot_db %>%
      dplyr::filter(!!rlang::sym(productive))
  }
  
  #filter missing clone_id
  if(any(is.na(Plot_db[[clone_id]]))){
    warning("some cell_ids are not associated with a clone_id (clone_id == NA), will be removed")
    Plot_db <- Plot_db %>%
      dplyr::filter(!is.na(!!rlang::sym(clone_id)))
  }
  
  if (any(duplicated(Plot_db[[cell_id]]))) {
    stop("duplicated ", cell_id, "s, filter before running HexmapClonotypes()")
  }
  
  #order Plot_db based on provided order.by 
  #can be different from color.by but if color.byl = NULL then default to order.by
  order_type <- match.arg(order_type)
  
  if (!is.null(order.by)) {
    stopifnot(order.by %in% colnames(Plot_db))
    Plot_db <- Plot_db %>%
      dplyr::arrange(order.by)
  } else {
    Plot_db <- Plot_db %>%
      dplyr::mutate(
        order_by = "all_sequences"
      )
    order.by <- "order_by"
  }
  
  if(!is.null(color.by)){
    stopifnot(color.by %in% colnames(Plot_db))
  } else {
    color.by <- order.by
  }

  # Step 1: Compute dominant origin per clone and add it to all sequence rows
  dominant_origin_lookup <- Plot_db %>%
    dplyr::count(!!rlang::sym(clone_id), !!rlang::sym(color.by)) %>%
    dplyr::group_by(!!rlang::sym(clone_id)) %>%
    dplyr::slice_max(n, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::rename(dominant_origin = !!rlang::sym(color.by)) %>%
    dplyr::select(!!rlang::sym(clone_id), dominant_origin)

  # Add dominant origin to all rows
  Plot_db <- Plot_db %>%
    left_join(dominant_origin_lookup, by = clone_id)

  # Now count total number of sequences per clone
  clone_sizes <- Plot_db %>%
    dplyr::count(!!rlang::sym(clone_id), name = "n") %>%
    dplyr::left_join(dominant_origin_lookup, by = clone_id) %>%
    dplyr::arrange(desc(n), desc(dominant_origin))

  # Pack within each clone
  pack_within_cloneSquare <- function(n) {
   # Compute number of rows/cols to fit `n` tightly
    cols <- ceiling(sqrt(n))
    rows <- ceiling(n / cols)

    # Hex spacing: flat-topped hexes
    dx <- radius * 3 / 2 # horizontal distance between centers
    dy <- sqrt(3) * radius # vertical distance between centers

    # Generate honeycomb grid positions
    coords <- expand.grid(row = 0:(rows - 1), col = 0:(cols - 1)) %>%
      slice(1:n) %>%
      mutate(
        dx = col * dx,
        dy = row * dy + ifelse(col %% 2 == 1, dy / 2, 0),
        r = radius
      )

    # Center layout around (0, 0)
    coords$dx <- coords$dx - mean(coords$dx)
    coords$dy <- coords$dy - mean(coords$dy)
    
    # reorder from right to left
    coords <- coords %>% dplyr::arrange(desc(dx))

    # Estimate bounding radius for spacing clones apart
    R <- max(sqrt(coords$dx^2 + coords$dy^2)) + radius + padding

    list(coords = coords, R = R)
  }
  
  pack_within_cloneHexagon <- function(n) {
    # Hex spacing: flat-topped hexes, using axial (q, r) coordinates
    dx <- radius * 3 / 2      # horizontal distance between centers (per q step)
    dy <- sqrt(3) * radius    # vertical distance between centers (per r step)
    
    # The 6 unit steps between neighboring hexes in axial coordinates
    directions <- list(c(1, 0), c(1, -1), c(0, -1), c(-1, 0), c(-1, 1), c(0, 1))
    
    # Generate hex positions ring by ring outward from the center (1 center
    # hex, then rings of 6, 12, 18, ... hexes) -- this fills a roughly
    # circular/hexagonal blob instead of a rectangular row x col grid.
    axial <- list(c(0, 0))
    k <- 1
    while (length(axial) < n) {
      hex <- k * directions[[5]]  # jump to the start of ring k
      for (i in 1:6) {
        for (j in seq_len(k)) {
          axial[[length(axial) + 1]] <- hex
          hex <- hex + directions[[i]]
        }
      }
      k <- k + 1
    }
    axial <- axial[seq_len(n)]  # trim to exactly n hexes (may cut a ring short)
    
    q <- vapply(axial, `[`, numeric(1), 1)
    r <- vapply(axial, `[`, numeric(1), 2)
    
    coords <- data.frame(
      dx = dx * q,
      dy = dy * (r + q / 2),
      r = radius
    )
    
    # Center layout around (0, 0)
    coords$dx <- coords$dx - mean(coords$dx)
    coords$dy <- coords$dy - mean(coords$dy)
    
    # reorder from right to left instead of inside/out
    coords <- coords %>% dplyr::arrange(desc(dx))
    
    # Estimate bounding radius for spacing clones apart
    R <- max(sqrt(coords$dx^2 + coords$dy^2)) + radius + padding
    
    list(coords = coords, R = R)
  }
  
  pack_within_cloneCircle <- function(n) {
    # Pack n equal-sized circles (one per sequence) as tightly as possible;
    # circleProgressiveLayout's greedy packing naturally produces a round
    # blob for equal-sized circles, rather than a rectangular grid.
    packed <- packcircles::circleProgressiveLayout(rep(radius, n), sizetype = "radius")
    
    coords <- data.frame(
      dx = packed$x,
      dy = packed$y,
      r  = radius
    )
    
    # Center layout around (0, 0)
    coords$dx <- coords$dx - mean(coords$dx)
    coords$dy <- coords$dy - mean(coords$dy)
    
    # reorder from right to left instead of circular
    coords <- coords %>% dplyr::arrange(desc(dx))
    
    # Estimate bounding radius for spacing clones apart
    R <- max(sqrt(coords$dx^2 + coords$dy^2)) + radius + padding
    
    list(coords = coords, R = R)
  }
  
  pack_within_clone <- function(clone_shape, n) {
    switch(clone_shape,
           square = pack_within_cloneSquare(n),
           hex = pack_within_cloneHexagon(n),
           circle = pack_within_cloneCircle(n),
           stop("Unknown layout")
    )
  }
  
  # Step 2: Lay out clone CENTROIDS (x_c, y_c) for every clone.
  #
  # Baseline: pack ALL clones together by size via
  # packcircles::circleProgressiveLayout() -- larger clones end up closer
  # to the center. 
  # If order_type = "circle" clones of similar sizes are progressively lay out
  # from the outside to the inside based on order.by, corresponding to the default 
  # output from circleProgressiveLayout().
  # If order_type = "pie", for all clone of size up to max_size_order, 
  # we will use the centroid outputs from circleProgressiveLayout() but
  # reorder all clone of size 0 < i < max_size_order based on angle 
  # reusing the computed positions that are technically interchangeable for 
  # clone of identical size as the per-clone hex grid calculation is performed 
  # AFTER centroid_layout calculation and reordering

  #packed_all <- lapply(clone_sizes$n, pack_within_clone)
  packed_all <- lapply(clone_sizes$n, function(x) pack_within_clone(clone_shape, x))
  clone_sizes$R <- sapply(packed_all, function(x) x$R)
  
  centroid_layout <- packcircles::circleProgressiveLayout(clone_sizes$R, sizetype = "radius") %>%
    tibble::as_tibble() %>%
    dplyr::rename(x_c = x, y_c = y)

  centroid_layout[[clone_id]] <- clone_sizes[[clone_id]]
  centroid_layout$R <- clone_sizes$R
  centroid_layout$n <- clone_sizes$n
  centroid_layout$angle <- (atan2(centroid_layout$x_c, centroid_layout$y_c) * 180 / pi) %% 360
  
  if (order_type == "pie") {
    if (is.null(max_size_order)) {
      max_size_order <- max(centroid_layout$n)
    }
    for(i in 1:max_size_order){
      clones_to_reorder <- centroid_layout %>% 
        dplyr::filter(n == i)
      
      if (nrow(clones_to_reorder) > 0) {
        #doublets$angle <- acos(doublets$x_c / sqrt(doublets$x_c^2 + doublets$y_c^2))
        ordered_clones <-  clones_to_reorder %>% dplyr::arrange(angle)
        
        clone_ids <- clones_to_reorder[[clone_id]]
        
        #artificially order singleton clone_id based on order.by infos
        clones_meta <- Plot_db[Plot_db[[clone_id]] %in% clone_ids, , drop = FALSE] %>%
          dplyr::distinct(!!rlang::sym(clone_id), .keep_all = TRUE)
        
        if (!is.null(order.by)) {
          clones_meta <- clones_meta %>%
            dplyr::select(!!rlang::sym(clone_id), !!rlang::sym(order.by)) %>%
            dplyr::arrange(!!rlang::sym(order.by), !!rlang::sym(clone_id))
        } else {
          clones_meta <- clones_meta %>%
            dplyr::select(!!rlang::sym(clone_id)) %>%
            dplyr::arrange(!!rlang::sym(clone_id))
        }
        
        ordered_clones[[clone_id]] <- clones_meta[[clone_id]]
        
        centroid_layout <- centroid_layout %>%
          dplyr::filter(n != i) %>%
          dplyr::bind_rows(ordered_clones)
      }
    }
  }
  
  # Step 3: ReBuild the per-clone hex grid AFTER centroid_layout is finalized, and in
  # centroid_layout's own row order. This keeps clone i's hex grid matched
  # to the correct centroid regardless of which branch above produced the
  # layout (important once row order can differ from clone_sizes, as it
  # does in the pie_order_singletons branch).
  
  #packed_clones <- lapply(centroid_layout$n, pack_within_clone)
  packed_clones <- lapply(centroid_layout$n, function(x) pack_within_clone(clone_shape, x))
  
  # Add positions to each sequence
  Plot_db <- Plot_db %>%
    dplyr::left_join(centroid_layout, by = clone_id) %>%
    dplyr::arrange(desc(n))

  coords_list <- vector("list", nrow(centroid_layout))

  for (i in seq_len(nrow(centroid_layout))) {
    n <- centroid_layout$n[i]
    clone <- centroid_layout[[clone_id]][i]
    subset <- Plot_db %>%
      dplyr::filter(!!rlang::sym(clone_id) == clone)
    if (!is.null(order.by)) {
      subset <- subset %>%
        dplyr::arrange(!!rlang::sym(order.by))
    }
    coords <- packed_clones[[i]]$coords
    coords[[cell_id]] <- subset[[cell_id]]
    coords[[clone_id]] <- clone
    coords$x <- coords$dx + centroid_layout$x_c[i]
    coords$y <- coords$dy + centroid_layout$y_c[i]
    #coords[[color.by]] <- subset[[color.by]]
    coords[[color.by]] <- rep(subset[[color.by]], length.out = nrow(coords))
    
    coords_list[[i]] <- coords
  }

  plot_data <- bind_rows(coords_list)

  # Step 4: Build hexagon coordinates manually
  generate_hex_coords <- function(x_center, y_center, r, id, fill_val) {
    angle <- seq(0, 2 * pi, length.out = 7)
    dplyr::tibble(
      x = x_center + r * cos(angle),
      y = y_center + r * sin(angle),
      group = id,
      fill = fill_val
    )
  }

  if (cell_shape == "hex") {
    hex_df <- purrr::pmap_dfr(
      list(plot_data$x, plot_data$y, plot_data$r, plot_data[[cell_id]], plot_data[[color.by]]),
      function(x, y, r, id, fill_val) {
        angle <- seq(0, 2 * pi, length.out = 7)
        dplyr::tibble(
          x = x + r * cos(angle),
          y = y + r * sin(angle),
          group = id,
          fill = fill_val
        )
      }
    )
  } else {
    hex_df <- plot_data %>%
      dplyr::mutate(x0 = x, y0 = y, group = cell_id, fill = .data[[color.by]])
  }

  # Step 5: Assign colors
  hex_df$fill <- addNA(factor(hex_df$fill))
  fill_levels <- levels(hex_df$fill)
  
  if (is.null(palette)) {
    #colors <- scales::hue_pal()(length(fill_levels))
    if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
      if (requireNamespace("scales", quietly = TRUE)) {
        message("RColorBrewer not installed — switching to scales::hue_pal()")
        colors <- scales::hue_pal()(length(fill_levels))
      } else {
        message("RColorBrewer and scales not installed — switching to basic color scheme")
        colors <- grDevices::colors()[sample(1:655, length(fill_levels))]
      }
    }
    if (length(fill_levels) <= 12) {
      colors <- RColorBrewer::brewer.pal(n = max(3, length(fill_levels)), name = "Paired")
    } else {
      # This uses colorRampPalette to interpolate the "Paired" palette for any number of levels
      colors <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 12, name = "Paired"))(length(fill_levels))
    }
    names(colors) <- fill_levels
  } else {
    colors <- palette
    missing_levels <- setdiff(fill_levels, names(colors))
    if (length(missing_levels) > 0) {
      message(paste0("Palette is incomplete. Generating colors for ", length(missing_levels), " missing levels."))
      if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
        if (requireNamespace("scales", quietly = TRUE)) {
          message("RColorBrewer not installed — switching to scales::hue_pal()")
          missing_colors <- scales::hue_pal()(length(missing_levels))
        } else {
          message("RColorBrewer and scales not installed — switching to basic color scheme")
          missing_colors <- grDevices::colors()[sample(1:655, length(missing_levels))]
        }
      }
      if (length(missing_levels) <= 12) {
        missing_colors <- RColorBrewer::brewer.pal(n = length(missing_levels), name = "Paired")
      } else {
        # This uses colorRampPalette to interpolate the "Paired" palette for any number of levels
        missing_colors <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 12, name = "Paired"))(length(missing_levels))
      }
      names(missing_colors) <- missing_levels
      colors <- c(colors, missing_colors)
    }
  }
  colors <- colors[fill_levels]

  # Step 6: Plot
  p <- ggplot2::ggplot(hex_df, ggplot2::aes(x = x, y = y, group = group, fill = fill)) +
    {
      if (cell_shape == "hex") {
        ggplot2::geom_polygon(color = NA, alpha = 0.9)
      } else {
        ggforce::geom_circle(aes(x0 = x0, y0 = y0, r = r), color = NA, alpha = 0.9)
      }
    } +
    ggplot2::coord_equal() +
    ggplot2::scale_fill_manual(
      values = colors
      ) +
    ggplot2::theme_void() +
    ggplot2::labs(title = title, fill = color.by)

  # Step 7 (optional): 
  # draw a small set of SHARED concentric "target" rings across the whole plot, 
  # one per clone-size bin, rather than an outline around every individual clone.
  #
  # Bins are ordered from largest clone size (innermost ring) to smallest
  # / singletons (outermost ring). For each bin, we find how far any
  # clone belonging to that bin *or a larger-size bin* reaches from the
  # origin, and draw the ring there. This guarantees properly nested,
  # non-crossing circles: the outermost ring (singletons, size 1) encloses
  # the entire plot; the innermost ring encloses just the biggest clones.
  
  if (!is.null(highlight_sizes)) {
    breaks_vec <- c(0, sort(unique(highlight_sizes)), Inf)
    
    if (is.null(size_labels)) {
      size_labels <- vapply(seq_len(length(breaks_vec) - 1), function(i) {
        lo <- breaks_vec[i] + 1
        hi <- breaks_vec[i + 1]
        if (is.infinite(hi)) {
          paste0(">", breaks_vec[i])
        } else if (lo == hi) {
          as.character(lo)
        } else {
          paste0(lo, "-", hi)
        }
      }, character(1))
    }
    
    # size_labels is ascending by size (e.g. "1", "2-5", "6-10", ">10")
    centroid_layout$size_bin <- cut(
      centroid_layout$n,
      breaks = breaks_vec,
      labels = size_labels,
      right = TRUE
    )
    centroid_layout$dist_reach <- sqrt(centroid_layout$x_c^2 + centroid_layout$y_c^2) + centroid_layout$R
    
    # process bins from LARGEST clone size to smallest (size 1 last),
    # since larger clones sit closer to the origin
    bin_levels_desc <- rev(size_labels)
    
    ring_radius <- numeric(length(bin_levels_desc))
    cum_max <- 0
    for (i in seq_along(bin_levels_desc)) {
      lvl <- bin_levels_desc[i]
      reach_this_bin <- centroid_layout$dist_reach[centroid_layout$size_bin == lvl]
      if (length(reach_this_bin) > 0) {
        cum_max <- max(cum_max, max(reach_this_bin))
      }
      ring_radius[i] <- cum_max - 1
    }
    
    ring_df <- dplyr::tibble(
      size_bin = factor(bin_levels_desc, levels = bin_levels_desc),
      r = ring_radius
    )
    
    # Rings on the main plot: plain black dotted circles, no color legend
    # generated from this layer (the legend is built separately below).
    p <- p +
      ggforce::geom_circle(
        data = ring_df,
        ggplot2::aes(x0 = 0, y0 = 0, r = r),
        inherit.aes = FALSE, 
        color = "black", 
        linetype = size_line_type,
        fill = NA, 
        linewidth = 0.5
      )
    
    # --- Standalone bullseye legend: evenly spaced concentric circles
    # (not to scale with the main plot), each band labeled with its
    # size-bin, from largest clone size (center) to size 1 (outer edge). ---
    n_bins <- nrow(ring_df)
    legend_r <- seq_len(n_bins)             # evenly spaced: 1, 2, 3, ...
    label_r  <- legend_r - 0.5              # place label mid-band
    label_r[1] <- 0                         # innermost label at the center
    
    legend_circles_df <- dplyr::tibble(r = legend_r)
    legend_labels_df <- dplyr::tibble(
      r = label_r,
      label = as.character(ring_df$size_bin)
    )
    
    size_legend <- ggplot2::ggplot() +
      ggforce::geom_circle(
        data = legend_circles_df,
        ggplot2::aes(x0 = 0, y0 = 0, r = r),
        color = "black", linetype = size_line_type, fill = NA, linewidth = 0.5
      ) +
      ggplot2::geom_text(
        data = legend_labels_df,
        ggplot2::aes(x = 0, y = r, label = label),
        size = 3
      ) +
      ggplot2::coord_equal(clip = "off") +
      ggplot2::theme_void() +
      ggplot2::labs(title = "Clone size")
    
    if (requireNamespace("patchwork", quietly = TRUE)) {
      p <- p + size_legend + patchwork::plot_layout(widths = c(4, 1))
    } else {
      message("Optional: 'patchwork' not installed — returning list(plot = ..., size_legend = ...) instead of a combined figure.")
      p <- list(plot = p, size_legend = size_legend)
    }
  }
  
  if (return_coords) {
    return(list(plot = p, coords = plot_data, centroids = centroid_layout, color.by = color.by, palette = colors))
  } else {
    return(p)
  }
}

#### Function to plot interactive hexmaps from repertoire data ####
#' Plots an interactive hexmap plots using plotly
#'
#' \code{iHexmapClonotypes} Plots individual interactive hexmap plots using plotly
#' @param db         an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param show_info which additional info to show in the hover text besides cell_id, clone_id, clone_size and color.by group
#' @param title     title for plot [default: "Interactive Clonotype Map"]
#' @param cell_size size of individual circles
#' @param use_webgl whether to use plotly::toWebGL() for plotting, defaults to TRUE for big datasets (>2000 cell_ids)
#' @param ... additional arguments to pass to SingleHexmapClonotypes
#'
#' @return an interactive hexmap plot
#'
#' @export
#' 

iHexmapClonotypes <- function(db,
                              show_info = NULL, 
                              title = "Interactive Clonotype Map",
                              cell_id = "cell_id",
                              clone_id = "clone_id",
                              cell_size = 5,
                              use_webgl = TRUE,
                              ...) {
  
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required for interactive plots.")
  }
  
  # Step 1: Get the coordinates from the original function
  results <- SingleHexmapClonotypes(
    db = db,
    cell_shape = "circle", # fixed for optimal compatibility with plotly
    return_coords = TRUE,
    ...
  )
  
  plot_coords <- results$coords
  centroids   <- results$centroids
  # Use the palette generated inside SingleHexmapClonotypes
  color.by <- results$color.by 
  final_palette <- results$palette 
  names(final_palette)[names(final_palette) == "<NA>"] <- "NA"
  
  #ensure palette is in hex format for plotly
  final_palette <- sapply(final_palette, ensure_hex)
  
  # Step 2: BUILD THE MASTER DATA FRAME
  
  # Start with coordinates (which now contain: x, y, cell_id, clone_id)
  plot_df <- plot_coords 
  
  # Import additional informations to pass to hover text
  if(!is.null(show_info)){
    show_info <- show_info[!show_info %in% c(cell_id, clone_id, color.by)]
    missing_info <- setdiff(show_info, colnames(db))
    if(length(missing_info)>0){
      warning("missing the following columns in the provided dataframe to show all requested info: ", paste(missing_info, collapse="; "))
      }
    if(length(show_info)>0){
      plot_df <- plot_df %>%
        dplyr::left_join(
          db %>% dplyr::select(!!!rlang::syms(c(show_info, cell_id))), 
          by = dplyr::join_by(!!rlang::sym(cell_id))
        )
    }
  }
  # Join the size 'n' from centroids using the clone_id
  plot_df <- plot_df %>%
    dplyr::left_join(
      centroids %>% dplyr::select(!!rlang::sym(clone_id), n), 
      by = dplyr::join_by(!!rlang::sym(clone_id))
    )
  
  # Step 3: PRE-CALCULATE VECTORS (Avoids all Formula/Symbol errors)
  group_vector <- as.character(plot_df[[color.by]])
  
  if (all(is.na(group_vector))) {
    warning("Coloring column not found in joined data. Plot will be monochrome.")
    group_vector <- rep("Default", length(group_vector))
    # Ensure our palette has a "Default" color to prevent the Warning
    if (!"Default" %in% names(final_palette)) {
      final_palette <- c(final_palette, "Default" = "grey")
    }
  } else {
    # Convert actual NA values to the string "NA"
    group_vector[is.na(group_vector)] <- "NA"
  }
  
  plot_df$group_name <- group_vector
  
  # Create the hover text vector
  hover_text <- paste0(
    "<b>cell_id:</b> ", as.character(plot_df[[cell_id]]), "<br>",
    "<b>clone_id:</b> ", as.character(plot_df[[clone_id]]), "<br>",
    "<b>clone_size:</b> ", as.character(plot_df$n), "<br>",
    "<b>", color.by, ":</b> ", group_vector, "<br>"
  )
  
  # Append any additional requested info
  if (!is.null(show_info)) {
    if (length(show_info)>0) {
      for (info in show_info) {
        if (info %in% colnames(plot_df)) {
          # Format as <b>ColumnName:</b> Value
          hover_text <- paste0(hover_text, "<br><b a>", info, ":</b> ", as.character(plot_df[[info]]))
        }
      }
    }
  }
  plot_df$hover_text <- hover_text
  
  # Step 4: BUILD PLOTLY BY ADDING TRACES INDIVIDUALLY
  # Start with an empty plotly object
  p <- plotly::plot_ly()
  
  unique_groups <- unique(plot_df$group_name)
  
  for(grp in unique_groups) {
    # Filter data for just this group
    group_data <- plot_df[plot_df$group_name == grp, ]
    
    # Get the exact hex color from the palette
    grp_color <- final_palette[grp]
    if(is.na(grp_color)) grp_color <- "grey"
    
    # Add this group as a separate trace
    p <- p %>% plotly::add_markers(
      data = group_data,
      x = ~x,
      y = ~y,
      name = grp, # This sets the legend name
      text = ~hover_text,
      hoverinfo = 'text',
      marker = list(
        color = grp_color, # Direct hex assignment
        size = cell_size,
        opacity = 1, 
        line = list(width = 0)
      )
    )
  }
  
  # Final Layout
  p <- p %>% plotly::layout(
    title = title,
    xaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE, fixedrange = FALSE),
    yaxis = list(title = "", showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE, scaleanchor = "x", scaleratio = 1),
    legend = list(title = list(text = color.by), orientation = "v"),
    showlegend = TRUE,
    plot_bgcolor = 'rgba(0,0,0,0)',
    paper_bgcolor = 'rgba(0,0,0,0)'
  )
  
  if (use_webgl && nrow(plot_df) > 2000) {
    p <- plotly::toWebGL(p)
  }
  
  return(p)
}

#### Function to plot CDR3 logos from repertoire data ####
#' Plots multiple individual CDR3 logo plots and save as pdf
#'
#' \code{CDR3logos} Batch plot individual CDR3 logo plots and save as pdf
#' @param db            an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param split.by      name of column to use to group sequences.
#' @param locus         name of the column containing locus identifier.
#' @param use_chains    name of the chain to plot. [default: heavy]
#' @param seq_type      'Ig' or 'TCR'
#' @param heavy         heavy chains to be used. if set to NULL, will default to IGH for Ig and TRB/TRD for TCR.
#' @param light         light chains to be used. if set to NULL, will default to IGL/IGK for Ig and TRA/TRG for TCR.
#' @param trim_junction whether to plot only the cdr3 when a junction is provided
#' @param junction      name of the column were junction sequences are stored. a default list for AIRR junction and junction_aa column is provided.
#' @param junction_type nt or aa
#' @param method        pass to ggseqlogo, method to used for plotting logo [default: "prob"]
#' @param plots_folder  path to folder for saving plots
#' @param min_size      minimun size of clones to plot
#' @param clone_id      name of the column containing clones identifier.
#' @param plot_all      whether to plot all sequence, avoids a warning message if no locus information is provided.
#' @param save_plot     whether to save the plot as a pdf
#' @param save_as       whether to save as 'pdf' or 'png'
#' @param return_plot   whether to return the ggplot object
#'
#' @return a ggseqlogo plot
#'
#' @import dplyr
#'
#' @export

CDR3logos <- function(db,
                      split.by = NULL,
                      locus = "locus",
                      seq_type = c("Ig", "TCR"),
                      use_chains = c("heavy", "light", "all"),
                      heavy = NULL,
                      light = NULL,
                      trim_junction = FALSE,
                      junction = list("aa" = "junction_aa", "dna" = "junction"),
                      junction_type = c("aa", "dna"),
                      method = c("prob", "bits"),
                      plots_folder = "VDJ_Clones/CDR3_logo",
                      min_size = 1,
                      clone_id = "clone_id",
                      plot_all = FALSE,
                      save_plot = TRUE,
                      save_as = c("pdf", "png"),
                      return_plot = FALSE) {
                          
  seq_type <- match.arg(seq_type)

  if (is.null(heavy)) {
    if (seq_type == "Ig") {
      heavy <- "IGH"
    }
    if (seq_type == "TCR") {
      heavy <- c("TRB", "TRD")
    }
  }
  if (is.null(light)) {
    if (seq_type == "Ig") {
      light <- c("IGK", "IGL")
    }
    if (seq_type == "TCR") {
      light <- c("TRA", "TRG")
    }
  }

  # define chains to be used:
  use_chains <- match.arg(use_chains)

  if (!use_chains %in% c("heavy", "light")) {
    stop("use_chains must be one of heavy or light.")
  } else {
    if (use_chains == "heavy") {
      chains <- heavy
    } else {
      chains <- light
    }
  }

  if (!locus %in% colnames(db)) {
    if (!plot_all) {
      warning("No locus information provided, plotting all sequences")
    }
    db$locus <- "all"
    chains <- "all"
  }

  junction_type <- match.arg(junction_type)
  if (!junction_type %in% c("aa", "dna")) {
    stop("Choosen 'junction_type' should be one of 'aa' or 'dna', defaulting to 'prob'.")
  }
  if (is.list(junction)) {
    junction_column <- junction[[junction_type]]
  } else {
    junction_column <- junction[1]
  }
  if (!junction_column %in% colnames(db)) {
    stop("missing '", junction_column, "' column in provided dataframe")
  }

  if (is.null(split.by)) {
    split <- FALSE
    db <- db %>%
      dplyr::mutate(
        All_sequences = "all_sequences"
      )
    split.by <- "All_sequences"
  } else {
    split <- TRUE
  }

  # if clone_id is in split.by, make sure clone_id is always at the end and returns a warning if not all cdr3s in a clone are the same length
  if (clone_id %in% split.by) {
    split.by <- c(split.by[split.by != clone_id], clone_id)
    warn_length <- TRUE
  } else {warn_length <- FALSE}

  groups <- db %>%
    dplyr::filter(!!rlang::sym(locus) %in% chains) %>%
    dplyr::group_by(!!!rlang::syms(split.by)) %>%
    dplyr::mutate(
      group_size = n()
    ) %>%
    dplyr::filter(group_size >= min_size) %>%
    dplyr::group_nest()

  plots <- purrr::map(groups$data, ~ SingleCDR3logo(
    junctions = .x[[junction_column]],
    trim_junction = trim_junction,
    junction_type = junction_type,
    method = method,
    warn_length = warn_length,
    return = "all"
  ))

  if (split) {
    group_names <- groups %>%
      dplyr::select(-data) %>%
      dplyr::mutate(id = purrr::pmap_chr(., ~ paste(..., sep = "_"))) %>%
      dplyr::pull(id)
  } else {
    group_names <- "All_sequences"
  }

  names(plots) <- group_names

  if (save_plot) {
    if (!stringr::str_ends(plots_folder, "/")) {
      plots_folder <- paste0(plots_folder, "/")
    }
    if (isFALSE(dir.exists(plots_folder))) {
      dir.create(plots_folder)
    }
    for (i in seq_along(plots)) {
      g <- plots[[i]][[1]]
      width = ((2 + as.numeric(levels(plots[[i]][[2]]$cdr3_length[1]))) / 4)
      name <- names(plots)[i]

      save_as <- match.arg(save_as)
      if (save_as == "pdf") {
        ggsave(g, filename = paste0(plots_folder, "/", name, "_CDR3_logo.pdf"), width = width, height = 2)
      }
      if (save_as == "png") {
        png(filename = paste0(plots_folder, "/", name, "_CDR3_logo.png"), width = width, height = 2)
        plot(g)
        dev.off()
      }
    }
  }
  if (return_plot) {
    return(plots)
  }
}

#### Function to plot a single CDR3 logo from repertoire data ####
#' returns one CDR3 logo plot
#'
#' \code{SingleCDR3logo} returns one CDR3 logo plot
#' @param junctions     a vector of sequences.
#' @param junction_type nt or aa
#' @param trim_junction whether to plot only the cdr3 when a junction is provided
#' @param method        pass to ggseqlogo, method to used for plotting logo [default: "prob"]
#' @param warn_length   whether to send a warning if sequences are of different lengths
#' @param return        whether to simply return the ggplot object or a list containing the ggplot object [default: "plot"] as well as information regarding the sequences lengths ["all"]
#'
#' @return a ggseqlogo plot or a named list with a ggseqlogo plot, a recap table of the length of all sequences provided and a vector of all sequences provided
#'
#' @import dplyr
#'
#' @keywords internal
#' 

SingleCDR3logo <- function(junctions,
                           junction_type = c("aa", "dna"),
                           trim_junction = FALSE,
                           method = c("prob", "bits"),
                           warn_length = FALSE,
                           return = c("plot", "all")) {
                         
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("Optional: 'ggplot2' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(ggplot2))

  if (!requireNamespace("ggseqlogo", quietly = TRUE)) {
    message("Optional: 'ggseqlogo' not installed — skipping plot.")
    return(invisible(NULL))
  }

  return <- match.arg(return)

  method <- match.arg(method)
  if (!method %in% c("prob", "bits")) {
    warning("Choosen 'method' for ggseqlogo should be one of 'prob' or 'bits', defaulting to 'prob'.")
    method <- "prob"
  }

  junction_type <- match.arg(junction_type)
  if (!junction_type %in% c("aa", "dna")) {
    stop("Choosen 'junction_type' should be one of 'aa' or 'dna', defaulting to 'prob'.")
  }

  lengths <- as.data.frame(table(nchar(junctions))) %>%
    dplyr::rename(
      nb_seq = Freq,
      cdr3_length = Var1
    )
  if (nrow(lengths) == 1) {
    if (trim_junction) {
      if (junction_type == "aa") {
        junctions <- Biostrings::AAStringSet(junctions)
        # removing first and last AA from junction
        junctions <- subseq(junctions, start = 2, end = -2)
        junctions <- as.character(junctions)
      }
      if (junction_type == "dna") {
        junctions <- Biostrings::DNAStringSet(junctions)
        # removing first three and last three AA from junction
        junctions <- subseq(junctions, start = 4, end = -4)
        junctions <- as.character(junctions)
      }
    }
  }
  if (nrow(lengths) > 1) {
    method <- "bits" # using Prob doesn't take '-' generated by gaps in the alignments into consideration
    if (warn_length) {
      warning("presence of clones with different cdr3 length")
    }
    if (!requireNamespace("ggseqlogo", quietly = TRUE)) {
      message("Alignement needed for cdr3s/junctions of variable length: 'msa' not installed — skipping plot. [try: BiocManager::install('msa')]")
      return(invisible(NULL))
    }
    if (junction_type == "aa") {
      junctions <- Biostrings::AAStringSet(junctions)
      if (trim_junction) {
        # removing first and last AA from junction
        junctions <- subseq(junctions, start = 2, end = -2)
      }
      junctions <- msa::msa(junctions, method = "ClustalW")
      junctions <- as.character(junctions)
    }
    if (junction_type == "dna") {
      junctions <- Biostrings::DNAStringSet(junctions)
      if (trim_junction) {
        # removing first three and last three AA from junction
        junctions <- subseq(junctions, start = 4, end = -4)
      }
      junctions <- msa::msa(junctions, method = "ClustalW")
      junctions <- as.character(junctions)
    }
  }
  g <- ggseqlogo::ggseqlogo(junctions, seq_type = junction_type, method = method)
  p <- list(g, lengths, junctions)
  names(p) <- c("cdr3_logo", "cdr3_length", "cdr3s")
  if (return == "plot") {
    return(g)
  }
  if (return == "all") {
    return(p)
  }
}

#### Plot frequencies of VH/VL pairing ####
#' Plot frequencies of VH/VL pairing
#'
#' \code{plotVGenePairing} Plot frequencies of VH/VL pairing
#' @param db        an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param split.by  name of column to use to group sequence.
#' @param groups_to_plot which groups to plot
#' @param plots_folder name for export folder [default: "Vgene_plots"]
#' @param downsample_clones whether to reduce clone to one value
#' @param locus     name of column containing locus values.
#' @param heavy     which chain to use as heavy chain [default: "IGH"], each cell should only have one contig for this chain
#' @param light     which chain to use as hlights chain [default: "IGH"], each cell should only have one contig for this chain
#' @param v_call    name of column containing v calls.
#' @param clone_id  name of column containing clone affiliations.
#' @param plot_freq whether to plot frequenceis (TRUE) or absolute counts (FALSE) [#TODO]
#' @param plot_significance whether to highlight significant differences between group 1 and other groups (red borders for dots)
#' @param ref       which group in groups_to_plot to use as ref. [default: first group in groups_to_plot]
#' @param save_plot whether to save the plot.
#' @param save_as   options for plot saving format (pdf or png)
#' @param filename  name for saved file 
#' @param return_plot whether to return the plot as a ggplot object
#'
#' @return a ggplot object with associated frequency and binomial test results for inputed data.
#'
#' @import dplyr
#' @import tidyr
#' @import tibble
#'
#' @export

plotVGenePairing <- function(db,
                             split.by = NULL, # max one column
                             groups_to_plot = NULL,
                             plots_folder = "Vgene_plots",
                             downsample_clones = FALSE,
                             locus = "locus",
                             seq_type = c("Ig", "TCR"),
                             v_call = "v_call",
                             h_level = c("gene", "family", "allele"),
                             l_level = c("gene", "family", "allele"),
                             invert_axis = FALSE,
                             clone_id = "clone_id",
                             plot_freq = TRUE,
                             plot_significance = FALSE,
                             ref = NULL,
                             save_plot = FALSE,
                             save_as = c("pdf", "png"),
                             filename = NULL,
                             height = NULL,
                             width = NULL,
                             return_plot = TRUE,
                             n_col = 2) {
                         
  save_as <- match.arg(save_as)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("Optional: 'ggplot2' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(ggplot2))

  seq_type <- match.arg(seq_type)

  if (seq_type == "Ig") {
    heavy <- "IGH"
    light <- c("IGK", "IGL")
  }
  if (seq_type == "TCR") {
    heavy <- c("TRB", "TRD")
    light <- c("TRA", "TRG")
  }
  
  h_level <- match.arg(h_level)
  if(!h_level %in% c("gene", "family", "allele")){
    warning("'h_level' must be one of allele, gene or family, defaulting to 'gene'")
    h_level <- "gene"
  }
  if(h_level == "allele"){h_level <- "call"}
  l_level <- match.arg(l_level)
  if(!l_level %in% c("gene", "family", "allele")){
    warning("'l_level' must be one of allele, gene or family, defaulting to 'gene'")
    l_level <- "gene"
  }
  if(l_level == "allele"){l_level <- "call"}
  
  if (!clone_id %in% colnames(db)) {
    stop(paste0("missing", clone_id, "collumn"))
  }

  if (is.null(split.by)) {
    split.by <- "all"
    db$all <- "all sequences"
  }

  if (!is.null(groups_to_plot)) {
    if (any(!groups_to_plot %in% levels(as.factor(db[[split.by]])))) {
      warning("The following group(s) to plot are not found in the ", split.by, " column, will be removed.")
      groups_to_plot <- groups_to_plot[groups_to_plot %in% levels(as.factor(db[[split.by]]))]
    }
    db <- db %>%
      dplyr::filter(!!rlang::sym(split.by) %in% groups_to_plot) %>%
      dplyr::mutate(
        !!rlang::sym(split.by) := factor(!!rlang::sym(split.by), levels = groups_to_plot)
      )
  }

  # Reformat the dataframe
  db <- db %>%
    dplyr::mutate(
      v_gene = alakazam::getGene(v_call, first = TRUE, collapse = TRUE, strip_d = TRUE, omit_nl = FALSE, sep = ","),
      v_family = alakazam::getFamily(v_call, first = TRUE, collapse = TRUE, strip_d = TRUE, omit_nl = FALSE, sep = ","),
      locus_simplified = ifelse(locus %in% heavy, "heavy", ifelse(locus %in% light, "light", NA))
    )

  if (any(is.na(db$locus_simplified))) {
    n_NA <- length(db$locus_simplified[is.na(db$locus_simplified)])
    db <- db %>%
      dplyr::filter(is.na(locus_simplified))
    warning(n_NA, " contigs removed as non ", paste(heavy, collapse = ", "), " or ", paste(light, collapse = ", "))
  }

  # [optional] Select only only representant per clone:
  if (downsample_clones) {
    db <- db %>%
      dplyr::select(cell_id, v_call, v_gene, v_family, locus_simplified, !!rlang::sym(split.by), clone_id) %>%
      dplyr::group_by(clone_id, locus_simplified) %>%
      dplyr::summarise(
        cell_id = unique(cell_id)[1],
        !!rlang::sym(split.by) := unique(!!rlang::sym(split.by))[1],
        v_call = unique(v_call)[1],
        v_gene = unique(v_gene)[1],
        v_family = unique(v_family)[1],
        locus_simplified = unique(locus_simplified)[1],
        .groups = "drop"
      )
  } else {
    db <- db %>%
      dplyr::select(cell_id, v_call, v_gene, v_family, locus_simplified, !!rlang::sym(split.by))
  }

  # Calculate pairing frequencies in cells with paired VH and VL:
  db_wide <- db %>%
    tidyr::pivot_wider(names_from = locus_simplified, values_from = c(v_call, v_gene, v_family)) %>%
    dplyr::rename(
      VH = !!rlang::sym(paste0("v_", h_level, "_heavy")),
      VL = !!rlang::sym(paste0("v_", l_level, "_light"))
    ) %>%
    tidyr::drop_na(VH, VL, !!rlang::sym(split.by))

  # pair_counts <- df_wide %>%
  #  dplyr::count(heavy, light)

  pair_freq <- db_wide %>%
    dplyr::count(!!rlang::sym(split.by), VH, VL) %>%
    dplyr::group_by(!!rlang::sym(split.by)) %>%
    dplyr::mutate(freq = n / sum(n)) %>%
    dplyr::ungroup()

  # Ensure full VH-VL grid for both groups (fill missing with 0 freq)
  all_combinations <- tidyr::expand_grid(
    !!rlang::sym(split.by) := unique(pair_freq[[split.by]]),
    VH = unique(pair_freq$VH),
    VL = unique(pair_freq$VL)
  )

  pair_freq_complete <- all_combinations %>%
    dplyr::left_join(pair_freq, by = c(split.by, "VH", "VL")) %>%
    tidyr::replace_na(list(freq = 0))

  groups <- levels(as.factor(pair_freq_complete[[split.by]]))
  if (any(is.null(ref), !ref %in% groups)) {
    ref <- groups[1]
  }

  # Create expected frequency matrix from the first group in the list:
  expected_db <- pair_freq_complete %>%
    dplyr::filter(!!rlang::sym(split.by) == ref) %>%
    dplyr::group_by(VH, VL) %>%
    dplyr::mutate(
      total = ifelse(is.na(n), 0, n),
      expected_p = freq
    )

  # TODO add possibility to import external Expected_freq_matrix (and then do binomial test on all groups)
  # Convert to a matrix for lookup
  expected_freq_matrix <- expected_db %>%
    dplyr::select(VH, VL, expected_p) %>%
    tidyr::pivot_wider(names_from = VL, values_from = expected_p) %>%
    tibble::column_to_rownames("VH") %>%
    as.matrix()

  # Apply binomial tests to Group 2
  # Total counts for group B
  db_b_list <- lapply(groups[!groups == ref], FUN = function(group) {
    total_in_group <- pair_freq_complete %>%
      dplyr::filter(!!rlang::sym(split.by) == group) %>%
      dplyr::mutate(
        total = ifelse(is.na(n), 0, n)
      ) %>%
      dplyr::pull(total)

    db_group <- pair_freq_complete %>%
      dplyr::filter(!!rlang::sym(split.by) == group) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        n = ifelse(is.na(n), 0, n),
        expected_p = expected_freq_matrix[VH, VL],
        pval = binom.test(x = n, n = sum(total_in_group), p = expected_p, alternative = "two.sided")$p.value
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        pval_adj = p.adjust(pval, method = "fdr"),
        "Significance (p < 0.05)" = pval_adj < 0.05
      )
    return(db_group)
  })

  db_plot <- pair_freq_complete %>%
    dplyr::filter(!!rlang::sym(split.by) == groups[1]) %>%
    dplyr::mutate(pval = NA, pval_adj = NA, "Significance (p < 0.05)" = FALSE) %>%
    dplyr::bind_rows(db_b_list)

  if (plot_significance) {
    if(!invert_axis){
      p <- ggplot2::ggplot(db_plot %>% dplyr::filter(freq > 0) %>% dplyr::arrange(freq), ggplot2::aes(x = VL, y = VH)) +
        ggplot2::geom_point(ggplot2::aes(size = freq, fill = freq, color = !!rlang::sym("Significance (p < 0.05)")), shape = 21, stroke = 0.5) +
        ggplot2::scale_color_manual(
          values = c("TRUE" = "red", "FALSE" = "black"),
          guide = "legend"
        )
    } else {
      p <- ggplot2::ggplot(db_plot %>% dplyr::filter(freq > 0) %>% dplyr::arrange(freq), ggplot2::aes(x = VH, y = VL)) +
        ggplot2::geom_point(ggplot2::aes(size = freq, fill = freq, color = !!rlang::sym("Significance (p < 0.05)")), shape = 21, stroke = 0.5) +
        ggplot2::scale_color_manual(
          values = c("TRUE" = "red", "FALSE" = "black"),
          guide = "legend"
        )
    }
  } else {
    if(!invert_axis){
      p <- ggplot2::ggplot(db_plot %>% dplyr::filter(freq > 0) %>% dplyr::arrange(freq), ggplot2::aes(x = VL, y = VH)) +
        ggplot2::geom_point(ggplot2::aes(size = freq, fill = freq), shape = 21, stroke = 0.5)
    } else {
      p <- ggplot2::ggplot(db_plot %>% dplyr::filter(freq > 0) %>% dplyr::arrange(freq), ggplot2::aes(x = VH, y = VL)) +
        ggplot2::geom_point(ggplot2::aes(size = freq, fill = freq), shape = 21, stroke = 0.5)
    }
  }
  p <- p +
    # scale_fill_gradientn(
    #  colors = c("white", "cornflowerblue", "yellow", "red"),
    #  values = scales::rescale(c(0, 0.25, 0.5, 1)),
    #  limits = c(0, max(pair_freq_complete$freq)),
    #  name = "Frequency"
    # ) +
    ggplot2::scale_fill_viridis_c(
      option = "D",
      direction = 1,
      limits = c(0, max(pair_freq_complete$freq)),
      name = "Frequency"
    ) +
    ggplot2::scale_size(range = c(2, 6), name = "Frequency") +
    ggplot2::scale_y_discrete(limits = rev) +
    ggplot2::facet_wrap(vars(!!rlang::sym(split.by)), ncol = n_col) +
    ggplot2::labs(
      title = "VH/VL Pairing",
      x = "VL", y = "VH"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.text.y = ggplot2::element_text(size = 6),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 6),
      legend.position = "right"
    )

  if (save_plot) {
    if (!stringr::str_ends(plots_folder, "/")) {
      plots_folder <- paste0(plots_folder, "/")
    }
    if (isFALSE(dir.exists(plots_folder))) {
      dir.create(plots_folder)
    }
    
    filename <- paste0(plots_folder, ifelse(is.null(filename), "VGene-pairing", gsub(".pdf", "", gsub(".png", "", filename))))
    
    n_y <- ifelse(invert_axis, length(unique(dplyr::filter(db_plot, freq > 0)$VL)), length(unique(dplyr::filter(db_plot, freq > 0)$VH)))
    n_x <- ifelse(invert_axis, length(unique(dplyr::filter(db_plot, freq > 0)$VH)), length(unique(dplyr::filter(db_plot, freq > 0)$VL)))
    n_row <- ceiling(length(groups) / n_col)
    
    if (is.null(height)) {
      height <- (0.1 * n_y)*n_row + 1.5
    }
    if (is.null(width)){
      width <- (0.12 * n_x)*n_col + 2
    }
    
    if (save_as == "pdf") {
      pdf(file = paste0(filename, ".pdf"), height = height, width = width)
      plot(p)
      dev.off()
    }
    if (save_as == "png") {
      png(filename = paste0(filename, ".png"), height = height, width = width)
      plot(p)
      dev.off()
    }
  }

  if (return_plot) {
    return(p)
  }
}


#### Function to plot Circos Plots highlighting shared clones between sub-repertoire ####
#' Plots multiple circos plots and save them as pdf
#'
#' \code{CircosClonotypes} Plots multiple donut plots and save them as pdf
#' @param db        an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param prefix    prefix to use for saved files
#' @param split.by  name of column to use to group sequence before plotting individual cirscoplots.
#' @param ...       arguments to be passed to SingleDonutPlotClonotypes()
#'
#' @return
#' saved pdf for as many donut plots as there are groups in the dataframe as defined by the split.by argument.
#' if the split.by argument points to more than one column, will group the dataset based on the first element(s) of the split.by argument
#' and keep only the last as split.by argument of the SingleDonutPlotClonotypes function.
#'
#' @details
#' db should be an AIRR formated database with a defined "clone_id" column
#' Defines clones to plot and colors based on clones properties:
#' Expanded clone = clone size >1 in one donor
#' Shared clone = clone found in at least two donors
#' Persisting clone = clone found in at least two time points and/or pop
#' Color choice:
#' Single Greys scale based on clone size in that donor (to account for sampling): "white" = singlets, "black"= biggest clone in all donors
#' Color for shared clones between donors
#' highlight = c("expanded", "top5")
#' Consistent color throughout time-points for persisting-expanded clones
#' Grey for non-persisting expanded clones
#' White for non expanded clones and regroup all sequences found only once in the dataset (non-persisting/non-expanded)
#'
#' @import dplyr
#' @importFrom purrr map
#'
#' @export

CircosClonotypes <- function(db,
                             split.by = NULL,
                             prefix = NULL,
                             return_plot = FALSE,
                             ...) {
  
  # library(dplyr, quiet = TRUE)
  
  if (is.null(split.by)) {
    if (!return_plot) {
      SingleCircosClonotypes(db, 
                             prefix = prefix,
                             return_plot = FALSE,
                             ...)
    } else {
      grob <- SingleCircosClonotypes(db, 
                                     prefix = prefix,
                                     return_plot = TRUE,
                                     ...)
      return(grob)
    }
  } else {
    if (!split.by %in% colnames(db)) {
      stop("split.by column does not exist in provided dataframe")
    }
    plot_group_circos <- function(data) {
      # Extract group name
      group_name <- unique(data[[split.by[1]]])
      if (length(split.by) > 1) {
        for (i in seq(2, length(split.by))) {
          group_name <- paste0(group_name, "_", unique(data[[split.by[i]]]))
        }
      }
      
      # Plot data
      if (!return_plot) {
        SingleCircosClonotypes(data,
                               prefix = paste(c(prefix, group_name), collapse = "_"),
                               return_plot = FALSE,
                               ...
        )
      } else {
        grobs <- SingleCircosClonotypes(data,
                                        prefix = paste(c(prefix, group_name), collapse = "_"),
                                        return_plot = TRUE,
                                        ...
        )
        return(grobs)
      }
    }
    
    grouped <- db %>%
      dplyr::group_by(!!!rlang::syms(split.by))
    
    split_data <- grouped %>%
      dplyr::group_split(.keep = TRUE)
    
    group_names <- grouped %>%
      dplyr::group_keys() %>%
      tidyr::unite("group_label", everything(), sep = "_") %>%
      dplyr::pull(group_label)
    
    grobs.list <- purrr::map(split_data, plot_group_circos)
    names(grobs.list) <- group_names
    
    if (return_plot) {
      return(grobs.list)
    }
  }
}

#### Function to plot a single Circos Plot highlighting shared clones between sub-repertoire ####
#' Plots a single circos plots and save it as pdf or return as grob
#'
#' \code{SingleCircosClonotypes} Plots a single circos plots and save it as pdf or return and/or return as a grob 
#' @param db        an AIRR formatted dataframe containing bcr (heavy and light chains) or tcr (TCRA, TCRB, TCRG or TCRD) sequences. Should contain only one chain for each type per cell_id, if not run resolveMultiHC() first.
#' @param use_chain which chain to use [default: "IGH"], each cell should only have one contig for this chain
#' @param layers    names of columns to be plotted as layers (from outer to inner tracks)
#' @param layers_col a named list of named vector for colors to be used for each group in each layer, if layers or groups are missing will be automatically added 
#' @param groups_to_plot which groups to plot. Should be a named list: list(layer1 = c(factor1, factor3), layer3 = c(...),...)). If no names are provided for a given layer, all group are plotted by default
#' @param reorder   a named list with the layers to reorder and the new order: list(layer1 = c(factor2, factor1, factor3), layer2 = c(...), ...)
#' @param links     which clonal relationships to plot: a combination of all, any layer (will plot layer-specific clones), any origin group (will plot all relationship with this group) or any particular clone.
#' @param links_col a named vector providing one color per type of link to plot
#' @param prefix    prefix to use for saved files
#' @param locus     name of column containing locus values.
#' @param cell_id   name of the column containing cell identifier.
#' @param clone_id  name of the column containing cell identifier.
#' @param plots_folder name for export folder [default: "Donut_plots"]
#' @param filename  name for saved plot file
#' @param margin    passed to track.margin in circos.par
#' @param height    height of saved plot
#' @param width     width of saved plot
#' @param innertrack_size width of inner track (where clones are plotted)
#' @param outertracks_size width of outer tracks
#' @param productive  name of column containing productive calls.
#' @param productive_only whether to exclude non productive sequences [default: TRUE]
#' @param save_plot whether to save the plot.
#' @param save_as   options for plot saving format (pdf or png)
#' @param return_plot whether to return the plot as a ggplot object
#' 
#' @return
#' saved pdf for as many donut plots as there are groups in the dataframe as defined by the split.by argument.
#' if the split.by argument points to more than one column, will group the dataset based on the first element(s) of the split.by argument
#' and keep only the last as split.by argument of the SingleDonutPlotClonotypes function.
#'
#' @details
#' db should be an AIRR formated database with a defined "clone_id" column.
#'
#' @import dplyr
#' @importFrom purrr map
#'
#' @keywords internal
#' 

SingleCircosClonotypes <- function(db,
                                   use_chain = "IGH",
                                   layers = NULL,
                                   layers_col = NULL,
                                   groups_to_plot = "all",
                                   reorder = NULL,
                                   links = NULL,
                                   links_col = NULL,
                                   locus = "locus",
                                   cell_id = "cell_id",
                                   clone_id = "clone_id",
                                   prefix = NULL,
                                   filename = NULL,
                                   plots_folder = "Circos_plots",
                                   height = 6,
                                   width = 9,
                                   margin = 0.02, 
                                   innertrack_size = 0.2,
                                   outertracks_size = 0.05,
                                   productive = "productive",
                                   productive_only = TRUE,
                                   save_plot = TRUE,
                                   save_as = c("pdf", "png"),
                                   return_plot = FALSE) {
  
  if (!requireNamespace("circlize", quietly = TRUE)) {
    message("'circlize' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(circlize))
  
  save_as <- match.arg(save_as)
  if (save_plot) {
    if (!save_as %in% c("pdf", "png")) {
      warning("The only saving option are 'pdf' and 'png', defaulting to 'pdf'.")
      save_as <- "pdf"
    }
    if (!stringr::str_ends(plots_folder, "/")) {
      plots_folder <- paste0(plots_folder, "/")
    }
    if (isFALSE(dir.exists(plots_folder))) {
      dir.create(plots_folder)
    }
  }
  
  if (!any(use_chain %in% c("IGH", "IGL", "IGK", "TRB", "TRA", "TRD", "TRG"))) {
    stop("use_chain should be one or a combinaison of IGH, IGL and IGK, TRB and TRD, TRA and TRG")
  }
  
  if (!clone_id %in% colnames(db)) {
    stop(paste0("missing", clone_id, "collumn"))
  }
  
  if (!is.null(prefix)) {
    if (isFALSE(dir.exists(paste0(plots_folder, prefix)))) {
      dir.create(paste0(plots_folder, prefix))
    }
  }
  
  if (any(!layers %in% colnames(db))) {
    stop("layers not properly defined : ", paste(layers[!layers %in% colnames(db)], collapse = " ;")," not in the provided dataframe")
  }
  
  layers <- rev(layers)
  
  #first layer is use for inside circle grouping:
  origin <- layers[[1]]
  
  #filter on chain to use and make sure all layers are factor columns:
  Plot_db <- db %>%
    dplyr::filter(!!rlang::sym(locus) %in% use_chain) %>%
    dplyr::mutate(
      dplyr::across(
        tidyselect::all_of(layers),
        ~ factor(.x, levels = levels(as.factor(.x))),
        .names = "{.col}"
      )
    )
  
  #reorder layers levels:
  if(!is.null(reorder)){
    Plot_db <- Plot_db %>%
      dplyr::mutate(
        dplyr::across(
          tidyselect::any_of(names(reorder)),
          ~ if (!is.null(reorder[[cur_column()]])) {
            forcats::fct_relevel(.x, reorder[[cur_column()]])
          } else {
            .x
          },
          .names = "{.col}"
        )
      )
    wrong_layers_in_reorder <- names(reorder)[!(names(reorder) %in% colnames(Plot_db))]
    if(length(wrong_layers_in_reorder) >0){
      warning("The following layers in 'reorder' were not found in the provided data frame: ", paste(wrong_layers_in_reorder, collapse = "; "))
    }
  }
  
  #filter groups to plot (groups_to_plot should be a named list: list(layer1 = c(factor1, factor3), layer3 = c(...),...))
  
  #TODO perform this step after defining Layer1, layer2... to allow filtering only one group?
  
  if(!groups_to_plot == "all"){
    for(layer in layers){
      if(!is.null(groups_to_plot[[layer]]) & any(groups_to_plot[[layer]] %in% levels(as.factor(Plot_db[[layer]])))){
        Plot_db <- Plot_db %>%
          dplyr::filter(!!rlang::sym(layer) %in% groups_to_plot[[layer]])
      }
    }
  }
  if(productive_only){
    Plot_db <- Plot_db %>%
      dplyr::filter(!!rlang::sym(productive))
  }
  
  if (any(duplicated(Plot_db[[cell_id]]))) {
    stop("duplicated cell_id: ", paste(Plot_db[duplicated(Plot_db[[cell_id]]), cell_id], collapse = ", "))
  }
  
  ## define color code for layers:
  #by default origin will be shades of grey other layer will be colored
  #if a named list of color exists, it will be used
  if(!is.null(layers_col)){
    for(layer in layers){
      if(!is.null(layers_col[[layer]])){
        missing_colors <- setdiff(levels(as.factor(Plot_db[[layer]])), names(layers_col[[layer]]))
        if(length(missing_colors) > 0){
          if((requireNamespace("RColorBrewer", quietly = TRUE)) & (requireNamespace("grDevices", quietly = TRUE))) {
            message("provided named color palette for ", layer, " is missing the following factors: ", paste(missing_colors, collapse = " ,"), "; missing will be added using RColorBrewer/colorRampPalette")
            if(layer != origin){
              col_missing <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Paired"))(length(missing_colors))
            } else {
              col_missing <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Greys")[1:5])(length(missing_colors))
            }
            names(col_missing) <- missing_colors
            layers_col[[layer]] <- c(layers_col[[layer]], col_missing)
          } else {
            if (requireNamespace("randomcoloR", quietly = TRUE)) {
              message("provided named color palette for ", layer, " is missing the following factors: ", paste(missing_colors, collapse = " ,"), "; missing will be added using randomcoloR")
              col_missing <- randomcoloR::randomColor(length(missing_colors))
              names(col_missing) <- missing_colors
              layers_col[[layer]] <- c(layers_col[[layer]], col_missing)
            } else {
              message("provided named color palette for ", layer, " is missing the following factors: ", paste(missing_colors, collapse = " ,"))
              return(NULL)
            }
          }
        }
      } else {
        #if no pallette are provided for some layers
        factors <- levels(as.factor(Plot_db[[layer]]))
        if((requireNamespace("RColorBrewer", quietly = TRUE)) & (requireNamespace("grDevices", quietly = TRUE))) {
          if(layer != origin){
            cols <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Paired"))(length(factors))
          } else {
            cols <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Greys")[1:5])(length(factors))
          }
          names(cols) <- factors
          layers_col[[layer]] <- cols
        } else {
          if (requireNamespace("randomcoloR", quietly = TRUE)) {
            message("RColorBrewer or grDevices not installed, switching to randomcoloR")
            cols <- randomcoloR::randomColor(length(factors))
            names(cols) <-factors
            layers_col[[layer]] <- cols
          } else {
            message("please provide a named color palette for ", layer, " or install RcolorBrewer and grDevices packages.")
            return(NULL)
          }
        }
      }
    }
  }  else {
    #if no pallette are provided
    layers_col <- list()
    for(layer in layers){
      factors <- levels(as.factor(Plot_db[[layer]]))
      if((requireNamespace("RColorBrewer", quietly = TRUE)) & (requireNamespace("grDevices", quietly = TRUE))) {
        if(layer != origin){
          cols <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Paired"))(length(factors))
        } else {
          cols <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Greys")[1:5])(length(factors))
        }
        names(cols) <-factors
        layers_col[[layer]] <- cols
      } else {
        if (requireNamespace("randomcoloR", quietly = TRUE)) {
          message("RColorBrewer or grDevices not installed, switching to randomcoloR")
          cols <- randomcoloR::randomColor(length(factors))
          names(cols) <-factors
          layers_col[[layer]] <- cols
        } else {
          message("please provide a named color palette for ", layer, " or install RcolorBrewer and grDevices packages.")
          return(NULL)
        }
      }
    }
  }
  
  ## update layers columns to reflect future sectors in circosplot
  for (i in seq_along(layers)) {
    Plot_db <- Plot_db %>%
      dplyr::mutate(
        !!rlang::sym(paste0("layer", i)) :=
          interaction(!!!rlang::syms(rev(layers[i:length(layers)])), sep = "_", lex.order = TRUE)
      )
  }
  
  ## create full recap for each sectors to be plotted and respective colors to use
  groups_infos <- Plot_db %>%
    dplyr::distinct(!!!rlang::syms(c(layers, paste0("layer", (1:length(layers)))))) %>%
    dplyr::arrange(!!!rlang::syms(rev(paste0("layer", (1:length(layers)))))) 
  
  for(i in 1:length(layers)){
    groups_infos <- groups_infos %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        !!rlang::sym(paste0("layer", i, "_col")) := layers_col[[layers[[i]]]][!!rlang::sym(layers[[i]])]
      )
  }
  
  origins <- groups_infos$layer1
  
  ## generate clone repartition table:
  Clones_by_groups_to_plot <- as.data.frame.matrix(table(Plot_db[[clone_id]], 
                                                         Plot_db$layer1))
  
  Clones_by_groups_to_plot$overall_clone_size <- rowSums(Clones_by_groups_to_plot)
  Clones_by_groups_to_plot$clone_id <- rownames(Clones_by_groups_to_plot)
  
  Clones_by_groups_to_plot <- dplyr::arrange(Clones_by_groups_to_plot, desc(Clones_by_groups_to_plot$overall_clone_size))
  
  ## define the main sectors: 
  df1 <- as.data.frame(colSums(Clones_by_groups_to_plot[, origins]))
  colnames(df1) <- "nb_cells"
  df1$xmin <- 0
  df1$xmax <- df1$nb_cells
  
  ## define clone order and length of each sectors: 
  df2.list <- lapply(origins, FUN = function(i){
    df <- Clones_by_groups_to_plot[Clones_by_groups_to_plot[,as.character(i)] >=1, c("clone_id",as.character(i))]
    colnames(df) <- c("clone_id", "nb_cells")
    df <- dplyr::arrange(df, desc(df$"nb_cells"))
    df$clone_segments_start <- cumsum(df$nb_cells)-df$nb_cells+1
    df$clone_segments_end <- cumsum(df$nb_cells)
    return(df)
  })
  names(df2.list) <- origins
  
  ## define clonal relationships to plot as links: 
  df3.list <- lapply(origins[-length(origins)], FUN = function(i, g=origins){
    min <- match(as.character(i), g)+1
    max <- length(g)
    comparison <- g[min:max]
    df.all <- data.frame(clone_id=character(),
                         size_orig=integer(), 
                         start_orig=numeric(),
                         size_end=integer(), 
                         start_end=numeric(),
                         stringsAsFactors=FALSE)
    for (k in 1:length(comparison)){
      common_clones_k <- intersect(df2.list[[as.character(i)]]$clone_id, df2.list[[as.character(comparison[k])]]$clone_id)
      if(!grepl(pattern = comparison[k], as.character(i)) & (length(common_clones_k) > 0)){ 
        is.common <- df2.list[[as.character(i)]]$clone_id %in% common_clones_k
        df <- df2.list[[as.character(i)]][is.common, c("clone_id", "nb_cells", "clone_segments_start")]
        colnames(df) <- c("clone_id", "size_orig", "start_orig")
        df$orig <- as.character(i)
        df$end <- as.character(comparison[k])
        df$size_end <- df2.list[[as.character(comparison[k])]]$nb_cells[match(df$clone_id, df2.list[[as.character(comparison[k])]]$clone_id)]
        df$start_end <- df2.list[[as.character(comparison[k])]]$clone_segments_start[match(df$clone_id, df2.list[[as.character(comparison[k])]]$clone_id)]
        df.all <- rbind(df.all, df)
      }
    }
    return(df.all)
  })
  names(df3.list) <- origins[-length(origins)]
  df3 <- do.call(rbind, df3.list)
  
  
  ## define color for links:
  #by default origin will be shades of grey other layer will be colored
  #if a named list of color exists, it will be used
  
  if(is.null(links)){
    if(length(layers)>1){
      links <- c("all", layers[2:min(3, length(layers))])
      links_col <- c("darkgrey", "dodgerblue", "darkred")[1:min(3, length(layers))]
      names(links_col) <- links
    } else {
      links <- "all"
      links_col <- c(all="darkgrey")
    }
  } 
  
  if(!is.null(links_col)){
    missing_colors <- setdiff(links, names(links_col))
  } else {
    missing_colors <- links
  }
  if(length(missing_colors) > 0){
    if("all" %in% missing_colors){
      col_all <- "darkgrey"
      names(col_all) <- "all"
      links_col <- c(links_col, col_all)
      missing_colors <- missing_colors[!missing_colors %in% "all"]
    }
    if(length(missing_colors) > 0){
      if((requireNamespace("RColorBrewer", quietly = TRUE)) & (requireNamespace("grDevices", quietly = TRUE))) {
        message("provided named color palette for links is missing the following factors: ", paste(missing_colors, collapse = " ,"), " ; missing values will be added using RColorBrewer(Set1)/colorRampPalette")
        if(length(missing_colors)<=9){
          col_missing <- RColorBrewer::brewer.pal(n = 9, name = "Set1")[1:length(missing_colors)]
        } else {
          col_missing <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 9, name = "Set1"))(length(missing_colors))
        }
        names(col_missing) <- missing_colors
        links_col <- c(links_col, col_missing)
      } else {
        if (requireNamespace("randomcoloR", quietly = TRUE)) {
          message("provided named color palette for links is missing the following factors: ", paste(missing_colors, collapse = ", "), " ; missing values will be added using randomcoloR")
          col_missing <- randomcoloR::randomColor(length(missing_colors))
          names(col_missing) <- missing_colors
          links_col <- c(links_col, col_missing)
        } else {
          message("provided named color palette for ", layer, " is missing the following factors: ", paste(missing_colors, collapse = ", "))
          return(NULL)
        }
      }
    }
  }  
  
  ## Plot circos plot
  if (save_plot) {
    if(is.null(filename)){
      if (!is.null(prefix)) {
        filename <- paste0(plots_folder, prefix, "/", prefix, "_Circosplot_by_", paste(layers, collapse = "_"), ".pdf")
      } else {
        filename <- paste0(plots_folder, "Circosplot_by_", paste(layers, collapse = "_"), ".pdf")
      }
    } else {
      if (!is.null(prefix)) {
        filename <- paste0(plots_folder, prefix, "/", filename, ".pdf")
      } else {
        filename <- paste0(plots_folder, filename, ".pdf")
      }
    }
    if (save_as == "pdf") {
      pdf(file = filename, height = height, width = width)
    }
    if (save_as == "png") {
      png(file = filename, height = height, width = width)
    }
  }
  if (!save_plot & return_plot){
    #just saving it as a temp png file
    filename <- tempfile(fileext = ".png")
    png(file = filename, height = height, width = width)
  }
  
  #par(mar=rep(0,4))
  
  circos.clear()
  
  limits <- 1.4+length(layers)*0.06
  
  circos.par(cell.padding=c(0,0,0,0), track.margin=c(0, margin), 
             start.degree = 90, gap.degree = 1,
             canvas.xlim = c(-limits,limits),
             canvas.ylim = c(-limits,limits))
  
  ## creating sector for each celltype based on nb of cells in a clone per cell_type:
  circos.initialize(factors = rownames(df1), x = df1$nb_cells, xlim = cbind(df1$xmin, df1$xmax))
  
  ## plotting tracks:
  #one track for type of sorted pop
  #one track for clones
  circos.trackPlotRegion(ylim = c(0, 1), factors = rownames(df1), track.height=innertrack_size,
                         #panel.fun for each sector
                         panel.fun = function(x, y) {
                           #select details of current sector
                           name = get.cell.meta.data("sector.index")
                           i = get.cell.meta.data("sector.numeric.index")
                           xlim = get.cell.meta.data("xlim")
                           ylim = get.cell.meta.data("ylim")
                           
                           #plot main sector
                           circos.rect(xleft=xlim[1], ybottom=ylim[1], xright=xlim[2], ytop=ylim[2], 
                                       col = groups_infos[["layer1_col"]][i], border= "black", lty = 1)
                         })
  
  ## add segments based on clone size:
  for (origin in origins){
    plot <- circos.segments(x0 = df2.list[[origin]]$clone_segments_end, x1 = df2.list[[origin]]$clone_segments_end, y0 = 0.2, y1 = 0.8, sector.index = origin, track.index = 1, col = "black", lwd = 0.5)
  }
  
  ## add outside track with donor info:
  groups_infos <- groups_infos %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      nb_cells = get.cell.meta.data("xlim", sector.index = layer1, track.index = 1)["max.data"],
      start_theta = circlize(0, 0, sector.index = layer1, track.index = 1)[1,"theta"],
      end_theta = circlize(nb_cells, 0, sector.index = layer1, track.index = 1)[1,"theta"]
    ) %>%
    dplyr::ungroup()
  
  if(length(layers)>1){
    for(i in (2:length(layers))){
      layer_groups <- unique(groups_infos[[paste0("layer", i)]])
      for (k in seq_along(layer_groups)){
        group <- layer_groups[k]
        group_infos <- groups_infos %>%
          dplyr::filter(!!rlang::sym(paste0("layer", i)) == group)
        #add outside sectors for that layer:
        rou1 <- 1 + (i-2)*(0.015+outertracks_size)
        rou2 <- rou1 + outertracks_size  
        draw.sector(min(group_infos$end_theta), max(group_infos$start_theta), rou1 = rou1, rou2 = rou2, clock.wise = FALSE, col = group_infos[[paste0("layer", i, "_col")]][1])
        
        if(i == length(layers)){
          #text direction (dd) and adjusments (aa):
          theta = circlize(mean(c(min(group_infos$end_theta), max(group_infos$start_theta))), 1.3)[1, 1] %% 360
          dd <- ifelse(theta < 90 || theta > 270, "clockwise", "reverse.clockwise")
          aa = c(1, 0.5)
          if(theta < 90 || theta > 270)  aa = c(0, 0.5)
          
          #add label:
          highlight.sector(sector.index = group_infos$layer1, track.index = 1, text.vjust = "21mm", col = NA, text = group,
                           facing = dd, niceFacing = TRUE, cex = 1)
        }
      }
    }
  }
  
  names_link <- list()
  
  if("all" %in% links){
    # plot all links:
    for(i in seq_along(df3$clone_id)){
      plot <- circos.link(sector.index1= df3$orig[i], point1=c(df3$start_orig[i], df3$start_orig[i] + df3$size_orig[i]-1),
                          sector.index2= df3$end[i], point2=c(df3$start_end[i], df3$start_end[i] + df3$size_end[i]-1),
                          col = links_col[["all"]], lwd = 0.5)
    }
    names_link <- list(all = "all shared clones")
  }
  
  if(any(links %in% layers)){
    for (layer in links[links %in% layers]){
      layer_groups <- levels(as.factor(Plot_db[[layer]]))
      # identify clones shared between groups in that layer [not to be plotted]
      highlight <- c()
      for (i in (1:(length(layer_groups)-1))){
        for (j in ((i+1):length(layer_groups))){
          highlight <- c(highlight, intersect(Plot_db[Plot_db[[layer]] == layer_groups[i], clone_id], 
                                              Plot_db[Plot_db[[layer]] == layer_groups[j], clone_id]))
        }
      }
      
      df_layer <- df3 %>%
        dplyr::filter(
          !(!!rlang::sym(clone_id) %in% unlist(highlight))
        )
      
      # plot highlight links
      if(nrow(df_layer)>0){
        for(i in 1:nrow(df_layer)){
          circos.link(sector.index1= df_layer$orig[i], point1=c(df_layer$start_orig[i], df_layer$start_orig[i] + df_layer$size_orig[i]-1),
                      sector.index2= df_layer$end[i], point2=c(df_layer$start_end[i], df_layer$start_end[i] + df_layer$size_end[i]-1),
                      col = links_col[[layer]], lwd = 0.5)
        }
      }
      names_link <- c(names_link, list(paste0(layer, "-specific clones")))
      names(names_link)[length(names(names_link))] <- layer
    }
  }
  
  if(any(links %in% origins)){
    for (origin in links[links %in% origins]){
      # selecting all links that start or finish in this origin 
      df_layer <- df3 %>%
        dplyr::filter(
          orig == origin | end == origin
        )
      
      # plot highlight links
      if(nrow(df_layer)>0){
        for(i in 1:nrow(df_layer)){
          circos.link(sector.index1= df_layer$orig[i], point1=c(df_layer$start_orig[i], df_layer$start_orig[i] + df_layer$size_orig[i]-1),
                      sector.index2= df_layer$end[i], point2=c(df_layer$start_end[i], df_layer$start_end[i] + df_layer$size_end[i]-1),
                      col = links_col[[origin]], lwd = 0.5)
        }
      }
      names_link <- c(names_link, list(origin = paste0(origin, "-originating clones")))
    }
  }
  
  if(any(links %in% Plot_db[[clone_id]])){
    clones_to_plot <- links[links %in% Plot_db[[clone_id]]]
    df_clones <- df3 %>%
      dplyr::filter(
        !!rlang::sym(clone_id) %in% clones_to_plot
      ) %>%
      dplyr::mutate(!!rlang::sym(clone_id) := factor(!!rlang::sym(clone_id), levels = clones_to_plot)) %>%
      dplyr::arrange(!!rlang::sym(clone_id))
    
    if(any(!clones_to_plot %in% df_clones[[clone_id]])){
      message("the following clones are not shared between groups and won't be plotted: ", clones_to_plot[!clones_to_plot %in% df_clones[[clone_id]]])
    }
    clones_to_plot <- unique(df_clones[[clone_id]])
    
    for(clone in clones_to_plot){
      df_clone <- df_clones %>%
        dplyr::filter(
          clone_id == clone
        )
      
      clone_col <- links_col[[as.character(clone)]]
      # plot highlight links
      if(nrow(df_clone)>0){
        for(i in 1:nrow(df_clone)){
          circos.link(sector.index1= df_clone$orig[i], point1=c(df_clone$start_orig[i], df_clone$start_orig[i] + df_clone$size_orig[i]-1),
                      sector.index2= df_clone$end[i], point2=c(df_clone$start_end[i], df_clone$start_end[i] + df_clone$size_end[i]-1),
                      col = clone_col, lwd = 0.5)
        }
      }
      names_link <- c(names_link, list(paste0("clone: ", clone)))
      names(names_link)[length(names(names_link))] <- clone
    }
  }
  
  if(any(!names(links_col) %in% names(names_link))){
    message("the following clone_id are not amongst links: ", names(links_col)[!names(links_col) %in% names(names_link)])
    links_col <- links_col[names(links_col) %in% names(names_link)]
  }
  
  links_infos <- data.frame(
    link = names(links_col),
    color = unlist(links_col),
    names = unlist(names_link)
  )
  
  ## draw legend
  suppressPackageStartupMessages(library(ComplexHeatmap))
  
  lgd_layers.list <- lapply(layers, FUN=function(layer){
    lgd_layer <- Legend(labels = names(layers_col[[layer]]), 
                        legend_gp = grid::gpar(fill = layers_col[[layer]]),
                        gap = unit(1, "mm"), 
                        title = layer,
                        border = "black")
    return(lgd_layer)
  })
  names(lgd_layers.list) <- layers
  
  lgd_links = Legend(labels = links_infos$names, 
                     type = "lines",
                     legend_gp = grid::gpar(fill= "white", col = links_infos$color),
                     title = "shared clones")
  
  lgd_list_vertical = do.call(packLegend, c(lgd_layers.list, list(links = lgd_links)))
  draw(lgd_list_vertical, x = unit(4, "mm"), just = "left")
  
  if (save_plot | return_plot) {
    dev.off()
  }
  
  if (return_plot) {
    # for visualisation only as it is currently impossible to directly export a circlize plot
    # TODO check circlizePlus package to plot circos plots directly in ggplot2
    
    if (!requireNamespace("magick", quietly = TRUE)) {
      message("Optional: 'magick' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (!requireNamespace("pdftools", quietly = TRUE)) {
      message("Optional: 'pdftools' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (!requireNamespace("gridExtra", quietly = TRUE)) {
      message("Optional: 'gridExtra' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (!requireNamespace("grid", quietly = TRUE)) {
      message("Optional: 'grid' not installed — skipping plot.")
      return(invisible(NULL))
    }
    if (save_as == "pdf") {
      img <- magick::image_read_pdf(filename, density = 150)
      tmp_png <- tempfile(fileext = ".png")
      magick::image_write(img, tmp_png)
      img_raster <- png::readPNG(tmp_png)
    } else {
      img_raster <- png::readPNG(filename)
    }
    grob <- grid::rasterGrob(img_raster, interpolate = TRUE)
    return(grob)
  }
}


#### Function to plot a heatmap highlighting shared and discordant mutations between members of a clone ####
#' Extract mutations and plot shared versus private mutations based on defined groups (group.by argument) 
#'
#' \code{sharedMutationsPlot} plot aligned sequences highlighting only mutations 
#' @param clone     an AIRR formatted dataframe containing bcr (heavy and light chains) sequences from sequences belonging to a unique clone.
#' @param sequence_id   name of the column containing unique sequence identifier.
#' @param cell_id   name of the column containing unique cell identifier.
#' @param use_chain which chain to use [default: "IGH"], each cell should only have one contig for this chain. Only use if cell_id is not set to NULL
#' @param locus     name of column containing locus values.
#' @param group.by  name of the column containing groups information (if NULL all sequences are considered as part of the same group).
#' @param order_by_tree whether to perform lineage analysis using dowser igphyml implementation and order sequences accordingly
#' @param use_tree  lineage tree to use for ordering (in the igphyml format), if NULL will attempt to use igphyml to built one
#' @param igphyml_dir directory where igphyml is installed 
#' @param plots_folder name for export folder [default: "SHM_plots"]
#' @param prefix    prefix to use for saved files
#' @param imgt_dir  path to imgt-gapped database [default = path suggested on installation: https://changeo.readthedocs.io/en/stable/examples/igblast.html]
#' @param organism  organism (any of "human", "mouse", "rhesus_monkey; for other see https://changeo.readthedocs.io/en/stable/examples/igblast.html)
#' @param align     type of alignment to perform. one of "d_masked" (all V(D)J without Ns and D regions of CDR3), "d_included" (all V(D)J without Ns regions of CDR3), "cdr3" (only the CDR3 region)
#' @param focus_on_mutation whether to only show mutated residues or show the full V(D)J alignment
#' @param sequence_alignment name of the column containing the aligned sequence.
#' @param germline_alignment name of the column containing the aligned germline.
#' @param germline_alignment_d_mask name of the column containing the d-masked aligned germline.
#' @param cdr1      name of the column containing the cdr1 sequence.
#' @param cdr2      name of the column containing the cdr1 sequence.
#' @param cdr3      name of the column containing the cdr1 sequence.
#' @param color.by  color scheme for highlighted mutations in heatmap
#' @param font_size font size for nucleotides labels inside heatmap
#' @param save_plot whether to save the plot.
#' @param return_plot whether to return the plot as a ggplot object
#' 
#' @return
#' if order_by_tree = FALSE, returns a ggplot2 plot with sequences ordered as in the input and mutated nucleotide as compared to germline or consensus CDR3 highlighted. 
#' if order_by_tree = TRUE, returns a tree and a ggplot2 plot with sequences ordered in the order of tree tips. 
#' if no common germline is found in the object, will rerun dowser::createGermline() beforehand.
#'
#' @export

sharedMutationsPlot <- function(clone,
                                sequence_id = "sequence_id",
                                cell_id = "cell_id",
                                clone_id = "clone_id",
                                v_call = "v_call",
                                d_call = "d_call",
                                j_call = "j_call",
                                junc_len = "junction_length",
                                trim_lengths = TRUE,
                                force_trim = TRUE,
                                use_chain = "IGH",
                                locus = "locus",
                                group.by = NULL, 
                                order_by_tree = FALSE,
                                use_tree = NULL,
                                tree_model = "igphyml",
                                igphyml_dir = "~/igphyml/src/igphyml",
                                plots_folder = "SHM_plots",
                                prefix = NULL,
                                imgt_dir = "~/share/germlines/imgt/",
                                organism = "human",
                                align = c("d_masked", "d_included", "cdr3"),
                                focus_on_mutation = FALSE,
                                sequence_alignment = "sequence_alignment",
                                germline_alignment = "germline_alignment",
                                germline_alignment_d_mask = "germline_alignment_d_mask",
                                cdr1 = "cdr1",
                                cdr2 = "cdr2",
                                cdr3 = "cdr3",
                                color.by = c("Missing info" = "lightgrey",
                                             "Shared between groups" = "#FCBBA1",
                                             "Shared inside group" = "#A1D99B",
                                             "Private" = "#9ECAE1"),
                                font_size = 2.5,
                                return_plot = FALSE,
                                save_plot = TRUE){
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    message("'ggplot2' not installed — skipping plot.")
    return(invisible(NULL))
  }
  suppressMessages(library(ggplot2))
  
  if(!is.null(cell_id)){
    if (!cell_id %in% colnames(clone)) {
      stop(paste0("missing", cell_id, "collumn: set cell_id = NULL if not working with single cell data"))
    }
    #select chains to align (!only usefull in single cell mode) 
    if (!any(use_chain %in% c("IGH", "IGL", "IGK", "TRB", "TRA", "TRD", "TRG"))) {
      stop("use_chain should be one or a combinaison of IGH, IGL and IGK, TRB and TRD, TRA and TRG")
    }
    if (!locus %in% colnames(clone)) {
      stop(paste0("missing", locus, "collumn"))
    }
    clone <- clone %>%
      dplyr::filter(locus %in% use_chain)
  }
  
  if(is.null(group.by)){
    group.by = "groups"
    clone <- clone %>%
      mutate(groups = "all")
  }
  if (!group.by %in% colnames(clone)) {
    stop(paste0("missing", group.by, "collumn"))
  }
  
  if (save_plot) {
    if (!stringr::str_ends(plots_folder, "/")) {
      plots_folder <- paste0(plots_folder, "/")
    }
    if (isFALSE(dir.exists(plots_folder))) {
      dir.create(plots_folder)
    }
  }
  
  #TODO if color.by not a named vector or not enough colors warning and default to original colors
  
  
  align = match.arg(align)
  if (!align %in% c("d_masked", "d_included", "cdr3")) {
    warning("The only saving option are d_masked, cdr3 or all, defaulting to d_masked.")
    align = "d_masked"
  }
  
  #check and correct for multiple germline alignment sequences in the clone (can occur for convergent/public clones)
  if(align %in% c("d_masked", "d_included")){
    if(align == "d_masked"){
      reference_alignment = germline_alignment_d_mask
    } else {
      reference_alignment = germline_alignment
    }
    #check for case with different germline alignments
    if(length(unique(clone[[reference_alignment]])) > 1){
      message("different ", reference_alignment," for clone ", paste(unique(clone[[clone_id]]), collapse = "|"),", will rerun dowser::createGermlines() to select a common germline")
      imgt_reference <- dowser::readIMGT(paste0(imgt_dir, organism, "/vdj/"))
      clone <- dowser::createGermlines(clone, 
                                       references = imgt_reference, 
                                       trim_lengths = trim_lengths,
                                       force_trim = force_trim,
                                       v_call = v_call,
                                       d_call = d_call,
                                       j_call = j_call,
                                       amino_acid = FALSE,
                                       id = sequence_id,
                                       clone = clone_id, 
                                       na.rm = FALSE)
    }
  }
  if(align == "cdr3" & order_by_tree){
    reference_alignment = germline_alignment
    #check for case with different germline alignments
    if(length(unique(clone[[reference_alignment]])) > 1){
      message("different ", reference_alignment," for clone ", paste(unique(clone[[clone_id]]), collapse = "|"),", will rerun dowser::createGermlines() to select a common germline")
      imgt_reference <- dowser::readIMGT(paste0(imgt_dir, organism, "/vdj/"))
      clone <- dowser::createGermlines(clone, 
                                       references = imgt_reference, 
                                       trim_lengths = trim_lengths,
                                       force_trim = force_trim,
                                       v_call = v_call,
                                       d_call = d_call,
                                       j_call = j_call,
                                       amino_acid = FALSE,
                                       id = sequence_id,
                                       clone = clone_id, 
                                       na.rm = FALSE)
    }
  }
  
  #create lineage tree and reorder sequence_id based on tree tips and duplicated sequences
  if(order_by_tree){
    #check the number of unique sequences
    collapsed_clone <- alakazam::collapseDuplicates(clone, id = sequence_id, seq = sequence_alignment, add_count = FALSE)
    
    if(length(collapsed_clone[[sequence_id]]) > 1){
      #generate tree on collapse clone db
      if(is.null(use_tree)){
        message("building tree")
        dowser_clone <- dowser::formatClones(collapsed_clone, 
                                             clone = clone_id,
                                             germ = germline_alignment_d_mask,
                                             v_call = v_call,
                                             j_call = j_call,
                                             junc_len = junc_len,
                                             text_fields=sequence_id, mask_char = ".", max_mask = 0, minseq=2)
        tree <- dowser::getTrees(dowser_clone, build=tree_model, exec=igphyml_dir, collapse = FALSE, nproc=10)
        tree_tips <- tree$trees[[1]]$tip.label
        tree_tips <- tree_tips[!tree_tips == "Germline"]
      } else {
        tree_tips <- use_tree$tip.label
        tree_tips <- tree_tips[!tree_tips == "Germline"]
      }
      
      #reintroduce identical sequences in the alignment
      duplicate_seqs <- alakazam::collapseDuplicates(clone, id = sequence_id, seq = sequence_alignment, add_count = FALSE, dry=TRUE)
      
      ordered_seqs <- list()
      for(i in seq_along(tree_tips)){
        ident_seqs <- duplicate_seqs[duplicate_seqs$collapse_id == duplicate_seqs$collapse_id[match(tree_tips[i], duplicate_seqs[[sequence_id]])], ][[sequence_id]]
        ordered_seqs[[i]] <- ident_seqs
      }
      ordered_seqs <- unlist(ordered_seqs)
      
      clone <- clone %>%
        dplyr::arrange(match(sequence_id, ordered_seqs))
      
    } else {
      if(length(clone[[sequence_id]])>1){warning("all sequences are identical, ignoring order_by_tree call")}
    }
  }
  
  seqs <- clone[[sequence_id]]
  
  #create mutation table
  if(align %in% c("d_masked", "d_included")){
    mut_tbl <- clone %>%
      dplyr::mutate(
        #find mutations
        muts = purrr::map2(
          !!rlang::sym(sequence_alignment),
          !!rlang::sym(reference_alignment),
          \(x, y) get_mutations(x, y, filter_query = FALSE, return = "tibble")
        )
      )
  }
  if(align == "cdr3"){
    #create mutation table for cdr3 sequence only and compared to consensus:
    cdr3_consensus = consensus_sequence(clone[[cdr3]])
    mut_tbl <- clone %>%
      dplyr::mutate(
        #find mutations
        cdr3_consensus = cdr3_consensus,
        muts = purrr::map2(
          !!rlang::sym(cdr3),
          cdr3_consensus,
          \(x, y) get_mutations(x, y, filter_query = FALSE, return = "tibble")
        )
      )
  }
  
  mut_tbl <- mut_tbl %>%
    dplyr::mutate(
      #reorder sequences
      sequence_id = factor(
        !!rlang::sym(sequence_id),
        levels = rev(seqs)
      )
    ) %>%
    dplyr::select(sequence_id, !!rlang::sym(group.by), muts) %>%
    tidyr::unnest(muts) %>%
    dplyr::mutate(
      mutation = paste0(position, mutant)
    ) %>%
    dplyr::group_by(mutation) %>%
    dplyr::mutate(
      n_seq = n(),
      sharing_class = dplyr::case_when(
        mutant %in% c(".", "-", "N") ~ "Missing info",
        n_seq == 1 ~ "Private",
        n_distinct(!!rlang::sym(group.by)) > 1 ~ "Shared between groups",
        .default = "Shared inside group"
      )
    ) %>%
    dplyr::ungroup()
  
  n_seq <- dplyr::n_distinct(mut_tbl$sequence_id)
  
  #create position map for plotting (either all residues or only mutated one (requires updating positions)) 
  if(focus_on_mutation){
    #remove positions with only missing info
    mut_tbl <- mut_tbl %>%
      dplyr::group_by(position, germline) %>%
      dplyr::mutate(
        true_mutation = dplyr::case_when(
          any(!mutant %in% c(".", "-", "N")) ~ TRUE,
          .default = FALSE
        )
      ) %>%
      dplyr::ungroup() %>%
      dplyr::filter(true_mutation) %>%
      dplyr::select(-true_mutation)
    
    #update plot positions
    position_map <- mut_tbl %>%
      dplyr::distinct(position, germline) %>%
      dplyr::arrange(position) %>%
      dplyr::mutate(
        plot_position = row_number()
      )
    
    mut_tbl <- mut_tbl %>%
      dplyr::left_join(position_map, by = c("position", "germline"))
    
    #create germline row
    germline_row <- position_map %>%
      dplyr::mutate(
        sequence_id = "Germline",
        sharing_class = NA,
        y = n_seq + 1
      )
    
  } else {
    if(align %in% c("d_masked", "d_included")){
      germline_chars <- strsplit(clone[[reference_seq]][1], "")[[1]]
      germline_name <- "Germline"
    }
    if(align == "cdr3"){
      germline_chars <- strsplit(cdr3_consensus, "")[[1]]
      germline_name <- "CDR3 consensus"
    }
    
    position_map <- tibble::tibble(
      position = seq_along(germline_chars),
      germline = germline_chars,
      plot_position = seq_along(germline_chars)
    )
    
    mut_tbl <- mut_tbl %>%
      dplyr::left_join(
        position_map,
        by = c("position", "germline")
      )
    
    #create germline row
    germline_row <- position_map %>%
      dplyr::mutate(
        sequence_id = germline_name,
        sharing_class = NA,
        y = n_seq + 1
      )
  }
  
  if(align %in% c("d_masked", "d_included")){
    #define the position of CDR1, CDR2 and CDR3 regions for later plotting
    imgt_regions <- tibble::tibble(
      region = c("CDR1","CDR2","CDR3"),
      sequence = c(
        clone[[cdr1]][1],
        clone[[cdr2]][1],
        clone[[cdr3]][1]
      )
    ) %>%
      dplyr::mutate(
        coords = purrr::map(
          sequence,
          ~ find_region_in_alignment(
            clone[[sequence_alignment]][1],
            .x
          )
        )
      ) %>%
      tidyr::unnest(coords)
    
    cdr_boxes <- imgt_regions %>%
      dplyr::filter(str_detect(region, "CDR")) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        xmin = {
          tmp <- position_map %>%
            filter(position >= start, position <= end)
          if(nrow(tmp) == 0) NA else min(tmp$plot_position) - 0.5
        },
        xmax = {
          tmp <- position_map %>%
            filter(position >= start, position <= end)
          if(nrow(tmp) == 0) NA else max(tmp$plot_position) + 0.5
        }
      ) %>%
      dplyr::ungroup() %>%
      dplyr::filter(!is.na(xmin))
  }
   
  #generate final plot  
  if(focus_on_mutation){
    if(align %in% c("d_masked", "d_included")){
      x_axis_text = "position in aligned IMGT-gapped sequence (mutated nt only)"
    }
    if(align == "cdr3"){
      x_axis_text = "position in CDR3 sequence (mutated nt only)"
    }
  } else {
    if(align %in% c("d_masked", "d_included")){
      x_axis_text = "position in aligned IMGT-gapped sequence"
    }
    if(align == "cdr3"){
      x_axis_text = "position in CDR3 sequence"
    }
  }
  
  g <- ggplot2::ggplot() +
    #CDRs boxes
    (if(align %in% c("d_masked", "d_included"))
      ggplot2::geom_rect(
        data = cdr_boxes,
        aes(
          xmin = xmin,
          xmax = xmax,
          ymin = -Inf,
          ymax = Inf
        ),
        inherit.aes = FALSE,
        fill = "grey80",
        alpha = 0.5
      ) else NULL) +
  #colored SHM boxes
    ggplot2::geom_tile(
      data = mut_tbl,
      aes(
        x = plot_position,
        y = sequence_id,
        fill = sharing_class
      ),
      color = "black",
      width = 0.95,
      height = 0.95
    ) +
    #mutated nucleotides
    ggplot2::geom_text(
      data = mut_tbl,
      aes(
        x = plot_position,
        y = sequence_id,
        label = mutant
      ),
      size = font_size
    ) +
    #original nucleotides
    ggplot2::geom_text(
      data = germline_row,
      aes(
        x = plot_position,
        y = n_seq + 1.35,
        label = germline
      ),
      #fontface = "bold",
      size = font_size
    ) +
    #CDRs names
    (if(align %in% c("d_masked", "d_included"))
      ggplot2::geom_text(
        data = cdr_boxes,
        aes(
          x = (xmin + xmax)/2,
          y = n_seq + 2.35,
          label = region
        ),
        #fontface = "bold",
        size = 3
      ) else NULL) +
    ggplot2::scale_x_continuous(
      breaks = position_map$plot_position,
      labels = position_map$position,
      expand = ggplot2::expansion(mult = c(0.01, 0.01))
    ) +
    ggplot2::scale_fill_manual(
      values = color.by
    ) +
    ggplot2::labs(
      x = x_axis_text,
      y = NULL,
      fill = NULL
    ) +
    ggplot2::coord_cartesian(
      ylim = c(
        0.75,
        n_seq + 0.25
      ),
      clip = "off"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 8
      ),
      axis.title.x = element_text(
        size = 9
      ),
      axis.text.y = element_text(
        size = 8
      ),
      plot.margin = margin(
        t = 35,
        r = 10,
        b = 10,
        l = 10
      ),
      legend.position = "bottom"
    )
  
  if(save_plot){
    if(is.null(prefix)){
      filename = paste0(plots_folder, "All_sequences_", align, "_alignment")
    } else {
      filename = paste0(plots_folder, prefix, "_", align, "_alignment")
    }
    #fix heatmap size for saving
    n_mutated_nt = length(germline_row$position)
    width = 8.2 + n_mutated_nt*0.35
    height = 4.5 + n_seq*0.35
    
    if(focus_on_mutation){
      ggsave(g, filename = paste0(filename, "_mutated_nt.pdf"), 
             units = "cm", width = width, height = height, limitsize = FALSE)
    } else {
      ggsave(g, filename = paste0(filename, "_all_nt.pdf"), 
             units = "cm", width = width, height = height, limitsize = FALSE)
    }
  }
  
  if(return_plot){
    if(order_by_tree){
      return(
        list(plot = g,
             tree = tree)
      )
    } else {
      return(g)
    }
  }  
}


#### Function to plot a heatmap highlighting shared and discordant mutations between members of a clone ####
#' Extract mutations and plot shared versus private mutations based on defined groups (group.by argument) 
#'
#' \code{DimPlotClonotypes} plot aligned sequences highlighting only mutations 
#' @param seurat    a seurat object containing V(D)J informations
#' @param sequence_id   name of the column containing unique sequence identifier.
#' @param cell_id   name of the column containing unique cell identifier.
#' @param use_chain which chain to use [default: "IGH"], each cell should only have one contig for this chain. Only use if cell_id is not set to NULL
#' @param locus     name of column containing locus values.
#' @param group.by  name of the column containing groups information (if NULL all sequences are considered as part of the same group).
#' @param order_by_tree whether to perform lineage analysis using dowser igphyml implementation and order sequences accordingly
#' @param use_tree  lineage tree to use for ordering (in the igphyml format), if NULL will attempt to use igphyml to built one
#' @param igphyml_dir directory where igphyml is installed 
#' @param plots_folder name for export folder [default: "SHM_plots"]
#' @param prefix    prefix to use for saved files
#' @param imgt_dir  path to imgt-gapped database [default = path suggested on installation: https://changeo.readthedocs.io/en/stable/examples/igblast.html]
#' @param organism  organism (any of "human", "mouse", "rhesus_monkey; for other see https://changeo.readthedocs.io/en/stable/examples/igblast.html)
#' @param align     type of alignment to perform. one of "d_masked" (all V(D)J without Ns and D regions of CDR3), "d_included" (all V(D)J without Ns regions of CDR3), "cdr3" (only the CDR3 region)
#' @param focus_on_mutation whether to only show mutated residues or show the full V(D)J alignment
#' @param sequence_alignment name of the column containing the aligned sequence.
#' @param germline_alignment name of the column containing the aligned germline.
#' @param germline_alignment_d_mask name of the column containing the d-masked aligned germline.
#' @param cdr1      name of the column containing the cdr1 sequence.
#' @param cdr2      name of the column containing the cdr1 sequence.
#' @param cdr3      name of the column containing the cdr1 sequence.
#' @param color.by  color scheme for highlighted mutations in heatmap
#' @param font_size font size for nucleotides labels inside heatmap
#' @param save_plot whether to save the plot.
#' @param return_plot whether to return the plot as a ggplot object
#' 
#' @return
#' if order_by_tree = FALSE, returns a ggplot2 plot with sequences ordered as in the input and mutated nucleotide as compared to germline or consensus CDR3 highlighted. 
#' if order_by_tree = TRUE, returns a tree and a ggplot2 plot with sequences ordered in the order of tree tips. 
#' if no common germline is found in the object, will rerun dowser::createGermline() beforehand.
#'
#' @export

DimPlotClonotypes <- function(seurat, 
                              seq_type = c("BCR", "TCR"), 
                              highlight = c("clones", "clone_size", "clone_freq", "shared", "pairing"), 
                              clone_id = NULL, 
                              clones = NULL, 
                              clone_size = NULL, 
                              highlight.clone.sizes = c(1, 2, 5, 10), 
                              clone_freq = NULL, 
                              highlight.clone.freqs = c(Small = 0.001, Medium = 0.01, Large = 0.1, Hyperexpanded = 1), #used here as upper limits
                              expanded_clone = NULL, 
                              split.by = NULL, 
                              force.recalculate = FALSE, 
                              reduction = NULL, 
                              group.by = NULL, 
                              starting_cluster = NULL, 
                              clusters.outline = NULL,
                              cluster.label = FALSE,
                              pairing = NULL, 
                              label = FALSE, 
                              pt.size = NULL, 
                              sizes.highlight = NULL, 
                              palette = NULL,
                              return_params = FALSE) {
  
  if(!inherits(seurat, "Seurat")) {
    stop("The provided object is NOT a Seurat object")
  }
  
  seq_type <- match.arg(seq_type)
  highlight <- match.arg(highlight)
  prefix <- tolower(seq_type)
  
  if(is.null(pt.size)){
    if(highlight %in% c("clones", "shared")){
      pt.size <- 0.05
    } 
  }
  if(is.null(sizes.highlight)){
    if(highlight %in% c("clones", "shared")){
      pt.size <- 0.05
      sizes.highlight <- 1} 
  }
  
  # Helper to resolve column names
  resolve_col <- function(col_val, default_name) {
    if (!is.null(col_val)) return(col_val)
    suggested <- paste0(prefix, "_", default_name)
    if (suggested %in% colnames(seurat@meta.data)) return(suggested)
    return(NULL)
  }
  
  clone_id <- resolve_col(clone_id, "clone_id")
  clone_size_col <- resolve_col(clone_size, "clone_size")
  clone_freq_col <- resolve_col(clone_freq, "clone_freq")
  expanded_col <- resolve_col(expanded_clone, "expanded_clone")
  pairing_col <- resolve_col(pairing, "info") # looking for bcr_info / tcr_info
  
  if (is.null(clone_id)) stop(paste("Missing clone_id column. Please provide one or ensure", prefix, "_clone_id exists."))
  
  # Recalculation clone_size and clone_freq if needed
  needs_recalc <- force.recalculate || 
    (highlight %in% c("clone_size", "clone_freq") && (is.null(clone_size_col) || is.null(clone_freq_col)))
  
  if (needs_recalc) {
    message("Recalculating clone sizes and frequencies...")
    sc_meta <- as.data.frame(seurat[[]])
    sc_meta$id <- rownames(sc_meta)
    
    if(is.null(split.by)){
      sc_meta <- sc_meta %>% dplyr::mutate(split_by_internal = "all_sequences")
      split_internal <- "split_by_internal"
    } else {
      split_internal <- split.by
    }
    
    has_clone <- which(!is.na(sc_meta[[clone_id]]))
    no_clone  <- which(is.na(sc_meta[[clone_id]]))
    
    calc_df <- sc_meta[has_clone, ]
    
    calc_results <- calc_df %>%
      dplyr::group_by(!!rlang::sym(split_internal)) %>%
      dplyr::mutate(group_size = n()) %>%
      dplyr::group_by(!!rlang::sym(clone_id)) %>%
      dplyr::mutate(
        calc_size = n(),
        calc_freq = n() / first(group_size)
      ) %>%
      dplyr::ungroup() %>%
      dplyr::select(id, calc_size, calc_freq) %>%
      as.data.frame() # Force back to data.frame
    
    na_results <- data.frame(
      id = sc_meta$id[no_clone],
      calc_size = NA,
      calc_freq = NA,
      stringsAsFactors = FALSE
    )
    
    final_meta <- rbind(calc_results, na_results)
    
    final_meta <- final_meta[match(rownames(seurat@meta.data), final_meta$id), ]
    
    final_meta <- as.data.frame(final_meta)
    rownames(final_meta) <- final_meta$id
    final_meta <- final_meta[, c("calc_size", "calc_freq")]
    
    seurat <- SeuratObject::AddMetaData(seurat, final_meta)
    clone_size_col <- "calc_size"
    clone_freq_col <- "calc_freq"
  }

  # Plotting Options
  
  if (highlight == "clones") {
    if (is.null(clones)) stop("Please provide a vector of 'clones' to highlight.")
    
    groups <- lapply(clones, function(x) {
      rownames(seurat@meta.data[seurat@meta.data[[clone_id]] == x, ])
    })
    names(groups) <- clones
    
    fill_levels <- clones
    if (is.null(palette)) {
      if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
        colors <- if(requireNamespace("scales", quietly = TRUE)) scales::hue_pal()(length(fill_levels)) else grDevices::colors()[1:length(fill_levels)]
      } else {
        if (length(fill_levels) <= 12) {
          colors <- RColorBrewer::brewer.pal(n = max(3, length(fill_levels)), name = "Set1")
        } else {
          colors <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 12, name = "Set1"))(length(fill_levels))
        }
      }
      names(colors) <- fill_levels 
    } else {
      colors <- palette
      missing_levels <- setdiff(fill_levels, names(colors))
      if (length(missing_levels) > 0) {
        extra_cols <- grDevices::colors()[1:length(missing_levels)]
        names(extra_cols) <- missing_levels
        colors <- c(colors, extra_cols)
      }
    }
    colors <- colors[fill_levels]
    
  } else if (highlight %in% c("clone_size", "clone_freq")) {
    target_col <- if(highlight == "clone_size") clone_size_col else clone_freq_col
    val_thresholds <- if(highlight == "clone_size") highlight.clone.sizes else highlight.clone.freqs
    
    groups <- list()
    # Create bins based on thresholds
    # For freq: Small (0 to 0.001), Medium (0.001 to 0.01), etc.
    thresh_vals <- sort(as.numeric(val_thresholds))
    bins <- c(0, thresh_vals)
    all_cells <- colnames(seurat) # Use this for stability as discussed before
    
    for(i in 1:length(bins)) {
      # Logic for the ranges
      if(i == 1){
        lower <- bins[i]
        upper <- bins[i+1]
        if(highlight == "clone_size" | is.null(names(highlight.clone.freqs)[i])){bin_name <- paste0(lower, " ≤ x ≤ ", upper)} else {bin_name <- paste0(names(highlight.clone.freqs)[i], " (", lower, " ≤ x ≤ ", upper, ")")}
        cells_in_bin <- which(seurat@meta.data[[target_col]] >= lower & 
                                seurat@meta.data[[target_col]] <= upper)
      } else if (i < length(bins)){
        lower <- bins[i] # Shift to the current threshold
        upper <- bins[i+1] # Look at the next one
        if(highlight == "clone_size" | is.null(names(highlight.clone.freqs)[i])){bin_name <- paste0(lower, " < x ≤ ", upper)} else {bin_name <- names(highlight.clone.freqs)[i-1]}
        cells_in_bin <- which(seurat@meta.data[[target_col]] > lower & 
                                seurat@meta.data[[target_col]] <= upper)
      } else {
        # This is the FINAL bin: everything above the last threshold
        lower <- bins[length(bins)] 
        if(highlight == "clone_size" | is.null(names(highlight.clone.freqs)[i])){bin_name <- paste0(" > ", lower)} else {bin_name <- names(highlight.clone.freqs)[i-1]}
        cells_in_bin <- which(seurat@meta.data[[target_col]] > lower)
      }
      
      if(length(cells_in_bin) > 0) {
        groups[[bin_name]] <- all_cells[cells_in_bin]
      }
    }
    groups <- groups[rev(seq_along(groups))] #to plot the highest size/freq group on top
    
    if (is.null(palette)) {
      # Default palette if none provided
      #custom_heat <- c("#440154", "#3b528b", "#fde725") 
      #colors <- grDevices::colorRampPalette(custom_heat)(length(groups))
      colors <- rev(grDevices::colorRampPalette(RColorBrewer::brewer.pal(9, "Blues")[c(3, 5, 7, 9)])(length(groups)))
      
    } else {
      # 1. Check if the palette is a character vector (colors)
      if (!is.character(palette)) {
        stop("The 'palette' argument must be a character vector of colors (e.g., c('#FF0000', 'blue')).")
      }
      
      # 2. Check if there are enough colors for the groups
      if (length(palette) < length(groups)) {
        warning(paste0("Provided palette has ", length(palette), 
                       " colors, but ", length(groups), 
                       " groups were found. The palette will be expanded using colorRampPalette."))
        
        # Expand the palette to match the number of groups
        colors <- grDevices::colorRampPalette(palette)(length(groups))
      } else {
        # If the palette is longer than needed, we take only the first N colors
        colors <- palette[1:length(groups)]
      }
    }
    names(colors) <- names(groups)
    
  } else if (highlight == "shared") {
    sc_meta <- seurat[[]]
    sc_meta$id <- rownames(sc_meta)
    
    if (is.null(split.by)) {
      sc_meta$split_tmp <- "all_sequences"
      split_internal <- "split_tmp"
    } else {
      split_internal <- split.by
    }
    
    if (is.null(group.by) || !(group.by %in% colnames(seurat@meta.data))) {
      stop(paste0("Outline could not be plotted: 'group.by' (", 
                     ifelse(is.null(group.by), "NULL", group.by), 
                     ") is not a valid column in the Seurat metadata."))
    } else {
      shared_meta <- sc_meta %>%
        dplyr::filter(!is.na(!!rlang::sym(clone_id))) %>%
        dplyr::group_by(!!rlang::sym(split_internal), !!rlang::sym(clone_id)) %>%
        dplyr::mutate(
          shared_between_clusters = length(unique(!!rlang::sym(group.by))) > 1,
          in_starting_cluster = starting_cluster %in% unique(!!rlang::sym(group.by)),
          shared = shared_between_clusters & in_starting_cluster
        ) %>%
        dplyr::ungroup()
      
      shared_cells <- shared_meta$id[shared_meta$shared == TRUE]
      
      #groups <- setNames(list(shared_cells), paste0("Shared with ", starting_cluster))
      groups <- setNames(list(shared_cells), "shared")
      
      if (is.null(palette)) {
        # Default if no palette provided for shared clones
        #colors <- "darkblue" 
        colors <- "coral2"
      } else {
        # If a palette is provided, take the first color
        # (Since 'Shared' is usually just one group)
        if (is.character(palette)) {
          colors <- palette[1]
        } else {
          stop("The 'palette' argument must be a character vector of colors.")
        }
      }
    }
    names(colors) <- names(groups)
    
  } else if (highlight == "pairing") {
    if (is.null(pairing_col)) {
      stop(paste("Pairing column not found. Please check your 'pairing' argument or ensure", prefix, "_info exists."))
    }
    
    all_levels <- na.omit(unique(seurat@meta.data[[pairing_col]]))
    
    groups <- lapply(all_levels, function(lvl) {
      rownames(seurat@meta.data[seurat@meta.data[[pairing_col]] == lvl, ])
    })
    names(groups) <- all_levels
    
    if (is.null(palette)) {
      # Use a default palette if none provided
      if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
        colors <- if(requireNamespace("scales", quietly = TRUE)) 
          scales::hue_pal()(length(groups)) else grDevices::colors()[1:length(groups)]
      } else {
        if (length(groups) <= 12) {
          colors <- rev(RColorBrewer::brewer.pal(n = min(length(groups), 12), name = "Paired"))
          if(length(groups) > 12) colors <- grDevices::colorRampPalette(colors)(length(groups))
        } else {
          colors <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(n = 12, name = "Paired"))(length(groups))
        }
      }
      names(colors) <- all_levels
    } else {
      # User provided a palette
      if (!is.character(palette)) stop("The 'palette' argument must be a character vector of colors.")
      
      ordered_palette <- palette[all_levels]
      missing_indices <- which(is.na(ordered_palette))
      
      if (length(missing_indices) > 0) {
        if (length(palette) < length(groups)) {
          warning("Palette too short; expanding via colorRampPalette to fill gaps.")
          expanded <- grDevices::colorRampPalette(palette)(length(groups))
          ordered_palette[missing_indices] <- expanded[missing_indices]
        } else {
          unused_colors <- palette[setdiff(names(palette), all_levels)]
          if(length(unused_colors) >= length(missing_indices)) {
            ordered_palette[missing_indices] <- unused_colors[1:length(missing_indices)]
          } else {
            expanded <- grDevices::colorRampPalette(palette)(length(groups))
            ordered_palette[missing_indices] <- unused_colors[1:length(missing_indices)]
          }
        }
      }
      colors <- ordered_palette
      names(colors) <- all_levels
    }
  }
  
  legend_title <- if(highlight == "shared"){
    paste0("clonal sharing with ", starting_cluster)
  } else {
    sub("_"," ", highlight)
  }
  
  # adapt names to ensure plotting in the right order and control of color code when passing to DimPlot
  real_names <- names(groups) # e.g., c("full", "light_only", "heavy_of")
  alias_names <- paste0("Group", 1:length(groups)) # e.g., c("Group1", "Group2", "Group3")
  alias_groups <- setNames(groups, alias_names)
  highlight_colors <- unname(colors[real_names])
  
  all_colors <- c("lightgrey", rev(highlight_colors))
  background <- ifelse(highlight == "clones", "other clones",  
                       ifelse(highlight %in% c("pairing", "clone_size", "clone_freq"), paste0("missing ", seq_type),
                              ifelse(highlight == "shared", "not shared", "background")))
  all_labels <- c(background, rev(real_names))
  
  if (return_params) {
    names(all_colors) <- all_labels
    return(list(
      highlight = highlight,
      seurat = seurat,        # Return updated seurat (in case recalculation happened)
      groups = groups,         # The list of cell names per group
      colors = all_colors,         # The final color vector
      reduction = reduction,   # Which reduction was used
      clone_id = clone_id,      # The resolved column name
      clusters = group.by,      # the clustering column used for shared clones
      clone_size_col = clone_size_col, # the column used for storing clone_size values
      clone_freq_col = clone_freq_col, # the column used for storing clone_freq values
      legend_title = legend_title,
      background = background,
      seq_type = seq_type
    ))
  }
  
  p <- Seurat::DimPlot(seurat, 
                       reduction = reduction, 
                       label = label, 
                       pt.size = pt.size,
                       cells.highlight = alias_groups, 
                       cols.highlight = rev(highlight_colors), #Seurat is reverting the color internally (also needs to be taken into account later)
                       sizes.highlight = sizes.highlight, 
                       cols = "lightgrey") # This 'cols' is for cells NOT in 'groups'
  
  # rename legend (group1 -> real name)
  p <- suppressMessages({p + ggplot2::scale_color_manual(
    values = all_colors, # Keep the colors the same
    labels = all_labels # Change "Group1" -> "real name"
  )
  })
  
  # Add the legend title using ggplot2 labs
  p <- p + ggplot2::labs(color = legend_title)
  
  # Add cluster(s) countour(s)
  if (!is.null(clusters.outline)) {
    if (is.null(group.by) || !(group.by %in% colnames(seurat@meta.data))) {
      warning(paste0("Outline could not be plotted: 'group.by' (", 
                     ifelse(is.null(group.by), "NULL", group.by), 
                     ") is not a valid column in the Seurat metadata."))
    } else {
      # Get all possible levels in the metadata column
      existing_clusters <- unique(as.character(seurat@meta.data[[group.by]]))
      
      all_coords <- Embeddings(seurat, reduction = reduction)
      
      for (cluster in clusters.outline) {
        if (!(cluster %in% existing_clusters)) {
          message(paste0("Warning: Cluster '", cluster, "' not found in column '", 
                         group.by, "'. Skipping outline for this cluster."))
          next
        }
        
        cluster_cells <- rownames(seurat@meta.data[seurat@meta.data[[group.by]] == cluster, ])
        
        if (length(cluster_cells) < 3) {
          message(paste0("Warning: Cluster '", cluster, "' has too few cells (<3) to calculate a density contour. Skipping."))
          next
        }
        
        cluster_coords <- all_coords[cluster_cells, , drop = FALSE]
        cluster_df <- as.data.frame(cluster_coords)
        colnames(cluster_df) <- c("X", "Y")
        
        p <- p + ggplot2::geom_density_2d(
          data = cluster_df,
          aes(x = X, y = Y),
          color = "black",
          linewidth = 0.5,
          alpha = 0.8,
          inherit.aes = FALSE # Essential to prevent conflicts with DimPlot aesthetics
        )
        
        if(cluster.label){
          # Calculate the centroid (average position) of the cluster
          centroid <- colMeans(cluster_coords)
          
          p <- p + ggplot2::annotate(
            "text", 
            x = centroid[1], 
            y = centroid[2], 
            label = cluster,
            color = "black",
            fontface = "bold",
            size = 4,            # Adjust size as needed
            vjust = 1.5          # Push text slightly above the center
          )
        }
      }
    }
  }
  
  return(p)
}

#### Function to plot interactive DimPlots from repertoire data ####
#' Plots an interactive DimPlot using plotly
#'
#' \code{iDimPlotClonotypes} Plots individual interactive DimPlots using plotly
#' @param seurat    a seurat object containing V(D)J informations
#' @param show_info which additional info to show in the hover text besides cell_id, clone_id, clone_size and color.by group
#' @param title     title for plot [default: "Interactive Clonotype Map"]
#' @param use_webgl whether to use plotly::toWebGL() for plotting, defaults to TRUE for big datasets (>2000 cell_ids)
#' @param ... additional arguments to pass to DimPlotClonotypes
#'
#' @return an interactive DimPlot
#'
#' @export
#' 

iDimPlotClonotypes <- function(seurat, 
                               show_info = NULL, 
                               title = "Interactive Clonotype Map",
                               use_webgl = TRUE, 
                               ...) {
  
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package 'plotly' is required for interactive plots.")
  }
  
  params <- DimPlotClonotypes(seurat, return_params = TRUE, ...)
  
  highlight <- params$highlight
  seurat_obj <- params$seurat
  groups      <- params$groups
  final_palette <- params$colors
  reduction_name <- params$reduction
  clone_id_col   <- params$clone_id
  legend_title <- params$legend_title
  background <- params$background
  clusters <- params$clusters
  clone_size_col <- params$clone_size_col
  clone_freq_col <- params$clone_freq_col
  seq_type <- params$seq_type
  
  if(!background %in% names(final_palette)){
    old_palette_names <- names(final_palette)
    final_palette <- c("lightgrey", final_palette)
    names(final_palette) <- c(background, old_palette_names)
  }
  
  #ensure palette is in hex format for plotly
  final_palette <- sapply(final_palette, ensure_hex)
  
  # Prepare Dataframe for Plotly
  coords <- Embeddings(seurat_obj, reduction = reduction_name)
  
  real_names <- colnames(coords)
  x_label <- real_names[1]
  y_label <- real_names[2]
  
  coords_df <- as.data.frame(coords)
  colnames(coords_df)[1:2] <- c("X", "Y")

  plot_df <- coords_df
  plot_df$cell_id <- rownames(coords)
  
  # Map cells to their highlight groups
  plot_df$plot_group <- background
  for(grp_name in names(groups)) {
    plot_df$plot_group[plot_df$cell_id %in% groups[[grp_name]]] <- grp_name
  }
  
  # Join metadata for hover info
  meta <- seurat_obj[[]]
  meta$cell_id <- rownames(meta)
  plot_df <- plot_df %>% dplyr::left_join(meta %>% dplyr::select(cell_id, everything()), by = "cell_id")
  
  # 3. Build Hover Text
  background <- ifelse(highlight == "clones", "other clones",  
                       ifelse(highlight %in% c("pairing", "clone_size", "clone_freq"), paste0("missing ", seq_type),
                              ifelse(highlight == "shared", "not shared", "background")))
  
  hover_text <- paste0(
    "<b>cell_id:</b> ", plot_df$cell_id, "<br>",
    "<b>clone_id:</b> ", plot_df[[clone_id_col]]
  )
  
  if(highlight == "pairing"){
    hover_text <- paste0(hover_text, "<br><b>pairing:</b> ", plot_df$plot_group)
  }
  if(highlight == "shared"){
    hover_text <- paste0(hover_text, "<br><b>", clusters, ":</b> ", plot_df[[clusters]])
  }
  if(highlight %in% c("clone_size", "clone_freq")){
    hover_text <- paste0(hover_text, "<br><b>clone_size:</b> ", plot_df[[clone_size_col]])
    hover_text <- paste0(hover_text, "<br><b>clone_freq:</b> ", plot_df[[clone_freq_col]])
  }
  
  if(!is.null(show_info)){
    for(info in show_info){
      if(info %in% colnames(plot_df)) {
        hover_text <- paste0(hover_text, "<br><b>", info, ":</b> ", plot_df[[info]])
      }
    }
  }
  plot_df$hover_text <- hover_text
  
  # Build Plotly
  p <- plotly::plot_ly()
  unique_groups <- unique(plot_df$plot_group)
  
  for(grp in unique_groups) {
    group_data <- plot_df[plot_df$plot_group == grp, ]
    
    grp_color <- as.character(final_palette[grp])
    if(is.na(grp_color)) grp_color <- "grey"
    name_label <- grp
    
    p <- p %>% plotly::add_markers(
      data = group_data,
      x = ~X,    
      y = ~Y,    
      name = name_label,
      text = ~hover_text,
      hoverinfo = 'text',
      marker = list(
        color = grp_color, 
        size = 4, 
        opacity = if(grp == background) 0.4 else 1,
        line = list(width = 0)
      )
    )
  }
  
  p <- p %>% plotly::layout(
    title = title,
    xaxis = list(
      title = x_label,
      showgrid = FALSE, 
      zeroline = FALSE, 
      showticklabels = FALSE
    ),
    yaxis = list(
      title = y_label,
      showgrid = FALSE, 
      zeroline = FALSE, 
      showticklabels = FALSE, 
      scaleanchor = "x"
    ),
    legend = list(title = list(text = legend_title)),
    plot_bgcolor = 'rgba(0,0,0,0)', 
    paper_bgcolor = 'rgba(0,0,0,0)'
  )
  
  if (use_webgl && nrow(plot_df) > 2000) {
    p <- plotly::toWebGL(p)
  }
  return(p)
}

#### convert color values to hex to pass to plotly ####
#'
#' \code{ensure_hex} convert color values to hex
#'
#' @keywords internal
#' 

ensure_hex <- function(color_val) {
  if (is.na(color_val)) return("grey") # Handle NAs
  
  # If it's already a hex code (starts with #), just return it
  if (grepl("^#", color_val)) {
    return(color_val)
  }
  
  # Convert R color name to RGB, then to Hex
  rgb_val <- grDevices::col2rgb(color_val)
  hex_val <- sprintf("#%02X%02X%02X", rgb_val[1], rgb_val[2], rgb_val[3])
  return(hex_val)
}

  