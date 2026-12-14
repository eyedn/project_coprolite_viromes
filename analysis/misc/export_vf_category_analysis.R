###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   export_vf_category_analysis.R
###############################################################################


# write named audit tables without changing upstream inputs or historical sets
export.vf.category.tables <- function(tables, directory, stem) {
  for (name in names(tables)) {
    table <- tables[[name]] %>% mutate(
      vfdb_version = "VFDB_setA", orf_pool = "all_bacterial_prokka_cds"
    )
    write.csv(table, figure.output.file(directory, paste0(
      stem, "_", gsub("\\.", "_", name), ".csv"
    )), row.names = FALSE)
  }
  invisible(NULL)
}


run.contig.category.analysis <- function(path, stats, reference, directory,
                                          excluded.origins = character(),
                                          downsample = FALSE,
                                          downsampling.directory = directory,
                                          examples.directory = directory) {
  data <- read.contig.vf.categories(path, stats, reference)
  data$units <- data$units %>% filter(!origin %in% excluded.origins)
  data$features <- data$features %>% filter(!origin %in% excluded.origins)
  data$excluded <- data$excluded %>% filter(!origin %in% excluded.origins)
  plots <- character()
  for (group in c("category", "origin")) {
    ending <- if (group == "category") "CategoryAndLifestyle" else {
      "PopulationAndLifestyle"
    }
    caption <- vf.exclusion.caption(data$excluded, group,
      groups = vf.group.order(data$units, group))
    composition <- prepare.vf.composition(
      data$units, data$features, names(data$palette), group,
      separate = TRUE, mapped.only = TRUE
    )
    export.vf.layout(composition, directory,
      paste0("contigsVFCompositionBy", ending), data$palette,
      caption = caption)
    plots <- c(plots, file.path(directory,
      paste0("contigsVFCompositionBy", ending, ".svg")))
    presence <- prepare.vf.presence(data$units, data$features, group, TRUE)
    export.vf.layout(presence, directory,
      paste0("contigsVFPresenceAbsenceBy", ending), presence = TRUE,
      caption = caption)
    plots <- c(plots, file.path(directory,
      paste0("contigsVFPresenceAbsenceBy", ending, ".svg")))
  }
  if (downsample) {
    results <- export.contig.vf.downsampling(
      data, downsampling.directory, examples.directory = examples.directory
    )
    plots <- c(plots, results$plots)
  }
  invisible(plots)
}


# each retained SVG and CSV share the exact data used to draw the bars
export.vf.layout <- function(data, directory, stem, palette = NULL,
                               presence = FALSE, mean = FALSE,
                               unit = "contigs", caption = NULL,
                               summary.name = paste0(stem, "Summary.csv"),
                               save.plot = TRUE, display = FALSE) {
  separate <- grepl("_lifestyle$", unique(data$layout))
  if (mean) {
    data <- data %>% mutate(proportion = mean,
      total.units = mean.total.units, empty.group = empty.draws == iterations)
    if (presence) data <- mutate(data, unit.count = mean.count) else {
      data <- mutate(data, total.vf.orfs = mean.total.vf.orfs,
                     category.orfs = mean.count)
    }
  }
  table <- data %>% mutate(vfdb_version = "VFDB_setA",
                           orf_pool = "all_bacterial_prokka_cds")
  readr::write_csv(table, figure.output.file(directory, summary.name))
  if (!save.plot) return(invisible(NULL))
  plot <- if (presence) create.vf.presence(data, separate, unit, mean) else {
    create.vf.composition(data, palette, separate)
  }
  if (mean && !presence) plot <- plot + labs(
    title = paste("Mean downsampled", unit, "VF-category composition"),
    caption = paste("Arithmetic means of iteration proportions.",
      "Zero VF denominators contribute zeros; bars can sum to less than 100%."))
  if (!is.null(caption)) plot <- plot + labs(caption = stringr::str_wrap(
    paste(plot$labels$caption, caption), 140
  )) + theme(plot.caption = element_text(hjust = 0))
  file <- figure.output.file(directory, paste0(stem, ".svg"))
  ggsave(file, plot,
    width = if (startsWith(unique(data$layout), "origin")) 22 else 11,
    height = 9)
  if (display) cat(knitr::knit_print(knitr::include_graphics(file)))
  invisible(plot)
}


export.contig.vf.downsampling <- function(data, directory,
                                            iterations = 1000L,
                                            lytic = 14613L,
                                            temperate = 19606L,
                                            paleo.lytic = 14613L,
                                            paleo.temperate = 19606L,
                                            examples.directory = directory) {
  results <- downsample.contig.vf(data$units, data$features,
    names(data$palette), iterations = iterations, lytic = lytic,
    temperate = temperate, paleo.lytic = paleo.lytic,
    paleo.temperate = paleo.temperate)
  plots <- character()
  for (type in c("composition", "presence")) {
    presence <- type == "presence"
    label <- if (presence) "PresenceAbsence" else "Composition"
    for (group in c("category", "origin")) {
      layout <- paste0(group, "_lifestyle")
      ending <- if (group == "category") "CategoryAndLifestyle" else {
        "PopulationAndLifestyle"
      }
      draws <- results[[type]] %>%
        filter(.data$layout == .env$layout)
      summary <- results[[paste0(type, ".summary")]] %>%
        filter(.data$layout == .env$layout)
      if (!presence) {
        draws <- filter(draws, mapping == "mapped_only")
        summary <- filter(summary, mapping == "mapped_only")
      }
      stem <- paste0("contigsVFDownsampled", label, "By", ending)
      caption <- vf.exclusion.caption(data$excluded, group,
                                      eligible.source = TRUE,
        groups = vf.group.order(data$units, group))
      export.vf.layout(summary, directory, stem, data$palette,
        presence, TRUE, caption = caption, save.plot = presence)
      if (presence) plots <- c(plots, file.path(directory,
                                                paste0(stem, ".svg")))
      for (iteration in seq_len(min(iterations, 10L))) {
        suffix <- sprintf("%02d", iteration)
        export.vf.layout(
          filter(draws, .data$iteration == .env$iteration),
          figure.output.directory(examples.directory, suffix),
          paste0(stem, suffix),
          data$palette, presence, caption = caption,
          summary.name = paste0(stem, "Summary", suffix, ".csv"),
          display = FALSE)
      }
    }
  }
  results$plots <- plots
  invisible(results)
}


export.checkv.vf.examples <- function(results, palette, directory,
                                       examples.directory = directory) {
  suffix <- "VFDB_setA_conservative"
  export.vf.category.tables(
    list(iterations = results$presence.iterations,
         summary = results$presence.summary), directory,
    paste0("checkv_presence_downsampling_", suffix))
  export.vf.category.tables(results[c("sizes", "settings")], directory,
                            paste0("checkv_sampling_", suffix))
  summary <- results$presence.summary %>%
    mutate(group = category, layout = "category_lifestyle")
  plot <- export.vf.layout(summary, directory,
    paste0("checkv_presence_downsampling_category_lifestyle_mapped_only_",
           suffix, "_mean"), presence = TRUE, mean = TRUE, unit = "genomes")
  print(plot)
  for (iteration in seq_len(min(10L, max(results$iterations$iteration)))) {
    composition <- results$iterations %>%
      filter(.data$iteration == .env$iteration) %>%
      mutate(group = category, layout = "category_lifestyle")
    presence <- results$presence.iterations %>%
      filter(.data$iteration == .env$iteration) %>%
      mutate(group = category, layout = "category_lifestyle")
    ending <- paste0("_category_lifestyle_mapped_only_", suffix,
                     sprintf("_iteration_%03d", iteration))
    export.vf.layout(composition, examples.directory,
      paste0("checkv_composition_downsampling", ending), palette,
      unit = "genomes")
    export.vf.layout(presence, examples.directory,
      paste0("checkv_presence_downsampling", ending),
      presence = TRUE, unit = "genomes")
  }
  invisible(NULL)
}
