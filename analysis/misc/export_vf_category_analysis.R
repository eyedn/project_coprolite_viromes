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
  # apply report-wide exclusions after reconciling the complete source pool
  data$units <- data$units %>% filter(!origin %in% excluded.origins)
  data$features <- data$features %>% filter(!origin %in% excluded.origins)
  data$excluded <- data$excluded %>% filter(!origin %in% excluded.origins)
  export.vf.category.tables(list(excluded.unknown.lifestyle = data$excluded),
                             directory, "contig_composition_VFDB_setA")
  for (mapped.only in c(FALSE, TRUE)) {
    for (group in c("category", "origin")) {
      for (separate in c(FALSE, TRUE)) {
        counts <- prepare.vf.composition(
          data$units, data$features, names(data$palette), group,
          separate, mapped.only
        )
        stem <- paste("contig_vf_composition", unique(counts$layout),
                       unique(counts$mapping), "VFDB_setA", sep = "_")
        export.vf.category.tables(list(counts = counts), directory, stem)
        plot <- create.vf.composition(counts, data$palette, separate)
        ggsave(figure.output.file(directory, paste0(stem, ".svg")), plot,
               width = if (group == "origin") 17 else 11, height = 8)
        print(plot)
      }
    }
  }
  for (group in c("category", "origin")) for (separate in c(FALSE, TRUE)) {
    counts <- prepare.vf.presence(data$units, data$features, group, separate)
    stem <- paste("contig_presence", unique(counts$layout), "mapped_only",
                  "VFDB_setA_recognized_lifestyle", sep = "_")
    plot <- export.vf.layout(counts, directory, stem, presence = TRUE)
    print(plot)
  }
  if (downsample) export.contig.vf.downsampling(
    data, downsampling.directory, examples.directory = examples.directory
  )
  samples <- data$units %>% distinct(sample.id, category)
  counts <- data$features %>% count(sample.id, vf.category, name = "n")
  results <- compare.sample.vf.categories(samples, counts, names(data$palette))
  export.vf.category.tables(results, directory,
                             "contig_sample_vf_category_differential_VFDB_setA")
  print(knitr::kable(results$tests))
  invisible(NULL)
}


# export one layout's data and SVG together so examples remain auditable
export.vf.layout <- function(data, directory, stem, palette = NULL,
                               presence = FALSE, mean = FALSE,
                               unit = "contigs") {
  separate <- grepl("_lifestyle$", unique(data$layout))
  if (mean) {
    data <- data %>% mutate(proportion = mean,
      total.units = mean.total.units, empty.group = empty.draws == iterations)
    if (presence) data <- mutate(data, unit.count = mean.count) else {
      data <- mutate(data, total.vf.orfs = mean.total.vf.orfs,
                     category.orfs = mean.count)
    }
  }
  export.vf.category.tables(list(counts = data), directory, stem)
  plot <- if (presence) create.vf.presence(data, separate, unit, mean) else {
    create.vf.composition(data, palette, separate)
  }
  if (unit == "genomes") plot <- plot + labs(
    title = paste(if (mean) "Mean downsampled" else "Downsampled",
      "CheckV genome", if (presence) "VF presence/absence" else {
        "VF-category composition"
      }), subtitle = "VFDB set A; conservative; mapped_only")
  if (mean && !presence) plot <- plot + labs(
    title = paste("Mean downsampled", unit, "VF-category composition"),
    caption = paste("Arithmetic means of iteration proportions.",
      "Zero VF denominators contribute zeros; bars can sum to less than 100%."))
  ggsave(figure.output.file(directory, paste0(stem, ".svg")), plot,
         width = if (startsWith(unique(data$layout), "origin")) 17 else 11,
         height = 8)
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
  suffix <- "VFDB_setA_recognized_lifestyle"
  export.vf.category.tables(results[c("selections", "sizes", "settings")],
    directory, paste0("contig_sampling_", suffix))
  for (type in c("composition", "presence")) {
    presence <- type == "presence"
    draws <- results[[type]]
    summary <- results[[paste0(type, ".summary")]]
    export.vf.category.tables(list(iterations = draws, summary = summary),
      directory, paste0("contig_", type, "_downsampling_", suffix))
    for (layout in unique(draws$layout)) {
      mappings <- if (presence) "mapped_only" else unique(draws$mapping)
      for (mapping in mappings) {
        subset <- draws %>% filter(.data$layout == .env$layout)
        means <- summary %>% filter(.data$layout == .env$layout)
        if (!presence) {
          subset <- subset %>% filter(.data$mapping == .env$mapping)
          means <- means %>% filter(.data$mapping == .env$mapping)
        }
        stem <- paste("contig", type, "downsampling", layout, mapping,
                      suffix, sep = "_")
        plot <- export.vf.layout(means, directory, paste0(stem, "_mean"),
          data$palette, presence, TRUE)
        print(plot)
        for (iteration in seq_len(min(iterations, 10L))) {
          export.vf.layout(filter(subset, .data$iteration == .env$iteration),
            examples.directory,
            paste0(stem, sprintf("_iteration_%03d", iteration)),
            data$palette, presence)
        }
      }
    }
  }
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
