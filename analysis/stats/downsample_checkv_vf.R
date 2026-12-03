###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   downsample_checkv_vf.R
###############################################################################


# seed locally so earlier report sections cannot alter the genome selections
downsample.checkv.vf <- function(stats, vf, category.names,
                                  iterations = 1000L, seed = 123L,
                                  lytic = 30L, temperate = 5L,
                                  paleo.lytic = 30L, paleo.temperate = 5L,
                                  mapped.only = FALSE) {
  if (iterations < 1L || iterations != as.integer(iterations)) {
    stop("Iterations must be a positive integer")
  }
  # validate all calls, including unknown lifestyles, before selecting genomes
  prepare.checkv.vf.composition(stats, vf, category.names)
  old.seed <- if (exists(".Random.seed", .GlobalEnv)) {
    get(".Random.seed", .GlobalEnv)
  } else NULL
  on.exit({
    if (is.null(old.seed)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old.seed, .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  genomes <- stats %>%
    mutate(lifestyle = normalize.checkv.lifestyle(checkv.lifestyle)) %>%
    filter(lifestyle %in% c("lytic", "temperate")) %>%
    arrange(category, lifestyle, genome.id)
  selections <- list()
  for (group in c("pal", "pre", "ind")) {
    for (life in c("lytic", "temperate")) {
      pool <- genomes %>% filter(category == group, lifestyle == life)
      size <- if (life == "lytic") lytic else temperate
      if (group == "pal") {
        expected <- if (life == "lytic") paleo.lytic else paleo.temperate
        if (nrow(pool) != expected) {
          stop("Paleo ", life, " must contain exactly ", expected, " genomes")
        }
        size <- nrow(pool)
      } else if (nrow(pool) < size) {
        stop(group, " ", life, " cannot supply ", size, " genomes")
      }
      for (iteration in seq_len(iterations)) {
        ids <- if (group == "pal") seq_len(size) else {
          sample.int(nrow(pool), size, replace = FALSE)
        }
        selections[[length(selections) + 1L]] <- pool[ids, ] %>%
          transmute(iteration, category, lifestyle, genome.id, checkv.filter)
      }
    }
  }
  selections <- bind_rows(selections)
  selected <- bind_rows(selections, mutate(selections, lifestyle = "all"))
  counts <- selected %>%
    inner_join(vf %>% select(checkv.filter, genome.id, vf.category),
               by = c("checkv.filter", "genome.id"),
               relationship = "many-to-many") %>%
    count(iteration, category, lifestyle, vf.category, name = "category.orfs")
  results <- list()
  mappings <- if (mapped.only) "mapped_only" else {
    c("mapped_inclusive", "mapped_only")
  }
  for (mapping in mappings) {
    categories <- if (mapping == "mapped_only") {
      setdiff(category.names, "Unmapped VF category")
    } else category.names
    results[[mapping]] <- crossing(
      iteration = seq_len(iterations), category = c("pal", "pre", "ind"),
      lifestyle = c("all", "lytic", "temperate"), vf.category = categories
    ) %>% left_join(counts,
      by = c("iteration", "category", "lifestyle", "vf.category")) %>%
      mutate(category.orfs = replace_na(category.orfs, 0L)) %>%
      group_by(iteration, category, lifestyle) %>%
      mutate(total.vf.orfs = sum(category.orfs),
             proportion = category.orfs / pmax(total.vf.orfs, 1L)) %>%
      ungroup() %>% mutate(mapping = mapping)
  }
  draws <- bind_rows(results) %>%
    mutate(category = factor(category, c("pal", "pre", "ind")),
           lifestyle = factor(lifestyle, c("all", "lytic", "temperate"),
                              c("All", "Lytic", "Temperate")),
           vf.category = factor(vf.category, category.names))
  summary <- draws %>% group_by(mapping, category, lifestyle, vf.category) %>%
    summarise(mean = mean(proportion), median = median(proportion),
              lower = quantile(proportion, .025),
              upper = quantile(proportion, .975),
              mean.category.orfs = mean(category.orfs),
              empty.draws = sum(total.vf.orfs == 0), iterations = n(),
              .groups = "drop")
  mapped <- vf %>% filter(vf.category != "Unmapped VF category") %>%
    distinct(checkv.filter, genome.id) %>% mutate(present = TRUE)
  presence.counts <- selected %>% left_join(mapped,
    by = c("checkv.filter", "genome.id"), relationship = "many-to-one") %>%
    mutate(status = if_else(replace_na(present, FALSE), "Present", "Absent")) %>%
    count(iteration, category, lifestyle, status, name = "unit.count")
  presence <- crossing(iteration = seq_len(iterations),
    category = c("pal", "pre", "ind"),
    lifestyle = c("all", "lytic", "temperate"),
    status = c("Present", "Absent")) %>%
    left_join(presence.counts,
      by = c("iteration", "category", "lifestyle", "status")) %>%
    mutate(unit.count = replace_na(unit.count, 0L)) %>%
    group_by(iteration, category, lifestyle) %>%
    mutate(total.units = sum(unit.count), empty.group = total.units == 0,
           proportion = unit.count / pmax(total.units, 1L)) %>% ungroup() %>%
    mutate(category = factor(category, c("pal", "pre", "ind")),
      lifestyle = factor(lifestyle, c("all", "lytic", "temperate"),
                         c("All", "Lytic", "Temperate")),
      status = factor(status, c("Present", "Absent"))) %>%
    arrange(iteration, category, lifestyle, status)
  presence.summary <- presence %>% group_by(category, lifestyle, status) %>%
    summarise(mean = mean(proportion), median = median(proportion),
      lower = quantile(proportion, .025), upper = quantile(proportion, .975),
      mean.count = mean(unit.count), mean.total.units = mean(total.units),
      empty.draws = sum(empty.group), iterations = n(), .groups = "drop")
  list(selections = selections, iterations = draws, summary = summary,
       example = filter(draws, iteration == 1L),
       presence.iterations = presence, presence.summary = presence.summary,
       sizes = selections %>% count(iteration, category, lifestyle,
                                     name = "selected"),
       settings = tibble(seed = seed, iterations = iterations, lytic = lytic,
         temperate = temperate, paleo.lytic = paleo.lytic,
         paleo.temperate = paleo.temperate,
         sampling.order = "category pal pre ind/lifestyle lytic temperate/iteration",
         pool.order = "category/lifestyle/genome.id",
         rng.kind = paste(RNGkind(), collapse = ";"),
         r.version = R.version.string))
}
