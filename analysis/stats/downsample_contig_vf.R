###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   downsample_contig_vf.R
###############################################################################


# index the pool once; only the current iteration's contig IDs are materialized
# category and population summaries use the identical stratified selections
prepare.contig.vf.sampling <- function(units, vf, category.names) {
  keys <- c("sample.id", "contig.id")
  if (anyDuplicated(units[keys]) || anyNA(units[keys])) {
    stop("Invalid contig sampling keys")
  }
  units <- units %>%
    mutate(lifestyle = normalize.checkv.lifestyle(lifestyle)) %>%
    filter(lifestyle %in% c("lytic", "temperate"),
           !origin %in% c("BEL", "ENG")) %>%
    arrange(category, lifestyle, sample.id, contig.id)
  calls <- vf %>% select(all_of(keys), vf.category) %>%
    inner_join(units %>% mutate(unit.index = row_number()) %>%
                 select(all_of(keys), unit.index), by = keys,
               relationship = "many-to-one")
  mapped <- unique(calls$unit.index[
    calls$vf.category != "Unmapped VF category"])
  units$mapped.present <- seq_len(nrow(units)) %in% mapped
  list(units = units, calls = calls, categories = category.names,
       groups = list(category = vf.group.order(units, "category"),
                     origin = vf.group.order(units, "origin")),
       strata = split(seq_len(nrow(units)),
                      paste(units$category, units$lifestyle)))
}


# aggregate integer unit and ORF bins rather than joining the full pool per draw
summarize.contig.vf.selection <- function(pool, indices) {
  units <- pool$units[indices, ]
  calls <- pool$calls[pool$calls$unit.index %in% indices, ]
  call.rows <- match(calls$unit.index, indices)
  compositions <- presences <- list()
  for (group in c("category", "origin")) {
    groups <- pool$groups[[group]]
    for (separate in c(FALSE, TRUE)) {
      lives <- if (separate) c("lytic", "temperate") else "all"
      grid <- expand.grid(group = groups, lifestyle = lives,
                          stringsAsFactors = FALSE)
      unit.bin <- match(units[[group]], groups) + length(groups) *
        (if (separate) match(units$lifestyle, lives) - 1L else 0L)
      n.bins <- nrow(grid)
      totals <- tabulate(unit.bin, nbins = n.bins)
      present <- tabulate(unit.bin[units$mapped.present], nbins = n.bins)
      layout <- paste0(group, if (separate) "_lifestyle" else "_pooled")
      grid$group <- factor(grid$group, groups)
      grid$lifestyle <- factor(grid$lifestyle, lives,
        if (separate) c("Lytic", "Temperate") else "All")
      presence <- bind_rows(
        mutate(grid, status = "Present", unit.count = present),
        mutate(grid, status = "Absent", unit.count = totals - present)
      ) %>% mutate(total.units = rep(totals, 2),
        empty.group = total.units == 0,
        proportion = unit.count / pmax(total.units, 1L), layout = layout,
        status = factor(status, c("Present", "Absent"))) %>%
        arrange(group, lifestyle, status)
      presences[[layout]] <- presence
      for (mapping in c("mapped_inclusive", "mapped_only")) {
        categories <- if (mapping == "mapped_only") {
          setdiff(pool$categories, "Unmapped VF category")
        } else pool$categories
        category.bin <- match(calls$vf.category, categories)
        counts <- matrix(tabulate(unit.bin[call.rows] + n.bins *
          (category.bin - 1L), nbins = n.bins * length(categories)),
          nrow = n.bins)
        denominators <- rowSums(counts)
        composition <- bind_rows(lapply(seq_along(categories), function(i) {
          mutate(grid, vf.category = categories[i], category.orfs = counts[, i],
            total.vf.orfs = denominators, total.units = totals,
            empty.group = totals == 0,
            proportion = counts[, i] / pmax(denominators, 1),
            layout = layout, mapping = mapping)
        })) %>% mutate(vf.category = factor(vf.category, categories)) %>%
          arrange(group, lifestyle, vf.category)
        compositions[[paste(layout, mapping)]] <- composition
      }
    }
  }
  add.all <- function(data) {
    pooled <- data %>% filter(grepl("_pooled$", layout)) %>%
      mutate(layout = sub("_pooled$", "_lifestyle", layout))
    bind_rows(data, pooled) %>% mutate(
      lifestyle = factor(lifestyle, c("All", "Lytic", "Temperate"))
    ) %>% arrange(layout, group, lifestyle)
  }
  list(composition = add.all(bind_rows(compositions)),
       presence = add.all(bind_rows(presences)))
}


summarize.vf.iterations <- function(draws, presence = FALSE) {
  keys <- if (presence) c("layout", "group", "lifestyle", "status") else {
    c("layout", "mapping", "group", "lifestyle", "vf.category")
  }
  result <- draws %>% group_by(across(all_of(keys))) %>%
    summarise(mean = mean(proportion), median = median(proportion),
      lower = quantile(proportion, .025), upper = quantile(proportion, .975),
      iterations = n(), empty.draws = sum(empty.group),
      mean.total.units = mean(total.units),
      mean.count = mean(if (presence) unit.count else category.orfs),
      .groups = "drop")
  if (!presence) {
    denominators <- draws %>% group_by(across(all_of(keys))) %>%
      summarise(mean.total.vf.orfs = mean(total.vf.orfs),
                zero.denominator.draws = sum(total.vf.orfs == 0),
                .groups = "drop")
    result <- left_join(result, denominators, by = keys)
  }
  result
}


downsample.contig.vf <- function(units, vf, category.names,
                                  iterations = 1000L, seed = 123L,
                                  lytic = 14613L, temperate = 19606L,
                                  paleo.lytic = 14613L,
                                  paleo.temperate = 19606L) {
  settings <- c(iterations, lytic, temperate, paleo.lytic, paleo.temperate)
  if (anyNA(settings) || any(settings < 1 | settings != as.integer(settings))) {
    stop("Sampling settings must be positive integers")
  }
  pool <- prepare.contig.vf.sampling(units, vf, category.names)
  targets <- c(lytic = lytic, temperate = temperate)
  paleo <- c(lytic = paleo.lytic, temperate = paleo.temperate)
  for (group in c("pal", "pre", "ind")) for (life in names(targets)) {
    n <- length(pool$strata[[paste(group, life)]])
    if (group == "pal" && n != paleo[[life]]) {
      stop("Paleo ", life, " must contain exactly ", paleo[[life]], " contigs")
    }
    if (group != "pal" && n < targets[[life]]) stop("Insufficient contig pool")
  }
  old.seed <- if (exists(".Random.seed", .GlobalEnv)) {
    get(".Random.seed", .GlobalEnv)
  } else NULL
  on.exit(if (is.null(old.seed)) rm(".Random.seed", envir = .GlobalEnv) else {
    assign(".Random.seed", old.seed, .GlobalEnv)
  }, add = TRUE)
  set.seed(seed)
  compositions <- presences <- selections <- sizes <- vector("list", iterations)
  for (iteration in seq_len(iterations)) {
    selected <- list()
    for (group in c("pal", "pre", "ind")) for (life in names(targets)) {
      candidates <- pool$strata[[paste(group, life)]]
      selected[[paste(group, life)]] <- if (group == "pal") candidates else {
        candidates[sample.int(length(candidates), targets[[life]], FALSE)]
      }
    }
    indices <- unlist(selected, use.names = FALSE)
    draw <- summarize.contig.vf.selection(pool, indices)
    compositions[[iteration]] <- mutate(draw$composition, iteration = iteration)
    presences[[iteration]] <- mutate(draw$presence, iteration = iteration)
    sizes[[iteration]] <- tibble(iteration = iteration,
      category = rep(c("pal", "pre", "ind"), each = 2),
      lifestyle = rep(names(targets), 3), selected = lengths(selected),
      available = lengths(pool$strata[names(selected)]))
    if (iteration <= 10L) selections[[iteration]] <- pool$units[indices, ] %>%
      select(sample.id, contig.id, category, origin, lifestyle) %>%
      mutate(iteration = iteration)
  }
  composition <- bind_rows(compositions)
  presence <- bind_rows(presences)
  list(composition = composition, presence = presence,
       composition.summary = summarize.vf.iterations(composition),
       presence.summary = summarize.vf.iterations(presence, TRUE),
       selections = bind_rows(selections), sizes = bind_rows(sizes),
       settings = tibble(seed = seed, iterations = iterations, lytic = lytic,
         temperate = temperate, paleo.lytic = paleo.lytic,
         paleo.temperate = paleo.temperate,
         sampling.order = "iteration/category pal pre ind/lifestyle lytic temperate",
         pool.order = "category/lifestyle/sample.id/contig.id",
         rng.kind = paste(RNGkind(), collapse = ";"),
         r.version = R.version.string))
}
