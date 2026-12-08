###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   prepare_vf_composition.R
###############################################################################


# pool qualifying ORFs across recognized lifestyles without sample exclusions
prepare.vf.composition <- function(units, vf, category.names,
                                    group = c("category", "origin"),
                                    separate = FALSE, mapped.only = FALSE) {
  group <- match.arg(group)
  if (separate) {
    pooled <- prepare.vf.composition(
      units, vf, category.names, group, FALSE, mapped.only
    )
    separate.counts <- prepare.vf.composition.strata(
      units, vf, category.names, group, TRUE, mapped.only
    )
    return(bind_rows(pooled, separate.counts) %>% mutate(
      lifestyle = factor(lifestyle, c("All", "Lytic", "Temperate")),
      layout = paste0(.env$group, "_lifestyle")
    ) %>% arrange(group, lifestyle, vf.category))
  }
  prepare.vf.composition.strata(
    units, vf, category.names, group, FALSE, mapped.only
  )
}


prepare.vf.composition.strata <- function(units, vf, category.names,
                                          group, separate, mapped.only) {
  origin.order <- c("AUT", "AWC", "BMS", "ZAF", "ZAP", "FJI", "MDG",
                    "MEX", "NPL", "PER", "TZA", "CHN", "DNK", "ESP", "USA")
  group.order <- if (group == "category") c("pal", "pre", "ind") else {
    c(origin.order, sort(setdiff(unique(units$origin), origin.order)))
  }
  categories <- if (mapped.only) {
    setdiff(category.names, "Unmapped VF category")
  } else category.names
  layout.name <- paste0(group, if (separate) "_lifestyle" else "_pooled")
  population <- units %>%
    filter(lifestyle %in% c("lytic", "temperate")) %>%
    transmute(sample.id, contig.id, group = .data[[group]],
              lifestyle = if (separate) lifestyle else "all")
  counts <- population %>%
    inner_join(vf %>% select(sample.id, contig.id, vf.category),
               by = c("sample.id", "contig.id"),
               relationship = "one-to-many") %>%
    filter(vf.category %in% categories) %>%
    count(group, lifestyle, vf.category, name = "category.orfs")
  crossing(group = group.order,
           lifestyle = if (separate) c("lytic", "temperate") else "all",
           vf.category = categories) %>%
    left_join(counts, by = c("group", "lifestyle", "vf.category")) %>%
    mutate(category.orfs = replace_na(category.orfs, 0L)) %>%
    group_by(group, lifestyle) %>%
    mutate(total.vf.orfs = sum(category.orfs),
           proportion = category.orfs / pmax(total.vf.orfs, 1L)) %>%
    ungroup() %>%
    mutate(group = factor(group, levels = group.order),
           lifestyle = factor(
             lifestyle,
             levels = if (separate) c("lytic", "temperate") else "all",
             labels = if (separate) c("Lytic", "Temperate") else "All"
           ),
           vf.category = factor(vf.category, levels = categories),
           mapping = if (mapped.only) "mapped_only" else "mapped_inclusive",
           layout = layout.name)
}


# complete the same group and lifestyle grid for every selection
vf.group.order <- function(units, group) {
  if (group == "category") return(c("pal", "pre", "ind"))
  origins <- c("AUT", "AWC", "BMS", "ZAF", "ZAP", "FJI", "MDG",
               "MEX", "NPL", "PER", "TZA", "CHN", "DNK", "ESP", "USA")
  c(origins, sort(setdiff(unique(units$origin), origins)))
}


prepare.vf.presence <- function(units, vf, group = c("category", "origin"),
                                 separate = FALSE) {
  group <- match.arg(group)
  if (separate) {
    pooled <- prepare.vf.presence(units, vf, group, FALSE)
    separate.counts <- prepare.vf.presence.strata(units, vf, group, TRUE)
    return(bind_rows(pooled, separate.counts) %>% mutate(
      lifestyle = factor(lifestyle, c("All", "Lytic", "Temperate")),
      layout = paste0(.env$group, "_lifestyle")
    ) %>% arrange(group, lifestyle, status))
  }
  prepare.vf.presence.strata(units, vf, group, FALSE)
}


prepare.vf.presence.strata <- function(units, vf, group, separate) {
  group.order <- vf.group.order(units, group)
  layout.name <- paste0(group, if (separate) "_lifestyle" else "_pooled")
  population <- units %>%
    filter(lifestyle %in% c("lytic", "temperate"))
  present <- vf %>% filter(vf.category != "Unmapped VF category") %>%
    distinct(sample.id, contig.id) %>% mutate(present = TRUE)
  counts <- population %>% left_join(present,
    by = c("sample.id", "contig.id"), relationship = "many-to-one") %>%
    transmute(group = .data[[group]],
              lifestyle = if (separate) lifestyle else "all",
              status = if_else(replace_na(present, FALSE), "Present", "Absent")) %>%
    count(group, lifestyle, status, name = "unit.count")
  crossing(group = group.order,
           lifestyle = if (separate) c("lytic", "temperate") else "all",
           status = c("Present", "Absent")) %>%
    left_join(counts, by = c("group", "lifestyle", "status")) %>%
    mutate(unit.count = replace_na(unit.count, 0L)) %>%
    group_by(group, lifestyle) %>%
    mutate(total.units = sum(unit.count), empty.group = total.units == 0,
           proportion = unit.count / pmax(total.units, 1L)) %>% ungroup() %>%
    mutate(group = factor(group, group.order),
           lifestyle = factor(lifestyle,
             if (separate) c("lytic", "temperate") else "all",
             if (separate) c("Lytic", "Temperate") else "All"),
           status = factor(status, c("Present", "Absent")),
           layout = layout.name) %>% arrange(group, lifestyle, status)
}


# count excluded source contigs after the report-wide population exclusions
vf.exclusion.caption <- function(excluded, group, eligible.source = FALSE,
                                   groups = vf.group.order(excluded, group)) {
  excluded <- excluded %>% filter(!origin %in% c("BEL", "ENG"))
  counts <- excluded %>% group_by(across(all_of(group))) %>%
    summarise(contigs = sum(contigs), .groups = "drop")
  values <- counts$contigs[match(groups, counts[[group]])]
  values[is.na(values)] <- 0L
  paste(
    "All includes only Lytic + Temperate.",
    if (eligible.source) {
      "Unknown/unclassified-lifestyle contigs excluded from the eligible source pool:"
    } else "Excluded unknown/unclassified-lifestyle contigs:",
    paste(paste0(groups, ": ", values), collapse = "; ")
  )
}
