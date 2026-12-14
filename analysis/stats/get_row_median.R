###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   get_row_median.R
###############################################################################


# gets median value
get_row_median <- function(
    data,
    num_iter,
    row_num,
    cats,
    max_resample = NULL,
    bootstrap = TRUE,
    group_labels = NULL
) {
  
  # pull the target row as numeric; drop NA/Inf columns
  y <- suppressWarnings(as.numeric(data[row_num, ]))
  names(y) <- colnames(data)
  keep <- is.finite(y) & !is.na(y)
  y <- y[keep]
  
  # use exact labels when supplied, or match substrings in column names
  if (!is.null(group_labels)) {
    if (length(group_labels) != ncol(data)) {
      stop("group_labels must contain one label per data column")
    }
    group_labels <- group_labels[keep]
  }
  vec_list <- setNames(vector("list", length(cats)), cats)
  for (cat in cats) {
    vec_list[[cat]] <- if (is.null(group_labels)) {
      y[grepl(cat, names(y), fixed = TRUE)]
    } else {
      y[which(group_labels == cat)]
    }
  }
  
  # no bootstrap: return 1-row data frame (same shape as bootstrap output)
  # ------------------------------------------------------------
  if (!bootstrap) {
    med_vec <- vapply(
      vec_list,
      function(v) if (length(v)) median(v, na.rm = TRUE) else NA_real_,
      numeric(1)
    )
    out <- as.data.frame(as.list(med_vec), check.names = FALSE)
    return(out)
  }
  

  # bootstrap
  pb <- progress_bar$new(
    format = "Time: :elapsedfull [:bar] Iteration :current/:total (:percent)",
    total = num_iter
  )
  
  boot_stats <- matrix(NA_real_, nrow = num_iter, ncol = length(cats))
  colnames(boot_stats) <- cats
  
  for (i in seq_len(num_iter)) {
    for (j in seq_along(cats)) {
      v <- vec_list[[j]]
      resample_size <- if (is.null(max_resample)) length(v) else max_resample
      if (length(v)) {
        # sample exact groups by index so singleton values are sampled as-is
        draw <- if (is.null(group_labels)) {
          sample(v, resample_size, replace = TRUE)
        } else {
          v[sample.int(length(v), resample_size, replace = TRUE)]
        }
        boot_stats[i, j] <- median(draw, na.rm = TRUE)
      }
    }
    pb$tick()
  }
  
  boot_stats
}

