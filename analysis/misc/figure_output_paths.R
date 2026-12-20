###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   figure_output_paths.R
###############################################################################


# looking up a destination never creates an unused output directory
figure.output.directory <- function(root, name) {
  if (length(name) != 1L || is.na(name) || !nzchar(name) ||
      name %in% c('.', '..') || basename(name) != name) {
    stop('Figure directories must be single names beneath the figure root')
  }
  file.path(root, name)
}


# call at the write boundary so each created directory receives an output
figure.output.file <- function(directory, name) {
  if (length(name) != 1L || is.na(name) || !nzchar(name) ||
      name %in% c('.', '..') || basename(name) != name) {
    stop('Figure filenames must not contain subdirectories')
  }
  if (!dir.exists(directory) &&
      !dir.create(directory, recursive = TRUE, showWarnings = FALSE)) {
    stop('Cannot create figure output directory: ', directory)
  }
  file.path(directory, name)
}


# publish exact copies of completed figure exports
copy.figure.output <- function(source, destination, name) {
  if (!file.copy(
    file.path(source, name), figure.output.file(destination, name),
    overwrite = TRUE
  )) {
    stop("Cannot copy figure output: ", name)
  }
  invisible(NULL)
}


# keep report intermediates outside the selected artifact tree
configure.figure.output <- function(root, report) {
  report <- match.arg(report, c('contigs', 'checkv'))
  report.root <- getOption('coprolite.report.images.dir', tempdir())
  report.root <- path.expand(report.root)
  if (!startsWith(report.root, '/')) {
    report.root <- file.path(getwd(), report.root)
  }
  knitr::opts_chunk$set(fig.path = paste0(
    figure.output.directory(report.root, paste0('report_', report)), '/'
  ))
  invisible(NULL)
}
