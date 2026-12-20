###############################################################################
#   Aydin Karatas
#   Project Coprolite Viromes
#   package_supp_tables.R
###############################################################################


# source this script after both reports have rendered
if (!requireNamespace("writexl", quietly = TRUE)) {
  stop("Install the writexl package to assemble the supplementary workbook")
}

project.data.dir <- path.expand(
  "~/Documents/ucla/research/project_coprolite_viromes_NOT_CODE"
)
figs.dir <- getOption("coprolite.figs.dir", file.path(project.data.dir, "outputs"))
inventory <- path.expand(getOption(
  "coprolite.sample.inventory",
  file.path(project.data.dir, "tables", "Supp. Tables", "supp_table_1.xlsx")
))
directory <- file.path(figs.dir, "suppTables")

# assemble sheets directly from the figure CSV copies
composition.files <- c(
  Contigs = "contigsVFCompositionByCategoryAndLifestyleSummary.csv",
  APGs = "genomesVFCompositionByCategoryAndLifestyle.csv"
)
composition <- lapply(composition.files, function(name) {
  read.csv(file.path(directory, name), check.names = FALSE)
})

# read the tables that must be published byte for byte
read.supp.table.bytes <- function(path) {
  size <- file.size(path)
  if (is.na(size) || dir.exists(path)) {
    stop("Supplementary table source file not found: ", path)
  }
  bytes <- tryCatch(
    readBin(path, "raw", n = size),
    error = function(err) {
      stop("Cannot read the supplementary table at ", path, "\n",
           conditionMessage(err), call. = FALSE)
    }
  )
  if (size == 0 || length(bytes) != size) {
    stop("The supplementary table is empty or could not be read in full: ",
         path)
  }
  bytes
}

inventory.bytes <- read.supp.table.bytes(inventory)
annotations.bytes <- read.supp.table.bytes(
  file.path(directory, "genomesVFAnnotationSummary.csv")
)

# stage the numbered files before replacing the existing copies
tables <- c(
  inventory = "suppTable1SampleInventory.xlsx",
  composition = "suppTable3VFComposition.xlsx",
  annotations = "suppTable4GenomeAnnotations.csv",
  inventory.legacy = "supp_table_1.xlsx"
)
staged <- vapply(tables, function(name) {
  tempfile(pattern = paste0(".", tools::file_path_sans_ext(name), "-"),
           tmpdir = directory, fileext = paste0(".", tools::file_ext(name)))
}, character(1))
destinations <- file.path(directory, tables)
tryCatch({
  writeBin(inventory.bytes, staged[["inventory"]])
  writeBin(inventory.bytes, staged[["inventory.legacy"]])
  writexl::write_xlsx(composition, staged[["composition"]])
  writeBin(annotations.bytes, staged[["annotations"]])
  for (i in seq_along(staged)) {
    if (!file.rename(staged[i], destinations[i])) {
      stop("Cannot replace the supplementary table at ", destinations[i])
    }
  }
}, finally = unlink(staged))
