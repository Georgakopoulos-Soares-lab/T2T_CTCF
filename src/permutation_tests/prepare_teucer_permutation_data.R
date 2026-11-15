# Load necessary libraries
suppressPackageStartupMessages({
  suppressWarnings({
    library("purrr", quietly = TRUE, verbose = FALSE)
    library("dplyr", quietly = TRUE, verbose = FALSE)
    library("GenomicRanges", quietly = TRUE, verbose = FALSE)
    library("readr", quietly = TRUE, verbose = FALSE)
    library("fs", quietly = TRUE, verbose = FALSE)
    library("yaml", quietly = TRUE, verbose = FALSE)
    library("rtracklayer", quietly = TRUE, verbose = FALSE)
  })
})

# Read the configuration YAML file that stores
# the paths of the directories used throughout the analysis
config <- read_yaml("../../config.yml")

res_path <- fs::path(config$res) # Path containing all results
# Path containing FIMO results for T2T primates
fimo_res <- fs::path(res_path, "fimo_res")

# Path containing metadata for T2T primates
data_path <- fs::path(config$data)
plots <- fs::path(res_path, "plots") # Path to store any generated plots

gat_dir <- fs::path(res_path, "misc", "gat")

# Load the new satellite annotations
new_sats <- rtracklayer::import(
  fs::path(data_path, "chm13", "chm13v2.0_new-satellites_2022DEC.bed"),
  format = "BED"
)

# Filter to keep ajax satellites
ajax_gr <- new_sats[
  new_sats$name == "ajax"
]

# Load teucer data into a dataframe
teucer_df <- readr::read_tsv(
  fs::path(data_path, "chm13", "chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed"),
  show_col_types = FALSE,
  col_names = c(
   "seqnames", "start", "end",
   "name", "score", "strand",
   "class", "subclass",
   "itemRgb", "blockCount",
   "blockSizes", "blockStarts",
   "RM index", "orig_out"
  )
) |>
  dplyr::select(
    seqnames, start, end, name, strand, class, subclass
  ) |>
  dplyr::filter(
    grepl("teucer", name)
  )

# Convert teucer dataframe into a GRanges object
teucer_gr <- makeGRangesFromDataFrame(
    teucer_df,
    keep.extra.columns = TRUE
)

# Keep only teucer ranges that are next to the ajax satellites
teucer_gr <- subsetByOverlaps(teucer_gr, ajax_gr, maxgap = 100, ignore.strand = TRUE)
teucer_gr$name <- "."

strand(teucer_gr) <- "*"

rtracklayer::export(
  teucer_gr,
  fs::path(gat_dir, "teucer.bed"),
  format = "BED"
)