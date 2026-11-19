# Load necessary libraries
suppressPackageStartupMessages({
    suppressWarnings({
        library("rtracklayer", quietly = TRUE, verbose = FALSE)
        library("purrr", quietly = TRUE, verbose = FALSE)
        library("dplyr", quietly = TRUE, verbose = FALSE)
        library("GenomicRanges", quietly = TRUE, verbose = FALSE)
        library("readr", quietly = TRUE, verbose = FALSE)
        library("fs", quietly = TRUE, verbose = FALSE)
        library("yaml", quietly = TRUE, verbose = FALSE)
        library("GenomeInfoDb", quietly = TRUE, verbose = FALSE)
    })
})

# Read the configuration YAML file that stores the paths of the directories used throughout the analysis
config <- read_yaml("../../config.yml")

res <- fs::path(config$res) # Path storing general results
fimo_res <- fs::path(res, "fimo_res") # Path containing FIMO results for CHM13, HG002, T2T primates, and human pangenome asseblies
data <- fs::path(config$data) # Path containing metadata for CHM13, HG002, T2T primates, and human pangenome asseblies

load_fimo_results <- function(genome_res) {
  # Load all FIMO results for the specified genome
  fimo_files <- fs::dir_ls(genome_res, glob = "*.tsv")

  ctcf_dfs <- purrr::map(fimo_files, ~ read_tsv(
    .x,
    comment = "# ", # Remove comment lines at the end of each FIMO file
    show_col_types = FALSE,
  ) |>
    select(-c(
      motif_alt_id, score,
      `p-value`, `q-value`, matched_sequence
    )) # Remove unnecessary columns
  )

  # Create one complete dataframe with the results
  res <- dplyr::bind_rows(ctcf_dfs)

  # Convert the dataframe into a GRanges
  # object for downstream interval manipulation
  fimo_gr <- GenomicRanges::makeGRangesFromDataFrame(
    res,
    seqnames.field = "sequence_name",
    start.field = "start",
    end.field = "stop",
    strand.field = "strand",
    keep.extra.columns = TRUE
  )

  # Make the results strand-agnostic
  GenomicRanges::strand(fimo_gr) <- "*"

  # Return the FIMO results
  fimo_gr
}

hg38_gr <- load_fimo_results(fs::path(fimo_res, "hg38"))
chm13_gr <- load_fimo_results(fs::path(fimo_res, "chm13"))

# Load hg38 assembly reportd
# Convert RefSeq names to UCSC style chromosome naming
hg38_refseq_map <- read_tsv(
    fs::path(data, "hg38", "GCF_000001405.40_GRCh38.p14_assembly_report.txt"),
    comment = "#",
    col_names = c(
        "Sequence-Name",
        "Sequence-Role",
        "Assigned-Molecule",
        "Assigned-Molecule-Location/Type",
        "GenBank-Accn",
        "Relationship","RefSeq-Accn",
        "Assembly-Unit",
        "Sequence-Length",
        "UCSC-style-name"
    ),
    show_col_types = FALSE
) |>
    dplyr::select(
        `UCSC-style-name`, `RefSeq-Accn`
    )

chr_map <- setNames(hg38_refseq_map$`UCSC-style-name`, hg38_refseq_map$`RefSeq-Accn`)

seqlevels(hg38_gr) <- chr_map[seqlevels(hg38_gr)]
canononical_chromosomes <- paste0("chr", c(1:22, "X", "Y"))

hg38_gr <- keepSeqlevels(
    hg38_gr,
    canononical_chromosomes,
    pruning.mode = "coarse"
)

hg38_gr <- sort(hg38_gr)
hg38_gr$id <- paste0("hg38_", seq_along(hg38_gr))

chm13_gr <- keepSeqlevels(
    chm13_gr,
    canononical_chromosomes,
    pruning.mode = "coarse"
)

chm13_gr <- sort(chm13_gr)
chm13_gr$id <- paste0("chm13_", seq_along(chm13_gr))

liftover_path <- fs::path(res, "misc", "liftover_analysis")
fs::dir_create(liftover_path)

hg38_list <- as.data.frame(hg38_gr) |>
    dplyr::select(seqnames, start, end, motif_id, id) |>
    split(~ motif_id)

purrr::iwalk(hg38_list, \(df, id) readr::write_tsv(df |> select(-motif_id), fs::path(liftover_path, paste0("hg38_", id, ".bed")), col_names = FALSE))


chm13_list <- as.data.frame(chm13_gr) |>
    dplyr::select(seqnames, start, end, motif_id, id) |>
    split(~ motif_id)

purrr::iwalk(chm13_list, \(df, id) readr::write_tsv(df |> select(-motif_id), fs::path(liftover_path, paste0("chm13_", id, ".bed")), col_names = FALSE))