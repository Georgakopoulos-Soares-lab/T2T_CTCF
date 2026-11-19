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
        library("ggplot2", quietly = TRUE, verbose = FALSE)
        library("readr", quietly = TRUE, verbose = FALSE)
    })
})

# Read the configuration YAML file that stores the paths of the directories used throughout the analysis
config <- read_yaml("../../config.yml")

# Path containing FIMO results for CHM13, HG002, T2T primates, and human pangenome asseblies
res <- fs::path(config$res)
fimo_res <- fs::path(res, "fimo_res") # Path containing FIMO results for CHM13, HG002, T2T primates, and human pangenome asseblies
plots <- fs::path(res, "plots") # Path to store any generated plots

liftover_dir <- fs::path(res, "misc", "liftover_analysis")

read_unlifted <- function(file_name){
    bed <- read_tsv(
        fs::path(file_name),
        comment = "#",
        col_names = c("seqnames", "start", "end", "name"),
        show_col_types = FALSE
    )

    gr <- makeGRangesFromDataFrame(bed, keep.extra.columns = TRUE)
    gr
}

create_stacked_bar <- function(motif) {
    # Load original chm13 sites
    chm13_gr <- rtracklayer::import(
        fs::path(liftover_dir, paste0("chm13_", motif, ".bed"))
    )

    # Load original hg38 sites
    hg38_gr <- rtracklayer::import(
        fs::path(liftover_dir, paste0("hg38_", motif, ".bed"))
    )

    # Load chm13 sites lifted over to hg38
    chm13_liftover_gr <- rtracklayer::import(
        fs::path(liftover_dir, paste0("chm13_", motif, ".liftover.hg38.bed"))
    )

    # Load hg38 sites lifted over to chm13
    hg38_liftover_gr <- rtracklayer::import(
        fs::path(liftover_dir, paste0("hg38_", motif, ".liftover.chm13.bed"))
    )

    # Load chm13 unmapped sites
    chm13_liftover_unmapped_gr <- read_unlifted(
        fs::path(liftover_dir, paste0("chm13_", motif, ".liftover.unmapped.hg38.bed"))
    )

    # Load hg38 unmapped sites
    hg38_liftover_unmapped_gr <- read_unlifted(
        fs::path(liftover_dir, paste0("hg38_", motif, ".liftover.unmapped.chm13.bed"))
    )

    # Detect chm13 lifted over sites that are CTCF sites in hg38
    chm13_to_hg38_hits <- findOverlaps(hg38_gr, chm13_liftover_gr, ignore.strand = TRUE, type = "within")
    chm13_ctcf_in_hg38 <- chm13_liftover_gr[unique(subjectHits(chm13_to_hg38_hits))]

    chm13_specific_sites <- as.data.frame(chm13_gr) |>
        dplyr::filter(
            (name %in% chm13_liftover_unmapped_gr$name) |
            (!name %in% chm13_ctcf_in_hg38$name)
        )

    hg38_to_chm13_hits <- findOverlaps(chm13_gr, hg38_liftover_gr, ignore.strand = TRUE, type = "within")
    hg38_ctcf_in_chm13 <- hg38_liftover_gr[unique(subjectHits(hg38_to_chm13_hits))]

    hg38_specific_sites <- as.data.frame(hg38_gr) |>
        dplyr::filter(
            (name %in% hg38_liftover_unmapped_gr$name) |
            (!name %in% hg38_ctcf_in_chm13$name)
        )

    classify <- function(gr, unmapped, shared, assembly) {
        tibble::tibble(name = gr$name, assembly = assembly) |>
            dplyr::mutate(
                category = dplyr::case_when(
                    name %in% unmapped$name ~ "Unliftable",
                    name %in% shared$name ~ "Shared",
                    TRUE ~ "Liftable, no motif in other assembly"
            ))
    }

    motif_categories_df <- dplyr::bind_rows(
        classify(chm13_gr, chm13_liftover_unmapped_gr, chm13_ctcf_in_hg38, "T2T-CHM13"),
        classify(hg38_gr, hg38_liftover_unmapped_gr, hg38_ctcf_in_chm13,  "GRCh38")
        ) |>
        dplyr::mutate(motif = motif)

    motif_categories_df <- motif_categories_df |>
    dplyr::count(motif, assembly, category) |>
    dplyr::mutate(category = factor(category, levels = c(
        "Unliftable", "Liftable, no motif in other assembly", "Shared")))

    motif_categories_pct_df <- motif_categories_df |>
    dplyr::group_by(motif, assembly) |>
    dplyr::mutate(
        pct = n / sum(n),
        x_lab = paste0(assembly, "<br>*n* = ", scales::label_comma()(sum(n)))
    ) |>
    dplyr::ungroup()

    stacked_bar <- ggplot(motif_categories_pct_df, aes(x = x_lab, y = pct, fill = category)) +
    geom_col(width = 0.8, colour = "black", linewidth = 0.2) +
    geom_text(
        aes(label = ifelse(pct >= 0.04, scales::label_percent(accuracy = 0.1)(pct), "")),
        position = position_stack(vjust = 0.5),
        colour = "white", size = 2
    ) +
    scale_fill_manual(values = c(
        "Shared" = "#8FB79B",
        "Liftable, no motif in other assembly" = "#7FA4C8",
        "Unliftable" = "#D08AB6")) +
    scale_y_continuous(labels = scales::label_percent(),
                        expand = expansion(mult = c(0, 0.02))) +
    guides(fill = guide_legend(reverse = TRUE)) +
    labs(x = NULL, y = "Share of motif sites", fill = NULL, title = motif) +
    theme_classic() +
    theme(
        plot.title = element_text(hjust = 0.5, size = 8, face = "bold"),
        panel.grid.major.y = element_line(color = "gray70", linewidth = 0.3),
        panel.grid.major.x = element_line(color = "gray70", linewidth = 0.3),
        legend.position = "none",
        plot.background = NULL,
        axis.text.x = ggtext::element_markdown(size = 8),
        axis.text.y = element_text(size = 6),
        axis.title.y = element_text(size = 8),
    )

    ggsave(
    fs::path(plots, paste0(motif, "_liftover_stacked.pdf")),
    stacked_bar, 
    width = 2.67,
    height = 2.08,
    bg = "transparent"
    )
}

motifs <- c("MA0139.2", "MA1929.2", "MA1930.2")

for (motif in motifs) {
    create_stacked_bar(motif)
}