#!/usr/bin/env Rscript
# =============================================================================
# Analysis of Extra-embryonic ectoderm / trophoblast lineage - Extended Data Fig. 13
#
# Inputs 
#   data/ecto_total_counts.csv
#   data/ecto_sub.rds
#
# Written by Dr. Noa Novershtern
# Run on R/4.3.1
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(svglite)
})

# ---- Paths and settings -----------------------------------------------------
working_dir = "/home/labs/hanna/noanov/Alejandro/SEURAT/GITHUB/"
data_dir   <- "data"
setwd(working_dir)
set.seed(1234)


# =============================================================================
# 1. Load the Seurat object and finalise cell-type labels
# =============================================================================
ecto.sub <- readRDS(file.path(data_dir, "ecto_sub.rds"))

# Colours are assigned to the cell types in alphabetical order (the order
# ggplot2 uses by default). The mapping is printed so it can be checked.
ecto_colors <- c(
  "#8FBC8F",    # Chorion
  "darkgreen",  # Chorion progenitors
  "#DEB887",    # ExE ectoderm / ExE mesoderm
  "green3",     # Intermediate chorion
  "#9ACD32",    # Mixed chorion
  "#BDB76B",    # Mixed chorion / epiblast
  "brown3"      # TGC progenitors
)

# =============================================================================
# 3. ED Fig. 13G - UMAP per sample type and stage on a grey background
# =============================================================================
umap_df <- as.data.frame(Embeddings(ecto.sub, reduction = "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$ct         <- ecto.sub$ct
umap_df$type_stage <- ecto.sub$type_stage

# The background layer has no type_stage column, so every facet shows all cells.
bg <- umap_df[, c("UMAP_1", "UMAP_2")]

p_13g <- ggplot(umap_df, aes(UMAP_1, UMAP_2)) +
  geom_point(data = bg, color = "grey90", size = 0.3) +
  geom_point(aes(color = ct), size = 0.3) +
  scale_color_manual(values = ecto_colors) +
  facet_wrap(~ type_stage, ncol = 3) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme_classic(base_family = font_family) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

p_13g

# =============================================================================
# 4. ED Fig. 13F - mean expression of marker-gene signatures on the UMAP
# =============================================================================
# Panels are drawn in the order of this list.
signatures <- list(
  Uncommitted_EPC      = c("Gjb3", "Krt19", "Lgals1", "Cald1", "Ctsl"),
  Epiblast             = c("Otx2", "Sox2", "Pou5f1"),
  Chorion_progenitors  = c("Sox3", "Bmp4", "Sox2"),
  Intermediate_Chorion = c("Ascl2", "Cited1", "Gjb3", "Ndrg1", "Irx2", "Irx3"),
  Chorion              = c("Irx4", "Esx1", "Id1", "Id3", "Phlda2", "Klhl13"),
  TGC_progenitors      = c("Adm", "Fosl1", "Hand1", "Trpm5", "Maged2", "Prl5a1"),
  SpA_TGC              = c("Ctla2a", "Pecam1"),
  p_TGC                = c("Serpinb9d", "Hsd3b6", "Rhox6", "Cts7", "Prl2c3"),
  SpT_Gly              = c("Dlx3", "Car2", "Ncam1", "Tpbpa")
)

signature_cols <- paste0(names(signatures), "_mean")
for (i in seq_along(signatures)) {
  ecto.sub <- AddMetaData(
    ecto.sub,
    metadata = rowMeans(FetchData(ecto.sub, vars = signatures[[i]])),
    col.name = signature_cols[i]
  )
}

plots_13f <- lapply(signature_cols, function(f) {
  suppressMessages(
    FeaturePlot(ecto.sub, features = f, min.cutoff = 0.5, order = TRUE) +
      scale_color_gradientn(colours = c("grey", "brown"),
                            limits  = c(0.5, 1.75),
                            oob     = scales::squish)
  ) +
    theme(axis.line       = element_blank(),
          axis.text       = element_blank(),
          axis.ticks      = element_blank(),
          axis.title      = element_blank(),
          legend.position = "none")
})

  wrap_plots(plots_13f, ncol = 3)


# =============================================================================
# 5. Cell-type proportions from the count tables
# =============================================================================
summarise_counts <- function(path, n_header, group_row, groups) {
  raw         <- read.csv(path, header = FALSE, stringsAsFactors = FALSE)
  group_of    <- as.character(unlist(raw[group_row, ]))
  body        <- raw[(n_header + 1):(nrow(raw) - 1), , drop = FALSE]
  cell_types  <- as.character(body[[1]])
  counts      <- matrix(suppressWarnings(as.numeric(as.matrix(body))),
                        nrow = nrow(body))
  
  bind_rows(lapply(groups, function(g) {
    cols <- which(group_of == g)
    if (length(cols) == 0) warning("No columns for group '", g, "' in ", path)
    data.frame(CellType = cell_types,
               Group    = g,
               Count    = rowSums(counts[, cols, drop = FALSE], na.rm = TRUE))
  })) %>%
    group_by(Group) %>%
    mutate(Proportion = Count / sum(Count)) %>%
    ungroup() %>%
    mutate(CellType = factor(CellType, levels = rev(unique(cell_types))))
}

celltype_colors <- c(
  "TGC_prog"             = "brown3",
  "SpT_Gly"              = "blue3",
  "SpA_TGC"              = "lightblue",
  "p_TGC"                = "#00AAFF",
  "Intermediate_Chorion" = "green3",
  "Chorion_prog"         = "darkgreen",
  "Chorion"              = "#8FBC8F"
)
celltype_labels <- c(
  "Uncommited_EPC"       = "EPC (Ectoplacental cone) progenitors",
  "TGC_prog"             = "TGC (Trophoblast giant cell) progenitors",
  "SpT_Gly"              = "SpT-Gly (Spongiotrophoblast and glycogen accumulating cells)",
  "SpA_TGC"              = "SpA-TGC (Spiral Artery Trophoblast Giant Cells)",
  "p_TGC"                = "P-TGC (Parietal Trophoblast Giant Cells)",
  "Intermediate_Chorion" = "Intermediate Chorion",
  "Chorion_prog"         = "Chorion progenitors",
  "Chorion"              = "Chorion"
)

table(ecto.sub$type_stage)
# ---- ED Fig. 13B - proportions per sample type and stage ---------------------
stage_levels <- c("PSI_ExUt_E75", "PSI_ExUt_E85",
                  "PRI_ExUt_E75", "PRI_ExUt_E85", "PRI_ExUt_E95",
                  "InUt_E75",   "InUt_E85",   "InUt_E95")

counts_new <- file.path(data_dir, "ecto_total_counts.csv")
stage_row  <- as.character(unlist(
  read.csv(counts_new, header = FALSE, stringsAsFactors = FALSE)[3, ]
))

stages_found <- unique(stage_row[!stage_row %in% c("", "Type_Stage")])
if (length(setdiff(stages_found, stage_levels)) > 0) {
  warning("Groups not in stage_levels (dropped from the plot): ",
          paste(setdiff(stages_found, stage_levels), collapse = ", "))
}

by_stage <- summarise_counts(counts_new, n_header = 3, group_row = 3,
                             groups = stages_found) %>%
  mutate(Group = factor(Group, levels = stage_levels)) %>%
  filter(!is.na(Group)) %>%
  # y position of each percentage label = middle of its bar segment
  group_by(Group) %>%
  arrange(Group, desc(CellType)) %>%
  mutate(label_y = cumsum(Proportion) - Proportion / 2) %>%
  ungroup()

p_13b <- ggplot(by_stage, aes(x = Group, y = Proportion, fill = CellType)) +
  geom_col(width = 0.8) +
  geom_text(aes(y = label_y,
                label = ifelse(Proportion > 0.03,
                               paste0(round(Proportion * 100, 1), "%"), "")),
            color = "white", size = 4, family = font_family) +
  scale_fill_manual(values = celltype_colors, labels = celltype_labels) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = NULL, fill = "Cell type") +
  theme_classic(base_size = 16, base_family = font_family) +
  theme(legend.position = "right",
        legend.text     = element_text(size = 9),
        axis.text.x     = element_text(angle = 45, hjust = 1))

p_13b
