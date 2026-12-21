# Single-cell and TCR figures
# Rscript SYS6010.2.SC.analysis.R [processed_data_directory] [figure_directory]
# Figures 1G-H, 2A-C (first four components of C), 2E, 4B, 4D, 4F, 4I and 6A-J.
# Supplementary panels S2A-E, S2H, S3E, S3H, S5A-E, S5G-I, S6A-D, S6F and S7A-C.
#
# Inputs are processed Seurat and repertoire objects, the final atlas cell
# roster, chromosome-level inferCNV calls and a private response table.
# clinical_response.tsv contains Patient and Response, one row per donor.
# R 4.4.3, Seurat 5.4.0, ggplot2 4.0.2, scRepertoire 2.6.2, pheatmap 1.0.13.
# Clinical groups come from the response table for all panels.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
})

set.seed(1234)
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args)) args[1] else "data"
output_dir <- if (length(args) > 1) args[2] else "figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(input_dir), dir.exists(output_dir))

data_file <- function(name) file.path(input_dir, name)
read_object <- function(name) {
  x <- readRDS(data_file(name))
  if (name == "Epi.new1.rds") {
    stopifnot(ncol(x) == 26296L, sum(x$recluster == "Epi_BCL2") == 3922L,
              sum(x$recluster == "Epi_CCL20") == 5107L)
  }
  x
}

rna_data <- function(obj) {
  mat <- GetAssayData(obj, assay = "RNA", layer = "data")
  stopifnot(identical(colnames(mat), colnames(obj)))
  mat
}

response_colors <- c(Normal = "#999999", PR = "#E15759", SD = "#4E79A7", PD = "#59A14F")
responses <- read.delim(data_file("clinical_response.tsv"), colClasses = "character")
stopifnot(all(c("Patient", "Response") %in% names(responses)),
          !anyNA(responses$Patient), all(nzchar(responses$Patient)),
          !anyDuplicated(responses$Patient), all(responses$Response %in% names(response_colors)),
          all(table(factor(responses$Response, levels = names(response_colors))) == c(3, 4, 7, 3)))

response_for <- function(patient) {
  group <- responses$Response[match(as.character(patient), responses$Patient)]
  if (anyNA(group)) stop("Missing patient response in the clinical metadata.")
  group
}

panel_file <- function(id) file.path(output_dir, paste0(id, ".pdf"))

save_panel <- function(plot, id, width, height) {
  message("Rendering ", id)
  grDevices::pdf(panel_file(id), width = width, height = height,
                 useDingbats = FALSE, useKerning = FALSE, encoding = "WinAnsi.enc")
  on.exit(grDevices::dev.off())
  if (inherits(plot, "grob")) grid::grid.draw(plot) else print(plot)
  invisible(NULL)
}

# Integrated atlas | Figures 1G-H and S2A-D
local({
  # Use the final cell roster and the original Harmony coordinates.
  roster <- read.delim(data_file("All_celltype_counts_re_metadata_for_distribution.xls"))
  parent <- read_object("Alldata.twocluster.rds")
  stopifnot(nrow(roster) == 180656L, !anyDuplicated(roster$cell),
            all(roster$cell %in% colnames(parent)))
  atlas <- subset(parent, cells = roster$cell)
  rm(parent)
  stopifnot(identical(as.character(atlas$Patient),
                      as.character(roster$Patient[match(colnames(atlas), roster$cell)])))
  atlas <- RunUMAP(atlas, dims = 1:30, reduction = "harmony", seed.use = 42, verbose = FALSE)

  # Figures 1G-H. Major lineages and EGFR on the same embedding.
  sizes <- sort(table(atlas$recluster), decreasing = TRUE)
  stopifnot(identical(as.integer(sizes), c(77030L, 27353L, 26296L, 20111L,
                                            14818L, 7120L, 6822L, 1106L)))
  types <- names(sizes)
  atlas$lineage <- factor(atlas$recluster, levels = types)
  palette <- colorRampPalette(c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2",
                                "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7",
                                "#9C755F", "#BAB0AC", "#6A51A3", "#17BECF"))
  colors <- setNames(palette(length(types)), types)
  p <- DimPlot(atlas, reduction = "umap", group.by = "lineage", cols = colors,
               raster = FALSE) + theme_bw() + theme(panel.grid = element_blank()) +
    labs(title = NULL, color = NULL)
  save_panel(p, "Fig1G", 8, 7.2)
  p <- FeaturePlot(atlas, features = "EGFR", reduction = "umap", max.cutoff = 3,
                   raster = FALSE, combine = FALSE)[[1]] +
    scale_color_gradientn(colors = c("#CACACA30", "#FFBF8750", "red")) +
    theme_bw() + theme(panel.grid = element_blank())
  save_panel(p, "Fig1H", 6.5, 6)

  # Figure S2A. Lineage markers in decreasing order of cell abundance.
  markers <- c("CD3D", "CD3E", "CD8A", "LYZ", "CD14", "FCGR3A", "EPCAM", "KRT8",
               "KRT17", "MS4A1", "CD79A", "CD19", "MZB1", "JCHAIN", "TNFRSF17",
               "COL1A1", "COL6A1", "ACTA2", "PECAM1", "VWF", "CDH5", "MS4A2",
               "CPA3", "TPSAB1")
  stopifnot(all(markers %in% rownames(atlas)))
  violins <- lapply(markers, function(gene) {
    VlnPlot(atlas, features = gene, group.by = "lineage", pt.size = 0, sort = FALSE, raster = FALSE,
            cols = colors, combine = FALSE)[[1]] +
      scale_x_discrete(limits = types, drop = FALSE) +
      labs(x = NULL, y = gene, title = NULL) +
      theme(legend.position = "none", axis.text.x = element_blank(),
            axis.text.y = element_text(size = 5),
            axis.ticks.x = element_blank(), axis.title.y = element_text(angle = 0, vjust = 0.5),
            plot.margin = margin(-0.1, 0, -0.1, 0, unit = "cm"))
  })
  last <- length(violins)
  violins[[last]] <- violins[[last]] +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.ticks.x = element_line())
  stack <- wrap_plots(violins, ncol = 1) +
    plot_annotation(theme = theme(plot.margin = margin(8, 8, 25, 8)))
  save_panel(stack, "FigS2A", 8, 11.5)

  # Figures S2B-C. Percentages use the total for each lineage as denominator.
  sites <- c(Normal = "#999999", Primary = "#E15759", LN = "#4E79A7", Blood = "#59A14F",
             Lung = "#F28E2B", Liver = "#B07AA1", Pelvis = "#76B7B2", Axillary = "#EDC948")
  response <- response_for(atlas$Patient)
  distribution <- function(group, palette, label) {
    group <- factor(group, levels = names(palette))
    stopifnot(!anyNA(group))
    tab <- as.data.frame(table(lineage = atlas$lineage, group = group)) |>
      dplyr::group_by(lineage) |>
      dplyr::mutate(percent = 100 * Freq / sum(Freq)) |>
      dplyr::ungroup()
    tab$lineage <- factor(tab$lineage, levels = rev(types))
    ggplot(tab, aes(lineage, percent, fill = group)) +
      geom_col(width = 0.78, color = "white", linewidth = 0.08) +
      coord_flip() + scale_fill_manual(values = palette, drop = FALSE) +
      theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank()) +
      labs(x = NULL, y = "Cells within cell type (%)", fill = label)
  }
  save_panel(distribution(atlas$Tissue, sites, "Tissue"), "FigS2B", 6, 4.5)
  save_panel(distribution(response, response_colors, "Response"), "FigS2C", 6, 4.5)

  # Figure S2D. Group-specific cells on common UMAP axes.
  xy <- data.frame(Embeddings(atlas, "umap"), response = response)
  names(xy)[1:2] <- c("UMAP_1", "UMAP_2")
  plots <- lapply(names(response_colors), function(group) {
    ggplot(xy[xy$response == group, ], aes(UMAP_1, UMAP_2)) +
      geom_point(color = response_colors[[group]], size = 0.22, alpha = 0.72,
                 shape = 16, stroke = 0) +
      coord_equal(xlim = range(xy$UMAP_1), ylim = range(xy$UMAP_2),
                  expand = FALSE, clip = "off") +
      ggtitle(group) + theme_void() +
      theme(plot.title = element_text(hjust = 0.5), plot.margin = margin(6, 18, 6, 18))
  })
  save_panel(wrap_plots(plots, ncol = 4), "FigS2D", 15.5, 3.9)
})

# Epithelial states and gene expression
local({
  epithelial <- read_object("Epi.new1.rds")
  DefaultAssay(epithelial) <- "RNA"
  meta <- epithelial[[]]
  umap <- grep("^umap$", Reductions(epithelial), ignore.case = TRUE, value = TRUE)
  stopifnot(length(umap) == 1L)
  state_colors <- c(
    "#279E6895", "#D6272895", "#AA40FC95", "#8C564B95", "#B5BD6195",
    "#17BECF95", "#E377C295", "#AEC7E895", "#FFBB7895", "#98DF8A95",
    "#FF989695", "#C5B0D595", "#1F77B495"
  )
  states <- c(
    "Epi_ALB", "Epi_ANXA1", "Epi_BCL2", "Epi_CAPS", "Epi_CCL20",
    "Epi_ISG15", "Epi_JUNB", "Epi_KIT", "Epi_KRT14", "Epi_KRT15",
    "Epi_KRT19", "Epi_KRT7", "Epi_TUBB"
  )
  names(state_colors) <- states
  stopifnot(setequal(meta$recluster, states))
  epithelial$recluster <- factor(meta$recluster, levels = states)

  # Figure 2A. Epithelial states on the epithelial UMAP.
  p <- DimPlot(epithelial, reduction = umap, group.by = "recluster",
               raster = FALSE) +
    scale_color_manual(values = state_colors)
  save_panel(p, "Fig2A", 6.3, 5)

  # Figure 2B. Marker expression across epithelial states.
  markers <- c(
    "ALB", "FGA", "ANXA1", "S100A7", "BCL2", "IGF1R", "CAPS", "CFAP299",
    "CCL20", "HLA-DQA1", "ISG15", "ISG20", "JUNB", "SERPINB3", "KIT",
    "NREP", "KRT14", "KRT1", "KRT15", "CEBPD", "KRT19", "CEL", "KRT7",
    "CFTR", "TUBB", "MKI67"
  )
  stopifnot(all(markers %in% rownames(epithelial)))
  p <- DotPlot(epithelial, group.by = "recluster", features = rev(markers),
               col.min = 0, col.max = 10, dot.scale = 8) +
    scale_color_gradient2(low = "#FFF8E060", mid = "#FEF4D2", high = "#C25160") +
    theme_bw() +
    theme(panel.grid.major = element_line(color = "grey80"), axis.title = element_blank(),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          legend.position = "top")
  save_panel(p, "Fig2B", 8, 4.5)

  # Figure 2C. Cell numbers and composition within each epithelial state.
  state <- factor(meta$recluster, levels = rev(states))
  totals <- data.frame(state = state) |> dplyr::count(state)
  p <- ggplot(totals, aes(state, n, fill = state)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = state_colors) +
    labs(x = NULL, y = "Cell number") + theme_bw() + theme(legend.position = "none")
  save_panel(p, "Fig2C_counts", 4, 5)

  composition <- function(group, palette, title) {
    stopifnot(length(group) == length(state), !anyNA(group))
    values <- data.frame(state = state, group = group) |>
      dplyr::count(state, group) |>
      dplyr::group_by(state) |>
      dplyr::mutate(percent = 100 * n / sum(n)) |>
      dplyr::ungroup()
    ggplot(values, aes(state, percent, fill = group)) +
      geom_col() + coord_flip() +
      scale_fill_manual(values = palette) +
      labs(x = NULL, y = "Percent (%)", fill = title) + theme_bw()
  }
  donors <- unique(as.character(meta$Patient))
  response <- factor(response_for(donors), levels = c("PR", "SD", "PD", "Normal"))
  stopifnot(!anyNA(response))
  donors <- donors[order(response, as.integer(sub("^[A-Za-z]+", "", donors)))]
  donor_colors <- c(RColorBrewer::brewer.pal(9, "Set1"), RColorBrewer::brewer.pal(8, "Set2"))
  p <- composition(factor(meta$Patient, levels = donors), donor_colors, "Patient")
  save_panel(p, "Fig2C_patient", 5, 5)
  site_colors <- c("#594C57", "#8F6D5F", "#EAE5E3", "#DB9C5E", "#420B2F", "#C25160", "#CC5D20")
  p <- composition(meta$Tissue, site_colors, "Tissue")
  save_panel(p, "Fig2C_tissue", 5, 5)

  # Figures 2C and S2H. Inferred malignancy from chromosome-level CNV calls.
  cnv <- read.delim(data_file("infercnv/map_metadata_from_infercnv.txt"), row.names = 1)
  flags <- paste0("has_cnv_chr", c(1:22, "X", "Y"))
  stopifnot(all(flags %in% names(cnv)), all(rownames(meta) %in% rownames(cnv)))
  calls <- as.matrix(cnv[rownames(meta), flags, drop = FALSE])
  stopifnot(all(calls %in% c(0, 1)))
  malignant <- rowSums(calls) > 15 & !meta$Tissue %in% c("Normal", "Ptumor")
  epithelial$cnv_status <- ifelse(malignant, "Malignant", "Non-malignant")
  p <- composition(epithelial$cnv_status, c("#D6272895", "#77777730"), "CNV status")
  save_panel(p, "Fig2C_malignancy", 5, 5)
  p <- DimPlot(epithelial, reduction = umap, group.by = "cnv_status", raster = FALSE) +
    scale_color_manual(values = c("Malignant" = "red", "Non-malignant" = "#77777730"))
  save_panel(p, "FigS2H", 6.2, 5.5)

  # Figures 2E and S2E. Normalized RNA expression on the epithelial UMAP.
  marker_map <- function(gene) {
    FeaturePlot(epithelial, features = gene, reduction = umap, max.cutoff = 3,
                raster = FALSE, combine = FALSE)[[1]] +
      scale_color_gradientn(colors = c("#CACACA30", "#FFBF8750", "red")) +
      theme_classic() +
      theme(plot.title = element_text(hjust = 0.5), legend.position = "top")
  }
  save_panel(marker_map("EGFR"), "Fig2E", 4, 4)
  markers <- lapply(c("EPCAM", "KRT8", "KRT18"), marker_map)
  save_panel(wrap_plots(markers, ncol = 3), "FigS2E", 10, 3.5)
})

# Figure 4 and Supplementary Figure 3 | Stromal cell states
dot_theme <- theme_bw() + theme(
  panel.grid.major = element_line(color = "grey80"),
  axis.title = element_blank(), axis.text = element_text(color = "black"),
  legend.position = "top"
)

# Square symbols use gene-wise scaled means on the linear expression scale.
square_dots <- function(object, genes) {
  dots <- FetchData(object, vars = c("recluster", genes)) |>
    pivot_longer(all_of(genes), names_to = "gene", values_to = "value") |>
    dplyr::group_by(recluster, gene) |>
    dplyr::summarise(average = mean(expm1(value)), percent = 100 * mean(value > 0),
              .groups = "drop") |>
    dplyr::group_by(gene) |>
    dplyr::mutate(scaled = pmin(10, pmax(0, as.numeric(scale(average))))) |>
    dplyr::ungroup() |>
    dplyr::mutate(gene = factor(gene, levels = genes))
  ggplot(dots, aes(gene, recluster, size = percent, color = scaled)) +
    geom_point(shape = 15) + scale_radius(range = c(0, 8)) +
    labs(size = "Percent Expressed", color = "Average Expression") + dot_theme
}

local({
  # Figure 4B | Stromal UMAP and lineage markers
  colors <- c(
    Epilike_KRT5 = "#D6E7A3", Fib_APOD = "orange1", Fib_CCL19 = "lightblue",
    Fib_COL1A1 = "#7142AC", Fib_RORA = "darkcyan", SMC_ACTA2 = "royalblue1",
    SMC_RGS5 = "red3", SMC_SOX5 = "#53A85F"
  )
  fib <- read_object("Fib.rds")
  stopifnot(ncol(fib) == 7120L, setequal(unique(fib$recluster), names(colors)))
  fib$recluster <- factor(fib$recluster, levels = names(colors))
  umap_theme <- theme_bw() + theme(panel.grid = element_blank())
  p <- DimPlot(fib, reduction = "umap", group.by = "recluster", raster = FALSE) +
    scale_color_manual(values = colors) + umap_theme
  save_panel(p, "Fig4B_states", 6.5, 5)
  genes <- c("COL1A1", "COL3A1", "COL6A1", "ACTA2", "EPCAM", "KRT19")
  plots <- lapply(genes, function(gene) {
    FeaturePlot(fib, features = gene, reduction = "umap", max.cutoff = 2,
                raster = FALSE, combine = FALSE)[[1]] +
      scale_color_gradientn(colors = c("#cacaca30", "#ffbf8750", "#FF6700")) +
      theme_void() + theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
  })
  save_panel(wrap_plots(plots, ncol = 3), "Fig4B_markers", 16, 10.5)

  # Figure 4D | Observed-to-expected ratios in pretreatment tumors
  meta <- fib[[]]
  meta <- meta[meta$Tissue != "Normal", , drop = FALSE]
  response <- response_for(meta$Patient)
  stopifnot(all(response %in% c("PR", "SD", "PD")))
  group <- factor(ifelse(response == "PR", "PR", "SD/PD"), levels = c("PR", "SD/PD"))
  observed <- table(meta$recluster, group)
  expected <- outer(rowSums(observed), colSums(observed)) / sum(observed)
  stopifnot(identical(as.integer(colSums(observed)), c(1857L, 5042L)))
  roe <- unclass(observed) / expected
  heatmap <- pheatmap::pheatmap(
    roe, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = TRUE,
    number_color = "black", breaks = seq(0, 2, length.out = 101), fontsize = 12,
    color = grDevices::colorRampPalette(c("#D6E7A3", "white", "#7142AC"))(100),
    silent = TRUE
  )
  save_panel(heatmap$gtable, "Fig4D", 3.5, 3.5)

  # Figure 4F | Stromal ligands and epithelial receptors
  epithelium <- read_object("Epi.new1.rds")
  angle <- theme(axis.text.x = element_text(angle = 45, hjust = 1),
                 legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))
  ligand <- DotPlot(fib, group.by = "recluster", features = c("WNT11", "IGF1"),
                    col.min = 0, col.max = 10, dot.scale = 8) +
    scale_color_gradient2(low = "#fff8e060", mid = "#fef4d2", high = "orange1") +
    scale_y_discrete(limits = rev(names(colors))) + coord_flip() + dot_theme + angle
  receptor <- square_dots(epithelium, c("FZD6", "IGF1R")) +
    scale_color_gradient2(low = "#fff8e060", mid = "#fef4d2", high = "#aa40fc95") +
    coord_flip() + angle
  save_panel(ligand, "Fig4F_ligands", 6, 3.5)
  save_panel(receptor, "Fig4F_receptors", 8, 3.5)

  # Figures 4I, S3E and S3H | Transcript levels across stromal subclusters
  box_genes <- c(
    Fig4I = "CD34", FigS3E_CD44 = "CD44", FigS3E_KLF4 = "KLF4",
    FigS3E_S100A6 = "S100A6", FigS3H_FTL = "FTL", FigS3H_EGFR = "EGFR"
  )
  for (panel in names(box_genes)) {
    p <- SCpubr::do_BoxPlot(sample = fib, feature = box_genes[[panel]],
                             group.by = "recluster") +
      scale_fill_manual(values = colors)
    save_panel(p, panel, 6, 6)
  }
})

# Figures 6, S5, S6 and S7. T-cell states and clonotypes
local({
  t_theme <- theme_bw() +
    theme(plot.title = element_text(size = rel(2), hjust = 0.5),
          axis.text = element_text(size = rel(1.2), color = "black"),
          panel.grid = element_blank(), panel.border = element_rect(color = "black", linewidth = 1),
          axis.line = element_line(color = "black", linewidth = 0.5),
          text = element_text(family = "sans", face = "bold"))
  response_levels <- c("PR", "SD", "PD")
  patient_order <- function(patients) {
    patients <- unique(as.character(patients))
    group <- factor(response_for(patients), levels = response_levels)
    stopifnot(!anyNA(group))
    patients[order(group, as.integer(gsub("[^0-9]", "", patients)), patients)]
  }

  cd4_states <- c(
    "CD4stem_ZBTB20", "CD4naive_LEF1", "CD4cm_CD69", "CD4eff_NKG7", "CD4ex_CXCL13",
    "CD4reg1_FOXP3", "CD4reg2_IKZF2", "CD4ISG_ISG15", "CD4Prolif_MKI67"
  )
  cd8_states <- c(
    "CD8stem_ZBTB20", "CD8naive_SELL", "CD8cm_FOS", "CD8em_ZNF683", "CD8eff_GNLY",
    "CD8eff_KIR3DL2", "MAIT_SLC4A10", "CD8ex_CXCL13", "CD8reg_FOXP3",
    "CD8ISG_ISG15", "CD8prolif_MKI67"
  )
  cd4_colors <- c(
    CD4cm_CD69 = "#9467BD", CD4eff_NKG7 = "#1F77B4", CD4ex_CXCL13 = "#FF7F0E",
    CD4ISG_ISG15 = "#8C564B", CD4naive_LEF1 = "#2CA02C", CD4Prolif_MKI67 = "#D62728",
    CD4reg1_FOXP3 = "#E377C2", CD4reg2_IKZF2 = "#17BECF", CD4stem_ZBTB20 = "#BCBD22"
  )
  cd8_colors <- c(
    CD8cm_FOS = "#1F77B4", CD8eff_GNLY = "#D62728", CD8eff_KIR3DL2 = "#2CA02C",
    CD8em_ZNF683 = "#FF7F0E", CD8ex_CXCL13 = "#9467BD", CD8ISG_ISG15 = "#17BECF",
    CD8naive_SELL = "#BCBD22", CD8prolif_MKI67 = "#E377C2", CD8reg_FOXP3 = "#8C564B",
    CD8stem_ZBTB20 = "#7F7F7F", MAIT_SLC4A10 = "#000000"
  )
  state_labels <- function(x) sub("^CD4eff_MKG7$", "CD4eff_NKG7", as.character(x))

  # Figures 6A-B and S5A, C. Cell states and observed-to-expected ratios
  plot_states <- function(obj, colors, umap_id, roe_id) {
    state <- factor(state_labels(obj$recluster), levels = names(colors))
    stopifnot(!anyNA(state))
    obj$state <- state
    p <- DimPlot(obj, reduction = "umap", group.by = "state", cols = colors) +
      t_theme + labs(title = NULL, color = NULL)
    save_panel(p, umap_id, 6.3, 5)

    group <- factor(response_for(obj$Patient), levels = response_levels)
    observed <- table(state, group)
    expected <- outer(rowSums(observed), colSums(observed)) / sum(observed)
    stopifnot(all(expected > 0))
    roe <- as.matrix(observed / expected)
    heatmap <- pheatmap::pheatmap(
      pmin(roe, 2), display_numbers = round(roe, 2), number_color = "black",
      cluster_rows = FALSE, cluster_cols = FALSE, fontsize = 11,
      color = colorRampPalette(c("#E6F2A6", "white", "#6A3D9A"))(100),
      breaks = seq(0, 2, length.out = 101), silent = TRUE
    )
    save_panel(heatmap$gtable, roe_id, 4, 4)
  }

  # Figures S5B, E. Gene-wise standardization of state means
  marker_heatmap <- function(obj, states, markers, id) {
    genes <- unlist(markers, use.names = FALSE)
    category <- rep(names(markers), lengths(markers))
    expr <- rna_data(obj)
    stopifnot(all(genes %in% rownames(expr)))
    expr <- as.matrix(expr[genes, , drop = FALSE])
    state <- state_labels(obj$recluster)
    stopifnot(setequal(state, states))
    means <- sapply(states, function(s) rowMeans(expr[, state == s, drop = FALSE]))
    z <- scale(t(means))
    z[is.na(z)] <- 0
    categories <- data.frame(Category = factor(category, levels = unique(category)), row.names = genes)
    gaps <- head(cumsum(rle(category)$lengths), -1)
    heatmap <- pheatmap::pheatmap(
      pmax(pmin(z, 2), -2), cluster_rows = FALSE, cluster_cols = FALSE,
      gaps_col = gaps, annotation_col = categories, annotation_names_col = FALSE,
      annotation_legend = FALSE, border_color = NA, fontsize_row = 10, fontsize_col = 8,
      angle_col = "90", breaks = seq(-2, 2, length.out = 101),
      color = colorRampPalette(c("#3B4CC0", "#F7F7F7", "#B40426"))(100), silent = TRUE
    )
    save_panel(heatmap$gtable, id, 14, 4)
  }

  cd4 <- read_object("CD4.new.rds")
  cd8 <- read_object("CD8.new.rds")
  stopifnot(ncol(cd4) == 27286L, ncol(cd8) == 42500L)
  plot_states(cd4, cd4_colors, "FigS5A", "FigS5C")
  plot_states(cd8, cd8_colors, "Fig6A", "Fig6B")
  marker_heatmap(cd4, cd4_states, list(
    Stem = c("ZBTB20", "FOXP1", "RUNX1"),
    Naive = c("CCR7", "SELL", "IL7R", "TCF7", "LEF1"),
    Memory = c("FOS", "CD69", "CXCR4"),
    Effector = c("GZMA", "GZMB", "NKG7", "PRF1", "GNLY", "IFNG", "CCL5"),
    Exhausted = c("CXCL13", "PDCD1", "TOX", "TOX2", "ICOS"),
    Treg = c("FOXP3", "IL2RA", "IKZF2", "CCR8"),
    ISG = c("ISG15", "IFIT1", "IFIT3", "MX1", "IFITM3"),
    Proliferation = c("MKI67", "TOP2A", "STMN1", "TYMS")
  ), "FigS5B")
  marker_heatmap(cd8, cd8_states, list(
    Stem = c("ZBTB20", "FOXP1", "RUNX1"),
    Naive = c("CCR7", "SELL", "IL7R", "TCF7", "LEF1"),
    `Central memory` = c("FOS", "CD69", "CXCR4", "JUN", "NR4A2"),
    `Effector memory` = c("ZNF683", "CXCR6", "LGALS1"),
    Effector = c("GZMA", "GZMB", "NKG7", "PRF1", "GNLY", "IFNG", "CCL5", "KLRD1", "KIR2DL3", "KIR3DL2"),
    MAIT = c("SLC4A10", "KLRB1", "ZBTB16", "RORA", "CCR6"),
    Exhausted = c("CXCL13", "PDCD1", "TOX", "TOX2", "HAVCR2", "LAG3", "TIGIT"),
    Treg = c("FOXP3", "IL2RA", "IKZF2", "CCR8"),
    ISG = c("ISG15", "IFIT1", "IFIT3", "MX1", "IFITM3"),
    Proliferation = c("MKI67", "TOP2A", "STMN1", "TYMS")
  ), "FigS5E")

  # Figure 6C. Strict clonotypes and scaled richness per donor
  combined <- read_object("combined.rds")
  donors <- patient_order(names(combined))
  counts <- scRepertoire::clonalQuant(combined, cloneCall = "gene+nt", scale = TRUE)$data
  counts$patient <- factor(sub("_.*$", "", counts$values), levels = donors)
  stopifnot(!anyNA(counts$patient), !anyDuplicated(counts$patient), nrow(counts) == length(donors))
  counts$Response <- factor(response_for(as.character(counts$patient)), levels = response_levels)
  richness <- function(measure, label) {
    ggplot(counts, aes(patient, .data[[measure]], fill = Response)) +
      geom_col(width = 0.78, color = "white", linewidth = 0.25) +
      scale_fill_manual(values = response_colors) + labs(x = NULL, y = label) + t_theme +
      theme(legend.position = "top", axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1))
  }
  save_panel(richness("contigs", "Clonotype number"), "Fig6C_count", 7, 4)
  save_panel(richness("scaled", "Scaled clonotype number"), "Fig6C_scaled", 7, 4)

  # Figures 6D and S5D. Clone sizes include cells with no detected TCR
  cd4_tcr <- read_object("CD4.TCR.rds")
  cd8_tcr <- read_object("CD8.TCR.rds")
  stopifnot(ncol(cd4_tcr) == 19364L, ncol(cd8_tcr) == 36276L)
  clone_colors <- c(
    "No TCR" = "#D9D9D9", "Single (0 < X <= 1)" = "#8DA0CB",
    "Small (1 < X <= 5)" = "#66C2A5", "Medium (5 < X <= 20)" = "#FFD92F",
    "Large (20 < X <= 100)" = "#FC8D62", "Hyperexpanded (100 < X <= 500)" = "#E78AC3"
  )
  plot_expansion <- function(obj, lineage, colors, id) {
    meta <- obj[[]]
    meta$state <- factor(state_labels(meta$recluster), levels = names(colors))
    stopifnot("cloneSize1" %in% names(meta), !anyNA(meta$cloneSize1), !anyNA(meta$state))
    p <- DimPlot(obj, reduction = "umap", group.by = "cloneSize1", raster = FALSE) +
      t_theme + scale_color_manual(values = clone_colors, drop = FALSE) +
      ggtitle(paste(lineage, "TCR clone size"))
    save_panel(p, paste0(id, "_UMAP"), 8, 5.5)
    proportions <- meta %>%
      dplyr::count(state, cloneSize1, name = "n_cells") %>%
      dplyr::group_by(state) %>%
      dplyr::mutate(percent = 100 * n_cells / sum(n_cells)) %>%
      dplyr::ungroup()
    p <- ggplot(proportions, aes(state, percent, fill = cloneSize1)) +
      geom_col(width = 0.75, color = "white", linewidth = 0.2) +
      scale_fill_manual(values = clone_colors, drop = FALSE) +
      labs(x = NULL, y = "Cells (%)", fill = "Clone size") + t_theme +
      theme(axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1))
    save_panel(p, paste0(id, "_composition"), 9, 4.8)
  }
  plot_expansion(cd4_tcr, "CD4", cd4_colors, "FigS5D")
  plot_expansion(cd8_tcr, "CD8", cd8_colors, "Fig6D")

  detected <- function(clone) {
    !is.na(clone) & !clone %in% c("", "NA", "NA;NA_NA;NA", "NA_NA")
  }

  # Figure 6E. Cells sharing expanded CD8ex_CXCL13 clonotypes in SD and PD
  tracked <- cd8_tcr[[]][, c("Patient", "CTstrict", "recluster")]
  tracked$Response <- response_for(tracked$Patient)
  state_counts <- tracked %>%
    dplyr::filter(Response %in% c("SD", "PD"), detected(CTstrict), !is.na(recluster)) %>%
    dplyr::count(Patient, Response, CTstrict, recluster, name = "state_cells")
  expanded <- state_counts %>%
    dplyr::group_by(Patient, Response, CTstrict) %>%
    dplyr::summarise(ex_cells = sum(state_cells[recluster == "CD8ex_CXCL13"]),
              total_cells = sum(state_cells), states = dplyr::n_distinct(recluster),
              .groups = "drop") %>%
    dplyr::filter(ex_cells >= 3, total_cells >= 5, states >= 2, total_cells > ex_cells)
  shared <- state_counts %>%
    dplyr::semi_join(expanded, by = c("Patient", "Response", "CTstrict")) %>%
    dplyr::filter(recluster != "CD8ex_CXCL13") %>%
    dplyr::group_by(Response, recluster) %>%
    dplyr::summarise(cells = sum(state_cells), .groups = "drop")
  state_order <- c(
    "CD8naive_SELL", "CD8stem_ZBTB20", "CD8cm_FOS", "CD8em_ZNF683", "CD8eff_GNLY",
    "CD8eff_KIR3DL2", "CD8ISG_ISG15", "CD8prolif_MKI67", "CD8reg_FOXP3", "MAIT_SLC4A10"
  )
  shared$recluster <- factor(shared$recluster, levels = rev(state_order))
  shared$Response <- factor(shared$Response, levels = c("SD", "PD"))
  stopifnot(!anyNA(shared$recluster))
  p <- ggplot(shared, aes(recluster, cells, fill = Response)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.68) +
    coord_flip() + scale_fill_manual(values = response_colors, breaks = c("PD", "SD")) +
    labs(x = NULL, y = NULL, title = "Cells sharing expanded CD8ex_CXCL13 clonotypes") +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold"))
  save_panel(p, "Fig6E", 7.5, 4.5)

  # Figure S6A-D. V and J gene usage by response
  repertoire <- lapply(response_levels, function(group) {
    do.call(rbind, combined[response_for(names(combined)) == group])
  })
  names(repertoire) <- response_levels
  plot_usage <- function(axis, label, id, width, height) {
    usage <- as.data.frame(scRepertoire::vizGenes(
      repertoire, x.axis = axis, plot = "heatmap", order.by = "variance",
      summary.fun = "percent", exportTable = TRUE
    ))
    usage$Gene <- rownames(usage)
    usage$delta <- usage$PR - usage$PD
    usage <- usage[order(abs(usage$delta), decreasing = TRUE), ]
    usage$Gene <- factor(usage$Gene, levels = rev(usage$Gene))
    long <- pivot_longer(usage, all_of(response_levels), names_to = "Response", values_to = "Percent")
    long$Response <- factor(long$Response, levels = response_levels)
    p <- ggplot(long, aes(Response, Gene, fill = Percent)) +
      geom_tile(color = "white", linewidth = 0.25) +
      scale_fill_gradient(low = "white", high = "#E15759") + t_theme +
      labs(x = NULL, y = NULL, title = paste(label, "usage (%)")) +
      theme(legend.position = "left", axis.text.y = element_text(size = 9))
    save_panel(p, paste0(id, "_usage"), width, height)
    usage$direction <- ifelse(usage$delta >= 0, "PR higher", "PD higher")
    p <- ggplot(usage, aes(Gene, delta, fill = direction)) +
      geom_col(width = 0.75, color = "white", linewidth = 0.2) +
      coord_flip() + t_theme +
      scale_fill_manual(values = c("PR higher" = "#E15759", "PD higher" = "#59A14F")) +
      labs(x = NULL, y = "PR - PD (%)", fill = NULL) +
      theme(legend.position = "top", axis.text.y = element_text(size = 9))
    save_panel(p, paste0(id, "_difference"), width, height)
  }
  plot_usage("TRAV", "TRA-V", "FigS6A", 6, 10)
  plot_usage("TRAJ", "TRA-J", "FigS6B", 6, 11)
  plot_usage("TRBV", "TRB-V", "FigS6C", 6, 10)
  plot_usage("TRBJ", "TRB-J", "FigS6D", 5, 6)

  # Figure S6F. Segment frequencies among TCR-positive CD8 and MAIT cells
  chains <- bind_rows(combined)
  chains <- chains[chains$barcode %in% colnames(cd8_tcr), ]
  stopifnot(!anyDuplicated(chains$barcode), all(c("TCR1", "TCR2", "CTgene") %in% names(chains)))
  segments <- paste(chains$TCR1, chains$TCR2, chains$CTgene, sep = ";")
  chains$state <- factor(cd8_tcr[[]][chains$barcode, "recluster"], levels = cd8_states)
  stopifnot(!anyNA(chains$state))
  chains$v <- grepl("(^|[;_.])TRAV1-2([;_.]|$)", segments)
  chains$j <- grepl("(^|[;_.])TRAJ33([;_.]|$)", segments)
  chains$same <- grepl("(^|[;_])TRAV1-2[.]TRAJ33[.]TRAC([;_]|$)", segments)
  frequencies <- chains %>%
    dplyr::group_by(state) %>%
    dplyr::summarise(TRAV = 100 * mean(v), TRAJ = 100 * mean(j),
              paired = 100 * mean(same), joint = 100 * mean(v & j), .groups = "drop") %>%
    pivot_longer(-state, names_to = "Feature", values_to = "Percent")
  frequencies$Feature <- factor(
    frequencies$Feature, levels = c("TRAV", "TRAJ", "paired", "joint"),
    labels = c("TRAV1-2", "TRAJ33", "TRAV1-2 + TRAJ33 same chain", "TRAV1-2 + TRAJ33 any alpha")
  )
  p <- ggplot(frequencies, aes(state, Feature, fill = Percent)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.1f", Percent)), size = 3) +
    scale_fill_gradientn(colors = c("white", "#FEE0D2", "#FC9272", "#DE2D26")) +
    labs(x = NULL, y = NULL) + t_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
  save_panel(p, "FigS6F", 9.2, 3.8)

  # Figure S7A-B. Morisita-Horn overlap of donor-specific strict clonotypes
  morisita_horn <- function(x, y) {
    nx <- sum(x)
    ny <- sum(y)
    if (nx == 0 || ny == 0) return(NA_real_)
    concentration <- sum(x^2) / nx^2 + sum(y^2) / ny^2
    2 * sum(x * y) / (concentration * nx * ny)
  }
  plot_overlap <- function(obj, states, lineage, id) {
    meta <- obj[[]]
    meta <- meta[detected(meta$CTstrict) & !is.na(meta$Patient) & !is.na(meta$recluster), ]
    state <- factor(state_labels(meta$recluster), levels = states)
    stopifnot(!anyNA(state))
    clones <- table(state, paste(meta$Patient, meta$CTstrict, sep = "__"))
    overlap <- matrix(NA_real_, length(states), length(states), dimnames = list(states, states))
    for (i in seq_along(states)) {
      for (j in seq_along(states)) {
        if (j > i) overlap[i, j] <- morisita_horn(clones[i, ], clones[j, ])
      }
    }
    df <- as.data.frame(as.table(overlap), responseName = "Morisita")
    names(df) <- c("row", "column", "Morisita")
    df <- df[!is.na(df$Morisita), ]
    df$row <- factor(df$row, levels = rev(states))
    df$column <- factor(df$column, levels = states)
    df$label <- sub("^0[.]000$", "0", sprintf("%.3f", df$Morisita))
    p <- ggplot(df, aes(column, row, fill = Morisita)) +
      geom_tile(color = "white", linewidth = 0.35) +
      geom_text(aes(label = label), size = 2.7, color = "white") +
      scale_fill_gradientn(colors = c("#440154", "#31688E", "#35B779", "#FDE725"),
                           limits = c(0, max(df$Morisita))) +
      coord_fixed() + theme_bw(base_size = 10) +
      labs(x = NULL, y = NULL, title = paste(lineage, "TCR clonotype sharing")) +
      theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 15))
    save_panel(p, id, 7.5, 6.8)
  }
  plot_overlap(cd4_tcr, cd4_states[c(2, 1, 3:9)], "CD4", "FigS7A")
  plot_overlap(cd8_tcr, cd8_states[c(2, 1, 3:6, 8:11, 7)], "CD8", "FigS7B")

  # Figure S7C. State composition of the 20 largest expanded clones per response
  meta <- cd8_tcr[[]][, c("Patient", "CTstrict")]
  meta$Patient <- as.character(meta$Patient)
  meta$CTstrict <- as.character(meta$CTstrict)
  meta$Response <- factor(response_for(meta$Patient), levels = response_levels)
  meta$state <- as.character(cd8[[]][rownames(meta), "recluster"])
  stopifnot(!anyNA(meta$Response), all(meta$state %in% cd8_states))
  meta <- meta[detected(meta$CTstrict), ]
  selected <- meta %>%
    dplyr::count(Response, Patient, CTstrict, name = "CloneCells") %>%
    dplyr::filter(CloneCells >= 2) %>%
    dplyr::arrange(dplyr::desc(CloneCells), match(Patient, donors), CTstrict) %>%
    dplyr::group_by(Response) %>%
    dplyr::slice_head(n = 20) %>%
    dplyr::group_by(Patient) %>%
    dplyr::arrange(dplyr::desc(CloneCells), CTstrict, .by_group = TRUE) %>%
    dplyr::mutate(CloneLabel = paste0(Patient, "_C", row_number(), "_n", CloneCells)) %>%
    dplyr::ungroup()
  composition <- dplyr::inner_join(meta, selected, by = c("Response", "Patient", "CTstrict")) %>%
    dplyr::count(CloneLabel, state, name = "Cells") %>%
    dplyr::group_by(CloneLabel) %>%
    dplyr::mutate(Percent = 100 * Cells / sum(Cells)) %>%
    dplyr::ungroup()
  values <- matrix(0, nrow(selected), length(cd8_states),
                   dimnames = list(unique(composition$CloneLabel), cd8_states))
  values[cbind(composition$CloneLabel, composition$state)] <- composition$Percent
  annotation <- as.data.frame(selected[, c("Response", "Patient", "CloneCells")])
  rownames(annotation) <- selected$CloneLabel
  annotation <- annotation[rownames(values), , drop = FALSE]
  annotation$Patient <- factor(annotation$Patient, levels = donors)
  stopifnot(nrow(selected) == 60L, !anyDuplicated(selected[, c("Patient", "CTstrict")]),
            all(abs(rowSums(values) - 100) < 1e-8))
  heatmap <- pheatmap::pheatmap(
    values, color = colorRampPalette(c("white", "#FDBB84", "#E34A33", "#7F0000"))(100),
    breaks = seq(0, 100, length.out = 101), cluster_rows = TRUE, cluster_cols = FALSE,
    annotation_row = annotation,
    annotation_colors = list(Response = response_colors[response_levels],
                             Patient = setNames(grDevices::hcl.colors(length(donors), "Dark 3"), donors)),
    border_color = NA, angle_col = "45", fontsize_row = 7, fontsize_col = 9,
    legend_breaks = seq(0, 100, 25), legend_labels = paste0(seq(0, 100, 25), "%"),
    main = "CD8 expanded clonotypes: state composition", silent = TRUE
  )
  save_panel(heatmap$gtable, "FigS7C", 11, max(7, nrow(values) * 0.145 + 2))
})

# Figure 6F. Antigen presentation in the two epithelial states
local({
  epi <- read_object("Epi.new1.rds")
  expr <- rna_data(epi)
  states <- c("Epi_CCL20", "Epi_BCL2")
  modules <- list(
    MHC_I_processing = c("HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2",
                         "TAPBP", "ERAP1", "ERAP2", "PSMB8", "PSMB9", "PSMB10",
                         "NLRC5", "CALR", "CANX"),
    MHC_II_presentation = c("CD74", "HLA-DRA", "HLA-DRB1", "HLA-DRB5", "HLA-DPA1",
                            "HLA-DPB1", "HLA-DQA1", "HLA-DQA2", "HLA-DQB1", "HLA-DMA",
                            "HLA-DMB", "CIITA", "CTSS", "CTSB", "CTSL"),
    IFNg_antigen_axis = c("STAT1", "STAT2", "IRF1", "IRF7", "IFNGR1", "IFNGR2",
                          "JAK1", "JAK2", "GBP1", "GBP2", "CXCL9", "CXCL10", "CXCL11"),
    Immune_contact_visibility = c("ICAM1", "VCAM1", "CD58", "ALCAM", "HLA-E",
                                  "NECTIN2", "CD70", "JAG1")
  )
  modules <- lapply(modules, intersect, rownames(expr))
  stopifnot(all(lengths(modules) > 0))
  shown <- c("Immune_contact_visibility", "MHC_I_processing", "MHC_II_presentation")
  genes <- unlist(modules[shown], use.names = FALSE)
  means <- sapply(states, function(state) {
    Matrix::rowMeans(expr[genes, epi$recluster == state, drop = FALSE])
  })
  delta <- data.frame(gene = genes, module = rep(shown, lengths(modules[shown])),
                      difference = means[, 1] - means[, 2]) |>
    dplyr::arrange(module, dplyr::desc(difference))
  delta$gene <- factor(delta$gene, levels = rev(delta$gene))
  p <- ggplot(delta, aes(difference, gene, fill = module)) +
    geom_col(width = 0.75) + geom_vline(xintercept = 0, color = "grey30", linewidth = 0.35) +
    facet_grid(module ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c("#7CAE00", "#00BFC4", "#C77CFF")) +
    labs(x = "Mean expression difference (Epi_CCL20 - Epi_BCL2)", y = NULL) +
    theme_bw(base_size = 9) + theme(legend.position = "none", panel.grid = element_blank())
  save_panel(p, "Fig6F_expression", 5, 8)

  # The total is the unweighted mean of all four per-cell module scores.
  scores <- as.data.frame(lapply(modules, function(genes) {
    Matrix::colMeans(expr[genes, , drop = FALSE])
  }))
  scores$Antigen_presentation_total <- rowMeans(scores)
  scores$patient <- epi$Patient
  scores$response <- response_for(epi$Patient)
  scores$state <- factor(epi$recluster, levels = states)
  measures <- c("Antigen_presentation_total", "MHC_I_processing", "MHC_II_presentation")
  paired <- scores |>
    dplyr::filter(response != "Normal", !is.na(state)) |>
    dplyr::group_by(patient, response, state) |>
    dplyr::summarise(across(all_of(measures), mean), .groups = "drop")
  stopifnot(dplyr::n_distinct(paired$patient) == 14L, all(table(paired$patient, paired$state) == 1L))
  long <- pivot_longer(paired, all_of(measures), names_to = "module", values_to = "score")
  p <- ggplot(long, aes(state, score, color = response, group = patient)) +
    geom_line(color = "grey65", linewidth = 0.35, alpha = 0.65) + geom_point(size = 2.6) +
    facet_wrap(~module, ncol = 1, scales = "free_y") +
    scale_color_manual(values = response_colors) +
    labs(x = NULL, y = "Mean module score per patient", color = "Response") +
    theme_bw(base_size = 10) + theme(panel.grid = element_blank())
  save_panel(p, "Fig6F_paired", 4, 7)
})

# Figure 6G. Within-lineage proportions across patients
local({
  fractions <- function(obj, states, minimum) {
    meta <- obj[[]]
    meta <- meta[response_for(meta$Patient) != "Normal", ]
    freq <- table(as.character(meta$Patient), as.character(meta$recluster))
    eligible <- rowSums(freq) >= minimum
    x <- 100 * prop.table(freq[eligible, , drop = FALSE], margin = 1)
    data.frame(patient = rownames(x), as.matrix(unclass(x[, states, drop = FALSE])))
  }
  epi <- fractions(read_object("Epi.new1.rds"), c("Epi_CCL20", "Epi_BCL2"), 100)
  cd4 <- fractions(read_object("CD4.new.rds"), "CD4reg1_FOXP3", 1)
  cd8 <- fractions(read_object("CD8.new.rds"), c("CD8eff_GNLY", "CD8ex_CXCL13"), 1)
  values <- dplyr::left_join(epi, cd4, by = "patient") |> dplyr::left_join(cd8, by = "patient")
  values$response <- response_for(values$patient)

  scatter <- function(x, y) {
    df <- values[complete.cases(values[, c(x, y)]), ]
    stopifnot(nrow(df) == 11L, dplyr::n_distinct(df[[x]]) > 2L, dplyr::n_distinct(df[[y]]) > 2L)
    test <- cor.test(df[[x]], df[[y]], method = "spearman", exact = FALSE)
    ggplot(df, aes(.data[[x]], .data[[y]])) +
      geom_point(aes(color = response), size = 3.2, alpha = 0.95) +
      geom_text_repel(aes(label = patient, color = response), size = 3.1,
                      show.legend = FALSE, max.overlaps = 50, seed = 1234) +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "grey45",
                  linetype = "dashed", linewidth = 0.45) +
      scale_color_manual(values = response_colors) + theme_bw(base_size = 11) +
      labs(x = paste(x, "(%)"), y = paste(y, "(%)"), color = "Response",
           title = sprintf("Spearman rho = %.2f, P = %.2g", test$estimate, test$p.value))
  }
  plots <- list(scatter("Epi_CCL20", "CD8eff_GNLY"), scatter("Epi_BCL2", "CD8eff_GNLY"),
                scatter("Epi_BCL2", "CD4reg1_FOXP3"), scatter("Epi_BCL2", "CD8ex_CXCL13"))
  save_panel(wrap_plots(plots, ncol = 2, guides = "collect"), "Fig6G", 10, 8)
})

# Figure 6H and Supplementary Figure 5G | Epithelial expression programs
local({
  epi <- read_object("Epi.new1.rds")
  expr <- rna_data(epi)
  state <- as.character(epi[[]][colnames(expr), "recluster"])
  colors <- c(Epi_BCL2 = "#E15759", Epi_CCL20 = "#4E79A7")
  integrins <- c("ITGAV", "ITGB6", "ITGB8")
  latent <- c("LTBP1", "LTBP2", "LTBP3", "LTBP4", "TGFB1", "TGFB2", "TGFB3")
  stopifnot(!anyNA(state), all(names(colors) %in% state),
            all(c("BCL2", integrins, latent) %in% rownames(expr)))

  # Figure 6H | Mean normalized RNA expression per cell
  cells <- state %in% names(colors)
  score_plot <- function(genes, label) {
    scores <- data.frame(
      cluster = factor(state[cells], levels = names(colors)),
      score = as.numeric(Matrix::colMeans(expr[genes, cells, drop = FALSE]))
    )
    ggplot(scores, aes(cluster, score, fill = cluster)) +
      geom_violin(scale = "width", width = 0.82, color = "grey40", linewidth = 0.15) +
      geom_boxplot(width = 0.16, outlier.size = 0.1, color = "black", linewidth = 0.18) +
      scale_fill_manual(values = colors) +
      labs(x = NULL, y = label) + theme_bw(base_size = 8) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
  }
  scores <- score_plot(integrins, "Integrin score") +
    score_plot(latent, "Latent TGFbeta\ncomplex score")
  save_panel(scores, "Fig6H", 4, 2.8)

  # Supplementary Figure 5G | Expression and detection rates in epithelial states
  genes <- c("BCL2", integrins, "LTBP1")
  states <- c(names(colors), setdiff(sort(unique(state)), names(colors)))
  dots <- do.call(rbind, lapply(states, function(cluster) {
    values <- expr[genes, state == cluster, drop = FALSE]
    data.frame(
      cluster = cluster, gene = genes,
      average = as.numeric(Matrix::rowMeans(values)),
      percent = 100 * as.numeric(Matrix::rowMeans(values > 0))
    )
  }))
  dots$cluster <- factor(dots$cluster, levels = states)
  dots$gene <- factor(dots$gene, levels = genes)
  p <- ggplot(dots, aes(gene, cluster, size = percent, color = average)) +
    geom_point() +
    scale_color_gradientn(colors = c("grey95", "#F6C85F", "#E15759"),
                          limits = c(0, 2.5), oob = scales::squish) +
    scale_size_continuous(range = c(0.3, 6)) +
    labs(x = NULL, y = NULL, color = "Avg exp", size = "Pct") +
    theme_bw(base_size = 8) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
          axis.text.y = element_text(face = "bold"))
  save_panel(p, "FigS5G", 3.8, 4.8)
})

# Shared CD8 clonotypes | Figures 6I-J and S5H-I
local({
  shared <- read_object("DIY_CD8ex_CXCL13_CD8em_ZNF683_shared_TCR_cells_with_TGFB_scores.rds")
  states <- c("CD8em_ZNF683", "CD8ex_CXCL13")
  state <- factor(shared$recluster, levels = states)
  clone <- interaction(shared$Patient, shared$CTstrict, drop = TRUE)
  stopifnot(ncol(shared) == 2401L, !anyNA(state), !anyNA(clone), nlevels(clone) == 183L,
            all(table(clone, state) > 0), all(response_for(shared$Patient) %in% c("SD", "PD")))

  # Figure S5H. Embedding of cells in the two shared clonotype states.
  p <- DimPlot(shared, group.by = "recluster", reduction = "umap",
               cols = c(CD8em_ZNF683 = "#FF7F0E", CD8ex_CXCL13 = "#9467BD")) +
    theme_bw() + theme(panel.grid = element_blank()) + labs(title = NULL, color = NULL)
  save_panel(p, "FigS5H", 6, 5)

  # Project cells onto the line between the two state centroids.
  xy <- Embeddings(shared, "umap")[colnames(shared), , drop = FALSE]
  start <- colMeans(xy[state == states[1], , drop = FALSE])
  end <- colMeans(xy[state == states[2], , drop = FALSE])
  axis <- end - start
  stopifnot(sum(axis^2) > 0)
  position <- as.vector(sweep(xy, 2, start, "-") %*% axis) / sum(axis^2)
  rescale <- function(x) (x - min(x)) / diff(range(x))
  position <- rescale(position)
  bin <- pmax(1L, pmin(50L, ceiling(position * 50)))
  expr <- rna_data(shared)
  gene_mean <- function(genes) {
    stopifnot(all(genes %in% rownames(expr)))
    as.numeric(Matrix::colMeans(expr[genes, , drop = FALSE]))
  }
  signals <- list(
    "ZNF683 marker" = gene_mean("ZNF683"),
    "Exhaustion program" = gene_mean(c("PDCD1", "CXCL13", "HAVCR2", "TIGIT",
                                        "TOX", "ENTPD1", "LAG3", "CTLA4")),
    "TGFBR2 receptor" = gene_mean("TGFBR2"),
    "TGFBR2-SMAD axis" = gene_mean(c("TGFBR2", "SMAD2", "SMAD3", "SMAD4", "SMAD7"))
  )
  cell_values <- bind_rows(lapply(names(signals), function(name) {
    data.frame(signal = name, position = position, bin = bin, value = signals[[name]])
  }))
  cell_values$signal <- factor(cell_values$signal, levels = names(signals))

  # Figure 6I. Scale each signal over nonempty bins before smoothing.
  trend <- cell_values |>
    dplyr::group_by(signal, bin) |>
    dplyr::summarise(position = mean(position), value = mean(value), .groups = "drop_last") |>
    dplyr::mutate(scaled = rescale(value)) |>
    dplyr::ungroup()
  p <- ggplot(trend, aes(position, scaled, color = signal)) +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.45, se = FALSE,
                linewidth = 1.45, lineend = "round") +
    scale_color_manual(values = c("#FF7F0E", "#E15759", "#6A51A3", "#4E79A7")) +
    theme_bw(base_size = 9) + theme(panel.grid = element_blank()) +
    labs(x = "UMAP projection (CD8em_ZNF683 to CD8ex_CXCL13)",
         y = "Min-max normalized binned mean", color = NULL)
  save_panel(p, "Fig6I", 6.8, 3.5)

  # Figure 6J. Positive expression is defined on the unscaled values.
  ends <- cell_values |>
    dplyr::filter(signal %in% c("TGFBR2 receptor", "TGFBR2-SMAD axis"),
           position <= 0.2 | position >= 0.8) |>
    dplyr::mutate(phase = ifelse(position <= 0.2, "Early", "Late")) |>
    dplyr::group_by(signal, phase) |>
    dplyr::summarise(percent = 100 * mean(value > 0), .groups = "drop")
  p <- ggplot(ends, aes(phase, percent, fill = phase)) +
    geom_col(width = 0.62, color = "black", linewidth = 0.18) +
    geom_text(aes(label = sprintf("%.1f%%", percent)), vjust = -0.25, size = 3) +
    facet_wrap(~signal, nrow = 1, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    scale_fill_manual(values = c(Early = "#BDBDBD", Late = "#6A51A3")) +
    theme_bw(base_size = 8) + theme(legend.position = "none", panel.grid = element_blank()) +
    labs(x = NULL, y = "Positive cells (%)")
  save_panel(p, "Fig6J", 4.2, 3.5)

  # Figure S5I. Gene-wise z scores of binned means.
  markers <- c("ZNF683", "GZMK", "NKG7", "CXCL13", "PDCD1", "HAVCR2", "TIGIT",
               "TOX", "ENTPD1", "TGFBR2", "SMAD2", "SMAD3", "SMAD4", "SMAD7")
  heat <- bind_rows(lapply(markers, function(gene) {
    data.frame(gene = gene, bin = bin, value = gene_mean(gene))
  })) |>
    dplyr::group_by(gene, bin) |>
    dplyr::summarise(value = mean(value), .groups = "drop_last") |>
    dplyr::mutate(z = as.numeric(scale(value))) |>
    dplyr::ungroup()
  heat$gene <- factor(heat$gene, levels = rev(markers))
  p <- ggplot(heat, aes((bin - 0.5) / 50, gene, fill = z)) +
    geom_tile() +
    scale_fill_gradient2(low = "#4E79A7", mid = "white", high = "#E15759",
                         limits = c(-2.2, 2.2), oob = scales::squish) +
    theme_bw(base_size = 8) + theme(panel.grid = element_blank()) +
    labs(x = "UMAP projection", y = NULL, fill = "Scaled\nexpression")
  save_panel(p, "FigS5I", 5, 3.6)
})
