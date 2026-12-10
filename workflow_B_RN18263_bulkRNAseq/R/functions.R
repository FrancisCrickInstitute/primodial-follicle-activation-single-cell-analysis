## R/functions.R — helpers for workflow_B_RN18263_bulkRNAseq
## The DESeq2 and plotting code follows the bioLOGIC functions as run in 352B (2022):
##   biologicSeqTools2::DGEanalysis (commit a524876) and analyses/Main_Analysis/13-B.11.volcanoplots.ma.plots.Rmd
suppressPackageStartupMessages({ library(ggplot2); library(ggrepel) })

## ---- 01: RSEM import -------------------------------------------------------------
## Read one column (expected_count or TPM) of <sample>.genes.results for all samples.
read_rsem_genes <- function(rsem_dir, samples, column = "expected_count") {
  cols <- lapply(samples, function(s) {
    f <- file.path(rsem_dir, paste0(s, ".genes.results"))
    x <- utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
    stats::setNames(x[[column]], x$gene_id)
  })
  ids <- names(cols[[1]])
  stopifnot(all(vapply(cols, function(v) identical(names(v), ids), logical(1))))
  m <- do.call(cbind, cols); dimnames(m) <- list(ids, samples); m
}

## Ensembl release-89 ENSMUSG -> MGI symbol (first symbol per gene id)
read_gene_table <- function(fn) {
  g <- utils::read.delim(fn, stringsAsFactors = FALSE)
  g <- g[!duplicated(g$ENSMUSG), c("ENSMUSG", "mgi_symbol", "gene_type")]
  g$mgi_symbol[is.na(g$mgi_symbol) | g$mgi_symbol == ""] <- g$ENSMUSG[is.na(g$mgi_symbol) | g$mgi_symbol == ""]
  g
}

## ---- 02: DESeq2 exactly as biologicSeqTools2::DGEanalysis ---------------------------
## comp column values carry "1_" (numerator) / "2_" (denominator) prefixes; contrasts are sorted
## alphabetically on the prefixed values, so the "1_" group is the numerator.
run_deseq2_as_run <- function(counts, samples, comp_col, model = "~ condition",
                              test = "Wald", beta_prior = TRUE, count_filter = 0) {
  cd <- samples[samples[[comp_col]] != "", c("sample_id", comp_col)]
  names(cd)[2] <- "condition"
  cd <- cd[order(cd$condition), ]
  contrasts <- sort(unique(cd$condition))
  contrasts <- sub("^[12]_", "", contrasts)
  cd$condition <- factor(sub("^[12]_", "", cd$condition))
  rownames(cd) <- cd$sample_id
  cnt <- counts[, rownames(cd)]
  cnt <- round(cnt)                       # as run: data.matrix(round(dfRSEM)) before DESeq2
  storage.mode(cnt) <- "integer"
  if (count_filter > 0) cnt <- cnt[rowSums(cnt) >= count_filter, ]   # As run: not applied (0)
  dds <- DESeq2::DESeqDataSetFromMatrix(cnt, colData = cd, design = stats::as.formula(model))
  dds <- DESeq2::DESeq(dds, test = test, betaPrior = beta_prior, quiet = TRUE)
  res <- DESeq2::results(dds, contrast = c("condition", contrasts))
  res <- as.data.frame(res)
  res$gene_id <- rownames(res)
  n_tested <- nrow(res)
  # As run: genes with padj = NA (all-zero, outliers, independent filtering) are removed
  res <- res[!is.na(res$padj), ]
  pz <- res$padj; pz[pz == 0] <- min(pz[pz != 0])
  res$lg10p <- -log10(pz)                 # as run: -log10(padj)
  res$lg2BaseMean <- log2(res$baseMean)
  list(res = res, dds = dds, contrast = contrasts, n_input = nrow(counts), n_tested = n_tested,
       samples = rownames(cd))
}

## As-run result table (bioLOGIC database table of 352A/352B), which the figures and the text counts were made from:
##  - gene universe: mean RSEM TPM over all 22 libraries > 1 (352A 'count_cut_off' column = that mean; 16,137 genes)
##  - one row per unique (ENSMUSG, mgi_symbol, hgnc_symbol) of the release-89 annotation, so genes with several
##    human orthologues appear more than once (16,183 rows; e.g. Icosl, Pmf1, Nbl1, Hist2h2aa2 among the DEGs)
asrun_report_rows <- function(res, tpm_all, gene_tab_file) {
  keep <- rownames(tpm_all)[rowMeans(tpm_all) > 1]
  g <- utils::read.delim(gene_tab_file, stringsAsFactors = FALSE)
  a <- unique(g[g$ENSMUSG %in% keep, c("ENSMUSG", "hgnc_symbol")])
  r <- merge(res[res$gene_id %in% keep, ], a, by.x = "gene_id", by.y = "ENSMUSG", all.x = TRUE)
  attr(r, "universe") <- keep
  r
}

## DEG status as used for the text numbers: padj < 0.05, any logFC
deg_status <- function(logFC, padj, padj_cut = 0.05, lfc_cut = 0) {
  ifelse(!is.na(padj) & padj < padj_cut & logFC >  lfc_cut, "up",
  ifelse(!is.na(padj) & padj < padj_cut & logFC < -lfc_cut, "down", "ns"))
}

## ---- Plots as in 13-B.11.volcanoplots.ma.plots.Rmd -----------------------------------
## df: gene, logFC, padj, lg10p, lg2BaseMean. Colour: |logFC| > sd_cut*SD(logFC) & padj < 0.05.
## Labels: top/bottom n_label genes by logFC. The as-run code drops rows with logFC == 0
## (genes zero-filled when the per-comparison tables were merged).
prep_volcano_data <- function(df, sd_cut = 2, n_label = 5, padj_cut = 0.05) {
  df <- df[df$logFC != 0, ]
  lfc_sel <- sd_cut * stats::sd(df$logFC)
  df$color <- "NS"
  df$color[df$logFC >  lfc_sel & df$padj < padj_cut] <- "Up"
  df$color[df$logFC < -lfc_sel & df$padj < padj_cut] <- "Down"
  df$color <- factor(df$color, levels = c("Down", "Up", "NS"))
  top <- df$gene[order(df$logFC, decreasing = TRUE)][seq_len(n_label)]
  bot <- df$gene[order(df$logFC, decreasing = FALSE)][seq_len(n_label)]
  df$label <- ifelse(df$gene %in% c(top, bot), df$gene, "")
  df <- df[order(df$color), ]
  attr(df, "lfc_sel") <- lfc_sel
  df
}

.theme_biologic <- function() {
  theme_bw() + theme(
    axis.text.y = element_text(size = 8), axis.text.x = element_text(size = 8),
    axis.title.y = element_text(size = 8), axis.title.x = element_text(size = 8),
    axis.line = element_line(colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    plot.title = element_text(hjust = 0.5, size = 12))
}
.col_vec <- c(Down = "blue", Up = "red", NS = "black")

plot_volcano_asrun <- function(df, xlab, ylab, title = NULL, seed = 42, dotsize = 1) {
  lfc_sel <- attr(df, "lfc_sel"); xmax <- max(abs(df$logFC))
  set.seed(seed)
  ggplot(df, aes(x = logFC, y = lg10p, color = color, label = label)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    geom_hline(yintercept = -log10(0.05), color = "grey", linewidth = 0.5, linetype = 2) +
    geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
    geom_vline(xintercept = c(-lfc_sel, lfc_sel), color = "grey", linewidth = 0.5, linetype = 2) +
    geom_point(shape = 16, size = dotsize) +
    scale_colour_manual(name = "Variability", values = .col_vec[levels(droplevels(df$color))]) +
    .theme_biologic() + xlim(-xmax, xmax) + labs(title = title, x = xlab, y = ylab) +
    guides(col = guide_legend(override.aes = list(shape = 16, size = 5))) +
    geom_text_repel(size = 3, max.overlaps = Inf, seed = seed, show.legend = FALSE)
}

## Companion MA plot (bioLOGIC makeMAplot: colour = padj < 0.05 by sign; dashed lines at +-sd_cut*SD;
## rows with lg2BaseMean <= 0 dropped; top/bottom 5 by logFC labelled)
plot_ma_asrun <- function(df, xlab, ylab, title = NULL, sd_cut = 2, n_label = 5, seed = 42, dotsize = 1) {
  df <- df[df$lg2BaseMean > 0, ]
  df$color <- "NS"
  df$color[df$logFC > 0 & df$padj < 0.05] <- "Up"
  df$color[df$logFC < 0 & df$padj < 0.05] <- "Down"
  df$color <- factor(df$color, levels = c("Down", "Up", "NS"))
  df <- df[order(df$color), ]
  top <- df$gene[order(df$logFC, decreasing = TRUE)][seq_len(n_label)]
  bot <- df$gene[order(df$logFC)][seq_len(n_label)]
  df$label <- ifelse(df$gene %in% c(top, bot), df$gene, "")
  ymax <- max(abs(df$logFC)); lfc_sel <- sd_cut * stats::sd(df$logFC)
  ggplot(df, aes(x = lg2BaseMean, y = logFC, color = color, label = label)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    geom_hline(yintercept = c(-lfc_sel, lfc_sel), color = "grey", linewidth = 0.5, linetype = 2) +
    geom_point(shape = 16, size = dotsize) +
    scale_colour_manual(name = "Significant", values = .col_vec[levels(droplevels(df$color))]) +
    .theme_biologic() + ylim(-ymax, ymax) + labs(title = title, x = xlab, y = ylab) +
    guides(col = guide_legend(override.aes = list(shape = 16, size = 5))) +
    geom_text_repel(size = 3, max.overlaps = Inf, seed = seed, show.legend = FALSE)
}

## ---- Supp 2A: TPM bar plots, mean +- SD with individual points ---------------------
plot_tpm_bars <- function(long, gene, group_levels, group_labels, ylab = "Transcripts per million (TPM)") {
  d <- long[long$gene == gene, ]
  d$group <- factor(d$group, levels = group_levels, labels = group_labels)
  s <- stats::aggregate(tpm ~ group, d, function(v) c(mean = mean(v), sd = stats::sd(v)))
  s <- data.frame(group = s$group, mean = s$tpm[, "mean"], sd = s$tpm[, "sd"])
  set.seed(1)
  ggplot(s, aes(x = group, y = mean)) +
    geom_col(aes(fill = group), colour = "black", width = 0.6, linewidth = 0.5) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.25, linewidth = 0.5) +
    geom_point(data = d, aes(x = group, y = tpm), size = 1.4,
               position = position_jitter(width = 0.08, height = 0)) +
    scale_fill_manual(values = c("white", "grey40"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08)), limits = c(0, NA)) +
    labs(title = gene, x = NULL, y = ylab) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(face = "bold.italic", hjust = 0.5),
          axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
          axis.text.y = element_text(colour = "black"))
}

## ---- Fig 3C handoff: gene selection rule (reproduces the published rows and order) ----
## up   = 25 genes with the largest logFC among padj < 0.05
## down = all genes with logFC < -1 and padj < 0.05
## rows ordered by logFC, decreasing (the 'p27-/- FC' bar column)
select_fig3c_genes <- function(df, n_up = 25, lfc_down = -1, padj_cut = 0.05) {
  sig <- df[!is.na(df$padj) & df$padj < padj_cut & df$logFC != 0, ]
  sig <- sig[!duplicated(sig$gene_id), ]
  sig <- sig[order(sig$logFC, decreasing = TRUE), ]
  up <- utils::head(sig[sig$logFC > 0, ], n_up)
  dn <- sig[sig$logFC < lfc_down, ]
  out <- rbind(cbind(up, block = "up"), cbind(dn, block = "down"))
  out$row_order <- seq_len(nrow(out))
  out
}

## ---- I/O ----------------------------------------------------------------------------
save_fig <- function(p, file, width = 6, height = 6) {
  ggsave(file, p, width = width, height = height, device = "pdf")
  ggsave(sub("\\.pdf$", ".png", file), p, width = width, height = height, dpi = 200)
  invisible(file)
}

## ---- E18.5 DE table for the figures, from either path -------------------------------
## saved_intermediate: comp_2 columns of the saved 2022 bioLOGIC table. The table holds no raw p value;
##   it is recovered from the Wald statistic, p = 2 * pnorm(-|stat|) (exact for the DESeq2 Wald test).
##   Rows with logFC == 0 and padj == 0 are zero-filled (gene not tested in comp_2) and are removed.
## recompute: WORK_DIR/dge/<comp>.<tag>.asrun_table.tsv from step 02 (same universe and row structure).
## Both paths keep the duplicated rows, because the as-run SD cut-off and the text counts include them;
## use unique_genes() for one row per gene.
load_e185_de <- function(path = REPRODUCE_PATH) {
  if (path == "recompute") {
    df <- utils::read.delim(file.path(WORK_DIR, "dge", paste0(COMPARISON, ".", CONTRAST_TAG, ".asrun_table.tsv")),
                            stringsAsFactors = FALSE)
    return(df[, c("gene_id", "gene", "lg2BaseMean", "logFC", "stat", "pvalue", "padj", "lg10p", "status")])
  }
  rt <- utils::read.delim(DGE_RESULT_TABLE, check.names = FALSE, stringsAsFactors = FALSE)
  col <- function(x) rt[[paste0(x, "_", CONTRAST_TAG)]]
  df <- data.frame(gene_id = rt$ENSMUSG, gene = rt$mgi_symbol, lg2BaseMean = col("lg2BaseMean"),
                   logFC = col("logFC"), stat = col("stat"), padj = col("padj"), lg10p = col("lg10p"),
                   stringsAsFactors = FALSE)
  df <- df[!(df$logFC == 0 & df$padj == 0), ]
  df$pvalue <- 2 * stats::pnorm(-abs(df$stat))
  df$status <- deg_status(df$logFC, df$padj, PADJ_CUT)
  df[, c("gene_id", "gene", "lg2BaseMean", "logFC", "stat", "pvalue", "padj", "lg10p", "status")]
}

unique_genes <- function(df) df[!duplicated(df$gene_id), ]


## ---- Fig 3C: bulk DEGs on single-cell Gc_1-Gc_4 x timepoint averages --------------------
## As run (358B DGE_Marker_Analysis_GC_subset_w_additional_heatmaps_03_2026.Rmd, heatmap 'p27KO_Resultst_Rel'):
##   rows  = select_fig3c_genes() (up: top 25 by logFC; down: all with logFC < -1; padj < 0.05), kept only if the
##           gene exists in the single-cell data with a non-zero row mean (log2(x / row mean) defined)
##   values = log2(AverageExpression / row mean), -Inf -> 0; colours -3 / 0 / 3 = #3060cf / #fffbbc / #c4463a
##   rows not clustered, split Up / Down; columns split by cluster, timepoints E18.5 / PND4 / PND7
##   right annotation = bulk logFC bar plot (red up, blue down)
plot_fig3c_heatmap <- function(sel, sc, clusters, timepoints = c("E185", "PD4", "PD7"),
                               tp_labels = c("E18.5", "PND4", "PND7")) {
  suppressPackageStartupMessages({ library(ComplexHeatmap); library(circlize); library(grid) })
  gcs  <- clusters$clusterName
  cols <- unlist(lapply(gcs, function(g) paste0("log2_row_mean_", g, "_", timepoints)))
  sel  <- sel[!duplicated(sel$gene), ]
  keep <- sel$gene %in% sc$gene
  m <- as.matrix(sc[match(sel$gene[keep], sc$gene), cols]); rownames(m) <- sel$gene[keep]
  ok <- !apply(is.na(m), 1, all)                     # row mean 0 -> log2(0/0) = NaN for every column
  dropped <- c(sel$gene[!keep], rownames(m)[!ok])
  m <- m[ok, , drop = FALSE]; m[is.infinite(m)] <- 0; m[is.na(m)] <- 0
  s <- sel[match(rownames(m), sel$gene), ]
  block <- factor(ifelse(s$block == "up", "Up", "Down"), levels = c("Up", "Down"))
  colnames(m) <- rep(tp_labels, length(gcs))
  col_split <- factor(rep(gcs, each = length(timepoints)), levels = gcs)
  top <- HeatmapAnnotation(tp = anno_text(rep(tp_labels, length(gcs)), rot = 0, just = "center",
                                          gp = gpar(fontsize = 6)), show_annotation_name = FALSE)
  row_ha <- rowAnnotation(`p27-/- FC` = anno_barplot(s$logFC, gp = gpar(fill = ifelse(s$logFC > 0, "#FF0000", "#0000FF")),
                                                       width = unit(12, "mm"), axis_param = list(gp = gpar(fontsize = 5))),
                          annotation_name_gp = gpar(fontsize = 7), annotation_name_side = "top", annotation_name_rot = 0)
  ht <- Heatmap(m, name = "log2 row mean", col = colorRamp2(c(-3, 0, 3), c("#3060cf", "#fffbbc", "#c4463a")),
                cluster_rows = FALSE, cluster_columns = FALSE, row_split = block, column_split = col_split,
                column_title_gp = gpar(fontsize = 10, fontface = "bold", col = clusters$clusterColor),
                row_title = NULL, show_column_names = FALSE, top_annotation = top, right_annotation = row_ha,
                row_names_gp = gpar(fontsize = 6, fontface = "italic"), border = TRUE,
                heatmap_legend_param = list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 6)))
  list(ht = ht, matrix = m, dropped = dropped)
}
