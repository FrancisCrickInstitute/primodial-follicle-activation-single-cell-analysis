## R/functions.R — helper functions for workflow_A_SC19235_scRNAseq
## Requires: Seurat (>= 5, run with v3 assays), Matrix, ggplot2, ggrepel, patchwork, ComplexHeatmap, circlize, glmGamPoi, readxl

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(patchwork)
})
options(Seurat.object.assay.version = "v3")   # same assay class as the original (Seurat 3/4) objects

## ---------------------------------------------------------------- input / design
read_design <- function() {
  list(samples  = utils::read.delim(SAMPLES_TSV,  stringsAsFactors = FALSE, check.names = FALSE),
       clusters = utils::read.delim(CLUSTERS_TSV, stringsAsFactors = FALSE, check.names = FALSE),
       cc       = utils::read.delim(CC_GENES_TSV, stringsAsFactors = FALSE))
}

## Load an object saved with save(OsC, file = ...) (.Robj) or saveRDS (.rds)
load_seurat <- function(path) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) return(readRDS(path))
  e <- new.env(); load(path, envir = e)
  obj <- e[[ls(e)[1]]]; rm(e); invisible(gc()); obj
}

## Layer access that works for v3 Assay objects saved with Seurat 3/4 and for Seurat 5 objects
assay_layer <- function(obj, layer = "data", assay = "RNA") {
  a <- obj@assays[[assay]]
  if (inherits(a, "Assay5")) SeuratObject::LayerData(a, layer = layer) else methods::slot(a, layer)
}

## Light, cached view of an object: meta.data, UMAP and log-normalised RNA data (sparse)
## mode "saved_intermediate" -> ORIGINAL_SEURAT_OBJECT; "recompute" -> WORK_DIR/03_annotated.rds
main_inputs <- function(mode = REPRODUCE_PATH, with_counts = FALSE) {
  cache <- file.path(WORK_DIR, paste0("cache_main_", mode, if (with_counts) "_counts", ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  src <- if (mode == "recompute") file.path(WORK_DIR, "03_annotated.rds") else ORIGINAL_SEURAT_OBJECT
  obj <- load_seurat(src)
  um <- obj@reductions$umap@cell.embeddings
  colnames(um) <- c("UMAP_1", "UMAP_2")
  md <- obj@meta.data
  md$cellID <- rownames(md)
  res <- list(meta = md, umap = um, data = assay_layer(obj, "data"),
              counts = if (with_counts) assay_layer(obj, "counts") else NULL, source = src)
  rm(obj); invisible(gc())
  saveRDS(res, cache)
  res
}

## ---------------------------------------------------------------- step 01: per-sample objects
## Read one CellRanger matrix (gene symbols, column 2) and strip the "-1" barcode suffix, as run.
read_10x_sample <- function(dir) {
  m <- Seurat::Read10X(data.dir = dir, gene.column = 2)
  bc <- sub("-1$", "", colnames(m))
  if (!anyDuplicated(bc)) colnames(m) <- bc
  m
}

## Re-implementation of biologicToolsSC::createNormSampleList() for one sample (code identical in
## commits b42c659 (used for the 2021 run) and 1d65b32): filters, LogNormalize, vst HVGs,
## per-sample cell-cycle scores, ScaleData of the variable features.
build_sample_object <- function(counts, sample_id, min_features, max_features, mt_cutoff,
                                n_top = 2000, s_genes, g2m_genes, mt_pattern = "^mt-") {
  x <- Seurat::CreateSeuratObject(counts = counts, project = sample_id, min.cells = 0, min.features = min_features)
  x$sampleID <- sample_id
  x[["percent_mt"]] <- Seurat::PercentageFeatureSet(x, pattern = mt_pattern)
  x <- subset(x, subset = nFeature_RNA > min_features & nFeature_RNA < max_features & percent_mt < mt_cutoff)
  x <- Seurat::NormalizeData(x, verbose = FALSE)
  x <- Seurat::FindVariableFeatures(x, selection.method = "vst", nfeatures = n_top, verbose = FALSE)
  x <- Seurat::CellCycleScoring(x, s.features = s_genes, g2m.features = g2m_genes, set.ident = TRUE)
  names(x@meta.data) <- gsub("\\.", "_", names(x@meta.data))
  x$CC_Difference <- x$S_Score - x$G2M_Score
  Seurat::ScaleData(x, verbose = FALSE, vars.to.regress = NULL)
}

## ---------------------------------------------------------------- step 02 / 04: integration as run
## CCA anchors -> IntegrateData -> cell-cycle scores on the merged RNA assay -> PCA/UMAP/clusters
## Integration weights as computed by Seurat 3.1.5 (FindWeights, C++ path, do.cpp = TRUE), which built the
## published object. Seurat >= 4 changed this step: approximate (Annoy) neighbours, unique anchor cells, k instead of
## k + 1 neighbours with the first dropped, and a kernel exp(-d*s/4) instead of exp(-d*s/2). With the Seurat 5 version
## the integrated values shift slightly (30-NN overlap of the PCA 0.84) and the UMAP layout changes.
FindWeights_seurat315 <- function(object, reduction = NULL, assay = NULL, integration.name = "integrated",
                                  dims = 1:10, features = NULL, k = 300, sd.weight = 1, nn.method = "rann",
                                  n.trees = 50, eps = 0, reverse = FALSE, verbose = TRUE) {
  if (reverse) stop("FindWeights_seurat315: reverse = TRUE is not supported")
  if (verbose) message("Finding integration vector weights (Seurat 3.1.5 method)")
  gid <- utils::getFromNamespace("GetIntegrationData", "Seurat")
  sid <- utils::getFromNamespace("SetIntegrationData", "Seurat")
  nn.cells2 <- gid(object, integration.name, "neighbors")$cells2
  anchors <- gid(object, integration.name, "anchors")
  anchors.cells2 <- nn.cells2[anchors[, "cell2"]]               # not made unique (as in 3.1.5)
  data.use <- if (is.null(features)) Embeddings(reduction)[nn.cells2, dims] else
    t(as.matrix(GetAssayData(object, assay = assay, layer = "data")[features, nn.cells2]))
  knn <- RANN::nn2(data = data.use[anchors.cells2, ], query = data.use, k = k + 1, eps = eps)   # exact neighbours
  idx <- knn$nn.idx[, -1, drop = FALSE]; d <- knn$nn.dists[, -1, drop = FALSE]                # first neighbour dropped
  d <- 1 - d / d[, ncol(d)]
  rn <- rownames(gid(object, integration.name, "integration.matrix"))
  rows_by_name <- split(seq_along(rn), rn)
  nc <- nrow(idx); kk <- ncol(idx)
  cellv <- rep(seq_len(nc), each = kk); posv <- as.vector(t(idx)); dv <- as.vector(t(d))       # cell by cell, as in the C++ loop
  rl <- rows_by_name[anchors.cells2[posv]]; len <- lengths(rl)
  i <- unlist(rl, use.names = FALSE); j <- rep(cellv, len); dd <- rep(dv, len)
  x <- 1 - exp(-1 * dd * anchors[i, "score"] / 2 * (1 / sd.weight)^2)
  keep <- !duplicated(cbind(i, j), fromLast = TRUE)          # Eigen setFromTriplets with "keep last" for duplicates
  w <- Matrix::sparseMatrix(i = i[keep], j = j[keep], x = x[keep], dims = c(length(rn), length(nn.cells2)))
  w <- w %*% Matrix::Diagonal(x = 1 / Matrix::colSums(w))
  sid(object, integration.name, "weights", w)
}

integrate_as_run <- function(sample_list, s_genes, g2m_genes, sample_tree = NULL, weights = INTEGRATION_WEIGHTS,
                             feature_order = NULL) {
  anchors <- Seurat::FindIntegrationAnchors(object.list = sample_list, dims = 1:N_PCS, k.filter = K_FILTER,
                                            nn.method = NN_METHOD, verbose = TRUE)
  if (weights == "seurat3") {   # swap in the 3.1.5 weight function for this call only
    orig_fw <- utils::getFromNamespace("FindWeights", "Seurat")
    utils::assignInNamespace("FindWeights", FindWeights_seurat315, "Seurat")
    on.exit(utils::assignInNamespace("FindWeights", orig_fw, "Seurat"), add = TRUE)
  }
  obj <- Seurat::IntegrateData(anchorset = anchors, dims = 1:N_PCS, k.weight = K_WEIGHT,
                               sample.tree = sample_tree, verbose = TRUE)
  obj$cellID <- colnames(obj)
  ## Optional: the order of the integration genes as stored in the original object. Seurat versions break ties in
  ## SelectIntegrationFeatures differently (8 of 2,000 positions); the order sets the irlba start vector in RunPCA.
  if (!is.null(feature_order) && setequal(feature_order, VariableFeatures(obj[["integrated"]]))) {
    VariableFeatures(obj[["integrated"]]) <- feature_order
    message("integration features: as-run order used")
  }
  ## keep the per-sample scores (as in the saved object) before re-scoring on the merged RNA assay
  obj$Phase_per_sample <- obj$Phase
  Seurat::DefaultAssay(obj) <- "RNA"
  obj <- Seurat::CellCycleScoring(obj, s.features = s_genes, g2m.features = g2m_genes, set.ident = TRUE)
  obj$S_Score <- obj$S.Score; obj$G2M_Score <- obj$G2M.Score
  obj$S.Score <- NULL; obj$G2M.Score <- NULL; obj$old.ident <- NULL
  Seurat::DefaultAssay(obj) <- "integrated"
  obj <- Seurat::ScaleData(obj, verbose = FALSE, vars.to.regress = NULL)
  obj <- Seurat::RunPCA(obj, npcs = N_PCS, verbose = FALSE, seed.use = PCA_SEED)
  obj <- Seurat::RunUMAP(obj, reduction = "pca", dims = 1:N_PCS, seed.use = UMAP_SEED, umap.method = "uwot",
                         n.neighbors = 30L, metric = "cosine", min.dist = 0.3)
  obj <- Seurat::FindNeighbors(obj, reduction = "pca", dims = 1:N_PCS, nn.method = NN_METHOD)
  obj <- Seurat::FindClusters(obj, resolution = CLUSTER_RES, algorithm = 1, random.seed = 0)
  Seurat::DefaultAssay(obj) <- "RNA"
  list(object = obj, anchors = anchors)
}

## ---------------------------------------------------------------- comparison metrics
## Adjusted Rand index (Hubert & Arabie)
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); c2 <- function(x) x * (x - 1) / 2
  s_ij <- sum(c2(tab)); s_a <- sum(c2(rowSums(tab))); s_b <- sum(c2(colSums(tab)))
  exp_ <- s_a * s_b / c2(n)
  (s_ij - exp_) / (0.5 * (s_a + s_b) - exp_)
}

## Procrustes fit of Y onto X (rotation/reflection + isotropic scale + translation);
## r = sqrt(1 - m^2) as in vegan::protest. Returns r and the fitted Y.
procrustes_fit <- function(X, Y) {
  X <- as.matrix(X); Y <- as.matrix(Y)
  Xc <- scale(X, scale = FALSE); Yc <- scale(Y, scale = FALSE)
  Xs <- Xc / sqrt(sum(Xc^2)); Ys <- Yc / sqrt(sum(Yc^2))
  sv <- svd(t(Xs) %*% Ys)
  R <- sv$v %*% t(sv$u); m2 <- 1 - sum(sv$d)^2
  Yfit <- (Ys %*% R) * sqrt(sum(Xc^2)) * sum(sv$d)
  Yfit <- sweep(Yfit, 2, attr(Xc, "scaled:center"), "+")
  list(r = sqrt(max(0, 1 - m2)), fitted = Yfit)
}

## ---------------------------------------------------------------- averages
## Same values as Seurat::AverageExpression(return.seurat = TRUE)[["RNA"]] data layer:
## log1p( mean over cells of expm1(log-normalised data) )
avg_expr_log1p <- function(data, groups) {
  groups <- factor(groups)
  M <- Matrix::sparseMatrix(i = seq_along(groups), j = as.integer(groups), x = 1,
                            dims = c(length(groups), nlevels(groups)))
  colnames(M) <- levels(groups)
  ex <- data; ex@x <- expm1(ex@x)
  avg <- as.matrix(ex %*% M) %*% diag(1 / as.vector(table(groups)), nrow = nlevels(groups))
  colnames(avg) <- levels(groups)
  log1p(avg)
}

## log2 of each value over its row mean, as in the original heatmap modules ("log2 row mean");
## rows with mean 0 are dropped, -Inf (value 0) is set to 0, as run.
log2_row_mean <- function(m) {
  m <- m[rowMeans(m) != 0, , drop = FALSE]
  r <- t(apply(m, 1, function(x) log2(x / mean(x))))
  r[r == -Inf] <- 0
  r
}

## Fig 3C (scRNA-seq half) and Supp Fig 1C input: average expression per cluster x timepoint for Gc_1-Gc_4.
## Columns ordered Gc_1..Gc_4, each E185, PD4, PD7 (alphabetical sample order, as run).
gc_cluster_sample_average <- function(data, meta, clusters = GC_MARKER_CLUSTERS) {
  keep <- meta$clusterName %in% clusters
  grp <- paste0(meta$clusterName[keep], "_", meta$sampleName[keep])
  avg <- avg_expr_log1p(data[, meta$cellID[keep], drop = FALSE], grp)
  ord <- as.vector(t(outer(clusters, sort(unique(meta$sampleName[keep])), paste, sep = "_")))
  avg[, ord[ord %in% colnames(avg)], drop = FALSE]
}

## ---------------------------------------------------------------- Supp 1C marker DGE (as run, 2023)
## One cluster vs the other Gc clusters with glmGamPoi on raw counts (cells as replicates),
## then ranked by avg_intensity * logFC among genes with |logFC| > 2 SD and padj < 0.05.
gc_marker_dge <- function(counts, data, meta, clusters = GC_MARKER_CLUSTERS) {
  keep <- meta$clusterName %in% clusters
  cells <- meta$cellID[keep]; grp_all <- meta$clusterName[keep]
  avg_all <- avg_expr_log1p(data[, cells, drop = FALSE], rep("all", length(cells)))[, 1]
  mat <- as.matrix(counts[, cells, drop = FALSE])
  mat <- mat[rowSums(mat) != 0, , drop = FALSE]
  out <- list()
  for (cl in clusters) {
    group <- ifelse(grp_all == cl, cl, "other_clusters")
    fit <- glmGamPoi::glm_gp(mat, design = group)
    args <- list(fit, contrast = paste0(cl, " - other_clusters"), sort_by = "pval", decreasing = FALSE)
    if ("max_lfc" %in% names(formals(glmGamPoi::test_de))) args$max_lfc <- Inf   # glmGamPoi 1.2.0 (as run) did not cap
    res <- do.call(glmGamPoi::test_de, args)
    res <- res[res$lfc > -100 & res$lfc < 100, ]
    res$padj <- res$adj_pval
    res$padj[res$padj == 0] <- min(res$padj[res$padj != 0])
    tab <- data.frame(gene = names(avg_all), avg_intensity = as.vector(avg_all))
    tab <- merge(tab, data.frame(gene = res$name, logFC = res$lfc, padj = res$padj), by = "gene", all = TRUE)
    tab[is.na(tab)] <- 0      # as run: untested genes get logFC 0 / padj 0 (they enter the SD)
    sd2 <- 2 * stats::sd(tab$logFC)
    tab$DGE_Status <- "Unchanged"
    tab$DGE_Status[tab$logFC >  sd2 & tab$padj < 0.05] <- "Up"
    tab$DGE_Status[tab$logFC < -sd2 & tab$padj < 0.05] <- "Down"
    tab <- tab[tab$DGE_Status != "Unchanged", ]
    tab$intensity_logFC <- tab$avg_intensity * tab$logFC
    tab <- tab[order(tab$intensity_logFC, decreasing = TRUE), ]
    tab$markerRank <- seq_len(nrow(tab)); tab$clusterName <- cl
    out[[cl]] <- tab
  }
  do.call(rbind, out)
}

## top-n genes per cluster, sorted alphabetically inside a cluster (as run)
top_marker_list <- function(long_table, n = 10, clusters = GC_MARKER_CLUSTERS) {
  sel <- long_table[long_table$markerRank <= n, ]
  l <- lapply(clusters, function(cl) sort(unique(sel$gene[sel$clusterName == cl])))
  names(l) <- clusters; l[lengths(l) > 0]
}

## ---------------------------------------------------------------- plotting
save_fig <- function(p, file, width = 7, height = 7) {
  grDevices::pdf(file, width = width, height = height, useDingbats = FALSE); print(p); grDevices::dev.off()
  grDevices::png(sub("\\.pdf$", ".png", file), width = width, height = height, units = "in", res = 150); print(p); grDevices::dev.off()
  invisible(file)
}

theme_viewer <- function() {
  theme_bw() + theme(axis.text = element_text(size = 8), axis.title = element_text(size = 8),
                     panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
                     plot.title = element_text(hjust = 0.5, size = 12))
}

## Fig 1A: UMAP coloured by expert cluster, one panel per timepoint (as exported from the viewer)
plot_umap_clusters_by_sample <- function(df, cluster_cols, sample_order, sample_labels, point_size = 0.3, min_label_cells = 10) {
  lims_x <- 1.1 * range(df$UMAP_1); lims_y <- 1.1 * range(df$UMAP_2)
  lab_all <- stats::aggregate(cbind(UMAP_1, UMAP_2) ~ clusterName, data = df, FUN = stats::median)
  ps <- lapply(seq_along(sample_order), function(i) {
    d <- df[df$sampleName == sample_order[i], ]
    n <- table(d$clusterName)
    lab <- lab_all[lab_all$clusterName %in% names(n)[n >= min_label_cells], ]
    ggplot(d, aes(UMAP_1, UMAP_2, colour = clusterName)) +
      geom_point(shape = 16, size = point_size) +
      ggrepel::geom_text_repel(data = lab, aes(label = clusterName), colour = "black", size = 2.5,
                               min.segment.length = Inf, seed = RANDOM_SEED) +
      scale_colour_manual("Cluster Names", values = cluster_cols) +
      guides(colour = guide_legend(override.aes = list(size = 3))) +
      coord_fixed(xlim = lims_x, ylim = lims_y) + labs(title = sample_labels[i], x = NULL, y = NULL) +
      theme_viewer() + theme(plot.title = element_text(hjust = 0, face = "bold"))
  })
  patchwork::wrap_plots(ps, nrow = 1)
}

## Supp Fig 1A: feature UMAP (viewer style: grey -> purple, cells drawn in object order)
plot_feature_umap <- function(df, gene, value, low = "#D3D3D3", high = "#3B2A86", point_size = 0.15) {
  df$Expr <- value
  ggplot(df, aes(UMAP_1, UMAP_2, colour = Expr)) + geom_point(shape = 16, size = point_size) +
    scale_colour_gradient("Expr", low = low, high = high, limits = c(0, ceiling(max(value)))) +
    coord_fixed() + labs(title = gene, x = NULL, y = NULL) + theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "italic", size = 10),
          legend.title = element_text(size = 6), legend.text = element_text(size = 5),
          legend.key.width = unit(0.25, "cm"), legend.key.height = unit(0.5, "cm"))
}

## Supp Fig 2B: viewer violin + jitter with "Sample: all n/N cells (x%) express <gene>" title
plot_viewer_violin <- function(df, gene, value, cluster_cols, cluster_levels, seed = RANDOM_SEED) {
  df$lg10Expr <- value
  df$clusterName <- factor(df$clusterName, levels = cluster_levels)
  n_tot <- nrow(df); n_expr <- sum(value != 0)
  title <- paste0("Sample: all ", n_expr, "/", n_tot, " cells (", 100 * round(n_expr / n_tot, 3), "%) express ", gene)
  set.seed(seed)
  ggplot(df, aes(clusterName, lg10Expr, colour = clusterName, fill = clusterName)) +
    geom_violin(alpha = 0.3, scale = "width", linewidth = 0.3) +
    geom_jitter(height = 0, width = 0.3, size = 0.5, shape = 16) +
    scale_colour_manual(values = cluster_cols) + scale_fill_manual(values = cluster_cols) +
    labs(title = title, y = paste0(gene, "\nlg10Expr")) + theme_bw() +
    theme(axis.text.x = element_text(angle = 90, size = 6, vjust = 0.5), plot.title = element_text(hjust = 0.5, size = 9))
}

## Fig 1B: dot plot (percent of cells with data > 0; average = log1p(mean(expm1(data))), not scaled)
dotplot_data <- function(data, meta, genes, clusters) {
  keep <- meta$clusterName %in% clusters
  d <- data[genes, meta$cellID[keep], drop = FALSE]; grp <- meta$clusterName[keep]
  avg <- avg_expr_log1p(d, grp)
  pct <- sapply(clusters, function(cl) 100 * Matrix::rowMeans(d[, grp == cl, drop = FALSE] > 0))
  out <- data.frame(gene = rep(genes, length(clusters)), clusterName = rep(clusters, each = length(genes)),
                    avg_exp = as.vector(avg[genes, clusters]), pct_exp = as.vector(pct[genes, clusters]))
  ## Seurat DotPlot(scale = TRUE): z-score of the average per gene across the plotted clusters, clipped to +-2.5
  z <- t(apply(avg[genes, clusters, drop = FALSE], 1, function(v) as.vector(scale(v))))
  z[z > 2.5] <- 2.5; z[z < -2.5] <- -2.5
  out$avg_exp_scaled <- as.vector(z)
  out
}
plot_dot <- function(dd, gene_table, clusters_bottom_to_top, cluster_cols) {
  dd$label <- factor(gene_table$label[match(dd$gene, gene_table$gene)], levels = gene_table$label)
  dd$group <- factor(gene_table$group[match(dd$gene, gene_table$gene)], levels = unique(gene_table$group))
  dd$clusterName <- factor(dd$clusterName, levels = clusters_bottom_to_top)
  ggplot(dd, aes(label, clusterName)) +
    geom_point(aes(size = pct_exp, colour = avg_exp_scaled)) +
    scale_radius("Perc Expr", range = c(0, 6), limits = c(0, 100), breaks = c(0, 25, 50, 75)) +
    scale_colour_gradientn("Avg Expr", colours = c("lightgrey", "#B7A6DA", "#7D63BE", "#3D4AB2")) +
    scale_y_discrete(position = "right") +
    facet_grid(. ~ group, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL) + theme_bw() +
    theme(axis.text.x = element_text(angle = 90, face = "italic", hjust = 1, vjust = 0.5),
          axis.text.y.right = element_text(colour = cluster_cols[clusters_bottom_to_top], angle = -45, face = "bold"),
          strip.text = element_blank(), strip.background = element_blank(), legend.position = "bottom")
}

## Supp Fig 1C: relative heatmap (code of the 2023 GC-subset report, addHeatmap2List(relativeExpression = TRUE))
heatmap_rel <- function(avg, gene_list, meta_cols, title = "Top 10 genes per cluster") {
  genes <- unique(unlist(gene_list)); genes <- genes[genes %in% rownames(avg)]
  hd <- avg[genes, , drop = FALSE]
  hd <- hd[rowMeans(hd) != 0, , drop = FALSE]
  hd <- t(apply(hd, 1, function(x) log2(x / mean(x)))); hd[hd == -Inf] <- 0
  split <- rownames(hd)
  for (g in names(gene_list)) split[split %in% gene_list[[g]]] <- g
  ## As run: rev() shifts the block labels (Gc_1 genes are labelled Gc_4, ...); with four blocks of
  ## equal size the genes still group by cluster, so only the (hidden) block titles are affected.
  ComplexHeatmap::Heatmap(
    hd, name = "log2 row mean", row_split = rev(split), column_split = meta_cols$clusterName,
    cluster_column_slices = FALSE, cluster_columns = FALSE, cluster_rows = TRUE,
    show_row_names = TRUE, show_column_names = TRUE, row_title = NULL, column_title_gp = grid::gpar(fontsize = 9),
    column_labels = meta_cols$label, row_names_gp = grid::gpar(fontsize = 6, fontface = "italic"),
    column_names_gp = grid::gpar(fontsize = 6), row_dend_width = grid::unit(20, "mm"),
    col = circlize::colorRamp2(c(-3, 0, 3), c("#3060cf", "#fffbbc", "#c4463a")),
    heatmap_legend_param = list(title_gp = grid::gpar(fontsize = 8, fontface = "bold"), labels_gp = grid::gpar(fontsize = 7)),
    border = TRUE)
}

## Supp Fig 1B: full UMAP (left, dashed outline round the selected cells) and sub-cluster UMAP (right)
plot_subcluster_with_inset <- function(full, sub, colour_col, cols, legend_title, highlight) {
  ## outline: convex hull of the selected cells within 2.5 x the median distance from their median position
  ## (a few Gc cells lie in other islands of the full UMAP and are left out of the outline)
  hull_d <- full[highlight, c("UMAP_1", "UMAP_2")]
  dist <- sqrt((hull_d$UMAP_1 - stats::median(hull_d$UMAP_1))^2 + (hull_d$UMAP_2 - stats::median(hull_d$UMAP_2))^2)
  hull_d <- hull_d[dist <= 2.5 * stats::median(dist), ]
  hull_d <- hull_d[grDevices::chull(hull_d), ]
  base <- function(d, x, y, size) ggplot(d, aes(.data[[x]], .data[[y]], colour = .data[[colour_col]])) +
    geom_point(shape = 16, size = size) + scale_colour_manual(legend_title, values = cols) +
    labs(x = "UMAP 1", y = "UMAP 2") + theme_bw() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.border = element_rect(colour = "black", fill = NA))
  p1 <- base(full, "UMAP_1", "UMAP_2", 0.1) +
    geom_polygon(data = hull_d, aes(UMAP_1, UMAP_2), inherit.aes = FALSE, fill = NA, colour = "black", linetype = "dashed") +
    theme(legend.position = "none") + coord_fixed()
  p2 <- base(sub, "subUMAP_1", "subUMAP_2", 0.3) + guides(colour = guide_legend(override.aes = list(size = 4)))
  p1 + p2 + patchwork::plot_layout(widths = c(1, 1.6))
}
