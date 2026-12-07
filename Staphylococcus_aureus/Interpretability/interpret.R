#!/usr/bin/env Rscript
# =====================================================================
# interpret.R - Analyses complémentaires (non présentes dans l'article)
#               persisters vs contrôles, S. aureus
#               R 3.4.1 / DESeq2 1.16.1 (image deseq2_1.16.1.sif),
#               graphiques en R de base : aucun paquet supplémentaire
#
# Usage : Rscript interpret.R counts.txt samples.csv GSE139659_IPvsctrl.complete.xls.gz outdir
#
# Sorties (dans outdir) :
#   1_qc_librairies.pdf       tailles de librairies, distributions, gènes à zéro
#   2_pca.pdf                 ACP (PC1/PC2, PC1/PC3, éboulis) sur données VST
#   2_pca_loadings.tsv        gènes qui portent PC1 et PC2
#   3_distances.pdf           distances et corrélations entre échantillons
#   4_heatmap_top50.pdf       50 gènes les plus significatifs (z-scores)
#   5_volcano.pdf             volcano plot
#   6_diagnostics.pdf         dispersion, histogramme des p-values, Cook
#   7_robustesse.pdf          DEG selon les seuils + leave-one-out
#   7_seuils.tsv, 7_leave_one_out.tsv
#   8_reproductibilite.pdf    nos comptages vs ceux des auteurs (GEO)
#   8_correlations_auteurs.tsv
#   resume.txt                bilan chiffré de toutes les analyses
# =====================================================================
suppressMessages(library(DESeq2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Usage : Rscript interpret.R counts.txt samples.csv geo.xls.gz outdir")
counts_file <- args[1]; samples_file <- args[2]; geo_file <- args[3]; outdir <- args[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(outdir, f)

# Tout ce qui est affiché va aussi dans resume.txt
sink(out("resume.txt"), split = TRUE)

col_cond <- c(control = "#2471A3", persister = "#C0392B")

# --- 0. Données --------------------------------------------------------
samples <- read.csv(samples_file, stringsAsFactors = FALSE)
rownames(samples) <- samples$sample

# Deux formats acceptés :
#  - counts.txt de featureCounts (notre pipeline) : mêmes étapes que bin/deseq2.R
#  - la table GEO des auteurs (.xls.gz) : leurs comptages bruts. L'analyse 8
#    (nous vs auteurs) est alors sautée puisqu'elle comparerait les auteurs à eux-mêmes.
# Appariement GEO (ordre des GSM) : IP1-3 = persisters 1-3, ctrl4-6 = contrôles 1-3
geo_cols <- c(ctrl4 = "control_1", ctrl5 = "control_2", ctrl6 = "control_3",
              IP1 = "persister_1", IP2 = "persister_2", IP3 = "persister_3")
read_geo <- function(f) {
  ref <- read.delim(gzfile(f), stringsAsFactors = FALSE, quote = "")
  # 8 lignes en fin de table (SAOUHSC_xxxxa) n'ont aucun comptage : on les retire
  ref <- ref[complete.cases(ref[, names(geo_cols)]), ]
  m <- round(as.matrix(ref[, names(geo_cols)]))
  storage.mode(m) <- "integer"
  rownames(m) <- ref$Name
  m
}
geo_mode <- grepl("\\.xls\\.gz$", counts_file)
if (geo_mode) {
  counts <- read_geo(counts_file)
  key <- paste(samples$condition, samples$replicate, sep = "_")
  counts <- counts[, match(key, geo_cols)]
  colnames(counts) <- samples$sample
} else {
  counts <- read.table(counts_file, header = TRUE, sep = "\t",
                       comment.char = "#", check.names = FALSE)
  rownames(counts) <- sub("^gene-", "", counts$Geneid)
  counts <- counts[, grep("\\.bam$", colnames(counts))]
  colnames(counts) <- sub("\\.bam$", "", colnames(counts))
  counts <- as.matrix(counts[, samples$sample])
}
samples$condition <- factor(samples$condition, levels = c("control", "persister"))
# étiquettes courtes pour les graphiques : C1..C3 = contrôles, P1..P3 = persisters
samples$label <- paste0(ifelse(samples$condition == "persister", "P", "C"), samples$replicate)
colnames(counts) <- samples$label
rownames(samples) <- samples$label
cols <- col_cond[as.character(samples$condition)]

dds <- DESeqDataSetFromMatrix(counts, samples, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, alpha = 0.05)
sig <- !is.na(res$padj) & res$padj < 0.05

# VST : variance stabilisée, adaptée à l'ACP et aux distances.
# blind = TRUE : la transformation ignore le plan d'expérience (exploration non biaisée)
vsd <- assay(varianceStabilizingTransformation(dds, blind = TRUE))

cat("=====================================================================\n")
cat(" Analyses complémentaires - S. aureus persisters vs contrôles\n")
cat(" Comptages :", if (geo_mode) "AUTEURS (table GEO)" else "notre pipeline (featureCounts)", "\n")
cat(" R", as.character(getRversion()), "/ DESeq2", as.character(packageVersion("DESeq2")), "\n")
cat("=====================================================================\n")
cat("Gènes :", nrow(counts), " | DEG (padj < 0.05) :", sum(sig),
    "(up", sum(sig & res$log2FoldChange > 0), "/ down", sum(sig & res$log2FoldChange < 0), ")\n\n")

# --- 1. Contrôle qualité des librairies --------------------------------
lib   <- colSums(counts)
zeros <- colSums(counts == 0)
sf    <- sizeFactors(dds)
norm  <- counts(dds, normalized = TRUE)

cat("--- 1. Librairies ---\n")
print(data.frame(echantillon = samples$label, condition = samples$condition,
                 reads_comptes = lib, genes_a_zero = zeros,
                 size_factor = round(sf, 3), row.names = NULL))
cat("\n")

pdf(out("1_qc_librairies.pdf"), width = 11, height = 4)
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1))
barplot(lib / 1e6, names.arg = samples$label, col = cols, las = 1,
        ylab = "Millions de reads comptés", main = "Taille des librairies")
boxplot(log2(norm + 1), names = samples$label, col = cols, las = 1,
        ylab = "log2(comptage normalisé + 1)", main = "Distribution après normalisation")
barplot(sf, names.arg = samples$label, col = cols, las = 1,
        ylab = "Size factor DESeq2", main = "Facteurs de normalisation")
abline(h = 1, lty = 2)
invisible(dev.off())

# --- 2. ACP ------------------------------------------------------------
# 500 gènes les plus variables (choix par défaut de DESeq2::plotPCA)
ntop <- 500
top  <- head(order(apply(vsd, 1, var), decreasing = TRUE), ntop)
pca  <- prcomp(t(vsd[top, ]), center = TRUE, scale. = FALSE)
pve  <- 100 * pca$sdev^2 / sum(pca$sdev^2)

cat("--- 2. ACP (VST, ", ntop, " gènes les plus variables) ---\n", sep = "")
cat(sprintf("  PC%d : %5.1f %% de variance\n", 1:min(5, length(pve)), pve[1:min(5, length(pve))]))
# PC1 sépare-t-elle les conditions ? (écart entre moyennes / écart-type global)
pc1 <- pca$x[, 1]
cat(sprintf("  PC1 moyenne contrôles = %.1f, persisters = %.1f\n",
            mean(pc1[samples$condition == "control"]), mean(pc1[samples$condition == "persister"])))
cat("\n")

plot_pc <- function(i, j) {
  x <- pca$x[, i]; y <- pca$x[, j]
  plot(x, y, pch = 19, cex = 2, col = cols,
       xlim = range(x) + c(-1, 1) * diff(range(x)) * 0.15,
       ylim = range(y) + c(-1, 1) * diff(range(y)) * 0.15,
       xlab = sprintf("PC%d (%.1f %%)", i, pve[i]), ylab = sprintf("PC%d (%.1f %%)", j, pve[j]),
       main = sprintf("ACP : PC%d vs PC%d", i, j))
  text(x, y, samples$label, pos = 3, offset = 0.9)
  abline(h = 0, v = 0, lty = 3, col = "grey60")
  legend("bottomright", legend = names(col_cond), col = col_cond, pch = 19, bty = "n")
}
pdf(out("2_pca.pdf"), width = 12, height = 4.2)
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1))
plot_pc(1, 2)
plot_pc(1, 3)
barplot(pve, names.arg = paste0("PC", seq_along(pve)), las = 1, col = "grey70",
        ylab = "% de variance expliquée", main = "Éboulis des valeurs propres")
invisible(dev.off())

# Gènes qui contribuent le plus à PC1 et PC2 (avec leur résultat DESeq2)
load_tab <- do.call(rbind, lapply(1:2, function(k) {
  l <- pca$rotation[, k]
  o <- head(order(abs(l), decreasing = TRUE), 25)
  g <- rownames(pca$rotation)[o]
  data.frame(axe = paste0("PC", k), gene = g, loading = round(l[o], 4),
             log2FC = round(res[g, "log2FoldChange"], 3), padj = signif(res[g, "padj"], 3))
}))
write.table(load_tab, out("2_pca_loadings.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Parmi les 25 gènes qui portent le plus PC1,",
    sum(load_tab$axe == "PC1" & !is.na(load_tab$padj) & load_tab$padj < 0.05),
    "sont DEG (padj < 0.05)\n\n")

# --- 3. Distances et corrélations entre échantillons -------------------
d   <- as.matrix(dist(t(vsd)))
cor_p <- cor(vsd, method = "pearson")
cat("--- 3. Corrélations de Pearson entre échantillons (VST) ---\n")
print(round(cor_p, 3))
intra <- function(cond) { m <- cor_p[samples$condition == cond, samples$condition == cond]; mean(m[upper.tri(m)]) }
inter <- mean(cor_p[samples$condition == "control", samples$condition == "persister"])
cat(sprintf("  corrélation moyenne intra-contrôles = %.3f, intra-persisters = %.3f, inter = %.3f\n\n",
            intra("control"), intra("persister"), inter))

pal_dist <- colorRampPalette(c("#08306B", "#6BAED6", "#F7FBFF"))(100)
pdf(out("3_distances.pdf"), width = 7, height = 7)
heatmap(d, symm = TRUE, col = pal_dist, ColSideColors = cols, RowSideColors = cols,
        margins = c(6, 6), main = "Distances euclidiennes (VST)")
hc <- hclust(dist(t(vsd)), method = "complete")
par(mar = c(3, 5, 3, 1))
plot(hc, main = "Classification hiérarchique des échantillons (VST)", xlab = "", sub = "",
     ylab = "Distance euclidienne")
invisible(dev.off())

# --- 4. Heatmap des 50 gènes les plus significatifs --------------------
o50 <- head(order(res$padj), 50)
z   <- t(scale(t(vsd[o50, ])))                       # z-score par gène
pal_z <- colorRampPalette(c("#2471A3", "white", "#C0392B"))(100)
pdf(out("4_heatmap_top50.pdf"), width = 7, height = 10)
heatmap(z, col = pal_z, scale = "none", ColSideColors = cols, margins = c(5, 9),
        cexRow = 0.6, main = "50 gènes les plus significatifs (z-score VST)")
invisible(dev.off())

# --- 5. Volcano plot ---------------------------------------------------
v <- as.data.frame(res)
v <- v[!is.na(v$padj), ]
v$mlog <- -log10(v$padj)
v$col  <- ifelse(v$padj < 0.05 & v$log2FoldChange > 0, "#C0392B",
          ifelse(v$padj < 0.05 & v$log2FoldChange < 0, "#2471A3", "grey70"))
pdf(out("5_volcano.pdf"), width = 7, height = 6)
par(mar = c(5, 5, 3, 1))
plot(v$log2FoldChange, v$mlog, pch = 20, cex = 0.6, col = v$col, las = 1,
     xlab = "log2 fold change (persisters / contrôles)", ylab = "-log10(padj)",
     main = "Volcano plot")
abline(h = -log10(0.05), lty = 2, col = "grey40")
abline(v = 0, lty = 3, col = "grey60")
top10 <- head(v[order(v$padj), ], 10)
text(top10$log2FoldChange, top10$mlog, rownames(top10), cex = 0.6, pos = 4)
legend("topleft", bty = "n", pch = 20, col = c("#C0392B", "#2471A3", "grey70"),
       legend = c(sprintf("up (%d)", sum(v$col == "#C0392B")),
                  sprintf("down (%d)", sum(v$col == "#2471A3")), "non significatif"))
invisible(dev.off())

# --- 6. Diagnostics du modèle -----------------------------------------
cooks <- log10(assays(dds)[["cooks"]])
cooks[!is.finite(cooks)] <- NA          # gènes à zéro partout : pas de distance de Cook
cat("--- 6. Diagnostics ---\n")
cat("  p-values < 0.05 (brutes) :", sum(res$pvalue < 0.05, na.rm = TRUE), "/", sum(!is.na(res$pvalue)), "\n")
cat("  gènes sans padj (filtrage indépendant / outliers de Cook) :", sum(is.na(res$padj)), "\n\n")
pdf(out("6_diagnostics.pdf"), width = 12, height = 4.2)
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1))
plotDispEsts(dds, main = "Estimation des dispersions")
hist(res$pvalue, breaks = 40, col = "grey70", border = "white", las = 1,
     xlab = "p-value brute", main = "Distribution des p-values")
boxplot(cooks, names = samples$label, col = cols, las = 1,
        ylab = "log10(distance de Cook)", main = "Influence de chaque échantillon")
invisible(dev.off())

# --- 7. Robustesse du nombre de DEG -----------------------------------
# 7a. Sensibilité aux seuils
grid <- expand.grid(padj = c(0.01, 0.05, 0.1), abs_log2FC = c(0, 0.5, 1, 2))
grid$DEG <- mapply(function(p, l) sum(!is.na(res$padj) & res$padj < p & abs(res$log2FoldChange) >= l),
                   grid$padj, grid$abs_log2FC)
write.table(grid, out("7_seuils.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("--- 7a. Nombre de DEG selon les seuils (article : 1477 à padj < 0.05) ---\n")
print(xtabs(DEG ~ padj + abs_log2FC, grid))
cat("\n")

# 7b. Leave-one-out : on retire un échantillon, on relance DESeq2 (2 vs 3)
cat("--- 7b. Leave-one-out (DESeq2 relancé sans chaque échantillon) ---\n")
deg_full <- rownames(res)[sig]
loo <- do.call(rbind, lapply(samples$label, function(s) {
  keep <- samples$label != s
  d2 <- DESeqDataSetFromMatrix(counts[, keep], samples[keep, ], design = ~ condition)
  d2 <- DESeq(d2, quiet = TRUE)
  r2 <- results(d2, alpha = 0.05)
  g2 <- rownames(r2)[!is.na(r2$padj) & r2$padj < 0.05]
  data.frame(echantillon_retire = s, DEG = length(g2),
             communs = length(intersect(g2, deg_full)),
             jaccard = round(length(intersect(g2, deg_full)) / length(union(g2, deg_full)), 3))
}))
print(loo, row.names = FALSE)
write.table(loo, out("7_leave_one_out.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n")

pdf(out("7_robustesse.pdf"), width = 11, height = 4.5)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
m <- xtabs(DEG ~ abs_log2FC + padj, grid)
barplot(t(m), beside = TRUE, las = 1, col = c("#1B4F72", "#5DADE2", "#D6EAF8"),
        xlab = "|log2FC| minimum", ylab = "Nombre de DEG", main = "DEG selon les seuils",
        legend.text = paste("padj <", colnames(m)), args.legend = list(bty = "n"))
abline(h = 1477, lty = 2, col = "#C0392B")
b <- barplot(loo$DEG, names.arg = paste("sans", loo$echantillon_retire), las = 2,
             col = col_cond[as.character(samples$condition)], ylab = "DEG (padj < 0.05)",
             main = "Leave-one-out", ylim = c(0, max(loo$DEG, sum(sig)) * 1.15))
abline(h = sum(sig), lty = 2)
text(b, loo$DEG, sprintf("J=%.2f", loo$jaccard), pos = 3, cex = 0.8)
invisible(dev.off())

# --- 8. Reproductibilité : nos comptages vs ceux des auteurs (GEO) ----
# Colonnes GEO : ctrl4-6 et IP1-3. Hypothèse d'appariement : ordre des GSM,
# IP1-3 = persisters 1-3 (GSM4145661-63), ctrl4-6 = contrôles 1-3 (GSM4145664-66)
if (geo_mode) {
  cat("--- 8. Reproductibilité : sautée (les comptages analysés sont ceux des auteurs) ---\n\n")
  cat("Fichiers écrits dans", normalizePath(outdir), "\n")
  sink()
  quit(save = "no")
}
ref_counts <- read_geo(geo_file)
colnames(ref_counts) <- c("C1", "C2", "C3", "P1", "P2", "P3")
common <- intersect(rownames(counts), rownames(ref_counts))

cat("--- 8. Reproductibilité des comptages (gènes communs :", length(common), ") ---\n")
corr <- data.frame(echantillon = colnames(ref_counts),
                   reads_nous = colSums(counts[common, colnames(ref_counts)]),
                   reads_auteurs = colSums(ref_counts[common, ]),
                   spearman = sapply(colnames(ref_counts), function(s)
                     cor(counts[common, s], ref_counts[common, s], method = "spearman")),
                   pearson_log = sapply(colnames(ref_counts), function(s)
                     cor(log2(counts[common, s] + 1), log2(ref_counts[common, s] + 1))))
corr$spearman <- round(corr$spearman, 4); corr$pearson_log <- round(corr$pearson_log, 4)
print(corr, row.names = FALSE)
write.table(corr, out("8_correlations_auteurs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ACP commune des 12 colonnes (6 nous + 6 auteurs) : si la reproduction est
# fidèle, chaque échantillon doit tomber sur son homologue des auteurs
both <- cbind(counts[common, colnames(ref_counts)], ref_counts[common, ])
colnames(both) <- c(paste0(colnames(ref_counts), "_nous"), paste0(colnames(ref_counts), "_auteurs"))
cd <- data.frame(condition = factor(rep(as.character(samples[colnames(ref_counts), "condition"]), 2),
                                    levels = c("control", "persister")),
                 source = rep(c("nous", "auteurs"), each = 6))
rownames(cd) <- colnames(both)
db <- DESeqDataSetFromMatrix(both, cd, design = ~ 1)
vb <- assay(varianceStabilizingTransformation(db, blind = TRUE))
tb <- head(order(apply(vb, 1, var), decreasing = TRUE), ntop)
pb <- prcomp(t(vb[tb, ]))
pvb <- 100 * pb$sdev^2 / sum(pb$sdev^2)
cat(sprintf("  ACP commune : PC1 %.1f %%, PC2 %.1f %%\n\n", pvb[1], pvb[2]))

pdf(out("8_reproductibilite.pdf"), width = 12, height = 4.5)
par(mfrow = c(1, 3), mar = c(5, 5, 3, 1))
x <- pb$x[, 1]; y <- pb$x[, 2]
plot(x, y, pch = ifelse(cd$source == "nous", 19, 1), cex = 2, lwd = 2,
     col = col_cond[as.character(cd$condition)],
     xlim = range(x) + c(-1, 1) * diff(range(x)) * 0.15,
     ylim = range(y) + c(-1, 1) * diff(range(y)) * 0.15,
     xlab = sprintf("PC1 (%.1f %%)", pvb[1]), ylab = sprintf("PC2 (%.1f %%)", pvb[2]),
     main = "ACP commune nous / auteurs")
text(x, y, sub("_.*", "", colnames(both)), pos = 3, offset = 0.9, cex = 0.8)
legend("bottomright", bty = "n", pch = c(19, 1, 15, 15), pt.cex = 1.5,
       col = c("grey30", "grey30", col_cond), legend = c("nous", "auteurs", names(col_cond)))
# nuage de points de l'échantillon le moins corrélé
worst <- corr$echantillon[which.min(corr$spearman)]
plot(log2(ref_counts[common, worst] + 1), log2(counts[common, worst] + 1), pch = 20, cex = 0.5,
     col = adjustcolor("black", 0.4), las = 1,
     xlab = "log2(comptage auteurs + 1)", ylab = "log2(notre comptage + 1)",
     main = sprintf("%s (le moins corrélé, rho = %.3f)", worst, min(corr$spearman)))
abline(0, 1, col = "#C0392B", lty = 2)
barplot(rbind(corr$reads_nous, corr$reads_auteurs) / 1e6, beside = TRUE, las = 1,
        names.arg = corr$echantillon, col = c("grey30", "grey80"),
        ylab = "Millions de reads comptés", main = "Profondeur : nous vs auteurs",
        legend.text = c("nous", "auteurs"), args.legend = list(bty = "n"))
invisible(dev.off())

cat("Fichiers écrits dans", normalizePath(outdir), "\n")
sink()
