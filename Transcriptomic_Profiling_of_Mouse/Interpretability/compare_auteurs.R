#!/usr/bin/env Rscript
# =====================================================================
# compare_auteurs.R - Nos DETs vs ceux des auteurs (Hu et al. 2020)
#                     Même principe que comparison_log2FC.pdf (S. aureus)
#                     R de base uniquement (image deseq2_1.26.0.sif)
#
# Données auteurs : Supplementary Table 1 de l'article (DETs à 11 et 33 dpi),
#   https://www.frontiersin.org/articles/10.3389/fmicb.2020.570903/full#supplementary-material
#   convertie en TSV dans reference/Hu2020_TableS1_{acute_dpi11,chronic_dpi33}.tsv
#   Elle ne contient QUE les DETs des auteurs (padj < 0,05 et |log2FC| > 1,5).
#
# Usage : Rscript compare_auteurs.R dossier_deseq2 dossier_reference outdir
#   ex. : Rscript Interpretability/compare_auteurs.R results/deseq2 reference results/comparaison
#
# Sorties (dans outdir) :
#   comparaison_log2FC.pdf          nos log2FC vs ceux des auteurs (11 et 33 dpi)
#   comparaison_categories.pdf      pourquoi un DET n'est trouvé que d'un côté
#   comparaison_dpi{11,33}.tsv      DETs des auteurs + nos valeurs + catégorie
#   seulement_nous_dpi{11,33}.tsv   nos DETs absents de la table des auteurs
#   comparaison_resume.txt          bilan chiffré
# =====================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage : Rscript compare_auteurs.R dossier_deseq2 dossier_reference outdir")
outdir <- args[3]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(outdir, f)
sink(out("comparaison_resume.txt"), split = TRUE)

# Seuils des auteurs (vérifiés dans leur table : padj max 0,0499, |log2FC| min 1,50)
padj_cut <- 0.05
lfc_cut  <- 1.5
fichiers <- c("11" = "Hu2020_TableS1_acute_dpi11.tsv", "33" = "Hu2020_TableS1_chronic_dpi33.tsv")
couleurs <- c("DET chez les deux"   = "#C0392B",
              "sens opposé"         = "black",
              "seuil padj"          = "#F1C40F",   # notre padj entre 0,05 et 0,1
              "seuil log2FC"        = "#E67E22",   # padj OK mais |log2FC| <= 1,5
              "padj NA (filtré)"    = "#5DADE2",   # filtrage indépendant / Cook
              "non DET chez nous"   = "grey60",
              "absent chez nous"    = "#8E44AD")

cat("=====================================================================\n")
cat(" Comparaison de nos DETs avec ceux des auteurs (Hu et al. 2020)\n")
cat(" Seuils : padj <", padj_cut, "et |log2FC| >", lfc_cut, "\n")
cat("=====================================================================\n")

res <- list()
for (dpi in names(fichiers)) {
  aut  <- read.delim(file.path(args[2], fichiers[dpi]), stringsAsFactors = FALSE, quote = "")
  ours <- read.delim(file.path(args[1], paste0("results_dpi", dpi, ".tsv")), stringsAsFactors = FALSE)
  # nos ID sont versionnés (ENSMUST...1), ceux des auteurs non
  ours$tx <- sub("\\.[0-9]+$", "", ours$transcript_id)
  ours$det <- !is.na(ours$padj) & ours$padj < padj_cut & abs(ours$log2FoldChange) > lfc_cut

  o <- ours[match(aut$transcript_id, ours$tx), ]
  d <- data.frame(transcript_id = aut$transcript_id, gene = aut$gene_symbol,
                  lfc_auteurs = aut$log2FoldChange, padj_auteurs = aut$padj,
                  lfc_nous = o$log2FoldChange, padj_nous = o$padj, pvalue_nous = o$pvalue,
                  baseMean_nous = o$baseMean, stringsAsFactors = FALSE)

  # Catégorie de chaque DET des auteurs, vu de notre côté
  categ <- rep("non DET chez nous", nrow(d))
  absent <- is.na(o$tx)
  categ[which(is.na(d$padj_nous))] <- "padj NA (filtré)"
  categ[which(d$padj_nous >= padj_cut & d$padj_nous < 0.1)] <- "seuil padj"
  categ[which(d$padj_nous < padj_cut & abs(d$lfc_nous) <= lfc_cut)] <- "seuil log2FC"
  categ[which(o$det & sign(d$lfc_nous) == sign(d$lfc_auteurs))] <- "DET chez les deux"
  categ[which(o$det & sign(d$lfc_nous) != sign(d$lfc_auteurs))] <- "sens opposé"
  categ[absent] <- "absent chez nous"
  d$categorie <- factor(categ, levels = names(couleurs))
  write.table(d, out(paste0("comparaison_dpi", dpi, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  # Nos DETs que les auteurs n'ont pas : leurs valeurs ne sont pas publiées,
  # on regarde seulement s'ils sont proches de nos seuils
  seul <- ours[ours$det & !(ours$tx %in% aut$transcript_id), ]
  seul$proche_seuil <- seul$padj > 0.01 | abs(seul$log2FoldChange) < 2
  write.table(seul[, c("transcript_id", "gene_name", "baseMean", "log2FoldChange", "padj", "proche_seuil")],
              out(paste0("seulement_nous_dpi", dpi, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  ok <- !is.na(d$lfc_nous)
  cat(sprintf("\n--- %s dpi ---\n", dpi))
  cat(sprintf("  DETs auteurs : %d (up %d / down %d)\n", nrow(d),
              sum(d$lfc_auteurs > 0), sum(d$lfc_auteurs < 0)))
  cat(sprintf("  DETs nous    : %d (up %d / down %d)\n", sum(ours$det),
              sum(ours$det & ours$log2FoldChange > 0), sum(ours$det & ours$log2FoldChange < 0)))
  cat(sprintf("  communs      : %d (%.1f %% des DETs des auteurs)\n",
              sum(d$categorie == "DET chez les deux"), 100 * mean(d$categorie == "DET chez les deux")))
  cat(sprintf("  seulement nous : %d, dont %d proches de nos seuils (padj > 0,01 ou |log2FC| < 2)\n",
              nrow(seul), sum(seul$proche_seuil)))
  cat(sprintf("  corrélation des log2FC (DETs des auteurs) : r = %.3f\n",
              cor(d$lfc_auteurs[ok], d$lfc_nous[ok])))
  cat("  DETs des auteurs, vus de notre côté :\n")
  print(table(d$categorie))
  res[[dpi]] <- list(d = d, seul = seul)
}

# --- Figure 1 : nos log2FC en fonction de ceux des auteurs ------------
pdf(out("comparaison_log2FC.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 1))
for (dpi in names(res)) {
  d <- res[[dpi]]$d
  d <- d[!is.na(d$lfc_nous), ]
  d <- d[order(d$categorie == "DET chez les deux", decreasing = TRUE), ]   # discordants au-dessus
  lim <- range(c(d$lfc_auteurs, d$lfc_nous, res[[dpi]]$seul$log2FoldChange), na.rm = TRUE)
  plot(d$lfc_auteurs, d$lfc_nous, pch = 20, cex = 0.6, xlim = lim, ylim = lim, las = 1,
       col = couleurs[as.character(d$categorie)],
       xlab = "log2 fold change - auteurs (Table S1)", ylab = "log2 fold change - nous",
       main = sprintf("%s dpi (%s)", dpi, ifelse(dpi == "11", "phase aiguë", "phase chronique")))
  abline(0, 1, lty = 2)
  abline(h = c(-lfc_cut, lfc_cut), v = c(-lfc_cut, lfc_cut), col = "grey85", lty = 3)
  # nos DETs absents de la table des auteurs : pas de valeur auteurs -> trait sur l'axe Y
  rug(res[[dpi]]$seul$log2FoldChange, side = 2, col = "#2471A3")
  n <- table(res[[dpi]]$d$categorie)
  leg <- names(couleurs)[n[names(couleurs)] > 0]
  legend("topleft", bty = "n", cex = 0.8,
         pch = c(rep(20, length(leg)), NA), lty = c(rep(NA, length(leg)), 1),
         col = c(couleurs[leg], "#2471A3"),
         legend = c(paste0(leg, " (", n[leg], ")"),
                    paste0("DET seulement chez nous (", nrow(res[[dpi]]$seul), ")")))
}
invisible(dev.off())

# --- Figure 2 : répartition des catégories -----------------------------
pdf(out("comparaison_categories.pdf"), width = 9, height = 5)
par(mar = c(5, 5, 4, 14), xpd = TRUE)
tab <- sapply(res, function(x) table(x$d$categorie))
tab <- rbind(tab, "seulement nous" = sapply(res, function(x) nrow(x$seul)))
barplot(tab, col = c(couleurs, "#2471A3"), las = 1, names.arg = paste(names(res), "dpi"),
        ylab = "Nombre de transcrits", main = "DETs des auteurs retrouvés (ou non) par notre analyse")
legend("topright", inset = c(-0.45, 0), bty = "n", fill = rev(c(couleurs, "#2471A3")),
       legend = rev(rownames(tab)), cex = 0.85)
invisible(dev.off())

cat("\nFichiers écrits dans", normalizePath(outdir), "\n")
sink()
