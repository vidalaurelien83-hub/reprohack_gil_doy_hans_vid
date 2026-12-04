#!/usr/bin/env Rscript
# =====================================================================
# discordance.R - Pourquoi certains gènes ne sont pas reproduits ?
#                 S. aureus, persisters vs contrôles : nous vs auteurs (GEO)
#                 R 3.4.1 (image deseq2_1.16.1.sif), R de base uniquement
#
# Point de départ : la figure comparison_log2FC.pdf (nos log2FC en fonction
# de ceux des auteurs). Les auteurs publient aussi leurs comptages bruts
# (table GEO) : on peut donc regarder, gène par gène, si un écart vient des
# COMPTAGES (trimming / mapping / featureCounts) ou de l'analyse DESeq2.
#
# Usage : Rscript discordance.R deseq2_results.tsv counts.txt samples.csv \
#                               GSE139659_IPvsctrl.complete.xls.gz outdir
#
# Sorties (dans outdir) :
#   discordance_genes.tsv     tous les gènes communs, avec leur catégorie
#   discordance_figures.pdf   4 pages (voir section 5)
#   discordance_resume.txt    bilan chiffré
# =====================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Usage : Rscript discordance.R deseq2_results.tsv counts.txt samples.csv geo.xls.gz outdir")
outdir <- args[5]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(outdir, f)
sink(out("discordance_resume.txt"), split = TRUE)

ours    <- read.delim(args[1], stringsAsFactors = FALSE)
fc      <- read.table(args[2], header = TRUE, sep = "\t", comment.char = "#",
                      check.names = FALSE, stringsAsFactors = FALSE)
samples <- read.csv(args[3], stringsAsFactors = FALSE)
ref     <- read.delim(gzfile(args[4]), stringsAsFactors = FALSE, quote = "")

# --- 1. Comptages bruts : nous (featureCounts) et auteurs (GEO) -------
fc$gene <- sub("^gene-", "", fc$Geneid)
bam <- grep("\\.bam$", colnames(fc), value = TRUE)
cnt_nous <- as.matrix(fc[, bam])
colnames(cnt_nous) <- sub("\\.bam$", "", bam)
rownames(cnt_nous) <- fc$gene
# noms courts communs aux deux sources : C1-C3 (contrôles), P1-P3 (persisters)
court <- paste0(ifelse(samples$condition == "control", "C", "P"), samples$replicate)
names(court) <- samples$sample
cnt_nous <- cnt_nous[, samples$sample]
colnames(cnt_nous) <- court[samples$sample]

# Colonnes GEO : ctrl4-6 = contrôles 1-3, IP1-3 = persisters 1-3 (ordre des GSM)
geo <- c(ctrl4 = "C1", ctrl5 = "C2", ctrl6 = "C3", IP1 = "P1", IP2 = "P2", IP3 = "P3")
ref <- ref[complete.cases(ref[, names(geo)]), ]   # retire les lignes sans comptage
cnt_aut <- as.matrix(ref[, names(geo)])
colnames(cnt_aut) <- geo
rownames(cnt_aut) <- ref$Name

ord    <- c("C1", "C2", "C3", "P1", "P2", "P3")
common <- Reduce(intersect, list(rownames(cnt_nous), rownames(cnt_aut), ours$gene))
cnt_nous <- cnt_nous[common, ord]
cnt_aut  <- cnt_aut[common, ord]

# CPM (comptages par million) : rend comparables deux librairies de tailles différentes
cpm <- function(m) t(t(m) / colSums(m)) * 1e6
cpm_n <- cpm(cnt_nous)
cpm_a <- cpm(cnt_aut)

# --- 2. Chevauchements entre gènes (coordonnées de counts.txt) --------
# featureCounts ne compte pas, par défaut, un read qui tombe sur deux gènes
# à la fois : un gène qui en chevauche un autre peut perdre des reads.
# Avec -s 1 (librairie orientée), seuls les chevauchements SUR LE MÊME BRIN
# posent problème.
st <- as.numeric(sub(";.*", "", fc$Start))
en <- as.numeric(sub(".*;", "", fc$End))
sd <- sub(";.*", "", fc$Strand)
ov_meme <- ov_oppose <- logical(nrow(fc))
for (i in seq_len(nrow(fc))) {
  j <- which(st <= en[i] & en >= st[i])
  j <- j[j != i]
  if (length(j)) {
    ov_meme[i]   <- any(sd[j] == sd[i])
    ov_oppose[i] <- any(sd[j] != sd[i])
  }
}
k <- match(common, fc$gene)

# --- 3. Table gène par gène -------------------------------------------
o <- ours[match(common, ours$gene), ]
r <- ref[match(common, ref$Name), ]
d <- data.frame(gene = common, produit = r$product,
                debut = st[k], fin = en[k], brin = sd[k], longueur = fc$Length[k],
                chevauche_meme_brin = ov_meme[k], chevauche_brin_oppose = ov_oppose[k],
                baseMean_nous = o$baseMean, baseMean_auteurs = r$baseMean,
                lfc_nous = o$log2FoldChange, lfc_auteurs = r$log2FoldChange,
                padj_nous = o$padj, padj_auteurs = r$padj,
                stringsAsFactors = FALSE)
d$deg_nous    <- !is.na(d$padj_nous)    & d$padj_nous    < 0.05
d$deg_auteurs <- !is.na(d$padj_auteurs) & d$padj_auteurs < 0.05
d$delta_lfc   <- d$lfc_nous - d$lfc_auteurs

# Écart de comptage par condition : log2(CPM moyen nous / CPM moyen auteurs).
# 0 = mêmes comptages. Si DESeq2 se comporte pareil des deux côtés,
# delta_lfc doit valoir à peu près ecart_persisters - ecart_controles.
moy <- function(m, g) rowMeans(m[, grep(g, colnames(m)), drop = FALSE])
d$ecart_controles  <- log2((moy(cpm_n, "^C") + 1) / (moy(cpm_a, "^C") + 1))
d$ecart_persisters <- log2((moy(cpm_n, "^P") + 1) / (moy(cpm_a, "^P") + 1))
d$delta_comptages  <- d$ecart_persisters - d$ecart_controles

# --- 4. Catégories de discordance -------------------------------------
oppose <- d$deg_nous & d$deg_auteurs & sign(d$lfc_nous) != sign(d$lfc_auteurs)
disc   <- (d$deg_nous != d$deg_auteurs) | oppose
categ  <- rep("concordant", nrow(d))
# which() : ignore les NA (gènes sans log2FC)
categ[which(disc & pmin(d$baseMean_nous, d$baseMean_auteurs) < 10)] <- "faible expression"
categ[which(disc & categ == "concordant" & abs(d$delta_lfc) < 0.5)] <- "effet de seuil"
categ[which(disc & categ == "concordant")] <- "comptages différents"
categ[which(oppose)] <- "sens opposé"
niveaux <- c("concordant", "effet de seuil", "faible expression",
             "comptages différents", "sens opposé")
d$categorie <- factor(categ, levels = niveaux)

d <- d[order(d$categorie != "concordant", abs(d$delta_lfc), decreasing = TRUE), ]
write.table(d, out("discordance_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("=====================================================================\n")
cat(" Discordances S. aureus : nos résultats vs ceux des auteurs (GEO)\n")
cat("=====================================================================\n\n")
cat("Gènes communs :", nrow(d), "\n")
cat("DEG nous :", sum(d$deg_nous), " | DEG auteurs :", sum(d$deg_auteurs),
    " | communs :", sum(d$deg_nous & d$deg_auteurs), "\n\n")

cat("--- Catégories ---\n")
cat("  effet de seuil       : log2FC proches (écart < 0,5) mais padj de part et d'autre de 0,05\n")
cat("  faible expression    : baseMean < 10, log2FC peu fiable\n")
cat("  comptages différents : écart de log2FC >= 0,5 entre nous et les auteurs\n")
cat("  sens opposé          : DEG chez les deux, mais dans des sens contraires\n\n")
print(table(d$categorie))

cat("\n--- D'où viennent les écarts de log2FC ? ---\n")
cat("Si l'écart vient des comptages (amont), delta_lfc ~ delta_comptages (pente ~ 1).\n")
ok <- is.finite(d$delta_lfc) & is.finite(d$delta_comptages) & d$baseMean_nous >= 10
cat(sprintf("  corrélation delta_lfc / delta_comptages : r = %.3f\n",
            cor(d$delta_lfc[ok], d$delta_comptages[ok])))
cat(sprintf("  pente de la régression                  : %.3f\n",
            coef(lm(delta_lfc ~ delta_comptages, data = d[ok, ]))[2]))

cat("\n--- Chevauchement d'un autre gène sur le même brin (%) ---\n")
print(round(100 * tapply(d$chevauche_meme_brin, d$categorie, mean), 1))

cat("\n--- Gènes les plus discordants ---\n")
top <- d[d$categorie %in% c("sens opposé", "comptages différents"), ]
top <- head(top[order(-(top$categorie == "sens opposé"), -abs(top$delta_lfc)), ], 15)
print(data.frame(gene = top$gene, categorie = top$categorie,
                 lfc_nous = round(top$lfc_nous, 2), lfc_auteurs = round(top$lfc_auteurs, 2),
                 ecart_C = round(top$ecart_controles, 2), ecart_P = round(top$ecart_persisters, 2),
                 chevauche = top$chevauche_meme_brin,
                 produit = substr(top$produit, 1, 40)), row.names = FALSE)

# --- 5. Figures --------------------------------------------------------
couleurs <- c("concordant" = "grey75", "effet de seuil" = "#F1C40F",
              "faible expression" = "#5DADE2", "comptages différents" = "#E67E22",
              "sens opposé" = "#C0392B")
pdf(out("discordance_figures.pdf"), width = 8, height = 7)

# Page 1 : la figure de comparaison, colorée par catégorie, gènes extrêmes nommés
dd <- d[order(d$categorie), ]                       # discordants dessinés au-dessus
plot(dd$lfc_auteurs, dd$lfc_nous, pch = 20, cex = ifelse(dd$categorie == "concordant", 0.5, 0.9),
     col = couleurs[as.character(dd$categorie)], las = 1,
     xlab = "log2 fold change - auteurs (GEO)", ylab = "log2 fold change - nous",
     main = "Gènes discordants entre nos résultats et ceux des auteurs")
abline(0, 1, lty = 2)
lab <- head(top, 10)
text(lab$lfc_auteurs, lab$lfc_nous, sub("SAOUHSC_", "", lab$gene), pos = 4, cex = 0.7)
legend("topleft", bty = "n", pch = 20, col = couleurs,
       legend = paste0(names(couleurs), " (", table(d$categorie)[names(couleurs)], ")"))

# Page 2 : l'écart de log2FC s'explique-t-il par l'écart de comptages ?
plot(d$delta_comptages[ok], d$delta_lfc[ok], pch = 20, cex = 0.7, las = 1,
     col = couleurs[as.character(d$categorie[ok])],
     xlab = "écart de comptages : log2(nous/auteurs) persisters - contrôles",
     ylab = "écart de log2FC : nous - auteurs",
     main = "Les écarts de log2FC viennent-ils des comptages ?")
abline(0, 1, lty = 2)
abline(h = 0, v = 0, col = "grey85")
legend("topleft", bty = "n", pch = 20, col = couleurs, legend = names(couleurs))

# Page 3 : comptages échantillon par échantillon pour les 6 gènes les plus discordants
par(mfrow = c(2, 3), mar = c(4, 4, 4, 1))
for (g in head(top$gene, 6)) {
  m <- rbind(nous = cpm_n[g, ], auteurs = cpm_a[g, ])
  barplot(m, beside = TRUE, las = 1, col = c("grey30", "grey80"), ylab = "CPM",
          main = paste0(g, "\n", substr(d$produit[d$gene == g], 1, 30)), cex.main = 0.85)
  mtext(sprintf("log2FC nous %.1f / auteurs %.1f",
                d$lfc_nous[d$gene == g], d$lfc_auteurs[d$gene == g]), side = 3, cex = 0.6)
}
legend("topright", bty = "n", fill = c("grey30", "grey80"), legend = c("nous", "auteurs"))

# Page 4 : part des gènes qui chevauchent un autre gène, par catégorie
par(mfrow = c(1, 1), mar = c(9, 5, 4, 1))
p <- 100 * tapply(d$chevauche_meme_brin, d$categorie, mean)
barplot(p, las = 2, col = couleurs[names(p)], ylab = "% de gènes",
        main = "Gènes qui chevauchent un autre gène sur le même brin")
invisible(dev.off())

cat("\nFichiers écrits dans", normalizePath(outdir), "\n")
sink()
