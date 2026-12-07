# Test : comptage non orienté (featureCounts `-s 0`)

Test fait le 7/12/2026 pour comprendre les discordances avec les auteurs
(`results/discordance/`). Ce n'est **pas** le résultat du pipeline : le
pipeline compte avec `-s 1` (librairie orientée), comme indiqué dans l'article.

## Question

Les comptages publiés par les auteurs sur GEO (`reference/GSE139659_IPvsctrl.complete.xls.gz`)
ont-ils été obtenus sans tenir compte du brin, contrairement à ce que dit l'article ?

## Ce qui a été fait (sur la VM)

1. Recomptage des 6 BAM du run `-q 30` (`results/bam/`) avec featureCounts 1.4.6-p3
   (image `subread_1.4.6-p3.sif`), mêmes options que le pipeline sauf le brin :

   ```bash
   featureCounts -s 0 -t gene -g ID -F GTF -T 4 -a data/reference/reference.gff \
       -o counts_s0.txt results/bam/SRR1037972{1..6}.bam    # non orienté
   featureCounts -s 2 ...                                    # orienté inverse
   ```

2. DESeq2 relancé sur `counts_s0.txt` avec le script du pipeline (`bin/deseq2.R`,
   image `deseq2_1.16.1.sif`), puis comparaison aux auteurs (`bin/compare_reference.R`).

## Fichiers

| Fichier | Contenu |
|---|---|
| `comptages/counts_s0.txt` | comptages non orientés (`-s 0`) |
| `comptages/counts_s2.txt` | comptages orientés inverse (`-s 2`) |
| `deseq2/deseq2_results.tsv` | résultats DESeq2 sur `counts_s0.txt` |
| `deseq2/MA_plot_all.pdf` | MA-plot correspondant |
| `deseq2/comparison_log2FC.pdf` | nos log2FC (`-s 0`) vs ceux des auteurs |
| `deseq2/comparison_discordant.tsv` | gènes DEG d'un seul côté |
| `fig3c/MA_plot_translation.pdf` | Fig. 3C refaite sur les résultats `-s 0` |
| `fig3c/translation_genes.tsv`, `fig3c_summary.txt` | gènes de la traduction et bilan |
| `discordance/discordance_figures.pdf` | figures de `discordance.R` sur les résultats `-s 0` |
| `discordance/discordance_genes.tsv`, `discordance_resume.txt` | catégories gène par gène et bilan |
| `annotation/` | KEGG (`sao00001`) et AureoWiki copiés depuis la VM (téléchargés par le run du 6/12) |

Fig. 3C et discordances lancées sur le PC (R de base) :

```bash
cd Interpretability/test_comptage_non_oriente/fig3c
Rscript ../../../bin/ma_translation.R ../deseq2/deseq2_results.tsv \
    ../annotation/kegg_sao00001.keg ../annotation/aureowiki_NCTC8325.tsv
cd ../../..      # retour dans Staphylococcus_aureus/
Rscript Interpretability/discordance.R Interpretability/test_comptage_non_oriente/deseq2/deseq2_results.tsv \
    Interpretability/test_comptage_non_oriente/comptages/counts_s0.txt samples.csv \
    reference/GSE139659_IPvsctrl.complete.xls.gz Interpretability/test_comptage_non_oriente/discordance
```

## Résultats

Comptages : gènes dont les 6 comptages sont à ±1 % de ceux des auteurs (sur 2 967)

| featureCounts | gènes à ±1 % | corrélation (log) |
|---|---|---|
| `-s 1` (pipeline) | 570 | 0,958 |
| **`-s 0`** | **2 783** | **0,982** |
| `-s 2` | 234 | 0,604 (quasi rien n'est compté) |

DESeq2 (padj < 0,05)

| | `-s 1` (pipeline) | **`-s 0`** | auteurs (GEO) |
|---|---|---|---|
| DEG | 1 482 | **1 462** | 1 479 |
| DEG communs avec les auteurs | 1 349 | **1 446** | — |
| dont sens opposé | 12 | **0** | — |
| DEG seulement chez nous / chez les auteurs | 133 / 130 | **16 / 33** | — |
| corrélation des log2FC | 0,921 | **0,992** | — |

Discordances avec les auteurs (`discordance.R`)

| Catégorie | `-s 1` (pipeline) | **`-s 0`** |
|---|---|---|
| concordant | 2 692 | **2 918** |
| effet de seuil | 141 | **33** |
| faible expression | 47 | **13** |
| comptages différents | 75 | **3** (SAOUHSC_T0008, R00016 : gènes d'ARN ; 00545) |
| sens opposé | 12 | **0** |

Fig. 3C (gènes de la traduction, KEGG du 6/12)

| | `-s 1` (pipeline) | **`-s 0`** |
|---|---|---|
| gènes / significatifs | 256 / 107 | **250 / 97** |
| log2FC infA, infB, infC, tsf, frr, pth | 1,00 ; 0,99 ; 1,68 ; 2,40 ; 0,98 ; −1,64 | 0,91 ; 0,90 ; 1,58 ; 2,30 ; 0,89 ; −1,56 |
| aaRS sous-exprimées | 19 / 20 | 19 / 20 |

La Fig. 3C ne change presque pas : les gènes de la traduction sont bien exprimés
sur leur brin, l'antisens y pèse peu. Les conclusions biologiques de l'article
tiennent avec les deux comptages.

## Conclusion

Les comptages déposés sur GEO correspondent à un comptage **non orienté** (`-s 0`),
alors que l'article indique `-s 1`. Les 12 gènes de sens opposé sont de petits gènes
situés en face d'une forte transcription antisens : comptés sans le brin, ils
reçoivent ces lectures antisens. Le pipeline garde `-s 1`, qui est le bon choix pour
une librairie TruSeq Stranded (et `-s 2` ne compte presque rien).
