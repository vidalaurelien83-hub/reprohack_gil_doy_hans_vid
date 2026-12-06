#!/bin/bash
# =====================================================================
# collecte_vm.sh - Rassemble sur la VM tout ce qu'il faut pour le rapport
#                  (résultats, logs, temps d'exécution) dans une seule archive
#
# Usage (sur la VM, à la racine du dépôt) :
#   bash collecte_vm.sh
# Puis, sur le PC (dans le dossier du dépôt) :
#   scp ubuntu@<IP-DE-LA-VM>:~/collecte_vm.tar.gz .
#   tar xzf collecte_vm.tar.gz      (crée le dossier collecte_vm/)
#
# Le script ne relance aucune analyse lourde : il copie les fichiers déjà
# produits. Seule exception : discordance.R (S. aureus), qui prend quelques
# secondes dans le conteneur DESeq2.
# =====================================================================
set -uo pipefail     # pas de -e : un fichier manquant ne doit pas tout arrêter

RACINE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HOME/collecte_vm"
rm -rf "$OUT"
mkdir -p "$OUT"

# Copie sans erreur bloquante, et note ce qui manque
copier() {   # copier <source(s)...> <dossier destination>
    local dest="${@: -1}"
    mkdir -p "$dest"
    for f in "${@:1:$#-1}"; do
        if [ -e "$f" ]; then cp -r "$f" "$dest/"; else echo "MANQUANT : $f" | tee -a "$OUT/manquants.txt"; fi
    done
}

# Temps d'exécution et ressources de chaque tâche, pour tous les runs Nextflow
logs_nextflow() {   # logs_nextflow <dossier projet> <dossier destination>
    local projet="$1" dest="$2"
    mkdir -p "$dest"
    ( cd "$projet" || exit
      export NXF_VER=25.04.8
      nextflow log > "$dest/nextflow_runs.txt" 2>&1
      # une ligne par tâche du dernier run complet
      nextflow log last -f name,status,duration,realtime,peak_rss,cpus,%cpu,submit,complete \
          > "$dest/nextflow_taches_dernier_run.tsv" 2>&1
      # tous les runs, au cas où le dernier ne contienne que des tâches en cache
      for run in $(nextflow log -q 2>/dev/null); do
          nextflow log "$run" -f name,status,duration,realtime,peak_rss,cpus \
              > "$dest/nextflow_taches_$run.tsv" 2>/dev/null
      done
      cp .nextflow.log* "$dest/" 2>/dev/null
      cp -- *report*.html *timeline*.html "$dest/" 2>/dev/null
      du -sh data work results* > "$dest/volumes_disque.txt" 2>/dev/null
    )
}

# ---------------------------------------------------------------------
# 1. Staphylococcus aureus
# ---------------------------------------------------------------------
SA="$RACINE/Staphylococcus_aureus"
D="$OUT/Staphylococcus_aureus"
echo "=== S. aureus"
copier "$SA/results/deseq2" "$SA/results/comparison" "$D"
copier "$SA/results/counts/counts.txt.summary" "$D/counts"
copier "$SA"/results/bam/*.bowtie.log "$D/bowtie"
# nombre de lectures avant / après Cutadapt
mkdir -p "$D/lectures"
for fq in "$SA"/data/fastq/*.fastq.gz "$SA"/results/trimmed/*.fastq.gz; do
    [ -e "$fq" ] || continue
    printf "%s\t%s\n" "$(basename "$fq")" "$(( $(zcat "$fq" | wc -l) / 4 ))"
done > "$D/lectures/nombre_lectures.tsv"
logs_nextflow "$SA" "$D/execution"

# Analyse des discordances avec les auteurs (Interpretability/discordance.R)
if [ -f "$SA/images/deseq2_1.16.1.sif" ] && [ -f "$SA/results/counts/counts.txt" ]; then
    ( cd "$SA" && apptainer exec images/deseq2_1.16.1.sif Rscript Interpretability/discordance.R \
        results/deseq2/deseq2_results.tsv results/counts/counts.txt samples.csv \
        reference/GSE139659_IPvsctrl.complete.xls.gz "$D/discordance" > /dev/null 2>&1 ) \
        || echo "ÉCHEC : discordance.R" | tee -a "$OUT/manquants.txt"
fi

# ---------------------------------------------------------------------
# 2. Souris (Toxoplasma gondii)
# ---------------------------------------------------------------------
MO="$RACINE/Transcriptomic_Profiling_of_Mouse"
D="$OUT/Transcriptomic_Profiling_of_Mouse"
echo "=== Souris"
# taux de mapping Salmon : fichiers restés dans work/
mkdir -p "$D/salmon"
for meta in "$MO"/work/*/*/*_quant/aux_info/meta_info.json; do
    [ -e "$meta" ] || continue
    ech=$(basename "$(dirname "$(dirname "$meta")")" _quant)
    tache=$(basename "$(dirname "$(dirname "$(dirname "$meta")")")")
    mkdir -p "$D/salmon/${ech}_${tache}"
    cp "$meta" "$D/salmon/${ech}_${tache}/"
    cp "$(dirname "$(dirname "$meta")")/lib_format_counts.json" "$D/salmon/${ech}_${tache}/" 2>/dev/null
    cp "$(dirname "$(dirname "$meta")")/logs/salmon_quant.log" "$D/salmon/${ech}_${tache}/" 2>/dev/null
done
# résumé : échantillon, lectures, taux de mapping, type de librairie
for d in "$D"/salmon/*/; do
    [ -f "$d/meta_info.json" ] || continue
    python3 - "$d" <<'EOF' 2>/dev/null
import json, sys, os
d = sys.argv[1]
m = json.load(open(os.path.join(d, "meta_info.json")))
lib = ""
f = os.path.join(d, "lib_format_counts.json")
if os.path.exists(f):
    lib = json.load(open(f)).get("expected_format", "")
print("\t".join([os.path.basename(d.rstrip("/")), str(m.get("num_processed")),
                 str(m.get("percent_mapped")), lib]))
EOF
done > "$D/salmon/resume_mapping.tsv"
logs_nextflow "$MO" "$D/execution"

# ---------------------------------------------------------------------
# 3. Environnement de la VM
# ---------------------------------------------------------------------
{
    echo "date : $(date -Iseconds)"
    uname -a
    grep -m1 "model name" /proc/cpuinfo
    echo "coeurs : $(nproc)"
    free -h | head -2
    df -h "$HOME" | tail -1
    apptainer --version
    java -version 2>&1 | head -1
    (cd "$SA" && NXF_VER=25.04.8 nextflow -version 2>/dev/null | grep -i version)
    (cd "$RACINE" && git log -1 --format="commit : %h %s")
} > "$OUT/environnement.txt" 2>&1

cd "$HOME" && tar czf collecte_vm.tar.gz collecte_vm
echo
echo "Archive prête : $HOME/collecte_vm.tar.gz ($(du -h collecte_vm.tar.gz | cut -f1))"
[ -f "$OUT/manquants.txt" ] && echo "Fichiers manquants : voir collecte_vm/manquants.txt"
echo "Sur le PC : scp ubuntu@<IP-DE-LA-VM>:~/collecte_vm.tar.gz ."
