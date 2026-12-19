#!/bin/bash
# Edit distance a coppie tra i domini RT dei LINE, cromosoma per cromosoma
# Da lanciare dentro /home/tello/centromere con l'ambiente conda dante attivo

# prefissi usati nei nomi dei file: Han = girasole, Ls = lattuga
prefixes=(Han Ls)
# GFF3 di DANTE dei due genomi, nello stesso ordine dei prefissi
gffs=(gff/HanXRQr2.0_chromosomes_only.dante.gff3 gff/LsPKU06.dante.gff3)
# FASTA dei due genomi, nello stesso ordine dei prefissi
fastas=(genomes/HanXRQr2.0_chromosomes_only.fasta genomes/LsPKU06.genome.fasta)

# crea le cartelle per i file intermedi (tmp) e per i risultati (rt_line)
mkdir -p tmp rt_line

# carica la configurazione di conda (serve per usare conda activate dentro uno script)
source /home/tello/miniforge3/etc/profile.d/conda.sh
# attiva l'ambiente con DANTE, seqkit, bedtools ed EMBOSS
conda activate dante

# ciclo sui due genomi: k=0 girasole, k=1 lattuga
for k in "${!prefixes[@]}"
do
    # prefisso del genoma corrente
    p=${prefixes[$k]}
    # GFF3 del genoma corrente
    gff=${gffs[$k]}
    # FASTA del genoma corrente
    fa=${fastas[$k]}
    # scrive nel log quale genoma sta processando
    echo "=== ${p} ==="

    # 1. toglie le righe di commento aggiunte da DANTE 0.2.12 che fanno fallire lo script di filtro
    grep -v -e "^##-" -e "^##DANTE" -e "^##PROTEIN" -e "^##REXdb" ${gff} > tmp/${p}.dante.clean.gff3

    # 2. filtro DANTE: solo domini RT di LINE, con le soglie di qualità di default
    dante_gff_output_filtering.py -dg tmp/${p}.dante.clean.gff3 -sd RT -el "Class_I|LINE" -ouf tmp/${p}.LINE_RT.gff3 -dps tmp/${p}.LINE_RT.prot.fa
    # cancella il GFF3 pulito e le sequenze proteiche, che non servono più
    rm tmp/${p}.dante.clean.gff3 tmp/${p}.LINE_RT.prot.fa

    # 3. toglie l'intestazione e ordina per cromosoma e inizio: RT1 = inizio più basso sul cromosoma
    grep -v "^#" tmp/${p}.LINE_RT.gff3 | sort -k1,1 -k4,4n > rt_line/${p}.LINE_RT.sorted.gff3
    # cancella il GFF3 filtrato non ordinato
    rm tmp/${p}.LINE_RT.gff3

    # 4. estrae le sequenze degli RT dal genoma; -s fa il reverse complement di quelli sul filamento -
    bedtools getfasta -fi ${fa} -bed rt_line/${p}.LINE_RT.sorted.gff3 -s -fo tmp/${p}.LINE_RT.fa

    # 5. porta tutto in maiuscolo: il genoma è soft-masked e il minuscolo falserebbe gli allineamenti
    seqkit seq -u tmp/${p}.LINE_RT.fa > rt_line/${p}.LINE_RT.upper.fa
    # cancella il FASTA con le minuscole
    rm tmp/${p}.LINE_RT.fa

    # 6. calcola la lunghezza mediana degli RT (colonna Q2 di seqkit stats in formato tabella)
    q2=$(seqkit stats -a -T rt_line/${p}.LINE_RT.upper.fa | tail -n 1 | cut -f10 | cut -d "." -f1)
    # lunghezza minima accettata: mediana - 5%
    min_len=$((q2 * 95 / 100))
    # lunghezza massima accettata: mediana + 5%
    max_len=$((q2 * 105 / 100))
    # scrive nel log mediana e intervallo usato
    echo "${p}: median ${q2} bp, keeping ${min_len}-${max_len} bp"
    # tiene solo gli RT di lunghezza compresa nell'intervallo (-g ignora eventuali gap)
    seqkit seq -g -m ${min_len} -M ${max_len} rt_line/${p}.LINE_RT.upper.fa > rt_line/${p}.LINE_RT.len_filt.fa
    # scrive nel log quanti RT c'erano prima e quanti dopo il filtro
    echo "${p}: $(grep -c ">" rt_line/${p}.LINE_RT.upper.fa) RT before, $(grep -c ">" rt_line/${p}.LINE_RT.len_filt.fa) after length filter"

    # 7. cartella per i file intermedi degli allineamenti di questo genoma
    d=tmp/needle_${p}
    # crea la cartella
    mkdir -p ${d}
    # lista dei cromosomi, presa dalle intestazioni (la parte prima dei due punti), nell'ordine del file
    grep ">" rt_line/${p}.LINE_RT.len_filt.fa | sed 's/>//' | cut -d ":" -f1 | uniq > ${d}/chroms.txt

    # ciclo sui cromosomi
    for c in $(cat ${d}/chroms.txt)
    do
        # prende solo gli RT di questo cromosoma
        seqkit grep -r -p "^${c}:" rt_line/${p}.LINE_RT.len_filt.fa > ${d}/${c}.fa
        # tabella di corrispondenza RTn -> coordinate originali e strand
        grep ">" ${d}/${c}.fa | sed 's/>//' | nl -w1 | sed 's/^/RT/' > rt_line/${p}.${c}.map.tsv
        # rinomina le sequenze RT1..RTn nell'ordine genomico (EMBOSS taglierebbe i nomi con i due punti)
        seqkit replace -p '.+' -r 'RT{nr}' ${d}/${c}.fa > ${d}/${c}.RT.fa
        # cancella il FASTA con i nomi originali
        rm ${d}/${c}.fa
        # numero di RT sul cromosoma
        n=$(grep -c ">" ${d}/${c}.RT.fa)

        # se ci sono meno di 2 RT non ci sono coppie da confrontare
        if [ ${n} -lt 2 ]
        then
            # lo scrive nel log
            echo "${p} ${c}: ${n} RT, skipped"
            # cancella il FASTA del cromosoma
            rm ${d}/${c}.RT.fa
            # passa al cromosoma successivo
            continue
        fi

        # ciclo su RTi: ogni RT confrontato solo con quelli che vengono dopo (i < j), ogni coppia una volta sola
        for i in $(seq 1 $((n - 1)))
        do
            # primo set: solo RTi
            seqkit range -r ${i}:${i} ${d}/${c}.RT.fa > ${d}/a.fa
            # secondo set: da RT(i+1) a RTn
            seqkit range -r $((i + 1)):${n} ${d}/${c}.RT.fa > ${d}/b.fa
            # allineamento globale Needleman-Wunsch di RTi contro tutti quelli del secondo set
            needleall -asequence ${d}/a.fa -bsequence ${d}/b.fa -gapopen 10 -gapextend 0.5 -aformat3 pair -outfile ${d}/${c}.RT${i}.needle -auto
        done
        # cancella i due set e il FASTA del cromosoma
        rm ${d}/a.fa ${d}/b.fa ${d}/${c}.RT.fa

        # unisce gli output di needleall del cromosoma in un unico file
        cat ${d}/${c}.RT*.needle > ${d}/${c}.all.needle
        # cancella gli output singoli
        rm ${d}/${c}.RT*.needle

        # estrae per ogni coppia: RT_a, RT_b, lunghezza dell'allineamento, posizioni identiche; una coppia per riga
        grep -e "^# 1:" -e "^# 2:" -e "^# Length:" -e "^# Identity:" ${d}/${c}.all.needle | sed 's/^# [^:]*: *//' | cut -d "/" -f1 | paste - - - - > ${d}/${c}.pairs.tsv
        # cancella l'output completo di needleall
        rm ${d}/${c}.all.needle

        # aggiunge edit distance (lunghezza - identiche) e edit distance normalizzata sulla lunghezza dell'allineamento
        awk -v OFS='\t' '{print $1, $2, $3, $4, $3 - $4, ($3 - $4) / $3}' ${d}/${c}.pairs.tsv > ${d}/${c}.ed.tsv
        # cancella la tabella senza distanze
        rm ${d}/${c}.pairs.tsv

        # ordina in ordine numerico per RT_a e poi RT_b (RT2 prima di RT10)
        sort -V -k1,1 -k2,2 ${d}/${c}.ed.tsv > ${d}/${c}.ed.sorted.tsv
        # cancella la tabella non ordinata
        rm ${d}/${c}.ed.tsv

        # scrive l'intestazione della tabella finale
        echo -e "chrom\tRT_a\tRT_b\taln_len\tidentical\tedit_dist\tnorm_edit_dist" > rt_line/${p}.${c}.editdist.tsv
        # aggiunge il nome del cromosoma come prima colonna e accoda le righe alla tabella finale
        sed "s/^/${c}\t/" ${d}/${c}.ed.sorted.tsv >> rt_line/${p}.${c}.editdist.tsv
        # cancella la tabella ordinata intermedia
        rm ${d}/${c}.ed.sorted.tsv

        # scrive nel log le coppie ottenute e quelle attese n*(n-1)/2: devono coincidere
        echo "${p} ${c}: $(($(wc -l < rt_line/${p}.${c}.editdist.tsv) - 1)) pairs (expected $((n * (n - 1) / 2)))"
    done
done
