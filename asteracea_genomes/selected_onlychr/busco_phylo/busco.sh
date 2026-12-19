for f in GCA_965198775.1.shortid.fasta GCA_965212395.1.shortid.fasta GCA_965217395.1.shortid.fasta GCA_965234795.1.shortid.fasta GCA_965601635.1.shortid.fasta HanXRQr2.0_chromosomes_only.fna LsPKU06.genome.fa
do
    name=${f%.*}
    busco \
        -i ${f} \
        -m genome \
        -l eudicots_odb10 \
        -c 6 \
        -o ${name}_busco \
        > ${name}_busco.log 2>&1
done
