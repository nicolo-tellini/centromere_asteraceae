grep "C:" */short_summary*.txt

# 2. Collect BUSCO runs
mkdir BUSCO_results
mv *_busco BUSCO_results/

# 3. BUSCO_phylogenomics
conda activate BUSCO_phylogenomics

count_buscos.py -i BUSCO_results

BUSCO_phylogenomics.py -i BUSCO_results -o busco_phylo -t 6 --supermatrix_only -psc 85 --random_seed 42

# 4. IQ-TREE (check file name with: ls busco_phylo/supermatrix)
conda activate iqtree

iqtree2 -s busco_phylo/supermatrix/SUPERMATRIX.fasta -m LG+G -T 6 --prefix asteraceae_busco
