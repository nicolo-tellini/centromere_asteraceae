for g in GCA_965198775.1 GCA_965212395.1 GCA_965217395.1 GCA_965234795.1 GCA_965601635.1
do
    apptainer exec --cleanenv -B $PWD tidecluster_1.22.1.sif \
        TideCluster.py run_all \
        -f ${g}.shortid.fasta \
        -pr ${g}_tc \
        -c 6 \
        > ${g}_tc.log 2>&1
done
