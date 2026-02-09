rule stanfit:
    input:
        processed='workflow/out/processed/{data}/stan/m{group_size}_data.json',
        model=lambda wc: model_dict[wc.model]
    output:
        out='workflow/out/fit/{data}/m{group_size}/{model}.csv',
        out_draws='workflow/out/fit/{data}/m{group_size}/{model}_draws.csv',
        out_object='workflow/out/fit/{data}/m{group_size}/{model}.rds'
    log:
        log='workflow/logs/{model}/m{group_size}_{data}.log',
    benchmark:
        'workflow/benchmark/{data}_{group_size}_{model}_stanfit.txt'
    conda:
        '../../workflow/envs/cmdstanr.yml'
    shell:
        """
        Rscript workflow/scripts/cmdstanr.R --input {input.processed} --model {input.model} \
            --out {output.out} --save_draws --out_draws {output.out_draws} --save_object --out_object {output.out_object} &> {log.log} 
        """

        
rule mpranalyze_labeled:
    input:
        dna='workflow/out/processed/{data}/mpranalyze/dna.csv',
        rna='workflow/out/processed/{data}/mpranalyze/rna.csv',
        dna_ano='workflow/out/processed/{data}/mpranalyze/dna_ano.csv',
        rna_ano='workflow/out/processed/{data}/mpranalyze/rna_ano.csv',
        controls='workflow/out/processed/{data}/mpranalyze/controls.csv',
        config='config/data/{data}.json'
    output:
        labeled='workflow/out/fit/{data}/mpranalyze_controls_labeled.rds',
        # unlabeled='workflow/out/fit/{data}/mpranalyze_controls_unlabeled.rds',
    log:
        log1='workflow/logs/mpranalyze/{data}_labeled.out',
        # log2='workflow/logs/mpranalyze/{data}_unlabeled.out',
    benchmark:
        'workflow/benchmark/{data}_mpranalyze_labeled.txt'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/run_mpranalyze.R \
            --dna {input.dna} --rna {input.rna} \
            --dna_ano {input.dna_ano} --rna_ano {input.rna_ano} \
            --out {output.labeled} --controls {input.controls} \
            --config {input.config} --label_controls &> {log.log1}
        """

rule mpranalyze_unlabeled:
    input:
        dna='workflow/out/processed/{data}/mpranalyze/dna.csv',
        rna='workflow/out/processed/{data}/mpranalyze/rna.csv',
        dna_ano='workflow/out/processed/{data}/mpranalyze/dna_ano.csv',
        rna_ano='workflow/out/processed/{data}/mpranalyze/rna_ano.csv',
        controls='workflow/out/processed/{data}/mpranalyze/controls.csv',
        config='config/data/{data}.json'
    output:
        # labeled='workflow/out/fit/{data}/mpranalyze_controls_unlabeled.rds',
        unlabeled='workflow/out/fit/{data}/mpranalyze_controls_unlabeled.rds',
    log:
        # log1='workflow/logs/mpranalyze/{data}_unlabeled.out',
        log2='workflow/logs/mpranalyze/{data}_unlabeled.out',
    benchmark:
        'workflow/benchmark/{data}_mpranalyze_unlabeled.txt'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO
            
        Rscript workflow/scripts/run_mpranalyze.R \
            --dna {input.dna} --rna {input.rna} \
            --dna_ano {input.dna_ano} --rna_ano {input.rna_ano} \
            --out {output.unlabeled} --controls {input.controls} \
            --config {input.config} &> {log.log2}
        """

rule postprocess_mpranalyze:
    input:
        'workflow/out/fit/{data}/mpranalyze_controls_{label_status}.rds'
    output:
        lrt='workflow/out/fit/{data}/{label_status}_lrt.csv',
        disp='workflow/out/fit/{data}/{label_status}_disp.csv',
        alpha='workflow/out/fit/{data}/{label_status}_alpha.csv'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO
        
        Rscript workflow/scripts/postprocess_mpranalyze.R  --fit {input} \
            --lrt {output.lrt} --disp {output.disp} --alpha {output.alpha}
        """

rule bcalm:
    input:
        df='workflow/out/processed/{data}/bcalm/df.csv',
        datamap='workflow/out/processed/{data}/bcalm/map.csv',
    output:
        'workflow/out/fit/{data}/bcalm.csv'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/bcalm.R --df {input.df} --datamap {input.datamap} \
            --out {output}
        """