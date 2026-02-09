rule process_half_ctrls:
    input:
        'workflow/out/processed/{data}.csv'
    output:
        expand('workflow/out/half_ctrls/{{data}}/sim_{i}.csv', i=range(config['n_rep']))
    params:
        n_sims=config['n_rep'],
        output_root='workflow/out/half_ctrls'
    shell:
        """
        python workflow/scripts/processing/half_ctrls.py --data {input} --name {wildcards.data} \
            --output_root {params.output_root} --n_sims {params.n_sims}
        """

rule process_stan_half_ctrls:
    input:
        data='workflow/out/half_ctrls/{data}/sim_{i}.csv',
        data_config='config/data/{data}.json'
    output:
        data='workflow/out/half_ctrls/{data}/stan/m{group_size}_data_{i}.json',
        df='workflow/out/half_ctrls/{data}/stan/m{group_size}_df_{i}.csv',
        effects='workflow/out/half_ctrls/{data}/stan/m{group_size}_effects_{i}.csv',
        effect_to_motif='workflow/out/half_ctrls/{data}/stan/m{group_size}_effect_to_motif_{i}.csv',
        correction_factors='workflow/out/half_ctrls/{data}/stan/m{group_size}_correction_factors_{i}.csv',
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/process.py --data {input.data} --config {input.data_config} --out_json {output.data} \
            --group_size {wildcards.group_size} --out_data {output.df} --effect_to_motif {output.effect_to_motif} \
            --effects {output.effects} --correction_factors {output.correction_factors}
        """

rule process_ik17_stan_half_ctrls:
    input:
        'workflow/out/half_ctrls/inoue_kircher_2017_{assay}/sim_{i}.csv'
    output:
        'workflow/out/half_ctrls/inoue_kircher_2017_{assay}/stan/m{group_size}_data_{i}.json'
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/process_inoue_kircher_2017.py --df {input} --out {output} --group_size {wildcards.group_size}
        """

rule process_mpranalyze_half_ctrls:
    input:
        data='workflow/out/half_ctrls/{data}/sim_{i}.csv',
        data_config='config/data/{data}.json'
    output:
        dna='workflow/out/half_ctrls/{data}/mpranalyze/dna_{i}.csv',
        rna='workflow/out/half_ctrls/{data}/mpranalyze/rna_{i}.csv',
        dna_ano='workflow/out/half_ctrls/{data}/mpranalyze/dna_ano_{i}.csv',
        rna_ano='workflow/out/half_ctrls/{data}/mpranalyze/rna_ano_{i}.csv',
        controls='workflow/out/half_ctrls/{data}/mpranalyze/controls_{i}.csv'
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/preprocess_mpranalyze.py --data {input.data} --dna {output.dna} \
            --rna {output.rna} --dna_ano {output.dna_ano} --rna_ano {output.rna_ano} \
            --controls {output.controls} --config {input.data_config}
        """


rule stanfit_half_ctrls:
    input:
        processed='workflow/out/half_ctrls/{data}/stan/m{group_size}_data_{i}.json',
        model=lambda wc: model_dict[wc.model]
    output:
        out='workflow/out/half_ctrls/{data}/fits/sim_{i}_m{group_size}_stan_{model}.csv',
        # out_draws='workflow/out/half_ctrls/{data}/fits/sim_{i}_m{group_size}_stan_{model}_draws.csv'
    log:
        log='workflow/logs/half_ctrls/{model}/sim_{i}_m{group_size}_{data}.log',
    benchmark:
        'workflow/benchmark/half_ctrls/{data}_m{group_size}_{model}_{i}_stanfit.txt'
    conda:
        '../../workflow/envs/cmdstanr.yml'
    shell:
        """
        Rscript workflow/scripts/cmdstanr.R --input {input.processed} --model {input.model} \
            --out {output.out} &> {log.log}
        """

rule mpranalyze_half_ctrls:
    input:
        dna='workflow/out/half_ctrls/{data}/mpranalyze/dna_{i}.csv',
        rna='workflow/out/half_ctrls/{data}/mpranalyze/rna_{i}.csv',
        dna_ano='workflow/out/half_ctrls/{data}/mpranalyze/dna_ano_{i}.csv',
        rna_ano='workflow/out/half_ctrls/{data}/mpranalyze/rna_ano_{i}.csv',
        controls='workflow/out/half_ctrls/{data}/mpranalyze/controls_{i}.csv',
        config='config/data/{data}.json'
    output:
        labeled='workflow/out/half_ctrls/{data}/fits/mpranalyze_controls_sim_{i}_labeled.rds',
        # unlabeled='workflow/out/half_ctrls/{data}/fits/mpranalyze_controls_sim_{i}_unlabeled.rds'
    benchmark:
        'workflow/benchmark/half_ctrls/{data}_mpranalyze_{i}_stanfit.txt'
    log:
        log='workflow/logs/mpranalyze/half_ctrls/{data}_{i}_labeled.out'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/run_mpranalyze.R \
            --dna {input.dna} --rna {input.rna} --config {input.config} \
            --dna_ano {input.dna_ano} --rna_ano {input.rna_ano} \
            --out {output.labeled} --controls {input.controls} --label_controls &> {log.log}
        """

rule mpranalyze_half_ctrls_unlabeled:
    input:
        dna='workflow/out/half_ctrls/{data}/mpranalyze/dna_{i}.csv',
        rna='workflow/out/half_ctrls/{data}/mpranalyze/rna_{i}.csv',
        dna_ano='workflow/out/half_ctrls/{data}/mpranalyze/dna_ano_{i}.csv',
        rna_ano='workflow/out/half_ctrls/{data}/mpranalyze/rna_ano_{i}.csv',
        controls='workflow/out/half_ctrls/{data}/mpranalyze/controls_{i}.csv',
        config='config/data/{data}.json'
    output:
        unlabeled='workflow/out/half_ctrls/{data}/fits/mpranalyze_controls_sim_{i}_unlabeled.rds',
    log:
        log='workflow/logs/mpranalyze/half_ctrls/{data}_{i}_unlabeled.out'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/run_mpranalyze.R \
            --dna {input.dna} --rna {input.rna} --config {input.config} \
            --dna_ano {input.dna_ano} --rna_ano {input.rna_ano} \
            --out {output.unlabeled} --controls {input.controls} &> {log.log}
        """

rule postprocess_mpranalyze_half_ctrls:
    input:
        'workflow/out/half_ctrls/{data}/fits/mpranalyze_controls_{label_status}.rds'
    output:
        lrt='workflow/out/half_ctrls/{data}/fits/{label_status}_lrt.csv',
        disp='workflow/out/half_ctrls/{data}/fits/{label_status}_disp.csv',
        alpha='workflow/out/half_ctrls/{data}/fits/{label_status}_alpha.csv'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/postprocess_mpranalyze.R  --fit {input} \
            --lrt {output.lrt} --disp {output.disp} --alpha {output.alpha}
        """

rule preprocess_bcalm_half_ctrls:
    input:
        data='workflow/out/half_ctrls/{data}/sim_{i}.csv',
        data_config='config/data/{data}.json'
    output:
        df='workflow/out/half_ctrls/{data}/bcalm/df_{i}.csv',
        datamap='workflow/out/half_ctrls/{data}/bcalm/map_{i}.csv',
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/preprocess_bcalm.py --df {input.data} --config {input.data_config} \
            --out_df {output.df} --out_map {output.datamap}
        """

rule bcalm_half_ctrls:
    input:
        df='workflow/out/half_ctrls/{data}/bcalm/df_{i}.csv',
        datamap='workflow/out/half_ctrls/{data}/bcalm/map_{i}.csv',
    output:
        'workflow/out/half_ctrls/{data}/fits/bcalm_{i}.csv'
    conda:
        '../../workflow/envs/bcalm.yml'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/bcalm.R --df {input.df} --datamap {input.datamap} \
            --out {output}
        """