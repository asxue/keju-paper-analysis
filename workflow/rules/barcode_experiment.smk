rule subsample:
    input:
        'workflow/out/half_ctrls/par1_throm/sim_{sim}.csv'
    output:
        expand('workflow/out/barcode_experiment/par1_throm/sim_{{sim}}/barcode_{cutoff}.csv',
                cutoff=cutoffs)
    conda:
        '../../workflow/envs/std.yml'
    params:
        out_root='workflow/out/barcode_experiment/par1_throm/sim_{sim}'
    shell:
        """
        python workflow/scripts/barcode_experiment/subsample.py --df {input} --out_root {params.out_root}
        """

rule subsample_preprocess:
    input:
        data='workflow/out/barcode_experiment/{data}/sim_{sim}/barcode_{cutoff}.csv',
        data_config='config/data/{data}.json'
    output:
        data='workflow/out/barcode_experiment/processed/{data}/sim_{sim}/stan/m{group_size}_barcode_{cutoff}_data.json',
        df='workflow/out/barcode_experiment/processed/{data}/sim_{sim}/stan/m{group_size}_barcode_{cutoff}_df.csv',
        effects='workflow/out/barcode_experiment/processed/{data}/sim_{sim}/stan/m{group_size}_barcode_{cutoff}_effects.csv',
        correction_factors='workflow/out/barcode_experiment/processed/{data}/sim_{sim}/stan/m{group_size}_barcode_{cutoff}_correction_factors.csv',
        effect_to_motif='workflow/out/barcode_experiment/processed/{data}/sim_{sim}/stan/m{group_size}_barcode_{cutoff}_effect_to_motif.csv'
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/process.py --data {input.data} --config {input.data_config} \
            --out_json {output.data} --group_size {wildcards.group_size} --out_data {output.df}  \
            --effects {output.effects} --correction_factors {output.correction_factors} \
            --effect_to_motif {output.effect_to_motif}
        """     

rule subsample_stanfit:
    input:
        processed='workflow/out/barcode_experiment/processed/{data}/sim_{sim}/stan/m{group_size}_barcode_{cutoff}_data.json',
        model=lambda wc: model_dict[wc.model]
    output:
        out='workflow/out/barcode_experiment/fit/{data}/sim_{sim}/m{group_size}/{model}_barcode_{cutoff}.csv',
        out_draws='workflow/out/barcode_experiment/fit/{data}/sim_{sim}/m{group_size}/{model}_barcode_{cutoff}_draws.csv',
        out_object='workflow/out/barcode_experiment/fit/{data}/sim_{sim}/m{group_size}/{model}_barcode_{cutoff}.rds'
    log:
        log='workflow/logs/barcode_experiment/{model}/sim_{sim}_barcode_{cutoff}_m{group_size}_{data}.log',
    benchmark:
        'workflow/benchmark/barcode_experiment/{data}_barcode_{cutoff}_sim_{sim}_{group_size}_{model}_stanfit.txt'
    conda:
        '../../workflow/envs/cmdstanr.yml'
    shell:
        """
        Rscript workflow/scripts/cmdstanr.R --input {input.processed} --model {input.model} \
            --out {output.out} --save_draws --out_draws {output.out_draws} --save_object --out_object {output.out_object} &> {log.log} 
        """
