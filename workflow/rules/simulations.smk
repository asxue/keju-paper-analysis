rule mean_enhancer_preprocess:
    input:
        df='workflow/out/processed/{data}/stan/{grouping}_df.csv',
        data='workflow/out/processed/{data}/stan/{grouping}_data.json'
    output:
        df='workflow/out/simulations/data/{data}/stan/{grouping}_df.csv',
        data='workflow/out/simulations/data/{data}/stan/{grouping}_data.json',
        dna='workflow/out/simulations/data/{data}/stan/{grouping}_dna.csv'
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/process_simulations.py --df {input.df} --data {input.data} \
            --out_df {output.df} --out_data {output.data} --out_dna {output.dna}
        """

rule mean_enhancer_fit:
    input:
        processed='workflow/out/simulations/data/{data}/stan/m{group_size}_data.json',
        model=lambda wc: model_dict[mean_enhancer_model_map[wc.data]]
    output:
        out='workflow/out/simulations/original_fit/{data}/m{group_size}/mean_enhancer_no_motif.csv',
        out_draws='workflow/out/simulations/original_fit/{data}/m{group_size}/mean_enhancer_no_motif_draws.csv'
    log:
        log='workflow/logs/mean_enhancer_no_motif/m{group_size}_{data}.log',
    conda:
        '../../workflow/envs/cmdstanr.yml'
    shell:
        """        
        Rscript workflow/scripts/cmdstanr.R --input {input.processed} --model {input.model} \
            --out {output.out} --out_draws {output.out_draws} --save_draws &> {log.log} 
        """

rule draw:
    input:
        draws='workflow/out/simulations/original_fit/{data}/m1/mean_enhancer_no_motif_draws.csv',
        df='workflow/out/simulations/data/{data}/stan/m1_df.csv',
        data='workflow/out/simulations/data/{data}/stan/m1_data.json',
        dna='workflow/out/simulations/data/{data}/stan/m1_dna.csv'
    output:
        expand('workflow/out/simulations/simdata/{{data}}/sim_{i}.csv', i=range(config['n_sims']))
    conda:
        '../../workflow/envs/std.yml'
    params:
        root='workflow/out/simulations/simdata/{data}',
        n_sims=config['n_sims']
    shell:
        """
        python workflow/scripts/simulations/draw.py --df {input.df} --data {input.data} \
            --draws {input.draws} --dna {input.dna} --root {params.root} --n_sims {params.n_sims}
        """

rule simprocess:
    input:
        df='workflow/out/simulations/simdata/{data}/sim_{i}.csv',
        data_config='config/data/{data}.json'
    output:
        data='workflow/out/simulations/processed/{data}/stan/m{group_size}_sim_{i}_data.json',
        df='workflow/out/simulations/processed/{data}/stan/m{group_size}_sim_{i}_df.csv',
        effects='workflow/out/simulations/processed/{data}/stan/m{group_size}_sim_{i}_effects.csv',
        effect_to_motif='workflow/out/simulations/processed/{data}/stan/m{group_size}_sim_{i}_effect_to_motif.csv',
        correction_factors='workflow/out/simulations/processed/{data}/stan/m{group_size}_sim_{i}_correction_factors.csv',
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/process.py --data {input.df} --config {input.data_config} \
            --out_json {output.data} --group_size {wildcards.group_size} --out_data {output.df}  \
            --effects {output.effects} --effect_to_motif {output.effect_to_motif} --correction_factors {output.correction_factors}
        """

rule simfit:
    input:
        processed='workflow/out/simulations/processed/{data}/stan/m{group_size}_sim_{i}_data.json',
        model=lambda wc: model_dict[wc.model]
    output:
        out='workflow/out/simulations/fits/{data}/m{group_size}/sim_{i}_stan_{model}.csv',
        out_draws='workflow/out/simulations/fits/{data}/m{group_size}/sim_{i}_stan_{model}_draws.csv'
    log:
        log='workflow/logs/simulations/{model}/m{group_size}_sim_{i}_{data}.log',
    conda:
        '../../workflow/envs/cmdstanr.yml'
    shell:
        """
        Rscript workflow/scripts/cmdstanr.R --input {input.processed} --model {input.model} \
            --out {output.out} --save_draws --out_draws {output.out_draws} &> {log.log} 
        """

rule sim_mpraprocess:
    input:
        data='workflow/out/simulations/simdata/{data}/sim_{i}.csv',
        data_config='config/data/{data}.json'
    output:
        dna='workflow/out/simulations/processed/{data}/mpranalyze/dna_{i}.csv',
        rna='workflow/out/simulations/processed/{data}/mpranalyze/rna_{i}.csv',
        dna_ano='workflow/out/simulations/processed/{data}/mpranalyze/dna_ano_{i}.csv',
        rna_ano='workflow/out/simulations/processed/{data}/mpranalyze/rna_ano_{i}.csv',
        controls='workflow/out/simulations/processed/{data}/mpranalyze/controls_{i}.csv'
    shell:
        """
        python workflow/scripts/processing/preprocess_mpranalyze.py --data {input.data} --dna {output.dna} \
            --rna {output.rna} --dna_ano {output.dna_ano} --rna_ano {output.rna_ano} \
            --controls {output.controls} --config {input.data_config} 
        """

rule sim_mpranalyze:
    input:
        dna='workflow/out/simulations/processed/{data}/mpranalyze/dna_{i}.csv',
        rna='workflow/out/simulations/processed/{data}/mpranalyze/rna_{i}.csv',
        dna_ano='workflow/out/simulations/processed/{data}/mpranalyze/dna_ano_{i}.csv',
        rna_ano='workflow/out/simulations/processed/{data}/mpranalyze/rna_ano_{i}.csv',
        controls='workflow/out/simulations/processed/{data}/mpranalyze/controls_{i}.csv',
        config='config/data/{data}.json'
    output:
        labeled='workflow/out/simulations/fits/{data}/mpranalyze/mpranalyze_controls_sim_{i}_labeled.rds',
        # unlabeled='workflow/out/half_ctrls/{data}/fits/mpranalyze_controls_sim_{i}_unlabeled.rds'
    benchmark:
        'workflow/benchmark/simulations/{data}_mpranalyze_{i}_stanfit.txt'
    log:
        log='workflow/logs/mpranalyze/simulations/{data}_{i}_labeled.out'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/run_mpranalyze.R \
            --dna {input.dna} --rna {input.rna} --config {input.config} \
            --dna_ano {input.dna_ano} --rna_ano {input.rna_ano} \
            --out {output.labeled} --controls {input.controls} --label_controls &> {log.log}
        """

rule sim_postprocess_mpranalyze:
    input:
        'workflow/out/simulations/fits/{data}/mpranalyze/mpranalyze_controls_sim_{i}_labeled.rds'
    output:
        lrt='workflow/out/simulations/fits/{data}/mpranalyze/sim_{i}_labeled_lrt.csv',
        disp='workflow/out/simulations/fits/{data}/mpranalyze/sim_{i}_labeled_disp.csv',
        alpha='workflow/out/simulations/fits/{data}/mpranalyze/sim_{i}_labeled_alpha.csv'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/postprocess_mpranalyze.R  --fit {input} \
            --lrt {output.lrt} --disp {output.disp} --alpha {output.alpha}
        """

rule sim_preprocess_bcalm:
    input:
        data='workflow/out/simulations/simdata/{data}/sim_{i}.csv',
        data_config='config/data/{data}.json'
    output:
        df='workflow/out/simulations/processed/{data}/bcalm/df_{i}.csv',
        datamap='workflow/out/simulations/processed/{data}/bcalm/map_{i}.csv',
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/preprocess_bcalm.py --df {input.data} --config {input.data_config} \
            --out_df {output.df} --out_map {output.datamap}
        """

rule sim_bcalm:
    input:
        df='workflow/out/simulations/processed/{data}/bcalm/df_{i}.csv',
        datamap='workflow/out/simulations/processed/{data}/bcalm/map_{i}.csv',
    output:
        'workflow/out/simulations/fits/{data}/bcalm/bcalm_{i}.csv'
    conda:
        '../../workflow/envs/bcalm.yml'
    shell:
        """
        module load gcc/11.3.0
        module load R/4.1.0-BIO

        Rscript workflow/scripts/bcalm.R --df {input.df} --datamap {input.datamap} \
            --out {output}
        """