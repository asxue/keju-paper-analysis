rule preprocess:
    input:
        'data/{data}.csv'
    output:
        'workflow/out/processed/{data}.csv'
    shell:
        """
        Rscript workflow/scripts/processing/preprocess.R --data {input} --out {output}
        """

rule preprocess_inoue_kreimer_18:
    input:
        'data/inoue_kreimer_2018/T0h_rep1_DNA.tsv.gz',
        'data/inoue_kreimer_2018/T0h_rep1_RNA.tsv.gz',
        'data/inoue_kreimer_2018/T0h_rep2_DNA.tsv.gz',
        'data/inoue_kreimer_2018/T0h_rep2_RNA.tsv.gz',
        'data/inoue_kreimer_2018/T0h_rep3_DNA.tsv.gz',
        'data/inoue_kreimer_2018/T0h_rep3_RNA.tsv.gz',
        'data/inoue_kreimer_2018/T72h_rep1_DNA.tsv.gz',
        'data/inoue_kreimer_2018/T72h_rep1_RNA.tsv.gz',
        'data/inoue_kreimer_2018/T72h_rep2_DNA.tsv.gz',
        'data/inoue_kreimer_2018/T72h_rep2_RNA.tsv.gz',
        'data/inoue_kreimer_2018/T72h_rep3_DNA.tsv.gz',
        'data/inoue_kreimer_2018/T72h_rep3_RNA.tsv.gz',
    output:
        'workflow/out/processed/inoue_kreimer_2018.csv'
    params:
        dna_threshold=5,
        rna_threshold=5
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/preprocess_inoue_kreimer_18.py --root data/inoue_kreimer_2018/ --out {output} \
            --dna_threshold {params.dna_threshold} --rna_threshold {params.rna_threshold}
        """

rule preprocess_inoue_kircher_17:
    input:
        'data/inoue_kircher_2017/GSM2221113_WT1-DNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221114_WT1-RNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221115_WT2-DNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221116_WT2-RNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221117_WT3-DNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221118_WT3-RNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221107_MT1-DNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221108_MT1-RNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221109_MT2-DNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221110_MT2-RNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221111_MT3-DNA.tsv.gz',
        'data/inoue_kircher_2017/GSM2221112_MT3-RNA.tsv.gz',
        smith='data/inoue_kircher_2017/smith_2013_expression.csv'
    output:
        wt='workflow/out/processed/inoue_kircher_2017_wt.csv',
        mt='workflow/out/processed/inoue_kircher_2017_mt.csv',
    conda:
        '../../workflow/envs/std.yml'
    params:
        dna_threshold=5,
        rna_threshold=5,
    shell:
        """
        python workflow/scripts/processing/preprocess_inoue_kircher_2017.py --root data/inoue_kircher_2017/ --mt {output.mt} \
             --wt {output.wt} --dna_threshold {params.dna_threshold} --rna_threshold {params.rna_threshold} --smith {input.smith} 
        """

rule process_ik17_stan:
    input:
        'workflow/out/processed/inoue_kircher_2017_{assay}.csv'
    output:
        'workflow/out/processed/inoue_kircher_2017_{assay}/stan/m{group_size}_data.json'
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/process_inoue_kircher_2017.py --df {input} --out {output} --group_size {wildcards.group_size}
        """
    
rule process_stan:
    input:
        data='workflow/out/processed/{data}.csv',
        data_config='config/data/{data}.json'
    output:
        data='workflow/out/processed/{data}/stan/m{group_size}_data.json',
        df='workflow/out/processed/{data}/stan/m{group_size}_df.csv',
        effects='workflow/out/processed/{data}/stan/m{group_size}_effects.csv',
        correction_factors='workflow/out/processed/{data}/stan/m{group_size}_correction_factors.csv',
        effect_to_motif='workflow/out/processed/{data}/stan/m{group_size}_effect_to_motif.csv'
    conda:
        '../../workflow/envs/std.yml'
    benchmark:
        'workflow/benchmark/{data}_{group_size}_processing.txt'
    shell:
        """
        python workflow/scripts/processing/process.py --data {input.data} --config {input.data_config} \
            --out_json {output.data} --group_size {wildcards.group_size} --out_data {output.df}  \
            --effects {output.effects} --correction_factors {output.correction_factors} \
            --effect_to_motif {output.effect_to_motif}
        """

rule process_mpranalyze:
    input:
        data='workflow/out/processed/{data}.csv',
        data_config='config/data/{data}.json'
    output:
        dna='workflow/out/processed/{data}/mpranalyze/dna.csv',
        rna='workflow/out/processed/{data}/mpranalyze/rna.csv',
        dna_ano='workflow/out/processed/{data}/mpranalyze/dna_ano.csv',
        rna_ano='workflow/out/processed/{data}/mpranalyze/rna_ano.csv',
        controls='workflow/out/processed/{data}/mpranalyze/controls.csv'
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/preprocess_mpranalyze.py --data {input.data} --dna {output.dna} \
            --rna {output.rna} --dna_ano {output.dna_ano} --rna_ano {output.rna_ano} \
            --controls {output.controls} --config {input.data_config} 
        """

rule split_sf_all_compounds:
    input:
        df='data/sf_all_compounds.csv',
        config='config/data/sf_all_compounds.json'
    output:
        'data/sf_zns04_split.csv',
        'data/sf_dfx_split.csv',
        'data/sf_licl2_split.csv',
        'data/sf_aicar_split.csv',
        'data/sf_dex_split.csv',
        'data/sf_cdcl2_split.csv',
        'config/data/sf_zns04_split.json',
        'config/data/sf_dfx_split.json',
        'config/data/sf_licl2_split.json',
        'config/data/sf_aicar_split.json',
        'config/data/sf_dex_split.json',
        'config/data/sf_cdcl2_split.json'
    params:
        root='data/',
        json_root='config/data/'
    shell:
        """
        python workflow/scripts/processing/split_big_data.py --data {input.df} --config {input.config} \
            --root {params.root} --json_root {params.json_root}
        """

rule split_gfp_adrb:
    input:
        df='data/gfp_adrb12345.csv',
        config='config/data/gfp_adrb12345.json'
    output:
        'data/gfp_adrb2-1_split.csv',
        'data/gfp_adrb2-2_split.csv',
        'data/gfp_adrb2-3_split.csv',
        'data/gfp_adrb2-4_split.csv',
        'data/gfp_adrb2-5_split.csv',
        'config/data/gfp_adrb2-1_split.json',
        'config/data/gfp_adrb2-2_split.json',
        'config/data/gfp_adrb2-3_split.json',
        'config/data/gfp_adrb2-4_split.json',
        'config/data/gfp_adrb2-5_split.json',
    params:
        root='data/',
        json_root='config/data/'
    shell:
        """
        python workflow/scripts/processing/split_big_data.py --data {input.df} --config {input.config} \
            --root {params.root} --json_root {params.json_root}
        """

rule preprocess_bcalm:
    input:
        data='workflow/out/processed/{data}.csv',
        data_config='config/data/{data}.json'
    output:
        df='workflow/out/processed/{data}/bcalm/df.csv',
        datamap='workflow/out/processed/{data}/bcalm/map.csv',
    conda:
        '../../workflow/envs/std.yml'
    shell:
        """
        python workflow/scripts/processing/preprocess_bcalm.py --df {input.data} --config {input.data_config} \
            --out_df {output.df} --out_map {output.datamap}
        """