rule process_half_ctrls:
    input:
        'workflow/out/processed/{data}.csv'
    output:
        expand('workflow/out/promoter_effects/{{data}}/{promoter}.csv', promoter=PROMOTERS)
    params:
        root='workflow/out/promoter_effects/{data}/'
    shell:
        """
        python workflow/scripts/processing/promoter_split.py --data {input} --out_root {params.root}
        """