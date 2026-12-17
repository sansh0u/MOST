rule all:
    input:
        f"{config['out_dir']}/zUMIs_output/{config['project']}.h5ad"


rule qc:
    input:
        r1=config["sequence_file"]["file1"],
        r2=config["sequence_file"]["file2"]
    output:
        r1=temp(f"{config['out_dir']}/filtered_R1.fastq.gz"),
        r2=temp(f"{config['out_dir']}/filtered_R2.fastq.gz")
    params:
        Adapter=config["advanced"]["adapter"],
        mismatch=config["advanced"]["adapter_mismatch"]
    threads:
        config["threads"]
    run:
        from most.preprocess.qc_adapt import qc_adapt
        qc_adapt(
            input.r1,
            input.r2,
            output.r1,
            output.r2,
            threads,
            params.Adapter,
            params.mismatch
        )


rule run_zumis:
    input:
        zumis=config["tools"]["zumis"],
        zcfg=f"{config['out_dir']}/filled.yaml",
        r1=f"{config['out_dir']}/filtered_R1.fastq.gz",
        r2=f"{config['out_dir']}/filtered_R2.fastq.gz"
    output:
        dgecounts=f"{config['out_dir']}/zUMIs_output/expression/{config['project']}.dgecounts.rds",
        gene_names=f"{config['out_dir']}/zUMIs_output/expression/{config['project']}.gene_names.txt"
    shell:
        """
        bash {input.zumis} \
        -c\
        -y {input.zcfg}
        """

rule h5AD:
    input:
        dgecounts=f"{config['out_dir']}/zUMIs_output/expression/{config['project']}.dgecounts.rds",
        gene_names=f"{config['out_dir']}/zUMIs_output/expression/{config['project']}.gene_names.txt",
        barcode=config["reference"]["barcode_file"]
        
    output:
        h5ad=f"{config['out_dir']}/zUMIs_output/{config['project']}.h5ad"
    params:
        zumis=config["tools"]["zumis"]
    run:
        from most.visual.zumis_to_h5ad import zumis_to_h5ad
        zumis_to_h5ad(
            input.dgecounts,
            input.gene_names,
            input.barcode,
            output.h5ad,
            flip_x_sum=None,
            zumis_path=params.zumis,
        )