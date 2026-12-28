import yaml
import subprocess
from pathlib import Path
from importlib.resources import files, as_file
from most.preprocess.scan_bc import scan, convert_range, parse_pair
from most.model import Config, STAR_DEFAULTS


def unzip(file_path, thread):
    file_path = str(file_path)
    if not file_path.endswith(".gz"):
        return file_path
    out = file_path[:-3]
    with open(out, "wb") as f:
        subprocess.run(
            ["pigz", "-p", str(thread), "-dc", file_path],
            stdout=f,
            check=True
        )
    return out


def load_yaml(cfg_path):
    with open(cfg_path, "r", encoding="utf-8") as f:
        data = yaml.safe_load(f)
    if data is None:
        raise ValueError("Empty YAML file")
    return Config(**data)


def dump_yaml(data, path):
    with open(path, "w", encoding="utf-8") as f:
        yaml.safe_dump(data, f, sort_keys=False)


def build_zumis_yaml(
    cfg, gtf_file, bc2_start, bc1_start, bc_len, umi_start, umi_len
):
    out = Path(cfg.out_dir)
    zpath = out / "filled.yaml"

    bc_str = (
        f"BC({bc2_start + 1}-{bc2_start + bc_len},"
        f"{bc1_start + 1}-{bc1_start + bc_len})"
    )

    base_definition = [bc_str]
    if umi_len > 0:
        umi_str = f"UMI({umi_start + 1}-{umi_start + umi_len})"
        base_definition.append(umi_str)

    with as_file(files("most.config") / "zUMIs.yaml") as template:
        with open(template, encoding="utf-8") as f:
            zcfg = yaml.safe_load(f)

    zcfg["project"] = cfg.project
    zcfg["sequence_files"]["file1"]["name"] = str(
        out / "filtered_R1.fastq.gz"
    )
    zcfg["sequence_files"]["file1"]["base_definition"] = ["cDNA(1-100)"]
    zcfg["sequence_files"]["file2"]["name"] = str(
        out / "filtered_R2.fastq.gz"
    )
    zcfg["sequence_files"]["file2"]["base_definition"] = base_definition
    zcfg["reference"]["STAR_index"] = cfg.reference.star_index
    zcfg["reference"]["GTF_file"] = gtf_file
    zcfg["out_dir"] = str(out)
    zcfg["num_threads"] = int(cfg.threads)
    zcfg["barcodes"]["barcode_file"] = cfg.reference.barcode_file
    params = {**STAR_DEFAULTS, **cfg.advanced.star_params}
    zcfg["reference"]["additional_STAR_params"] = " ".join(
        f"--{key} {value}" for key, value in params.items()
    )
    if cfg.advanced.star_params:
        print("zUMIs additional_STAR_params:", zcfg["reference"]["additional_STAR_params"], flush=True)

    dump_yaml(zcfg, zpath)
    return zpath


def config_cal(cfg):
    method = cfg.method
    out_dir = Path(cfg.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    threads = int(cfg.threads)

    cfg.reference.fa_file = unzip(cfg.reference.fa_file, threads)
    cfg.reference.gtf_file = unzip(cfg.reference.gtf_file, threads)

    result = scan(cfg, method)
    bc2_start, bc1_start = result["bc2"], result["bc1"]
    bc_len, read_len = result["bc_len"], result["read_len"]
    umi_start, umi_len = result["umi_start"], result["umi_len"]
    cfg.advanced.umi_len = umi_len

    bc2_end = bc2_start + bc_len
    bc1_end = bc1_start + bc_len
    linker1 = cfg.advanced.linker1
    linker2 = cfg.advanced.linker2

    if read_len == 100:
        linker2 = ""

    k1 = len(linker1)
    k2 = len(linker2)

    restrictleft1 = bc1_end + k1 + umi_len
    restrictleft2 = bc2_end + k2 + umi_len

    if umi_len == 0 or umi_start < bc2_start:
        seq_start = bc1_end + k1 + 19
    else:
        seq_start = bc1_end + k1 + umi_len + 19

    cfg.runtime.k1 = k1
    cfg.runtime.k2 = k2
    cfg.runtime.bc2_start = bc2_start
    cfg.runtime.bc2_end = bc2_end
    cfg.runtime.bc1_start = bc1_start
    cfg.runtime.bc1_end = bc1_end
    cfg.runtime.restrictleft1 = restrictleft1
    cfg.runtime.restrictleft2 = restrictleft2
    cfg.runtime.seq_start = seq_start
    cfg.runtime.umi_start = umi_start

    if method == "ATAC":
        genomic_read_len = read_len - seq_start

        if genomic_read_len < 20:
            print(f"Warning: estimated genomic read length is {genomic_read_len} bp. "
                "Check UMI and linker settings.")

        cfg.runtime.chromap_min_read_length = 20 if genomic_read_len < 30 else 30

    runtime_path = out_dir / "runtime.yaml"
    dump_yaml(cfg.model_dump(mode="json"), runtime_path)

    zpath = None
    if method == "ZUMIS":
        zpath = build_zumis_yaml(
            cfg,
            cfg.reference.gtf_file,
            bc2_start,
            bc1_start,
            bc_len,
            umi_start,
            umi_len
        )

    return runtime_path, zpath