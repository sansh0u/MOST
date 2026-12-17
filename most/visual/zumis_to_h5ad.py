"""Export zUMIs umicount/inex/all as a spatial AnnData count matrix."""
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory


R_EXPORT = """
args <- commandArgs(trailingOnly = TRUE)
library(Matrix)
counts <- readRDS(args[1])[["umicount"]][["inex"]][["all"]]
if (is.null(counts)) stop("Missing umicount/inex/all: check UMI and intron counting.")
stopifnot(length(dim(counts)) == 2, !is.null(rownames(counts)),
          !is.null(colnames(counts)))
writeMM(as(counts, "CsparseMatrix"), file.path(args[2], "counts.mtx"))
writeLines(rownames(counts), file.path(args[2], "genes.txt"))
writeLines(colnames(counts), file.path(args[2], "barcodes.txt"))
"""


def load_layout(barcode_file):
    """One column requires a complete MOST-ordered square grid. Three columns supply XY."""
    from math import isqrt
    import numpy as np
    import pandas as pd

    layout = pd.read_csv(barcode_file, sep=r"\s+", header=None, dtype=str, keep_default_na=False)
    if layout.shape[1] == 1:
        n = isqrt(len(layout))
        if n * n != len(layout):
            raise ValueError("Incomplete or non-square grid. Provide barcode, X, Y columns.")
        print(f"Assuming a complete {n}x{n} MOST grid in file order (X descending, Y ascending).")
        layout[1] = np.repeat(np.arange(n, 0, -1), n)
        layout[2] = np.tile(np.arange(1, n + 1), n)
    elif layout.shape[1] != 3:
        raise ValueError("Expected one or three columns without a header.")
    layout.columns = ["barcode", "x_coord", "y_coord"]
    layout = layout.astype({"x_coord": "int64", "y_coord": "int64"})
    return layout.set_index("barcode", verify_integrity=True)


def zumis_to_h5ad(
    dgecounts_file,
    gene_names_file,
    barcode_file,
    h5ad_file,
    flip_x_sum=None,
    zumis_path=None,
):
    """Store every input spot. For the notebook orientation use flip_x_sum=51."""
    import anndata as ad
    import pandas as pd
    from scipy.io import mmread
    from scipy.sparse import csr_matrix

    for filename in (dgecounts_file, gene_names_file, barcode_file):
        if not Path(filename).is_file():
            raise FileNotFoundError(filename)

    rscript = "Rscript"
    env = os.environ.copy()
    if zumis_path:
        bindir = Path(zumis_path).expanduser().resolve().parent / "zUMIs-env" / "bin"
        rscript = bindir / "Rscript"
        if not rscript.is_file():
            raise FileNotFoundError(f"Missing {rscript}. Check tools.zumis and the unpacked zUMIs-env.")
        if not os.access(rscript, os.X_OK):
            raise PermissionError(f"Not executable: {rscript}")
        env["PATH"] = str(bindir) + os.pathsep + env.get("PATH", "")
    print(f"Using Rscript: {rscript}", flush=True)
    layout = load_layout(barcode_file)
    output = Path(h5ad_file)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp)
        script = work / "export.R"
        script.write_text(R_EXPORT)
        subprocess.run([str(rscript), "--vanilla", str(script), str(dgecounts_file),
                        str(work)], check=True, env=env)
        counts = csr_matrix(mmread(work / "counts.mtx").T)
        genes = (work / "genes.txt").read_text().splitlines()
        barcodes = (work / "barcodes.txt").read_text().splitlines()

        annotation = pd.read_csv(gene_names_file, sep="\t", dtype=str,
                                 keep_default_na=False, usecols=["gene_id", "gene_name"])
        symbols = annotation.drop_duplicates().set_index("gene_id", verify_integrity=True)
        var = symbols.reindex(genes).rename_axis("gene_id").reset_index()
        names = var["gene_name"].fillna("")
        var["gene_name"] = names.where(names != "", var["gene_id"])
        var.index = pd.Index(var["gene_name"].tolist())

        obs = layout.loc[barcodes].copy()
        obs.insert(0, "barcode", obs.index.to_numpy())
        obs.index = pd.Index(obs.x_coord.astype(str) + "x" + obs.y_coord.astype(str))
        if not obs.index.is_unique:
            raise ValueError("Multiple count columns map to the same spot.")
        if flip_x_sum is not None:
            obs["x_coord"] = flip_x_sum - obs["x_coord"]

        adata = ad.AnnData(X=counts, obs=obs, var=var)
        adata.var_names_make_unique()
        adata.obsm["spatial"] = obs[["x_coord", "y_coord"]].to_numpy()
        staged = work / "output.h5ad"
        adata.write_h5ad(staged, compression="gzip")
        staged.replace(output)

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Convert existing zUMIs results without running upstream rules.")
    parser.add_argument("directory", type=Path, help="Path to zUMIs_output")
    parser.add_argument("project")
    parser.add_argument("-b", "--barcode", required=True, help="Full square MOST whitelist or barcode X Y layout (no header)")
    parser.add_argument("--zumis", help="Path to zUMIs.sh for its bundled Rscript (default: PATH)")
    args = parser.parse_args()
    prefix = args.directory / "expression" / args.project
    dest = args.directory / f"{args.project}.h5ad"
    if dest.exists():
        parser.error(f"Output already exists: {dest}")
    zumis_to_h5ad(f"{prefix}.dgecounts.rds", f"{prefix}.gene_names.txt", args.barcode, dest,
                   zumis_path=args.zumis)
    print(f"Saved {dest}")
