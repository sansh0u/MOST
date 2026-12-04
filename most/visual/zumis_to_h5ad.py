"""Export zUMIs umicount/inex/all as a spatial AnnData count matrix."""
from pathlib import Path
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


def zumis_to_h5ad(
    dgecounts_file,
    gene_names_file,
    barcode_file,
    h5ad_file,
    flip_x_sum=None,
):
    """Store every input spot. For the notebook orientation use flip_x_sum=51."""
    import anndata as ad
    import pandas as pd
    from scipy.io import mmread
    from scipy.sparse import csr_matrix

    for filename in (dgecounts_file, gene_names_file, barcode_file):
        if not Path(filename).is_file():
            raise FileNotFoundError(filename)

    output = Path(h5ad_file)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        work = Path(tmp)
        script = work / "export.R"
        script.write_text(R_EXPORT)
        subprocess.run(["Rscript", "--vanilla", str(script), str(dgecounts_file),
                        str(work)], check=True)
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

        layout = pd.read_csv(barcode_file, sep="\t", header=None, usecols=[0, 1, 2],
                             names=["barcode", "x_coord", "y_coord"],
                             dtype={"barcode": str, "x_coord": "int64", "y_coord": "int64"},
                             keep_default_na=False)
        obs = layout.set_index("barcode", verify_integrity=True).loc[barcodes].copy()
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
