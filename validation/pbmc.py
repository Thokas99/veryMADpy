"""Prepare GEM-X PBMC counts and run the default veryMADpy vignette."""

import argparse
import hashlib
import json
from importlib.metadata import version
from inspect import signature
from io import StringIO
from pathlib import Path
from urllib.request import urlretrieve

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc

import verymadpy as vm

CACHE = Path(".validation-cache/pbmc")
SAMPLES = tuple(f"Donor {i}" for i in range(1, 5))
CELL_COUNTS = (5710, 5989, 4782, 5722)
LANDING_PAGE_COUNTS = (5709, 5987, 4773, 5721)
CHECKSUMS = (
    "6c46fc939ed9d39d8cc228c29f2e6e6b0af0771a1a2c2bf1abc71e6788b122d5",
    "dbeb85c62cc14389c31bc7713fde032c78c6c3882f4a157caccdee8130ba1f28",
    "c3f45154a23810da224d884954efc229e5b26c5d88bdb6943a9d099a400ffd10",
    "ed8ec6a78506cf59dad57b17fad57008fd41faa70a1b37d39de853017690889f",
)
ANNOTATION_SHA256 = "1f1fb0b87ba6b721b7e8417ff2db6c6b5d4a7cdd183724c610541487494fc4ea"
METRICS = ("total_counts", "n_genes_by_counts", "pct_counts_mt")


def source_urls(donor: int) -> tuple[str, str]:
    slug = f"5k_Human_Donor{donor}_PBMC_3p_gem-x"
    key = f"{slug}_{slug}"
    page = f"https://www.10xgenomics.com/datasets/{slug}"
    matrix = (
        f"https://cf.10xgenomics.com/samples/cell-exp/9.0.0/{key}/"
        f"{key}_count_sample_filtered_feature_bc_matrix.h5"
    )
    return page, matrix


def donor_one_annotations(cache: Path, url: str, barcodes: pd.Index) -> pd.DataFrame:
    """Read barcode-linked vendor labels embedded in the Cell Ranger report."""
    path = cache / "donor-1-summary.html"
    if not path.exists():
        partial = path.with_suffix(".part")
        urlretrieve(url, partial)
        partial.replace(path)
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != ANNOTATION_SHA256:
            raise ValueError("Donor 1 Cell Ranger report checksum differs.")
    html = path.read_text()
    payload, _ = json.JSONDecoder().raw_decode(html[html.index("const data = ") + 13 :])
    content = payload["per_sample"][0]["data"]["cell_annotation_tab"]["content"]
    datasets = content["cell_annotation_umap_plot_chart"]["inner"]["spec"]["datasets"]
    labels = [
        pd.read_csv(StringIO(csv), index_col="barcode")
        for csv in datasets.values()
        if csv.startswith("umap_x,umap_y,barcode,coarse_cell_type,")
    ]
    if len(labels) != 1 or not labels[0].index.is_unique or set(labels[0].index) != set(barcodes):
        raise ValueError("Donor 1 annotation barcodes do not match its count matrix.")
    columns = {"coarse_cell_type": "cell_type", "fine_cell_type": "cell_subtype"}
    return labels[0].loc[barcodes, list(columns)].rename(columns=columns)


def prepare(cache: Path = CACHE) -> ad.AnnData:
    """Read verified gene-expression counts without subsetting cells."""
    cache.mkdir(parents=True, exist_ok=True)
    samples, provenance = [], []
    for donor, (sample, expected) in enumerate(zip(SAMPLES, CELL_COUNTS), 1):
        page, matrix = source_urls(donor)
        path = cache / f"donor-{donor}.h5"
        if not path.exists():
            partial = path.with_suffix(".part")
            urlretrieve(matrix, partial)
            with partial.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != CHECKSUMS[donor - 1]:
                    raise ValueError(f"{sample}: downloaded matrix checksum differs.")
            partial.replace(path)
        with path.open("rb") as handle:
            checksum = hashlib.file_digest(handle, "sha256").hexdigest()
        if checksum != CHECKSUMS[donor - 1]:
            raise ValueError(f"{sample}: cached matrix checksum differs.")
        with h5py.File(path) as source:
            software = source.attrs["software_version"]
            chemistry = source.attrs["chemistry_description"].decode()
        data = sc.io.read_10x_h5(path, gex_only=False)
        if not data.var["feature_types"].eq("Gene Expression").all():
            raise ValueError(f"{sample}: non-gene-expression features found.")
        if data.n_obs != expected or not data.obs_names.is_unique:
            raise ValueError(f"{sample}: unexpected cell count or duplicate barcodes.")
        if not np.isfinite(data.X.data).all() or (data.X.data < 0).any():
            raise ValueError(f"{sample}: expected nonnegative finite counts.")
        data.obs["barcode"] = data.obs_names
        data.var["gene_symbol"] = data.var_names
        data.var_names = data.var["gene_ids"].to_numpy()
        annotation_url = ""
        if donor == 1:
            annotation_url = matrix.removesuffix("count_sample_filtered_feature_bc_matrix.h5")
            annotation_url += "web_summary.html"
            labels = donor_one_annotations(cache, annotation_url, data.obs_names)
            data.obs = data.obs.join(labels)
        samples.append(data)
        provenance.append(
            {
                "sample_id": sample,
                "landing_page": page,
                "matrix_url": matrix,
                "sha256": checksum,
                "bytes": path.stat().st_size,
                "cells": data.n_obs,
                "landing_page_cells": LANDING_PAGE_COUNTS[donor - 1],
                "genes": data.n_vars,
                "software": software,
                "chemistry": chemistry,
                "annotation_url": annotation_url,
                "annotation_sha256": ANNOTATION_SHA256 if donor == 1 else "",
            }
        )
    if any(not sample.var_names.equals(samples[0].var_names) for sample in samples[1:]):
        raise ValueError("The feature IDs or their order differ among the donor matrices.")
    result = ad.concat(
        dict(zip(SAMPLES, samples)), label="sample_id", index_unique=":", merge="same", join="outer"
    )
    result.var["mt"] = result.var["gene_symbol"].str.upper().str.startswith("MT-")
    pd.DataFrame(provenance).to_csv(cache / "provenance.csv", index=False)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--inspect", action="store_true", help="Plot QC and compare named fits.")
    args = parser.parse_args()
    adata = prepare(args.cache)
    print(f"Scanpy {version('scanpy')}: {signature(sc.pp.calculate_qc_metrics)}")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    vm.pp.flag_mad_outliers(adata, batch_key="sample_id")
    adata_filtered = vm.pp.filter(adata)
    print(vm.pp.summarize_mad(adata, include_combined=True)[["batch", "metric", "flagged"]])
    adata_filtered.write_h5ad(args.cache / "filtered.h5ad")
    if args.inspect:
        fig, _ = vm.pl.qc_summary(adata, save=args.cache / "vignette-qc.svg", show=False)
        from matplotlib import pyplot as plt

        plt.close(fig)
        vm.pp.flag_mad_outliers(adata, key_added="pooled")
        vm.pp.flag_mad_outliers(
            adata,
            metrics={
                "total_counts": {"tail": "lower", "transform": "log1p", "n_mads": 4},
                "n_genes_by_counts": {"tail": "lower", "transform": "log1p", "n_mads": 4},
                "pct_counts_mt": {"tail": "upper", "n_mads": 5},
            },
            batch_key="sample_id",
            key_added="custom",
        )
        for key in (None, "pooled", "custom"):
            summary = vm.pp.summarize_mad(adata, key_added=key, include_combined=True)
            combined = summary.loc[summary["status"].eq("combined")]
            print(f"{key or 'default batch'}: {combined['flagged'].sum():,} unique flags")


if __name__ == "__main__":
    main()
