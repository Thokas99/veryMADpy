"""Render publication examples from cached QC observations and stored fits."""

from pathlib import Path

import pandas as pd

import verymadpy as vm

CACHE = Path(".validation-cache/pbmc")


def cached_qc(cache: Path = CACHE) -> pd.DataFrame:
    """Fit current default QC on cached metrics without loading expression."""
    obs = pd.read_csv(cache / "r-input.csv", index_col="cell_id")
    return vm.pp.flag_mad_outliers(obs, batch_key="sample_id")


def main() -> None:
    from matplotlib import pyplot as plt

    data = cached_qc()
    output = Path("docs/validation/figures")
    output.mkdir(parents=True, exist_ok=True)
    examples = {
        "qc_example_violins": vm.pl.violin,
        "qc_rainclouds": vm.pl.raincloud,
        "qc_combined_outcomes": lambda frame, **kw: vm.pl.outlier_summary(
            frame, combined_only=True, **kw
        ),
        "qc_violin_panel": vm.pl.qc_summary,
        "qc_raincloud_panel": lambda frame, **kw: vm.pl.qc_summary(frame, kind="raincloud", **kw),
    }
    with plt.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42, "savefig.dpi": 180}):
        for index, (name, render) in enumerate(examples.items()):
            handle = render(data, show=False)
            if index >= 3:
                fig = handle[0]
            elif index == 2:
                fig = handle.figure
            else:
                fig = handle[0].figure
            for suffix in ("svg", "pdf"):
                fig.savefig(output / f"{name}.{suffix}", bbox_inches="tight")
            plt.close(fig)
    report = vm.pp.summarize_mad(data, include_combined=True)
    report.to_csv(output.parent / "tables/qc_summary.csv", index=False)


if __name__ == "__main__":
    main()
