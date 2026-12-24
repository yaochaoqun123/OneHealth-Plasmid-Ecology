# Fig2b: Plasmid detection by metagenomic and cultivation-based approaches.

import hashlib
import json
import shutil
import sys
import tempfile
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Rectangle
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import MaxNLocator

BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent / "01纯菌宏基因组比较分析"
ATLAS = BASE.parent / "02质粒全景图谱"
INPUTS = [
    "01.group.txt",
    "01.info_all_ARG_air_meta.tsv",
    "01.info_all_ARG_air_strain.tsv",
    "01.info_all_ARG_water_meta.tsv",
    "01.info_all_ARG_water_strain.tsv",
]
HABITATS = [
    "hospital_wastewater",
    "farm_wastewater",
    "WWTP_wastewater",
    "river_water",
    "hospital_air",
    "farm_air",
    "community_air",
]
GENES = ["KPC", "NDM", "tet(X)", "mcr", "tmexcd-toprj"]
CATEGORIES = ["Both", "Metagenome only", "Culture-based only"]
COLORS = ["#66C2A4", "#FB8D61", "#8D9FCA"]


def sha256(filename):
    return hashlib.sha256(filename.read_bytes()).hexdigest()


def copy_inputs():
    """Copy the original tables and document their provenance with SHA256."""
    manifest = []
    for filename in INPUTS:
        source, destination = (SOURCE / filename, BASE / filename)
        if not destination.exists():
            shutil.copyfile(source, destination)
        assert sha256(source) == sha256(destination), f"Input differs: {filename}"
        manifest.append({"file": filename, "source": str(source), "sha256": sha256(source)})
    shutil.copyfile(SOURCE / "code.txt", BASE / "01原比较分析代码.txt")
    shutil.copyfile(ATLAS / "code_final.txt", BASE / "01热图配色参考代码.txt")


def read_method(method):
    tables = [
        pd.read_csv(BASE / f"01.info_all_ARG_{medium}_{method}.tsv", sep="\t")
        for medium in ("air", "water")
    ]
    combined = pd.concat(tables, ignore_index=True)
    assert not combined["sample_ID"].duplicated().any()
    assert set(combined.columns) == {"sample_ID", *GENES}
    combined = combined.set_index("sample_ID")[GENES]
    combined = combined.apply(pd.to_numeric, errors="coerce").fillna(0)
    assert np.isfinite(combined.to_numpy()).all()
    assert (combined >= 0).all().all()
    return combined


def analyze():
    meta, culture = (read_method("meta"), read_method("strain"))
    groups = pd.read_csv(BASE / "01.group.txt", sep="\t")
    assert not groups["SampleID"].duplicated().any()
    groups["Source_type"] = groups["Source_type"].replace({"river_wastewater": "river_water"})
    groups = groups.set_index("SampleID")
    assert set(meta.index) == set(culture.index) == set(groups.index)
    assert set(groups["Source_type"]) == set(HABITATS)
    index = sorted(set(meta.index) | set(culture.index))
    meta = meta.reindex(index).fillna(0) > 0
    culture = culture.reindex(index).fillna(0) > 0
    combined = meta | culture
    samples = pd.DataFrame(index=index)
    samples.index.name = "sample_ID"
    samples["Source_type"] = groups.loc[index, "Source_type"]
    samples["Metagenome_positive"] = meta.any(axis=1)
    samples["Culture_positive"] = culture.any(axis=1)
    samples["Shared_ARG_family"] = (meta & culture).any(axis=1)
    samples["Category"] = np.select(
        [
            samples.Metagenome_positive & samples.Culture_positive,
            samples.Metagenome_positive,
            samples.Culture_positive,
        ],
        CATEGORIES,
        default="Neither",
    )
    records, heat_records, sample_gene_records = ([], [], [])
    for habitat in HABITATS:
        mask = samples["Source_type"] == habitat
        denominator = int(mask.sum())
        counts = samples.loc[mask, "Category"].value_counts()
        positives = int(combined.loc[mask].any(axis=1).sum())
        record = {"Source_type": habitat, "Total_samples": denominator}
        record.update({category: int(counts.get(category, 0)) for category in CATEGORIES})
        record["Neither"] = int(counts.get("Neither", 0))
        record["Positive_samples"] = positives
        record["Any_target_detection_rate_pct"] = 100 * positives / denominator
        assert sum((record[category] for category in CATEGORIES)) == positives
        assert positives + record["Neither"] == denominator
        records.append(record)
        for gene in GENES:
            count = int(combined.loc[mask, gene].sum())
            heat_records.append(
                {
                    "Source_type": habitat,
                    "ARG": gene,
                    "Positive_samples": count,
                    "Total_samples": denominator,
                    "Detection_rate_pct": 100 * count / denominator,
                }
            )
    for sample in index:
        for gene in GENES:
            mp, cp = (bool(meta.loc[sample, gene]), bool(culture.loc[sample, gene]))
            category = (
                "Both"
                if mp and cp
                else "Metagenome only"
                if mp
                else "Culture-based only"
                if cp
                else "Neither"
            )
            sample_gene_records.append(
                {
                    "sample_ID": sample,
                    "Source_type": samples.loc[sample, "Source_type"],
                    "ARG": gene,
                    "Meta_Detect": int(mp),
                    "Culture_Detect": int(cp),
                    "Category": category,
                }
            )
    summary = pd.DataFrame(records).set_index("Source_type")
    heat = pd.DataFrame(heat_records)
    rates = heat.pivot(index="Source_type", columns="ARG", values="Detection_rate_pct").reindex(
        index=HABITATS, columns=GENES
    )
    samples.to_csv(BASE / "02sample_detection_classification.tsv", sep="\t")
    summary.to_csv(BASE / "02habitat_detection_summary.tsv", sep="\t")
    heat.to_csv(BASE / "02ARG_positive_samples_and_rates.tsv", sep="\t", index=False)
    rates.to_csv(BASE / "02ARG_detection_rate_matrix.tsv", sep="\t")
    pd.DataFrame(sample_gene_records).to_csv(
        BASE / "02sample_ARG_method_comparison.tsv", sep="\t", index=False
    )
    return (summary, rates)


def plot_figure(summary, rates):
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.linewidth": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
        }
    )
    figure = plt.figure(figsize=(19 / 2.54, 10.8 / 2.54), facecolor="white")
    bottom, height, row_height = (0.29, 0.54, 0.74)
    bar = figure.add_axes([0.235, bottom, 0.365, height], facecolor="white")
    heat = figure.add_axes([0.63, bottom, 0.31, height], facecolor="white")
    y = np.arange(len(HABITATS))
    left = np.zeros(len(HABITATS))
    denominator = summary.loc[HABITATS, "Total_samples"].to_numpy()
    percentages = (
        summary.loc[HABITATS, CATEGORIES].div(summary.loc[HABITATS, "Total_samples"], axis=0) * 100
    )
    percentages.to_csv(BASE / "02habitat_detection_percentages.tsv", sep="\t")
    for category, color in zip(CATEGORIES, COLORS):
        values = percentages[category].to_numpy()
        bar.barh(
            y, values, left=left, height=row_height, color=color, edgecolor="white", linewidth=0.3
        )
        left += values
    bar.set_yticks(y)
    bar.set_yticklabels(HABITATS)
    bar.set_ylim(6.5, -0.5)
    bar.set_xlim(0, 100)
    bar.set_xticks([0, 25, 50, 75, 100])
    bar.set_xlabel("Samples with detected plasmids (%)", labelpad=7)
    bar.tick_params(axis="y", length=0, pad=6)
    bar.tick_params(axis="x", width=0.6, length=3)
    for spine in ("top", "right", "left"):
        bar.spines[spine].set_visible(False)
    color_map = LinearSegmentedColormap.from_list("atlas_white", ["#FFFFFF", "#B67D72"], N=256)
    maximum = max(10, int(np.ceil(rates.to_numpy().max() / 10) * 10))
    normalizer = Normalize(vmin=0, vmax=maximum)
    mesh = ScalarMappable(norm=normalizer, cmap=color_map)
    mesh.set_array(rates.to_numpy())
    assert list(rates.index) == HABITATS
    for row in range(len(HABITATS)):
        for column in range(len(GENES)):
            heat.add_patch(
                Rectangle(
                    (column - 0.46, row - row_height / 2),
                    0.92,
                    row_height,
                    facecolor=color_map(normalizer(rates.iloc[row, column])),
                    edgecolor="none",
                    linewidth=0,
                )
            )
    heat.set_xlim(-0.5, 4.5)
    heat.set_ylim(6.5, -0.5)
    heat.set_xticks(np.arange(5))
    heat.set_xticklabels(
        [
            "$\\mathit{bla}_{\\mathrm{KPC}}$",
            "$\\mathit{bla}_{\\mathrm{NDM}}$",
            "$\\mathit{tet}\\mathrm{(X)}$",
            "$\\mathit{mcr}$",
            "$\\mathit{tmexCD}$-$\\mathit{toprJ}$",
        ]
    )
    heat.tick_params(axis="x", length=0, pad=7, labelrotation=0)
    plt.setp(heat.get_xticklabels(), ha="center", fontsize=8)
    heat.get_xticklabels()[-1].set_fontsize(7)
    heat.set_yticks([])
    for spine in heat.spines.values():
        spine.set_visible(False)
    legend = [Patch(facecolor=color, label=category) for category, color in zip(CATEGORIES, COLORS)]
    figure.legend(
        handles=legend,
        loc="upper left",
        bbox_to_anchor=(0.225, 0.96),
        ncol=3,
        frameon=False,
        fontsize=7.5,
        handlelength=1.2,
        columnspacing=1.3,
    )
    color_axis = figure.add_axes([0.65, 0.925, 0.27, 0.023], facecolor="white")
    color_bar = figure.colorbar(
        mesh, cax=color_axis, orientation="horizontal", ticks=[0, 20, 40, 60]
    )
    color_bar.solids.set_rasterized(False)
    color_bar.outline.set_linewidth(0.4)
    color_bar.ax.tick_params(labelsize=7, length=2, width=0.4)
    color_bar.set_label("Positive samples (%)", fontsize=8, labelpad=3)
    bar_box, heat_box = (bar.get_position(), heat.get_position())
    assert abs(bar_box.y0 - heat_box.y0) < 1e-12
    assert abs(bar_box.y1 - heat_box.y1) < 1e-12
    assert np.allclose(bar.get_ylim(), heat.get_ylim())
    assert np.allclose(left, summary.loc[HABITATS, "Any_target_detection_rate_pct"])
    layout = {
        "figure_cm": [19, 10.8],
        "bar_bounds": list(bar_box.bounds),
        "heatmap_bounds": list(heat_box.bounds),
        "row_order": HABITATS,
        "row_height": row_height,
        "panel_gap_cm": (heat_box.x0 - bar_box.x1) * 19,
        "colors": dict(zip(CATEGORIES, COLORS)),
        "background": "#FFFFFF",
    }
    for extension in ("svg", "pdf", "png"):
        figure.savefig(
            BASE / f"03multiomics_detection_bar_heatmap.{extension}",
            dpi=300,
            facecolor="white",
            transparent=False,
            metadata=None,
        )
    plt.close(figure)


def verify_pdf():
    sys.path.insert(0, str(Path(tempfile.gettempdir()) / "codex_pdf_libs"))
    import fitz

    with fitz.open(BASE / "03multiomics_detection_bar_heatmap.pdf") as document:
        assert len(document) == 1
        page = document[0]
        assert len(page.get_images(full=True)) == 0, "Unexpected raster image"
        page.get_pixmap(matrix=fitz.Matrix(2, 2), alpha=False).save(
            BASE / "03PDF_render_preview.png"
        )


def main():
    copy_inputs()
    summary, rates = analyze()
    plot_figure(summary, rates)
    verify_pdf()


if __name__ == "__main__":
    main()
