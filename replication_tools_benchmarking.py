#!/usr/bin/env python3
"""Benchmark phage life-cycle predictors against known life cycles.

Compares RepliDecPlus, RepliDec, PhageAI, DeePhage, BACPHLIP, PhaBOX/PhaTYP and
PHACTS on two reference sets (Mavrich, RefSeq), each evaluated on complete
genomes and on simulated contigs.


Metrics
-------
Default (multi-class, Virulent/Temperate/Chronic): weighted-average F1 and
recall, accuracy, MCC.

Requirements: numpy (v2.5.1), pandas (v3.0.5), scikit-learn (v1.9.0), matplotlib (v3.11.1), seaborn (v0.13.2) .
"""

from __future__ import annotations

import argparse
import warnings
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.metrics import accuracy_score, f1_score, matthews_corrcoef, recall_score

# --------------------------------------------------------------------------- #
# Configuration
# --------------------------------------------------------------------------- #

# Column name -> display name. The order is the order of bars in the figures.
DISPLAY_NAMES = {
    "replidec_plus": "RepliDecPlus",
    "replidec": "RepliDec",
    "phageAI": "PhageAI",
    "deephage": "DeePhage",
    "bacphlip": "BACPHLIP",
    "phabox": "PhaBOX/PhaTYP",
    "phacts": "PHACTS",
}
TOOLS = list(DISPLAY_NAMES)
COLORS = dict(zip(DISPLAY_NAMES.values(),
                  ["#D74B76", "#046586", "#28A9A1", "#C9A77C", "#F4A016", "#F6BBC6", "#E71F19"]))
METRICS = ["sensitivity", "accuracy", "F1_score", "mcc"]

# (ID column, label column) in each tool's output. BACPHLIP (probabilities,
# ID = index) and PHACTS (no header) are handled separately.
COLUMNS = {
    "deephage": ("Header", "possible_lifestyle"),
    "phabox": ("Accession", "TYPE"),
    "replidec": ("sample_name", "final_label"),
    "replidec_plus": ("sample_name", "final_replication_cycle"),
}

# Label spellings used by the different tools -> canonical label.
CANONICAL_LABELS = {
    "virulent": "Virulent", "lytic": "Virulent",
    "temperate": "Temperate",
    "chronic": "Chronic",
    "unknown": "Unknown", "-": "Unknown",  # PhaBOX: "unknown" (genomes), "-" (contigs)
}

# Label that is guaranteed to differ from the truth. Used to score PhaBOX
# "Unknown" calls as errors so that all tools are compared on the same rows.
WRONG_LABEL = {"Virulent": "Temperate", "Temperate": "Virulent", "Chronic": "Temperate"}


@dataclass(frozen=True)
class Dataset:
    """Where the raw results of one dataset live (paths relative to --base-dir).

    raw                 tool -> (file, separator)
    truth               two-column table: genome ID, true life cycle
    contig_map          contig -> genome table (space-separated, columns
                        ``query`` and ``subject_name``); None for genomes
    short_id_tools      tools whose IDs (column ``sub_ID``) are only a substring
                        of the full genome ID
    truth_ids_are_substrings   the IDs in ``truth`` are substrings of the
                        full genome IDs
    """
    name: str
    raw: dict | None = None
    truth: str | None = None
    contig_map: str | None = None
    short_id_tools: tuple = ()
    truth_ids_are_substrings: bool = False


_SIM = "simulation_results"
_RP = "../test_datasets/replidecplus_test"  # RepliDecPlus outputs live outside base-dir

DATASETS = {
    "mavrich_genomes": Dataset("mavrich_genomes"),  # table has to be supplied
    "refseq_genomes": Dataset(
        "refseq_genomes",
        raw={
            "bacphlip": ("bacphlip/refseq_backphlip.tsv", "\t"),
            "deephage": ("deephage/refseq_testD2.tsv", "\t"),
            "phabox": ("phabox_phatyp/refseq_phabox.tsv", "\t"),
            "phacts": ("phacts/refseq_phacts.tsv", "\t"),
            "replidec": ("replidec/refseq_replidec.tsv", "\t"),
            "replidec_plus": (f"{_RP}/testD2/ReplidecPlus.summary.final.txt", "\t"),
        },
        truth="refseq_true_life_cycle.tsv",
        short_id_tools=("replidec_plus",),
    ),
    "refseq_contigs": Dataset(
        "refseq_contigs",
        raw={
            "bacphlip": (f"{_SIM}/bacphlip_results/testD2_simulation_bacphlip.tsv", "\t"),
            "deephage": (f"{_SIM}/deephage_results/testD2_simulation_result.csv", ","),
            "phabox": (f"{_SIM}/phabox_results/testD2_sim_results/final_prediction/phatyp_prediction.tsv", "\t"),
            "phacts": (f"{_SIM}/phacts_results/testD2_simulation/merged_phacts_testD2_sim_results.tsv", "\t"),
            "replidec": (f"{_SIM}/replidec_results/simulated_testD2_contigs_filtered.tsv", "\t"),
            "replidec_plus": (f"{_RP}/testD2_sim/ReplidecPlus.summary.final_with_names.txt", ","),
        },
        truth="refseq_true_life_cycle.tsv",
        contig_map=f"{_SIM}/contigs_to_genomes_mappings/testD2_mapping.tbl",
    ),
    "mavrich_contigs": Dataset(
        "mavrich_contigs",
        raw={
            "bacphlip": (f"{_SIM}/bacphlip_results/mavrich_simulation_bacphlip.tsv", "\t"),
            "deephage": (f"{_SIM}/deephage_results/mavrich_simulation_result.csv", ","),
            "phabox": (f"{_SIM}/phabox_results/mavrich_sim_results/final_prediction/phatyp_prediction.tsv", "\t"),
            "phacts": (f"{_SIM}/phacts_results/mavrich_simulation/merged_phacts_mav_sim_results.tsv", "\t"),
            "replidec": (f"{_SIM}/replidec_results/simulated_mavrich_contigs_filtered.tsv", "\t"),
            "replidec_plus": (f"{_RP}/testD1_sim/ReplidecPlus.summary.final_with_names.txt", ","),
        },
        truth="mavrich_true_life_cycle.tsv",
        contig_map=f"{_SIM}/contigs_to_genomes_mappings/mavrich_mapping.tbl",
        truth_ids_are_substrings=True,
    ),
}


# --------------------------------------------------------------------------- #
# Step 1: build complete tables from raw tool output
# --------------------------------------------------------------------------- #

def normalise_labels(labels: pd.Series) -> pd.Series:
    """Map the different label spellings to Virulent/Temperate/Chronic/Unknown."""
    key = labels.astype(str).str.strip().str.lower()
    return key.map(CANONICAL_LABELS).fillna(labels)


def match_ids(short_ids, full_ids) -> dict:
    """Map each short ID to the full ID that contains it.

    An exact match wins; otherwise the first full ID containing the short ID
    is used (with a warning if there are several candidates).
    """
    full_ids = list(full_ids)
    full_set = set(full_ids)
    mapping = {}
    for short in pd.unique(short_ids):
        if short in full_set:
            mapping[short] = short
            continue
        hits = [f for f in full_ids if short in f]
        if len(hits) > 1:
            warnings.warn(f"'{short}' matches {len(hits)} IDs; using '{hits[0]}'")
        mapping[short] = hits[0] if hits else None
    return mapping


def _drop_duplicate_keys(df: pd.DataFrame, key: str, source: str) -> pd.DataFrame:
    duplicated = df[key].duplicated()
    if duplicated.any():
        warnings.warn(f"{source}: {duplicated.sum()} duplicated '{key}' values; keeping the first")
        df = df[~duplicated]
    return df


def read_prediction(tool: str, path: Path, sep: str, short_ids: bool = False) -> pd.DataFrame:
    """Read one tool's output as a table with columns ``ID`` and ``label``."""
    if tool == "bacphlip":
        # BACPHLIP reports probabilities; the larger one is the call (ties -> Temperate).
        raw = pd.read_csv(path, sep=sep, index_col=0)
        label = np.where(raw["Virulent"] > raw["Temperate"], "Virulent", "Temperate")
        pred = pd.DataFrame({"ID": raw.index, "label": label})
    elif tool == "phacts":
        pred = pd.read_csv(path, sep=sep, header=None, usecols=[0, 1], names=["ID", "label"])
    else:
        id_col, label_col = COLUMNS[tool]
        if short_ids:
            id_col = "sub_ID"
        pred = (pd.read_csv(path, sep=sep, usecols=[id_col, label_col])
                .rename(columns={id_col: "ID", label_col: "label"}))
    pred["label"] = normalise_labels(pred["label"])
    return _drop_duplicate_keys(pred, "ID", str(path))


def build_complete_table(ds: Dataset, base: Path) -> pd.DataFrame:
    """Merge all tool predictions and the ground truth for one dataset.

    RepliDec's output defines the set of IDs; every other tool is left-joined.
    """
    preds = {tool: read_prediction(tool, base / path, sep, short_ids=tool in ds.short_id_tools)
             for tool, (path, sep) in ds.raw.items()}

    table = pd.DataFrame({"ID": preds["replidec"]["ID"]})
    for tool, pred in preds.items():
        if tool in ds.short_id_tools:
            pred["ID"] = pred["ID"].map(match_ids(pred["ID"], table["ID"]))
            pred = pred.dropna(subset=["ID"])
        table = table.merge(pred.rename(columns={"label": tool}), on="ID", how="left")

    # Genome that each row belongs to (identity for genomes, mapping for contigs).
    if ds.contig_map:
        mapping = pd.read_csv(base / ds.contig_map, sep=" ", usecols=["query", "subject_name"])
        mapping = _drop_duplicate_keys(mapping, "query", ds.contig_map)
        table["genome"] = table["ID"].map(mapping.set_index("query")["subject_name"])
    else:
        table["genome"] = table["ID"]

    truth = pd.read_csv(base / ds.truth, sep="\t")
    truth.columns = ["genome", "replication"]
    if ds.truth_ids_are_substrings:
        truth["genome"] = truth["genome"].map(
            match_ids(truth["genome"], table["genome"].dropna().unique()))
        truth = truth.dropna(subset=["genome"])
    truth["replication"] = normalise_labels(truth["replication"])
    truth = _drop_duplicate_keys(truth, "genome", ds.truth)
    return table.merge(truth, on="genome", how="left")


# --------------------------------------------------------------------------- #
# Step 2: scoring
# --------------------------------------------------------------------------- #

def find_table(base: Path, name: str) -> Path:
    for ext in (".tsv", ".csv"):
        path = base / "complete_tables" / f"{name}{ext}"
        if path.exists():
            return path
    raise FileNotFoundError(f"No complete table for '{name}' in {base / 'complete_tables'}")


def load_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t" if path.suffix == ".tsv" else ",")
    return df.loc[:, ~df.columns.str.startswith("Unnamed")]  # stray index columns


def prepare(table: pd.DataFrame, phabox_unknown: str = "wrong"):
    """Normalise labels, resolve PhaBOX "Unknown" calls and drop incomplete rows.

    phabox_unknown="wrong": an Unknown call counts as an error (set to a label
    that differs from the truth); "keep": leave it as its own class.
    Returns the cleaned table and the list of tools it contains.
    """
    df = table.copy()
    tools = [t for t in TOOLS if t in df]
    for col in tools + ["replication"]:
        df[col] = normalise_labels(df[col])

    if "phabox" in tools and phabox_unknown == "wrong":
        unknown = df["phabox"].eq("Unknown")
        df.loc[unknown, "phabox"] = df.loc[unknown, "replication"].map(WRONG_LABEL)

    incomplete = df[tools + ["replication"]].isna().any(axis=1)
    if incomplete.any():
        warnings.warn(f"Dropping {incomplete.sum()} rows with a missing prediction or true label")
    return df[~incomplete], tools


def evaluate(df: pd.DataFrame, tools: list, binary: bool = False) -> pd.DataFrame:
    """F1, accuracy, sensitivity (recall) and MCC for every tool."""
    if binary:
        # Same rows for every tool: drop Chronic according to the truth and to
        # the two RepliDec variants (as in the original analysis).
        cols = [c for c in ("replication", "replidec", "replidec_plus") if c in df]
        df = df[~df[cols].eq("Chronic").any(axis=1)]
    kwargs = {"pos_label": "Temperate"} if binary else {"average": "weighted"}

    rows = []
    for tool in tools:
        truth, pred = df["replication"], df[tool]
        rows.append({
            "tool": tool,
            "F1_score": f1_score(truth, pred, **kwargs),
            "accuracy": accuracy_score(truth, pred),
            "sensitivity": recall_score(truth, pred, **kwargs),
            "mcc": matthews_corrcoef(truth, pred),
        })
    return pd.DataFrame(rows)


def plot_scores(scores: dict, out_path: Path) -> None:
    """One row per entry of ``scores`` (genomes, contigs), one column per metric."""
    long = pd.concat([s.assign(group=g) for g, s in scores.items()])
    long = long.melt(id_vars=["tool", "group"], value_vars=METRICS, var_name="metric")
    long["tool"] = long["tool"].map(DISPLAY_NAMES)
    long["value"] *= 100

    fig, axes = plt.subplots(len(scores), len(METRICS), figsize=(25, 10), squeeze=False)
    handles = labels = None
    for row, group in enumerate(scores):
        for col, metric in enumerate(METRICS):
            ax = axes[row, col]
            sns.barplot(data=long[(long["group"] == group) & (long["metric"] == metric)],
                        x="group", y="value", hue="tool",
                        hue_order=list(DISPLAY_NAMES.values()), palette=COLORS,
                        alpha=0.8, linewidth=2, edgecolor="white", ax=ax)
            ax.set_ylabel(f"{metric} (%)", fontsize=14)
            ax.set_xlabel("")
            ax.set_xticks([])
            ax.set_ylim(0, 100)
            ax.tick_params(labelsize=12)
            for side in ("left", "bottom"):
                ax.spines[side].set_linewidth(2)
            sns.despine(ax=ax)

            if col == 0:  # panel letter (A, B, ...) outside the first axis of each row
                ax.text(-0.25, 1.05, "ABCDEFGH"[row], transform=ax.transAxes,
                        fontsize=24, fontweight="bold", va="bottom", ha="right")
            if handles is None:
                handles, labels = ax.get_legend_handles_labels()
            ax.get_legend().remove()

    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.08),
               ncol=len(labels), frameon=False, fontsize=14)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def run_scoring(base: Path, out_dir: Path, binary: bool, phabox_unknown: str) -> None:
    suffix = "_binary" if binary else ""
    (out_dir / "score_tables").mkdir(parents=True, exist_ok=True)
    for benchmark in ("mavrich", "refseq"):
        scores = {}
        for kind in ("genomes", "contigs"):
            name = f"{benchmark}_{kind}"
            df, tools = prepare(load_table(find_table(base, name)), phabox_unknown)
            scores[kind] = evaluate(df, tools, binary)
            scores[kind].to_csv(out_dir / "score_tables" / f"{name}{suffix}.csv", index=False)
            print(f"\n{name}{suffix}\n{scores[kind].round(3).to_string(index=False)}")
        plot_scores(scores, out_dir / f"{benchmark}_scores{suffix}.pdf")


# --------------------------------------------------------------------------- #
# Command line
# --------------------------------------------------------------------------- #

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["build", "score"])
    parser.add_argument("--base-dir", type=Path, required=True,
                        help="directory containing the raw tool results")
    parser.add_argument("--out-dir", type=Path, default=Path("results"),
                        help="where score tables and figures are written (score)")
    parser.add_argument("--binary", action="store_true",
                        help="Temperate vs Virulent only, Chronic excluded (score)")
    parser.add_argument("--phabox-unknown", choices=["wrong", "keep"], default="wrong",
                        help="count PhaBOX 'Unknown' calls as errors (default) or keep as a class (score)")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.command == "build":
        out = args.base_dir / "complete_tables"
        out.mkdir(exist_ok=True)
        for ds in DATASETS.values():
            if ds.raw is None:
                continue
            table = build_complete_table(ds, args.base_dir)
            table.to_csv(out / f"{ds.name}.tsv", sep="\t", index=False)
            print(f"{ds.name}: {len(table)} rows -> {out / (ds.name + '.tsv')}")
    else:
        run_scoring(args.base_dir, args.out_dir, args.binary, args.phabox_unknown)


if __name__ == "__main__":
    main()
