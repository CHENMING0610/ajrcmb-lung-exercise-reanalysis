#!/usr/bin/env python3
"""Describe post hoc Cyp4b1/Fads1 expression in two independent lung references."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

GENES = {
    "Cyp4b1": ("ENSRNOG00000055078", "CYP4B1"),
    "Fads1": ("ENSRNOG00000020480", "FADS1"),
}
LINEAGES = ["Epithelial", "Endothelial", "Mesenchymal", "Myeloid", "Lymphoid"]
MIN_CELLS = 20


def read_tsv(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False)


def rat_cells(workspace, branch):
    index = read_tsv(branch / "data_audit/control_barcode_index.tsv")
    original_path = workspace / "project/ajrcmb_submission/reference/inputs/GSE307675_cell_metadata.tsv.gz"
    with gzip.open(original_path, "rt") as source:
        names = ["cell_barcode"] + source.readline().rstrip("\n").split("\t")
    original = pd.read_csv(
        original_path, sep="\t", names=names, skiprows=1,
        dtype={"Experiment": str, "Annotation": str},
    )
    control = original.loc[original.Sample == "Ctrl"].set_index("cell_barcode")
    control = control.loc[index.cell_barcode]
    assert len(control) == len(index) == 8383
    assert not index.cell_barcode.duplicated().any()
    assert (control.Experiment + "_" + control.Annotation).tolist() == index.author_control_unit.tolist()
    assert control.CellType.tolist() == index.author_celltype.tolist()
    mapping_path = branch / "data_audit/proposed_author_lineage_map.tsv"
    mapping = read_tsv(mapping_path).set_index("author_celltype").proposed_lineage
    assert index.author_celltype.map(mapping).equals(index.proposed_lineage)

    archive_path = branch / "results/rat_pseudobulk_features.tsv"
    archived_features = read_tsv(archive_path)
    inputs = [original_path, mapping_path, archive_path, branch / "data_audit/control_barcode_index.tsv"]
    frames = []
    for filename, subset in index.groupby("matrix_file"):
        path = workspace / filename
        inputs.append(path)
        with h5py.File(path) as source:
            matrix = source["matrix"]
            feature_ids = matrix["features/id"].asstr()[:]
            feature_names = matrix["features/name"].asstr()[:]
            assert feature_ids.tolist() == archived_features.gene_id.tolist()
            assert feature_names.tolist() == archived_features.symbol.tolist()
            idx = subset.matrix_column_0based.to_numpy()
            assert np.unique(idx).size == idx.size
            assert matrix["barcodes"].asstr()[:][idx].tolist() == subset.matrix_barcode.tolist()
            indptr = matrix["indptr"][:]
            genes = matrix["indices"][:]
            values = matrix["data"][:]
            assert np.issubdtype(values.dtype, np.integer) and values.min() >= 0
            cutoffs = zip(indptr[idx], indptr[idx + 1])
            target_index = {}
            for gene, (stable_id, _) in GENES.items():
                matches = np.flatnonzero((feature_ids == stable_id) & (feature_names == gene))
                assert matches.size == 1 and (feature_names == gene).sum() == 1
                target_index[gene] = matches.item()
            frame = pd.DataFrame({
                "unit": subset.author_control_unit.to_numpy(),
                "fine": subset.author_celltype.to_numpy(),
                "lineage": subset.proposed_lineage.to_numpy(),
                "library_size": np.zeros(idx.size, dtype=np.int64),
                **{gene: np.zeros(idx.size, dtype=np.int64) for gene in GENES},
            })
            for row, (start, end) in enumerate(cutoffs):
                this_genes = genes[start:end]
                counts = values[start:end]
                frame.loc[row, "library_size"] = counts.sum(dtype=np.int64)
                for gene, feature in target_index.items():
                    frame.loc[row, gene] = counts[this_genes == feature].sum(dtype=np.int64)
            frames.append(frame)
    cells = pd.concat(frames, ignore_index=True)
    assert cells.unit.nunique() == 4 and cells.fine.nunique() == 44
    assert cells.lineage.isin(LINEAGES).sum() == 8340
    assert (cells.library_size > 0).all()
    return cells, inputs


def human_cells(workspace, branch):
    qc_path = branch / "results/human_column_qc.tsv.gz"
    frozen_path = branch / "source_research/travaglini_lung_cells_frozen.tsv"
    ortholog_path = branch / "method_review/independent_shared_mapping.tsv"
    expr_path = workspace / "tmp/intersection_sources/trav10x_exprMatrix.tsv.gz"
    qc = read_tsv(qc_path).sort_values("matrix_column_zero_based")
    assert qc.matrix_column_zero_based.tolist() == list(range(len(qc)))
    frozen = read_tsv(frozen_path)
    joined = qc.set_index("cell_id").loc[frozen.cell_id]
    for column in ["matrix_column_zero_based", "donor", "canonical_cell_type", "lineage"]:
        assert joined[column].tolist() == frozen[column].tolist()
    assert joined.tissue.eq("lung").all() and len(joined) == 60993
    orthologs = read_tsv(ortholog_path).set_index("rat_gene_id")
    features = {}
    for gene, (rat_id, human_gene) in GENES.items():
        match = orthologs.loc[rat_id]
        assert match.status == "PASS_SHARED_STRICT_1TO1"
        assert match.human_feature == f"{human_gene}|{human_gene}"
        features[match.human_feature.encode()] = gene
    target_counts = {}
    with gzip.open(expr_path, "rb") as source:
        feature, *columns = source.readline().decode().rstrip("\r\n").split("\t")
        assert feature == "gene" and columns == qc.cell_id.tolist()
        for line in source:
            feature, _, values = line.rstrip(b"\r\n").partition(b"\t")
            if feature not in features:
                continue
            assert not values.translate(None, b"0123456789\t")
            counts = np.fromstring(values, dtype=np.int64, sep="\t")
            assert counts.size == len(columns)
            target_counts[features[feature]] = counts[frozen.matrix_column_zero_based]
            if len(target_counts) == len(GENES):
                break
    assert set(target_counts) == set(GENES)
    cells = pd.DataFrame({
        "unit": joined.donor.to_numpy().astype(str),
        "fine": joined.canonical_cell_type.to_numpy(),
        "lineage": joined.lineage.to_numpy(),
        "library_size": joined.matrix_total_UMI.to_numpy(),
        **target_counts,
    })
    assert cells.unit.nunique() == 3 and cells.fine.nunique() == 57
    assert cells.lineage.isin(LINEAGES).sum() == 60953
    assert (cells.library_size > 0).all()
    return cells, [qc_path, frozen_path, ortholog_path, expr_path]


def summarize(cells, species):
    rows = []
    for resolution in ["lineage", "fine"]:
        source = cells[cells.lineage.isin(LINEAGES)] if resolution == "lineage" else cells
        for label in sorted(source[resolution].unique()):
            label_rows = source[source[resolution] == label]
            lineage = label_rows.lineage.unique().item()
            for unit in sorted(cells.unit.unique()):
                group = label_rows[label_rows.unit == unit]
                library_size = int(group.library_size.sum())
                for gene in GENES:
                    gene_counts = int(group[gene].sum())
                    detected = int(group[gene].gt(0).sum())
                    rows.append({
                        "species": species, "resolution": resolution, "unit": unit, "cell_label": label,
                        "lineage": lineage, "gene": gene, "n_cells": len(group), "library_size": library_size,
                        "gene_count": gene_counts, "n_detected": detected,
                        "cpm": 1e6 * gene_counts / library_size if library_size else np.nan,
                        "fraction_detected": detected / len(group) if len(group) else np.nan,
                    })
    results = pd.DataFrame(rows)
    groups = ["species", "resolution", "cell_label", "gene"]
    results["eligible_ge20_in_all_units"] = results.groupby(groups).n_cells.transform("min").ge(MIN_CELLS)
    return results


def verify_aggregation(rat, human, branch):
    results = branch / "results"
    rows = read_tsv(results / "rat_pseudobulk_columns.tsv")
    features = read_tsv(results / "rat_pseudobulk_features.tsv").set_index("gene_id")
    data = np.load(results / "rat_pseudobulk_counts.npz", allow_pickle=False)["counts"]
    assert len(rows) == 100 and data.shape == (25400, 100)
    for record in rows.itertuples(index=False):
        actual = rat[
            rat.resolution.eq(record.resolution) & rat.unit.eq(record.unit) &
            rat.cell_label.eq(record.cell_type)
        ].set_index("gene")
        assert actual.eligible_ge20_in_all_units.all()
        assert actual.n_cells.eq(record.n_cells).all()
        assert actual.library_size.eq(record.library_size).all()
        for gene, (gene_id, _) in GENES.items():
            feature = int(features.loc[gene_id, "feature_index"])
            assert actual.loc[gene, "gene_count"] == data[feature, record.column_index]
    human_counts = read_tsv(results / "human_pseudobulk_raw_counts.tsv").set_index("gene_id")
    human_detected = read_tsv(results / "human_pseudobulk_raw_detected_cells.tsv").set_index("gene_id")
    human_qc = read_tsv(results / "human_pseudobulk_library_qc.tsv")
    assert len(human_qc) == 15
    for record in human_qc.itertuples(index=False):
        actual = human[
            human.resolution.eq("lineage") & human.unit.eq(str(record.donor)) &
            human.cell_label.eq(record.lineage)
        ].set_index("gene")
        assert actual.n_cells.eq(record.n_cells).all()
        assert actual.library_size.eq(record.library_size).all()
        for gene, (_, human_gene) in GENES.items():
            assert actual.loc[gene, "gene_count"] == human_counts.loc[human_gene, record.column_id]
            assert actual.loc[gene, "n_detected"] == human_detected.loc[human_gene, record.column_id]
    human_fine = read_tsv(branch / "source_research/travaglini_canonical_type_coverage_frozen.tsv")
    human_fine = human_fine.set_index("canonical_cell_type").all_three_donors_ge20
    actual = human[human.resolution.eq("fine")].groupby("cell_label").eligible_ge20_in_all_units.first()
    assert actual.equals(human_fine.reindex(actual.index))
    return [
        results / name for name in [
            "rat_pseudobulk_columns.tsv", "rat_pseudobulk_features.tsv", "rat_pseudobulk_counts.npz",
            "human_pseudobulk_raw_counts.tsv", "human_pseudobulk_raw_detected_cells.tsv",
            "human_pseudobulk_library_qc.tsv",
        ]
    ] + [branch / "source_research/travaglini_canonical_type_coverage_frozen.tsv"]


def build_reports(all_rows, branch, output):
    eligible = all_rows[all_rows.eligible_ge20_in_all_units].copy()
    eligible["cpm_rank"] = eligible.groupby(["species", "gene", "resolution", "unit"]).cpm.rank(
        ascending=False, method="min"
    )
    by_label = eligible.groupby(["species", "gene", "resolution", "cell_label", "lineage"]).agg(
        n_units=("unit", "nunique"), n_cells=("n_cells", "sum"),
        min_cells_per_unit=("n_cells", "min"), max_cells_per_unit=("n_cells", "max"),
        units_with_detection=("n_detected", lambda values: values.gt(0).sum()),
        min_cpm=("cpm", "min"), median_cpm=("cpm", "median"), max_cpm=("cpm", "max"),
        min_fraction_detected=("fraction_detected", "min"),
        median_fraction_detected=("fraction_detected", "median"),
        max_fraction_detected=("fraction_detected", "max"),
        units_ranked_first_by_cpm=("cpm_rank", lambda values: values.eq(1).sum()),
        median_cpm_rank=("cpm_rank", "median"),
    ).reset_index()
    by_label.sort_values(
        ["species", "gene", "resolution", "median_cpm"], ascending=[True, True, True, False]
    ).to_csv(output / "cell_reference_summary.tsv", sep="\t", index=False, float_format="%.9g")

    lineage = eligible[eligible.resolution.eq("lineage")].pivot(
        index=["species", "gene", "unit"], columns="lineage", values="cpm"
    ).reset_index()
    lineage["epithelial_minus_lymphoid_log2_cpm1"] = (
        np.log2(lineage.Epithelial + 1) - np.log2(lineage.Lymphoid + 1)
    )
    paths = [branch / f"results/{species}_shared_program_scores.tsv" for species in ["rat", "human"]]
    program = pd.concat([read_tsv(path) for path in paths], ignore_index=True)
    program = program.loc[program.program.eq("PI") & program.lineage.eq("Lymphoid")].copy()
    assert program.members.eq(60).all()
    scores = program.assign(unit=program.donor.astype(str)).pivot(
        index=["species", "unit"], columns="method", values="score"
    ).add_prefix("PI60_lymphoid_").reset_index()
    context = lineage.merge(scores, on=["species", "unit"], validate="many_to_one")
    assert len(context) == len(lineage)
    context.to_csv(output / "epithelial_lymphoid_context.tsv", sep="\t", index=False, float_format="%.9g")
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("handoff_root", type=Path, help="Path of extracted AJRCMB_Complete_Handoff")
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    workspace = args.handoff_root.resolve() / "workspace"
    branch = workspace / "project/ajrcmb_submission/intersection_colocalization"
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)

    rat, rat_inputs = rat_cells(workspace, branch)
    human, human_inputs = human_cells(workspace, branch)
    rat_results = summarize(rat, "rat")
    human_results = summarize(human, "human")
    verify_inputs = verify_aggregation(rat_results, human_results, branch)
    results = pd.concat([rat_results, human_results], ignore_index=True)
    results.to_csv(output / "cell_reference_by_unit.tsv", sep="\t", index=False,
                   na_rep="NA", float_format="%.9g")
    score_inputs = build_reports(results, branch, output)

    inputs = sorted(set(rat_inputs + human_inputs + verify_inputs + score_inputs))
    hashes = {}
    for path in inputs:
        with path.open("rb") as source:
            hashes[str(path.relative_to(workspace))] = hashlib.file_digest(source, "sha256").hexdigest()
    receipt = {
        "inputs_relative_to_handoff_workspace_sha256": hashes,
        "rat_units": int(rat.unit.nunique()), "human_donors": int(human.unit.nunique()),
        "rat_eligible_fine_types": 20, "human_eligible_fine_types": 25,
        "checks": "Rat 100 and human 15 frozen pseudobulk columns reproduced for gene and library counts; human detection reproduced",
        "absence_of_training_contrast": True, "new_p_or_q": False,
    }
    (output / "cell_reference_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
