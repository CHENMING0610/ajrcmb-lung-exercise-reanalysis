"""Check frozen cross-layer identities against refits and replay cell-level summaries."""

from collections import defaultdict
import csv
from math import isclose
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
workspace = root / "data/frozen/workspace"
replay = Path(sys.argv[1])


def records(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def truth(value):
    return value.lower() == "true"


def negative_hit(row, effect):
    return row["padj_fixed_family"] != "NA" and float(row["padj_fixed_family"]) < .05 and float(row[effect]) < 0


inter = workspace / "project/ajrcmb_submission/intersection_colocalization/results"
identity = [r for r in records(inter / "bulk_gene_level_intersections.tsv")
            if truth(r["primary_intersection_eligible"])]
assert len(identity) == len({r["gene_id"] for r in identity}) == 8753
rna = {r["gene_id"]: r for r in records(replay / "rat/primary_rna.tsv")}
protein = {r["feature_ID"]: r for r in records(replay / "rat/protein20_all_features.tsv")}
for tag, count, expected in (
    ("member_PI", 57, set()),
    ("member_cholesterol", 18, set()),
    ("member_lipid", 308, {"Cyp4b1", "Fads1"}),
):
    subset = [r for r in identity if truth(r[tag])]
    dual = {r["gene_symbol"] for r in subset
            if negative_hit(rna[r["gene_id"]], "log2FoldChange")
            and negative_hit(protein[r["feature_ID"]], "estimate")}
    assert len(subset) == count and dual == expected
    print(tag, len(subset), sorted(dual))

cells = records(root / "data/derived/cell_results/cell_reference_by_unit.tsv")
pair_values = defaultdict(dict)
for r in cells:
    if r["resolution"] != "lineage" or not truth(r["eligible_ge20_in_all_units"]):
        continue
    computed = 1e6 * int(r["gene_count"]) / int(r["library_size"])
    assert isclose(computed, float(r["cpm"]), rel_tol=5e-9, abs_tol=1e-12)
    pair_values[(r["species"], r["gene"], r["unit"])][r["lineage"]] = computed
for species, expected_units in (("rat", 4), ("human", 3)):
    for gene in ("Cyp4b1", "Fads1"):
        profiles = [v for (s, g, unit), v in pair_values.items() if s == species and g == gene]
        assert len(profiles) == expected_units and all(v["Epithelial"] > v["Lymphoid"] for v in profiles)
        print(species, gene, "higher epithelial CPM", len(profiles), "of", expected_units)

for species in ("human", "rat"):
    rows = records(inter / f"{species}_shared_program_scores.tsv")
    props = [r for r in rows if r["lineage"] in {"Lymphoid", "Epithelial"}]
    for program, lineage in (("PI", "Lymphoid"), ("cholesterol", "Epithelial")):
        for method in ("log2_CPM_centered", "rank_shared12405_centered"):
            scores = [float(r["score"]) for r in props if r["program"].lower() == program.lower()
                      and r["lineage"] == lineage and r["method"] == method]
            assert len(scores) == (3 if species == "human" else 4) and sum(scores) > 0
            print(species, program, lineage, method, sum(scores) / len(scores))
