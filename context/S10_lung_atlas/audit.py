#!/usr/bin/env python3
"""Audit Supplement Table S10 from frozen cell-type UMI totals."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


BRANCH = Path(__file__).resolve().parent
RAT_TAGS = ("1_Bar1", "1_Bar2", "3_Bar19", "3_Bar20")
CAPILLARY_TYPES = {"gCap", "gCap ERG"}
EXPECTED_CAPILLARY_TOTALS = [(44, 105), (67, 129), (75, 234), (86, 203)]
EXPECTED_FRACTIONS = ["41.9", "51.9", "32.1", "42.4"]


def read_totals():
    with (BRANCH / "cell_type_totals.tsv").open(newline="") as handle:
        profiles = defaultdict(dict)
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["species"], row["gene"], row["cell_label"])
            unit = row["unit"]
            n, library, count, detected = [
                int(row[field]) for field in ("n_cells", "library_size", "gene_count", "n_detected")
            ]
            assert unit not in profiles[key], f"Repeated cell type and unit: {key}, {unit}"
            assert 0 <= detected <= n and 0 <= count <= library
            assert (n == 0) == (library == 0)
            profiles[key][unit] = (n, library, count, detected)
    return profiles


def write_tsv(path, names, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(names)
        writer.writerows(rows)


def audit(out):
    out.mkdir(parents=True, exist_ok=True)
    profiles = read_totals()
    units = {"rat": set(RAT_TAGS), "human": {"D1", "D2", "D3"}}
    eligible = defaultdict(list)
    target_counts = dict.fromkeys(RAT_TAGS, 0)
    all_counts = dict.fromkeys(RAT_TAGS, 0)
    label_count = defaultdict(int)
    cell_rows = []
    for (species, gene, label), values in sorted(profiles.items()):
        assert set(values) == units[species], f"Missing units for {species}, {gene}, {label}"
        label_count[species, gene] += 1
        is_eligible = min(x[0] for x in values.values()) >= 20
        for unit, (n, library, count, detected) in sorted(values.items()):
            cpm = 1e6 * count / library if library else None
            cell_rows.append((species, gene, unit, label, n, library, count, detected, cpm, is_eligible))
            if is_eligible:
                eligible[species, gene, unit].append((cpm, label))
            if species == "rat" and gene == "Fads1":
                all_counts[unit] += count
                if label in CAPILLARY_TYPES:
                    target_counts[unit] += count
    assert label_count == {("rat", "Cyp4b1"): 44, ("rat", "Fads1"): 44,
                           ("human", "Cyp4b1"): 57, ("human", "Fads1"): 57}
    assert [(target_counts[u], all_counts[u]) for u in RAT_TAGS] == EXPECTED_CAPILLARY_TOTALS
    fractions = [f"{100 * target_counts[u] / all_counts[u]:.1f}" for u in RAT_TAGS]
    assert fractions == EXPECTED_FRACTIONS
    ranks = []
    top = {}
    for (species, gene, unit), records in sorted(eligible.items()):
        records = sorted(records, key=lambda record: (-record[0], record[1]))
        assert len(records) == (20 if species == "rat" else 25)
        for index, (cpm, label) in enumerate(records, 1):
            if index == 1 or cpm != previous_cpm:
                rank = index
            previous_cpm = cpm
            ranks.append((species, gene, unit, label, cpm, rank))
        top[species, gene, unit] = [label for cpm, label in records if cpm == records[0][0]]
    assert [top["rat", "Fads1", u] for u in RAT_TAGS] == [["gCap"], ["gCap ERG"], ["gCap ERG"], ["gCap"]]
    assert [top["rat", "Cyp4b1", u] for u in RAT_TAGS] == [["Matrix Fibroblast"], ["Matrix Fibroblast"], ["AT2-a"], ["AT2-a"]]
    assert all(top["human", "Cyp4b1", u] == ["Alveolar Epithelial Type 1"] for u in units["human"])
    write_tsv(out / "S10_capillary_Fads1_umi_fractions.tsv",
              ("author_control_tag", "gCap_or_gCap_ERG_Fads1_UMI", "all_cell_type_Fads1_UMI", "percent"),
              ((u, target_counts[u], all_counts[u], pct) for u, pct in zip(RAT_TAGS, fractions)))
    write_tsv(out / "S10_eligible_cell_type_ranks.tsv", ("species", "gene", "unit", "cell_label", "CPM", "rank"), ranks)
    write_tsv(out / "S10_all_cell_type_cpm.tsv",
              ("species", "gene", "unit", "cell_label", "n_cells", "library_UMIs", "gene_UMIs", "n_detected", "CPM", "eligible"), cell_rows)
    print("PASS. Recalculated the four Table S10 fractions and verified the reported highest eligible cell-type ranks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    audit(parser.parse_args().output_dir)
