#!/usr/bin/env python3
import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path


def write_table(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def audit(series_matrix, count_matrix, library_map, output):
    with gzip.open(series_matrix, "rt", encoding="utf-8") as stream:
        keys = defaultdict(list)
        for row in csv.reader(stream, delimiter="\t"):
            if row and row[0].startswith("!Sample_"):
                keys[row[0]].append(row[1:])

    def characteristic(label):
        prefix = label + ": "
        candidates = [row for row in keys["!Sample_characteristics_ch1"] if row[0].startswith(prefix)]
        if len(candidates) != 1 or not all(word.startswith(prefix) for word in candidates[0]):
            raise ValueError("inconsistent characteristic " + label)
        return [word.removeprefix(prefix) for word in candidates[0]]

    library_rows = [row for row in keys["!Sample_description"] if row[0].split("_")[0].isdigit()]
    assert len(library_rows) == 1
    library_names = library_rows[0]
    with gzip.open(count_matrix, "rt", encoding="utf-8-sig") as stream:
        counts = set(next(csv.reader(stream)))
    count_labels = [value.removeprefix("X") for value in counts if value not in {"ENSMUSG", "Symbol"}]
    assert len(count_labels) == len(library_names) and set(count_labels) == set(library_names)
    requested_tissues = {"Lung", "Heart", "Liver"}
    meta = {}
    tissues_by_id = defaultdict(Counter)
    annotations = [characteristic(key) for key in ("tissue", "Sex", "treatment", "zeitgeber time")]
    assert all(len(values) == len(library_names) for values in annotations)
    for name, tissue, sex, arm, zt in zip(library_names, *annotations):
        identifier = name.split("_")[0]
        assert (sex, arm, zt) == meta.setdefault(identifier, (sex, arm, zt))
        tissues_by_id[identifier][tissue] += 1

    complete = {identifier for identifier, organs in tissues_by_id.items()
                if all(organs[tissue] == 1 for tissue in requested_tissues)}
    with library_map.open() as stream:
        manuscript_ids = {record["pid"] for record in csv.DictReader(stream, delimiter="\t")
                          if record["cohort"] == "REDs"}
    assert manuscript_ids == complete
    for tissue in requested_tissues:
        assert {identifier for identifier, organs in tissues_by_id.items() if organs[tissue] > 0} == complete

    aggregate = Counter()
    animal_source = []
    for identifier in sorted(meta, key=int):
        status = "three_target_organs" if identifier in complete else "other_organs_only"
        sex, arm, zt = meta[identifier]
        aggregate[status, sex, arm, zt] += 1
        animal_source.append((identifier, sex, arm, zt, status, len(tissues_by_id[identifier]),
                              ",".join(sorted(tissues_by_id[identifier]))))

    group_summary = []
    for sex in ("female", "male"):
        for arm in ("Control", "Deficient"):
            for zt in ("ZT05", "ZT17"):
                n_target = aggregate["three_target_organs", sex, arm, zt]
                n_other = aggregate["other_organs_only", sex, arm, zt]
                # Original Sample collection and processing gives 10 mice for each sex×arm×ZT.
                group_summary.append((sex, arm, zt, 10, n_target, n_other, n_target + n_other))
    assert len(complete) == 24 and len(meta) == 36
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "reds_selection_public_identifiers.tsv",
                ("public_id", "sex", "original_arm", "zt", "target_organ_coverage", "number_of_tissues",
                 "public_tissues"), animal_source)
    write_table(output / "reds_selection_by_stratum.tsv",
                ("sex", "original_arm", "zt", "source_paper_sacrificed_n", "public_lung_heart_liver_n",
                 "other_public_tissue_ids_n", "any_public_rna_id_n"), group_summary)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python audit_reds_selection.py REPLAY_DIR OUTPUT_DIR")
    replay, destination = map(Path, sys.argv[1:])
    source = replay / "inputs" / "reds"
    audit(source / "GSE243060_series_matrix.txt.gz",
          source / "GSE243060_RED-S_mouse_tissue_expression_raw_counts_v1.csv.gz",
          replay / "results" / "library_map.tsv", destination)
