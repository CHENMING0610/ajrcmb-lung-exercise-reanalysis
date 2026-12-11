"""Extract the reported Many et al. eight-week lung RNA contrasts from the source XLSX."""
import argparse
import csv
import re
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

XML = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
DOC_REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
PKG_REL = "{http://schemas.openxmlformats.org/package/2006/relationships}"
CONTRASTS = {
    "3A": {"F_8W - F_SED": "Female", "M_8W - M_SED": "Male"},
    "5A": {"(M_8W - M_SED) - (F_8W - F_SED)": "Male minus female"},
}
COLUMN_NAMES = {
    "A": "contrast", "B": "featureName", "D": "gene_symbol",
    "F": "logFC", "K": "P.Value", "L": "adj.P.Val",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with ZipFile(args.workbook) as book, args.output.open("w", newline="") as out:
        refs = ET.parse(book.open("xl/_rels/workbook.xml.rels")).getroot()
        paths = {
            ref.get("Id"): "xl/" + ref.get("Target")
            for ref in refs.findall(PKG_REL + "Relationship")
        }
        workbook = ET.parse(book.open("xl/workbook.xml")).getroot()
        sheet_paths = {
            sheet.get("name"): paths[sheet.get(DOC_REL + "id")]
            for sheet in workbook.find(XML + "sheets")
        }
        strings = [
            "".join(t.text or "" for t in entry.iter(XML + "t"))
            for entry in ET.parse(book.open("xl/sharedStrings.xml")).getroot()
        ]

        def value(cell):
            raw = cell.findtext(XML + "v")
            if cell.get("t") == "s":
                return strings[int(raw)]
            return raw

        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["sheet", "excel_row", "sample_contrast", "rat_id", "symbol",
                         "published_logFC", "published_nominal_p", "published_adjusted_p"])
        for sheet, contrasts in CONTRASTS.items():
            with book.open(sheet_paths[sheet]) as stream:
                for _, row in ET.iterparse(stream, events=("end",)):
                    if row.tag != XML + "row":
                        continue
                    number = int(row.get("r"))
                    first = row.find(XML + "c")
                    label = value(first)
                    if number > 1 and label not in contrasts:
                        row.clear()
                        continue
                    cells = {}
                    for cell in row.findall(XML + "c"):
                        col = re.match(r"[A-Z]+", cell.get("r")).group()
                        if col in COLUMN_NAMES:
                            cells[col] = value(cell)
                    if number == 1:
                        assert cells == COLUMN_NAMES
                    elif cells.get("B") and re.fullmatch(r"ENSRNOG\d{11}", cells["B"]):
                        writer.writerow([sheet, number, contrasts[label],
                                         *(cells.get(col) for col in ("B", "D", "F", "K", "L"))])
                    row.clear()


if __name__ == "__main__":
    main()
