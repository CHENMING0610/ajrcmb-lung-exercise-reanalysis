"""Extract the Fads1 source cells from the publisher REDs Table S2A workbook."""

import argparse
import csv
import hashlib
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

SHA256 = '984c1fbb95a4865abc87b8800bd618e9fef0f7f59e09be93ba147bf10f447e86'
TARGET = 'ENSMUSG00000010663'
SYMBOL = 'Fads1'


def locate_rows(path):
    # The publisher worksheet has more than 11 million cells. Scan its first
    # two shared-string IDs per row, then decode the headers and target row.
    with ZipFile(path) as archive:
        shared = ET.fromstring(archive.read('xl/sharedStrings.xml'))
        values = [''.join(entry.itertext()) for entry in shared]
        ids = {str(i).encode() for i, label in enumerate(values) if label in (TARGET, SYMBOL)}
        if not ids:
            raise ValueError('Missing Fads1 ID and symbol in shared strings')
        match = re.compile(rb'<c r="([AB])([0-9]+)"[^>]*\bt="s"[^>]*><v>([0-9]+)</v></c>')
        pending = b''
        known = set()
        with archive.open('xl/worksheets/sheet1.xml') as sheet_xml:
            while chunk := sheet_xml.read(1024 * 1024):
                raw = pending + chunk
                for hit in match.finditer(raw):
                    if hit[3] in ids:
                        known.add(int(hit[2]))
                pending = raw[-160:]
        return sorted(known)


def extract(workbook, models):
    with workbook.open('rb') as stream:
        if hashlib.file_digest(stream, 'sha256').hexdigest() != SHA256:
            raise ValueError('Publisher workbook hash does not match expected Mendeley v3 hash')
    rows = locate_rows(workbook)
    if not rows:
        raise ValueError('No candidate row located')
    sheet = load_workbook(workbook, read_only=True, data_only=True)['Table S2A']
    header = next(sheet.iter_rows(min_row=3, max_row=3, values_only=True))
    with models.open() as stream:
        estimates = {(r['endpoint'], r['contrast']): r for r in csv.DictReader(stream, delimiter='\t')
                     if r['cohort'] == 'REDs' and r['scaling'] == 'TMM'}
    outputs = []
    for row_index in rows:
        row = next(sheet.iter_rows(min_row=row_index, max_row=row_index, values_only=True))
        if TARGET not in row[:2] and SYMBOL not in row[:2]:
            continue
        if row[0] != TARGET or row[1] != SYMBOL:
            raise ValueError(f'Unexpected identifiers at target row {row_index}: {row[:2]}')
        for organ, abbreviation in [('Lung', 'LUN'), ('Heart', 'HEA'), ('Liver', 'LIV')]:
            for sex in ['Female', 'Male']:
                prefix = f'{abbreviation}_{sex[0]}'
                fc = header.index(f'{prefix}.log2FoldChange')
                se = header.index(f'{prefix}.lfcSE')
                p = header.index(f'{prefix}.pvalue')
                padj = header.index(f'{prefix}.padj')
                model = estimates[organ, sex.lower()]
                outputs.append({'organ': organ, 'sex': sex, 'symbol': SYMBOL,
                                'ensembl_id': TARGET, 'source_sheet': sheet.title, 'source_row': row_index,
                                'fc_cell': f'{get_column_letter(fc + 1)}{row_index}',
                                'padj_cell': f'{get_column_letter(padj + 1)}{row_index}',
                                'published_logfc': row[fc], 'published_lfcse': row[se],
                                'published_p': row[p], 'published_padj': row[padj],
                                'reanalysis_estimate': model['estimate'], 'reanalysis_lower': model['lower'],
                                'reanalysis_upper': model['upper']})
    if len(outputs) != 6 or len({(r['organ'], r['sex']) for r in outputs}) != 6:
        raise ValueError(f'Expected six tissue-by-sex source rows, found {len(outputs)}')
    return sorted(outputs, key=lambda r: (['Lung', 'Heart', 'Liver'].index(r['organ']), r['sex']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source_workbook', type=Path)
    parser.add_argument('study_models', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    extracted = extract(args.source_workbook, args.study_models)
    with args.output.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, delimiter='\t', fieldnames=list(extracted[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(extracted)
