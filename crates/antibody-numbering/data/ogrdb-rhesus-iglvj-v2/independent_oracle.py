"""All-record literal oracle independent of curate.py; no native/scientific code.

Pass captured gc.prt and set96 HTML paths explicitly. This reader derives V CDR
bounds from gapped columns, not the producer's delineation-to-protein conversion.
"""
from pathlib import Path
from html.parser import HTMLParser
import argparse
import hashlib
import json
import re

ROOT = Path(__file__).parent

class SourceTable(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, attributes):
        if tag == 'tr':
            self.row = []
        elif tag == 'td' and self.row is not None:
            self.cell = ''

    def handle_data(self, text):
        if self.cell is not None:
            self.cell += text

    def handle_endtag(self, tag):
        if tag == 'td' and self.cell is not None:
            self.row.append(self.cell.strip())
            self.cell = None
        elif tag == 'tr' and self.row is not None:
            self.rows.append(self.row)
            self.row = None

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--genetic-code', type=Path, required=True)
    parser.add_argument('--web-table', type=Path, required=True)
    options = parser.parse_args()
    gc = options.genetic_code.read_bytes()
    assert hashlib.sha256(gc).hexdigest() == '2aecbdd09ecc5e0d233c105090a593737298ef93d88f6bc0c1bef26df6051a04'
    text = gc.decode()
    block = text[text.index('ncbieaa'):text.index('ncbieaa') + 600]
    amino = re.search(r'ncbieaa\s+"([A-Z*]+)"', block).group(1)
    bases = [re.search(r'Base' + str(n) + r'\s+([TCAG]+)', block).group(1) for n in [1, 2, 3]]
    table = {''.join(codon): aa for codon, aa in zip(zip(*bases), amino)}
    def translate(dna):
        return ''.join(table[dna[n:n + 3]] for n in range(0, len(dna) - 2, 3))
    html = options.web_table.read_bytes()
    assert hashlib.sha256(html).hexdigest() == '388e291b26d4945231aa7d91a493974f581fc81436b9070225e09998da4de04b'
    parsed = SourceTable()
    parsed.feed(html.decode())
    rows = [row for row in parsed.rows if len(row) == 23 and row[0].startswith('IGL')]
    web = {row[0]: row for row in rows}
    assert len(rows) == len(web) == 437
    records = {}
    for block in (ROOT / 'gapped.fasta').read_text().split('>')[1:]:
        label, *lines = block.splitlines()
        assert label not in records
        records[label] = ''.join(lines)
    assert hashlib.sha256((ROOT / 'source.json').read_bytes()).hexdigest() == '99ddd02166818417790c3ab6d7162dc64af0b0643ac89df0f1f00e06e15e97e5'
    assert hashlib.sha256((ROOT / 'gapped.fasta').read_bytes()).hexdigest() == 'eda5754afd0a89ac781798354fccf97ed1f2895bd9728a3e8c1f363b1c605724'
    source = json.loads((ROOT / 'source.json').read_bytes())['GermlineSet'][0]
    assert len(source['allele_descriptions']) == len(records) == 437
    facts = []
    for a in sorted(source['allele_descriptions'], key=lambda row: row['allele_description_ref']):
        dna, gapped, row = a['coding_sequence'], records[a['label']], web[a['label']]
        assert dna == gapped.replace('.', '')
        assert dna == a['sequence'][a['gene_start'] - 1:a['gene_end']]
        assert row[21] == a['sequence'] and row[22] == gapped
        assert int(row[1]) == a['release_version']
        item = dict(allele_ref=a['allele_description_ref'], allele_id=a['allele_description_id'],
                    label=a['label'], release_version=int(a['release_version']),
                    sequence_type=a['sequence_type'], api_functional=a['functional'],
                    web_functionality=row[5], original_sequence=a['sequence'],
                    gene_start=a['gene_start'], gene_end=a['gene_end'], coding_dna=dna,
                    coding_translations=[translate(dna[n:]) for n in range(3)])
        if a['sequence_type'] == 'V':
            prefix = gapped[:312]
            codons = [prefix[n:n + 3] for n in range(0, 312, 3)]
            protein = ''.join('-' if codon == '...' else table[codon] for codon in codons)
            cdrs = []
            for kind, first, last in [(1, 27, 38), (2, 56, 65)]:
                start = len(prefix[:(first - 1) * 3].replace('.', '')) // 3
                end = len(prefix[:last * 3].replace('.', '')) // 3
                d = a['v_gene_delineations'][0]
                assert d[f'cdr{kind}_start'] == start * 3 + 1
                assert d[f'cdr{kind}_end'] == end * 3
                cdrs.append(dict(kind=kind, start=start, end=end))
            assert a['v_gene_delineations'][0]['fwr3_end'] == len(prefix.replace('.', ''))
            atypical = [(position, protein[position - 1], canonical)
                        for position, canonical in [(23, 'C'), (41, 'W'), (104, 'C')]
                        if protein[position - 1] != canonical]
            admitted = a['functional'] and row[5] in ['F', 'ORF'] and not atypical and '*' not in protein
            item.update(aligned_nucleotides=prefix, aligned_protein=protein,
                        cdrs=cdrs, atypical_anchors=atypical, admitted=admitted)
        else:
            anchor = a['j_cdr3_end'] - 1
            complete = (len(dna) - anchor) // 3
            fr4 = translate(dna[anchor:anchor + complete * 3])
            admitted = a['functional'] and row[5] in ['F', 'ORF'] and len(fr4) == 10 and fr4[:2] == 'FG' and fr4[3] == 'G' and '*' not in fr4
            item.update(raw_frame=a['j_codon_frame'], declared_anchor=a['j_cdr3_end'],
                        anchor_offset=anchor, fr4_protein=fr4,
                        fr4_nucleotides=dna[anchor:anchor + complete * 3],
                        trailing_nucleotides=dna[anchor + complete * 3:], admitted=admitted)
        facts.append(item)
    assert sum(row['admitted'] and row['sequence_type'] == 'V' for row in facts) == 398
    assert sum(row['admitted'] and row['sequence_type'] == 'J' for row in facts) == 14
    assert sum(not row['admitted'] for row in facts) == 25
    output = dict(scope='Independent source-coordinate/translation observations; not a second numbering matcher',
                  code1_sha256=hashlib.sha256(gc).hexdigest(), web_sha256=hashlib.sha256(html).hexdigest(),
                  records=facts)
    (ROOT / 'independent-oracle.json').write_text(json.dumps(output, separators=(',', ':')) + '\n')
    print('independent allele facts', len(facts))

if __name__ == '__main__':
    main()
