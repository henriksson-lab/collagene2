#!/usr/bin/env python3
"""Independent literal rat/rabbit/pig IG observations; no curator/native calls."""
from pathlib import Path
import argparse
import hashlib
import json
import re

CODE_SHA256 = '2aecbdd09ecc5e0d233c105090a593737298ef93d88f6bc0c1bef26df6051a04'
RAT_GRID_SHA256 = '7c401a9fe0539db2600ffc6ba904e35032023d88c6debf817c19a464606a90fb'


def bounded(path, maximum):
    with path.open('rb') as handle:
        raw = handle.read(maximum + 1)
    if len(raw) > maximum:
        raise ValueError('independent observation byte bound')
    return raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-directory', type=Path, required=True)
    parser.add_argument('--captures', type=Path, required=True)
    parser.add_argument('--rat-evidence', type=Path, required=True)
    parser.add_argument('--rat-igh-columns', type=Path, required=True)
    parser.add_argument('--genetic-code', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    code_bytes = bounded(args.genetic_code, 64 * 1024)
    assert hashlib.sha256(code_bytes).hexdigest() == CODE_SHA256
    code_text = code_bytes.decode()
    block = code_text[code_text.index('ncbieaa'):code_text.index('ncbieaa') + 600]
    amino = re.search(r'ncbieaa\s+"([A-Z*]+)"', block).group(1)
    bases = [re.search(r'Base' + str(n) + r'\s+([TCAG]+)', block).group(1) for n in [1, 2, 3]]
    code = {''.join(codon): residue for codon, residue in zip(zip(*bases), amino)}

    def translated(dna):
        # X is an explicitly unknown raw codon observation, not an inferred AA.
        return ''.join(code.get(dna[n:n + 3], 'X') for n in range(0, len(dna) - 2, 3))

    evidence_bytes = bounded(args.rat_evidence, 64 * 1024)
    assert hashlib.sha256(evidence_bytes).hexdigest() == RAT_GRID_SHA256
    rat = {record['allele']: record for record in json.loads(evidence_bytes)['records']}
    rat_columns_bytes = bounded(args.rat_igh_columns, 64 * 1024)
    rat_columns = json.loads(rat_columns_bytes)['ordered_labels']
    assert len(rat_columns) == 106
    assert rat_columns[32] == {'number': 32, 'insertion': {'Decimal': 1}}
    assert rat_columns[103] == {'number': 102, 'insertion': {'Letters': 'A'}}
    captures = json.loads(bounded(args.captures, 64 * 1024))
    pins = {Path(row['file']).name: row['sha256'] for row in captures}
    facts = []
    for species, title in [('Rattus_norvegicus', 'rat'), ('Oryctolagus_cuniculus', 'rabbit'), ('Sus_scrofa', 'pig')]:
        for locus in ['IGH', 'IGK', 'IGL']:
            for kind in ['V', 'J']:
                group = locus + kind
                filename = species + '-' + group + '.fasta'
                raw = bounded(args.source_directory / filename, 512 * 1024)
                assert hashlib.sha256(raw).hexdigest() == pins[filename]
                for block in raw.decode().split('>')[1:]:
                    header, *lines = block.splitlines()
                    fields = header.split('|')
                    if fields[-1] == '':
                        fields.pop()
                    assert len(fields) == 15
                    sequence = ''.join(lines).upper()
                    coding = sequence.replace('.', '')
                    phase_text = fields[7].strip()
                    interval = fields[5].strip()
                    declared = [int(n) for n in interval.split('..')] if interval else None
                    assert declared is None or len(declared) == 2
                    partial = fields[13].strip()
                    taxon_matches = fields[2].split('_', 1)[0].strip() == species.replace('_', ' ')
                    admitted_header = (taxon_matches and not any(value.strip() for value in fields[8:11])
                                       and fields[14].strip() in ['', 'rev-compl']
                                       and (not partial or kind == 'V' and partial == "partial in 3'"))
                    item = dict(dataset=title, file=filename, group=group, locus=locus, kind=kind,
                                original_header=header,
                                allele_ref=f'IMGT:{species}:{group}:{fields[0]}:{fields[1]}',
                                label=fields[1], accession=fields[0], functionality=fields[3],
                                raw_sequence=sequence, coding_sequence=coding,
                                phase_text=phase_text or None, partial=partial,
                                source_taxon_matches_directory=taxon_matches,
                                raw_accession_interval=declared,
                                accession_span_matches_extracted=(declared[1] - declared[0] + 1 == len(coding)) if declared else None,
                                source_reverse_marker=fields[14].strip() or None,
                                coding_translations=[translated(coding[n:]) for n in range(3)])
                    if kind == 'V':
                        labels = rat_columns if title == 'rat' and locus == 'IGH' else [
                            {'number': n, 'insertion': 'None'} for n in range(1, 105)]
                        prefix = sequence[:len(labels) * 3]
                        codons = [prefix[n:n + 3] for n in range(0, len(prefix), 3)]
                        complete = len(prefix) == len(labels) * 3 and all(
                            c == '...' or len(c) == 3 and set(c) <= set('ACGT') for c in codons)
                        protein = ''.join('-' if c == '...' else translated(c) or 'X' for c in codons)
                        phase_supported = phase_text == '1'
                        if title == 'rat' and locus == 'IGL':
                            primary = rat[fields[1]]
                            assert fields[0] == primary['accession'] and phase_text == '' and declared is None
                            assert len(coding) == primary['accession_interval_one_based_inclusive'][1] - primary['accession_interval_one_based_inclusive'][0] + 1
                            for point in primary['observed_named_positions']:
                                assert protein[point['position'] - 1] == point['residue']
                            phase_supported = True
                            item['primary_register_positions'] = primary['observed_named_positions']
                            item['position1_cleavage_uncertain'] = True
                        occupied = [(label, residue) for label, residue in zip(labels, protein) if residue != '-']
                        cdrs = []
                        for cdr, low, high in [(1, 27, 38), (2, 56, 65)]:
                            selected = [i for i, (label, _) in enumerate(occupied) if low <= label['number'] <= high]
                            if selected:
                                cdrs.append(dict(kind=cdr, start=selected[0], end=selected[-1] + 1))
                        retained = (admitted_header and phase_supported and complete and '*' not in protein
                                    and len(cdrs) == 2 and (partial != "partial in 3'" or codons[-1] != '...'))
                        anchors = [(n, next((residue for label, residue in zip(labels, protein)
                                            if label == {'number': n, 'insertion': 'None'}), None))
                                   for n in [23, 41, 104]]
                        canonical = all(actual == expected for (_, actual), expected in zip(anchors, 'CWC'))
                        item.update(alignment_labels=labels, complete_prefix=complete,
                                    aligned_nucleotides=prefix, aligned_protein=protein,
                                    cdrs=cdrs, retained=retained,
                                    model_eligible=retained and canonical,
                                    atypical_anchors=[dict(position=n, actual=actual, canonical=expected)
                                                     for (n, actual), expected in zip(anchors, 'CWC')
                                                     if actual != expected])
                    else:
                        phase = int(phase_text) - 1 if phase_text in ['1', '2', '3'] else None
                        protein = translated(sequence[phase:]) if phase is not None else ''
                        expected_anchor = 'W' if locus == 'IGH' else 'F'
                        sites = [i for i in range(len(protein) - 3) if protein[i] == expected_anchor
                                 and protein[i + 1] == 'G' and protein[i + 3] == 'G']
                        retained = False
                        item.update(expected_anchor=expected_anchor, frame_translation=protein,
                                    matching_anchor_offsets_aa=sites)
                        if phase is not None and len(sites) == 1:
                            anchor = phase + sites[0] * 3
                            complete = (len(sequence) - anchor) // 3
                            end = anchor + complete * 3
                            fr4 = translated(sequence[anchor:end])
                            retained = (admitted_header and set(sequence) <= set('ACGT')
                                        and 10 <= complete <= 12 and '*' not in fr4)
                            item.update(anchor_offset=anchor, fr4_nucleotides=sequence[anchor:end],
                                        fr4_protein=fr4, terminal_partial=sequence[end:],
                                        named_positions=list(range(118, 118 + complete)))
                        item.update(retained=retained, model_eligible=retained)
                    facts.append(item)
    assert len(facts) == 684
    expected = [('rat', 329, 12), ('rabbit', 134, 25), ('pig', 64, 19)]
    for title, v, j in expected:
        selected = [fact for fact in facts if fact['dataset'] == title]
        assert sum(fact['kind'] == 'V' and fact['retained'] for fact in selected) == v
        assert sum(fact['kind'] == 'J' and fact['retained'] for fact in selected) == j
    output = dict(scope='Independent literal all684 raw source-coordinate/translation observations; no curator/native matcher calls',
                  code1_sha256=hashlib.sha256(code_bytes).hexdigest(),
                  rat_evidence_sha256=RAT_GRID_SHA256,
                  rat_igh_column_facts_sha256=hashlib.sha256(rat_columns_bytes).hexdigest(), records=facts)
    args.output.write_text(json.dumps(output, separators=(',', ':'), ensure_ascii=False) + '\n')
    print('Independent exact original V/J records:', len(facts))


if __name__ == '__main__':
    main()
