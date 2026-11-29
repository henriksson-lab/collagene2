"""Emit one pinned compact current Corpus. Independent MIT stdlib curation only.

No network or third-party scientific program; no numbering/query matcher.
The separate gc.prt/source-position oracle does not call this script.
"""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).parent
PINS = {
    'source-labels.json': '8091563cd12afef67cd19e765d7f4e9763464a5e97c180e9f9ff2879268b88de',
    'source.json': '99ddd02166818417790c3ab6d7162dc64af0b0643ac89df0f1f00e06e15e97e5',
    'gapped.fasta': 'eda5754afd0a89ac781798354fccf97ed1f2895bd9728a3e8c1f363b1c605724',
}
COLUMN_POLICY = (
    'Exact OGRDB IGL_VJ release2 paired IMGT-gapped triplet ordinals1..104, '
    'crosschecked against actual coding DNA and declared CDR1/2 nucleotide intervals; '
    'JSON labels are absent. Admission requires API functional=true, exact captured '
    'release2 web coding categories F or ORF and C23/W41/C104. All437 observations remain '
    'retained;24 provider-false/web-P records and one provider-true ORF with L41 are omitted. '
    'Source-label evidence is release2 set96, HTML SHA256 '
    '388e291b26d4945231aa7d91a493974f581fc81436b9070225e09998da4de04b.'
)
J_POLICY = (
    'Exact rhesus IGL_VJ.2: raw j_codon_frame2 is opaque; declared Phe at nucleotide8 '
    'locates offset7. Authored conditional IMGT118..127 label10 actual complete '
    'codons; final G remains unnumbered. AIRR frame prose versus observed anchor '
    'phase remains a recorded convention ambiguity, not a provider correction. '
    'F/ORF categories and the provider boolean remain distinct documentary facts; no functionality '
    'or processing prediction is made.'
)
TABLE = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'

def translate(dna):
    assert len(dna) % 3 == 0 and set(dna) <= set('ACGT')
    amino = []
    for i in range(0, len(dna), 3):
        n = 0
        for base in dna[i:i + 3]:
            n = n * 4 + 'TCAG'.index(base)
        amino.append(TABLE[n])
    return ''.join(amino)

def position(n):
    return {'number': n, 'insertion': 'None'}

def emit():
    for name, pin in PINS.items():
        assert (ROOT / name).stat().st_size <= 2 * 1024 * 1024
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == pin
    source = json.loads((ROOT / 'source.json').read_bytes())['GermlineSet']
    assert len(source) == 1
    source = source[0]
    assert source['germline_set_id'] == 'OGRDB:G00093'
    assert source['germline_set_ref'] == 'OGRDB:IGL_VJ.2'
    assert source['release_version'] == 2
    assert source['release_date'] == '2026-02-05T00:00:00'
    assert source['species'] == {'id': 'NCBITAXON:9544', 'label': 'Macaca mulatta'}
    assert source['locus'] == 'IGL'
    assert source['species_subgroup'] is None
    assert source['species_subgroup_type'] is None
    alleles = source['allele_descriptions']
    assert len(alleles) == 437
    fasta = {}
    for block in (ROOT / 'gapped.fasta').read_text().split('>')[1:]:
        label, *lines = block.splitlines()
        assert label not in fasta
        fasta[label] = ''.join(lines)
    labels = json.loads((ROOT / 'source-labels.json').read_bytes())
    assert labels['html_sha256'] == '388e291b26d4945231aa7d91a493974f581fc81436b9070225e09998da4de04b'
    labels = {r['allele_ref']: r for r in labels['records']}
    assert len(labels) == len(fasta) == len(alleles)
    used_labels = set()
    used_ids = set()
    v_entries, j_entries, excluded, observations = [], [], [], []
    for allele in sorted(alleles, key=lambda a: a['allele_description_ref']):
        label = allele['label']
        ref = allele['allele_description_ref']
        assert label not in used_labels and allele['allele_description_id'] not in used_ids
        used_labels.add(label)
        used_ids.add(allele['allele_description_id'])
        gapped = fasta[label]
        dna = allele['coding_sequence']
        assert set(gapped) <= set('ACGT.') and set(dna) <= set('ACGT')
        assert gapped.replace('.', '') == dna
        assert allele['sequence'][allele['gene_start'] - 1:allele['gene_end']] == dna
        assert allele['locus'] == 'IGL' and allele['species'] == source['species']
        row = labels[ref]
        assert row['label'] == label and row['api_functional'] == allele['functional']
        assert row['allele_release_version'] == allele['release_version']
        assert row['sequence_sha256'] == hashlib.sha256(allele['sequence'].encode()).hexdigest()
        assert row['gapped_sha256'] == hashlib.sha256(gapped.encode()).hexdigest()
        assert row['web_functionality'] in ['F', 'ORF', 'P']
        reasons = []
        if not allele['functional']:
            reasons.append('provider-functional-false;web-category-P')
            assert row['web_functionality'] == 'P'
        if allele['functional']:
            assert row['web_functionality'] in ['F', 'ORF']
        entry = dict(source=0, allele_ref=ref, allele_id=allele['allele_description_id'],
                     label=label, release_version=int(allele['release_version']), source_header=None)
        observation = dict(allele_ref=ref, label=label, sequence_type=allele['sequence_type'],
                           api_functional=allele['functional'], web_functionality=row['web_functionality'])
        if allele['sequence_type'] == 'V':
            prefix = gapped[:312]
            assert len(prefix) == 312
            protein = ''.join('-' if prefix[i:i + 3] == '...' else translate(prefix[i:i + 3])
                              for i in range(0, 312, 3))
            definitions = allele['v_gene_delineations']
            assert len(definitions) == 1 and definitions[0]['delineation_scheme'] == 'IMGT'
            d = definitions[0]
            assert d['aligned_sequence'] is None and d['alignment_labels'] is None
            assert len(prefix.replace('.', '')) == d['fwr3_end']
            cdrs = []
            for kind in [1, 2]:
                start, end = d[f'cdr{kind}_start'] - 1, d[f'cdr{kind}_end']
                assert start % 3 == 0 and end % 3 == 0 and 0 <= start < end <= d['fwr3_end']
                cdrs.append(dict(kind=kind, start=start // 3, end=end // 3))
            atypical = [dict(column=n, actual=protein[n - 1], expected=expected)
                        for n, expected in [(23, 'C'), (41, 'W'), (104, 'C')]
                        if protein[n - 1] != expected]
            if '*' in protein:
                reasons.append('stop-in-V-prefix')
            if atypical:
                reasons.append('noncanonical-V-anchor:' + ','.join(f"{a['column']}={a['actual']}" for a in atypical))
            observation.update(aligned_protein=protein, atypical_anchors=atypical)
            entry.update(aligned_nucleotides=prefix, aligned_protein=protein,
                         alignment_labels=[position(i) for i in range(1, 105)],
                         cdrs=cdrs, non_cysteine_anchors=[])
            if not reasons:
                assert '*' not in protein and not atypical
                v_entries.append(entry)
        else:
            assert allele['sequence_type'] == 'J'
            assert allele['j_codon_frame'] == 2 and allele['j_cdr3_end'] == 8
            assert len(dna) == 38
            anchor, end = 7, 37
            protein = translate(dna[anchor:end])
            assert protein[0] == 'F' and protein[1] == 'G' and protein[3] == 'G'
            assert len(protein) == 10 and dna[end:] == 'G'
            observation.update(raw_frame=2, declared_anchor=8, fr4_protein=protein,
                               trailing_nucleotides='G')
            entry.update(original_sequence=allele['sequence'], coding_nucleotides=dna,
                         gene_start=allele['gene_start'], gene_end=allele['gene_end'],
                         provider_codon_frame=2, provider_j_cdr3_end=8, anchor_offset=7,
                         fr4_nucleotides=dna[anchor:end], fr4_protein=protein,
                         fr4_positions=[position(i) for i in range(118, 128)], trailing_nucleotides='G')
            if not reasons:
                j_entries.append(entry)
        observation.update(admitted=not reasons, omission_reasons=reasons)
        observations.append(observation)
        if reasons:
            excluded.append(dict(allele_ref=ref, sequence_type=allele['sequence_type'], reason=';'.join(reasons)))
    assert len(v_entries) == 398 and len(j_entries) == 14 and len(excluded) == 25
    corpus = dict(
        version=5, id='ogrdb-rhesus-iglvj-v2', edition='2.2026-02-05',
        taxonomy=dict(scientific_name='Macaca mulatta', taxonomy_id='NCBITAXON:9544'),
        cohort='Indian-origin rhesus macaque study allele union; not a phased individual genotype',
        source_policy={'PinnedColumns': dict(gapped_sha256=PINS['gapped.fasta'],
                                             column_policy=COLUMN_POLICY, j_phase_policy=J_POLICY)},
        license='CC0-1.0', license_url='https://ogrdb.airr-community.org/render_page/licensing_statement.html',
        scope='rhesus-IGL_VJ.2-provider-true-F-ORF-canonical-V-prefix-and-conditional-J-FR4',
        j_label_rule='IMGT-118-sequential-complete-J-codons',
        sources=[dict(set_id=source['germline_set_id'], set_ref=source['germline_set_ref'],
                      release_version=2, release_date=source['release_date'], species=source['species']['label'],
                      taxonomy_id=source['species']['id'], locus='IGL', author=source['author'],
                      url='https://ogrdb.airr-community.org/api_v2/germline/set/9544.IGL_VJ/2',
                      sha256=PINS['source.json'], original_records=437, v_records=398,
                      j_records=14, excluded=excluded)], v_entries=v_entries, j_entries=j_entries)
    raw = json.dumps(corpus, separators=(',', ':'), ensure_ascii=True) + '\n'
    assert len(raw.encode()) < 2 * 1024 * 1024
    (ROOT / 'references.json').write_text(raw)
    (ROOT / 'observations.json').write_text(json.dumps(observations, indent=2) + '\n')
    print('rhesus current corpus bytes', len(raw.encode()), 'V/J/omitted', len(v_entries), len(j_entries), len(excluded))

if __name__ == '__main__':
    emit()
