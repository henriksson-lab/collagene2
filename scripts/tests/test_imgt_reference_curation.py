"""Current maintainer source admission; no application/scientific process calls."""
from pathlib import Path
import hashlib
import importlib.util
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location('imgt_reference_curator', ROOT / 'scripts/build_imgt_references.py')
CURATOR = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = CURATOR
SPEC.loader.exec_module(CURATOR)


class SourceAdmission(unittest.TestCase):
    def test_exact_input_pin_and_byte_admission_precede_fasta_decoding(self):
        original = b'>a\nACG'
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / 'fixture.fasta'
            path.write_bytes(original)
            source = CURATOR.SourceData(path.name, hashlib.sha256(original).hexdigest(), 8)
            self.assertEqual(source.read(root), original)
            path.write_bytes(original + b'\n')
            with self.assertRaisesRegex(ValueError, 'exact pinned source bytes'):
                source.read(root)
            path.write_bytes(b'x' * 9)
            with self.assertRaisesRegex(ValueError, 'source byte bound'):
                source.read(root)

    def test_rat_missing_raw_phase_requires_exact_independent_source_register(self):
        source = ROOT / 'crates/antibody-numbering/data/imgt-ig-202643-4/raw'
        filename = 'Rattus_norvegicus-IGLV.fasta'
        owner = CURATOR.SourceData(filename, CURATOR.SOURCE_PINS[filename])
        records = owner.records(owner.read(source))
        header, fields, sequence = records[0]
        profile = next(item for item in CURATOR.PROFILES if item['title'] == 'rat')
        entry, reason, _ = CURATOR.derive_v(profile, 'IGL', header, fields, sequence,
                                           0, 'declared-fixture-reference', {})
        self.assertIsNone(entry)
        self.assertIn('no blank-phase fallback', reason)

    def test_complete_required_prefix_survives_later_partial_but_not_unknown_104(self):
        source = ROOT / 'crates/antibody-numbering/data/imgt-ig-202643-4/raw'
        filename = 'Oryctolagus_cuniculus-IGKV.fasta'
        owner = CURATOR.SourceData(filename, CURATOR.SOURCE_PINS[filename])
        header, fields, sequence = next(row for row in owner.records(owner.read(source))
                                        if row[1][1] == 'IGKV1S10*01')
        self.assertEqual(fields[13].strip(), "partial in 3'")
        profile = next(item for item in CURATOR.PROFILES if item['title'] == 'rabbit')
        entry, reason, _ = CURATOR.derive_v(profile, 'IGK', header, fields, sequence,
                                           2, 'literal-source-record', {})
        self.assertIsNone(reason)
        self.assertEqual(entry['alignment_labels'][-1], {'number': 104, 'insertion': 'None'})
        self.assertEqual(entry['aligned_nucleotides'][-3:], 'TGT')
        self.assertEqual(entry['source_header'], header)
        missing = sequence[:309] + '...' + sequence[312:]
        entry, reason, _ = CURATOR.derive_v(profile, 'IGK', header, fields, missing,
                                           2, 'unknown-required-occupancy', {})
        self.assertIsNone(entry)
        self.assertIn('named104 occupancy', reason)

    def test_real_large_source_and_same_label_distinct_accessions_are_not_collapsed(self):
        source = ROOT / 'crates/antibody-numbering/data/imgt-ig-202643-4/raw'
        filename = 'Mus_musculus-IGHV.fasta'
        owner = CURATOR.SourceData(filename, CURATOR.SOURCE_PINS[filename])
        raw = owner.read(source)
        self.assertEqual(len(raw), 286994)
        self.assertGreater(len(raw), 256 * 1024)
        self.assertEqual(len(owner.records(raw)), 678)
        filename = 'Mus_musculus-IGKV.fasta'
        owner = CURATOR.SourceData(filename, CURATOR.SOURCE_PINS[filename])
        paired = [row[1] for row in owner.records(owner.read(source))
                  if row[1][1] == 'IGKV10-94*01']
        self.assertEqual({fields[0] for fields in paired}, {'AF441461', 'M54906'})
        self.assertEqual({fields[2].split('_', 1)[0] for fields in paired},
                         {'Mus spretus', 'Mus musculus'})


if __name__ == '__main__':
    unittest.main()
