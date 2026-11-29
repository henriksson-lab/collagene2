use collagene_antibody_numbering::references::load;
use collagene_core::sequence::translation::{TranslationOptions, translate};
use collagene_model::{Alphabet, Sequence};
#[test]
fn every_reference_translation_and_cdr_boundary_agrees_with_the_existing_scientific_core() {
    let corpus = load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::HUMAN_IG_ID,
        )
        .unwrap(),
    )
    .unwrap();
    let mut codons = 0;
    for e in corpus.v_entries() {
        let sequence =
            Sequence::new(Alphabet::Dna, &e.aligned_nucleotides.replace('.', "")).unwrap();
        let report = translate(&sequence, &TranslationOptions::default()).unwrap();
        assert_eq!(
            report.protein,
            e.aligned_protein.replace('-', ""),
            "{}",
            e.allele_ref
        );
        assert_eq!(report.trailing_bases, 0);
        assert_eq!(report.ambiguous_codons, 0);
        assert!(!report.protein.contains('*'));
        codons += report.translated_codons;
        let numbered = e
            .aligned_protein
            .bytes()
            .zip(&e.alignment_labels)
            .filter(|(aa, _)| *aa != b'-')
            .map(|(_, label)| usize::from(label.number))
            .collect::<Vec<_>>();
        for cdr in &e.cdrs {
            let (low, high) = if cdr.kind == 1 { (27, 38) } else { (56, 65) };
            assert!(
                numbered[cdr.start..cdr.end]
                    .iter()
                    .all(|n| (low..=high).contains(n))
            );
            assert!(numbered[..cdr.start].iter().all(|n| *n < low));
            assert!(numbered[cdr.end..].iter().all(|n| *n > high));
        }
    }
    assert!(codons > 30_000);
}

#[test]
fn every_j_fr4_translation_matches_the_core_and_preserves_the_untranslated_terminal_base() {
    let corpus = load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::HUMAN_IG_ID,
        )
        .unwrap(),
    )
    .unwrap();
    for entry in corpus.j_entries() {
        let dna = Sequence::new(Alphabet::Dna, &entry.fr4_nucleotides).unwrap();
        let report = translate(&dna, &TranslationOptions::default()).unwrap();
        assert_eq!(report.protein, entry.fr4_protein, "{}", entry.allele_ref);
        assert_eq!(report.trailing_bases, 0);
        let full_tail = Sequence::new(
            Alphabet::Dna,
            &entry.coding_nucleotides[entry.anchor_offset..],
        )
        .unwrap();
        let full = translate(&full_tail, &TranslationOptions::default()).unwrap();
        assert_eq!(full.protein, entry.fr4_protein);
        assert_eq!(full.trailing_bases, 1);
        assert_eq!(entry.fr4_positions.len(), full.translated_codons);
    }
}

#[test]
fn mouse_captured_v_and_authored_fr4_segments_translate_with_the_existing_core() {
    let corpus = load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGH_ID,
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!(
        corpus.pin().unwrap(),
        collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGH_ID
        )
        .unwrap()
    );
    assert_eq!(corpus.v_entries().len(), 95);
    assert_eq!(corpus.j_entries().len(), 4);
    for entry in corpus.v_entries() {
        let dna = Sequence::dna(&entry.aligned_nucleotides.replace('.', "")).unwrap();
        let translated = translate(&dna, &TranslationOptions::default()).unwrap();
        assert_eq!(
            translated.protein,
            entry.aligned_protein.replace('-', ""),
            "{}",
            entry.allele_ref
        );
        assert_eq!(translated.trailing_bases, 0);
        assert_eq!(translated.ambiguous_codons, 0);
    }
    for entry in corpus.j_entries() {
        let dna = Sequence::dna(&entry.fr4_nucleotides).unwrap();
        let translated = translate(&dna, &TranslationOptions::default()).unwrap();
        assert_eq!(
            translated.protein, entry.fr4_protein,
            "{}",
            entry.allele_ref
        );
        assert_eq!(translated.trailing_bases, 0);
        // These are explicitly authored rule labels; raw provider frame metadata
        // is not reinterpreted as provider-supplied IMGT J numbering.
        assert_eq!(
            entry.fr4_positions,
            (118..=128)
                .map(|n| n
                    .to_string()
                    .parse::<collagene_antibody_numbering::Position>()
                    .unwrap())
                .collect::<Vec<_>>()
        );
    }
}

#[test]
fn exact_mouse_lambda_prefixes_and_all_admitted_j_extents_agree_with_native_translation() {
    let corpus = load(
        &collagene_antibody_numbering::references::pin(
            collagene_antibody_numbering::references::MOUSE_IGL_ID,
        )
        .unwrap(),
    )
    .unwrap();
    for entry in corpus.v_entries() {
        let translated = translate(
            &Sequence::dna(&entry.aligned_nucleotides.replace('.', "")).unwrap(),
            &TranslationOptions::default(),
        )
        .unwrap();
        assert_eq!(translated.protein, entry.aligned_protein.replace('-', ""));
    }
    for entry in corpus.j_entries() {
        let whole = Sequence::dna(&entry.coding_nucleotides[entry.anchor_offset..]).unwrap();
        let translated = translate(&whole, &TranslationOptions::default()).unwrap();
        assert_eq!(
            translated.protein, entry.fr4_protein,
            "{}",
            entry.allele_ref
        );
        assert_eq!(translated.trailing_bases, entry.trailing_nucleotides.len());
        assert!(
            entry
                .fr4_positions
                .iter()
                .all(|position| position.number <= 128)
        );
        assert_eq!(entry.provider_codon_frame, 2);
    }
}

#[test]
fn human_and_mouse_tcr_named_columns_and_actual_j_tails_translate_with_the_core() {
    use collagene_antibody_numbering::references;
    let mut through_129 = 0;
    for id in [references::HUMAN_TCR_ID, references::MOUSE_TCR_ID] {
        let corpus = references::load(&references::pin(id).unwrap()).unwrap();
        for entry in corpus.v_entries() {
            let dna = Sequence::dna(&entry.aligned_nucleotides.replace('.', "")).unwrap();
            let translated = translate(&dna, &TranslationOptions::default()).unwrap();
            assert_eq!(
                translated.protein,
                entry.aligned_protein.replace('-', ""),
                "{}",
                entry.allele_ref
            );
            assert_eq!(translated.trailing_bases, 0);
            assert_eq!(entry.aligned_protein.len(), entry.alignment_labels.len());
        }
        for entry in corpus.j_entries() {
            let tail = Sequence::dna(&entry.coding_nucleotides[entry.anchor_offset..]).unwrap();
            let translated = translate(&tail, &TranslationOptions::default()).unwrap();
            assert_eq!(
                translated.protein, entry.fr4_protein,
                "{}",
                entry.allele_ref
            );
            assert_eq!(translated.trailing_bases, entry.trailing_nucleotides.len());
            assert_eq!(entry.fr4_positions.len(), translated.translated_codons);
            through_129 += usize::from(entry.fr4_positions.last().is_some_and(|p| p.number == 129));
        }
    }
    assert_eq!(through_129, 1);
}
