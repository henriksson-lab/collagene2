use super::*;
fn prepared() -> Prepared {
    Prepared::new(V_JSON, V_FASTA, J_JSON, J_FASTA).unwrap()
}
#[test]
fn all_mouse_lambda_alleles_match_independent_literal_columns_boundaries_and_j_tails() {
    let owner = prepared();
    let corpus = owner.runtime_corpus().unwrap();
    let expected: serde_json::Value = serde_json::from_str(include_str!(
        "../../../data/ogrdb-mouse-c57bl6j-lambda-v1/independent-oracle.json"
    ))
    .unwrap();
    assert_eq!(owner.joins().len(), 10);
    assert_eq!(corpus.v_entries().len(), 3);
    assert_eq!(corpus.j_entries().len(), 6);
    for allele in expected["v"].as_array().unwrap() {
        let actual = corpus
            .v_entries()
            .iter()
            .find(|entry| entry.allele_ref == allele["allele_ref"].as_str().unwrap())
            .unwrap();
        assert_eq!(
            actual.aligned_protein,
            allele["imgt_1_104_protein"].as_str().unwrap()
        );
        for cdr in &actual.cdrs {
            let dna = actual.aligned_nucleotides.replace('.', "");
            let peptide = super::super::translate(&dna[cdr.start * 3..cdr.end * 3]).unwrap();
            let oracle = &allele["cdrs"][usize::from(cdr.kind) - 1];
            assert_eq!(peptide, oracle["amino_acids"].as_str().unwrap());
            assert_eq!(oracle["exact_correspondence"], true);
        }
        assert_eq!(
            (
                actual.aligned_protein.as_bytes()[22],
                actual.aligned_protein.as_bytes()[40],
                actual.aligned_protein.as_bytes()[103]
            ),
            (b'C', b'W', b'C')
        );
    }
    assert_eq!(owner.observations().len(), 7);
    for oracle in expected["j"].as_array().unwrap() {
        let observation = owner
            .observations()
            .iter()
            .find(|entry| entry.allele_ref == oracle["allele_ref"].as_str().unwrap())
            .unwrap();
        assert_eq!(observation.provider_frame, 2);
        assert_eq!(observation.provider_anchor, 8);
        assert_eq!(
            observation.anchor_offset,
            oracle["anchor_zero_based"].as_u64().unwrap() as usize
        );
        assert_eq!(
            observation.complete_translation,
            oracle["fr4_from_declared_anchor"].as_str().unwrap()
        );
        assert_eq!(
            observation.terminal_partial,
            oracle["trailing_bases"].as_str().unwrap()
        );
        assert_eq!(
            observation.admitted,
            oracle["canonical_FGxG"].as_bool().unwrap()
        );
        if observation.admitted {
            let entry = corpus
                .j_entries()
                .iter()
                .find(|entry| entry.allele_ref == observation.allele_ref)
                .unwrap();
            assert_eq!(entry.fr4_protein, observation.complete_translation);
            assert_eq!(entry.trailing_nucleotides, observation.terminal_partial);
            assert_eq!(entry.fr4_positions.len(), entry.fr4_protein.len());
            assert!(
                entry
                    .fr4_positions
                    .iter()
                    .all(|label| label.parse::<usize>().unwrap() <= 128)
            );
            assert_eq!(
                entry.fr4_positions.last().unwrap(),
                if entry.label == "IGLJ-PG3G" {
                    "128"
                } else {
                    "127"
                }
            );
        } else {
            assert!(observation.provider_functional);
            assert!(
                observation
                    .omission_reason
                    .as_deref()
                    .unwrap()
                    .contains("FGxG")
            );
            assert!(
                !corpus
                    .j_entries()
                    .iter()
                    .any(|entry| entry.allele_ref == observation.allele_ref)
            );
        }
    }
    let omission = &corpus.sources()[1].excluded[0];
    assert_eq!(omission.allele_ref, "OGRDB:Mus musculus:IGLJ-UWMQ.1");
    assert_eq!(
        omission.reason,
        "provider-functional-without-canonical-J-FGxG-anchor"
    );
    let installed = crate::references::load(&Species::MouseC57Bl6J).unwrap();
    assert_eq!(
        serde_json::to_value(&corpus).unwrap(),
        serde_json::to_value(installed).unwrap()
    );
    assert_eq!(owner.captures().len(), 4);
    assert!(
        installed
            .diagnostics()
            .unwrap()
            .iter()
            .any(|note| note.contains("opaque"))
    );
}
#[test]
fn lambda_curation_refuses_changed_or_cross_scope_raw_inputs_before_derivation() {
    let mut changed = V_JSON.to_vec();
    changed.push(b'\n');
    assert!(matches!(
        Prepared::new(&changed, V_FASTA, J_JSON, J_FASTA),
        Err(Error::Binding)
    ));
    assert!(matches!(
        Prepared::new(super::super::JSON, V_FASTA, J_JSON, J_FASTA),
        Err(Error::Binding)
    ));
    let oversized = vec![b' '; input::MAX_JSON + 1];
    assert!(matches!(
        Prepared::new(&oversized, V_FASTA, J_JSON, J_FASTA),
        Err(Error::Limit(_))
    ));
}
