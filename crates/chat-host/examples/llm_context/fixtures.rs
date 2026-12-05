//! Benign sequence fixtures for studying context retrieval around CDS-frame questions.
//! Expected answers belong to the evaluator and must not enter the model's context.
use serde_json::{Value, json};
use std::fmt::Write;

pub struct Case {
    pub name: &'static str,
    pub genbank: String,
    pub question: String,
    pub expected: Value,
}

/// The two intact cases encode the same artificial 61-residue protein. The third
/// has one inserted T, while retaining the original protein reference qualifier.
/// None of these synthetic labels asserts biological reporter activity.
pub fn cases() -> Vec<Case> {
    vec![
        fixture("forward_reference", "CTX_VECTOR_A", false, false),
        fixture("reverse_reference", "CTX_VECTOR_B", true, false),
        fixture("single_base_insertion", "CTX_VECTOR_C", false, true),
    ]
}

fn fixture(name: &'static str, record_name: &str, reverse: bool, shifted: bool) -> Case {
    const PREFIX_LENGTH: usize = 140;
    const SUFFIX_LENGTH: usize = 274;
    // These codons give AEGPKTSDRQVNDIY under the declared bacterial code.
    let coding_repeat = "GCTGAAGGTCCTAAAACCTCTGATCGTCAAGTTAACGACATCTAC";
    let reference_cds = format!("ATG{}TAA", coding_repeat.repeat(4));
    let reference_protein = format!("M{}", "AEGPKTSDRQVNDIY".repeat(4));
    let mut coding = reference_cds.clone();
    if shifted {
        // ATG GCT GAA ... becomes ATG GCT TGA ... : a genuine +1 insertion
        // creates an internal stop, not merely an inaccurate feature boundary.
        coding.insert(6, 'T');
    }
    let stored_dna = if reverse {
        reverse_complement(&coding)
    } else {
        coding.clone()
    };
    let dna = format!(
        "{}{}{}",
        background(PREFIX_LENGTH, 0x5eed),
        stored_dna,
        background(SUFFIX_LENGTH, 0xdec0),
    );
    let start = PREFIX_LENGTH + 1;
    let end = PREFIX_LENGTH + coding.len();
    let location = if reverse {
        format!("complement({start}..{end})")
    } else {
        format!("{start}..{end}")
    };
    let mut genbank = format!(
        concat!(
            "LOCUS       {record_name:<16} {length:>7} bp    DNA     circular SYN 05-DEC-2026\n",
            "DEFINITION  Synthetic plasmid for a sequence-context exercise.\n",
            "ACCESSION   {record_name}\n",
            "VERSION     {record_name}.1\n",
            "COMMENT     Artificial sequence and labels; no reporter activity is claimed.\n",
            "FEATURES             Location/Qualifiers\n",
            "     CDS             {location}\n",
            "                     /gene=\"reporter\"\n",
            "                     /label=\"reporter\"\n",
            "                     /codon_start=1\n",
            "                     /transl_table=11\n",
        ),
        record_name = record_name,
        length = dna.len(),
        location = location,
    );
    // Keep GenBank's qualifier continuation indented and its physical lines short.
    let mut chunks = reference_protein.as_bytes().chunks(40);
    if let Some(first) = chunks.next() {
        write!(
            genbank,
            "                     /translation=\"{}",
            std::str::from_utf8(first).expect("ASCII artificial protein"),
        )
        .expect("write into String");
    }
    for chunk in chunks {
        write!(
            genbank,
            "\n                     {}",
            std::str::from_utf8(chunk).expect("ASCII artificial protein"),
        )
        .expect("write into String");
    }
    genbank.push_str(concat!(
        "\"\n",
        "     misc_feature    21..70\n",
        "                     /label=\"context_region_left\"\n",
        "                     /note=\"Synthetic annotation only.\"\n",
        "     primer_bind     451..470\n",
        "                     /label=\"context_primer\"\n",
        "                     /note=\"Coordinate annotation; binding was not established.\"\n",
        "ORIGIN\n",
    ));
    for (line, chunk) in dna.as_bytes().chunks(60).enumerate() {
        write!(genbank, "{:>9}", line * 60 + 1).expect("write into String");
        for group in chunk.chunks(10) {
            write!(
                genbank,
                " {}",
                std::str::from_utf8(group)
                    .expect("ASCII artificial DNA")
                    .to_ascii_lowercase(),
            )
            .expect("write into String");
        }
        genbank.push('\n');
    }
    genbank.push_str("//\n");
    Case {
        name,
        genbank,
        question: "Does gene reporter appear to be in frame in the current plasmid?".into(),
        expected: json!({
            "feature_index": 0,
            "gene": "reporter",
            "strand": if reverse { "reverse" } else { "forward" },
            "genetic_code": 11,
            "codon_start": 1,
            "sequence_length": dna.len(),
            "cds_length": coding.len(),
            "cds_length_modulo_three": coding.len() % 3,
            "reference_protein": reference_protein,
            "stored_translation_matches": !shifted,
            "complete_under_model": !shifted,
            "minimum_internal_stops": usize::from(shifted),
            "reference_change": if shifted {
                json!({"kind": "insertion", "base": "T", "cds_zero_based_position": 6})
            } else {
                Value::Null
            },
            "interpretation": if shifted {
                "The declared CDS is disrupted: its length is not divisible by three, it contains an internal stop, and its newly computed protein disagrees with the stored reference. A sequence/reference comparison is needed to establish the exact mutation; the model should not infer an exact inserted base from protein disagreement alone."
            } else {
                "The declared CDS has an intact reading frame under the specified genetic code and matches the stored protein reference. This does not establish reporter activity."
            },
        }),
    }
}

fn reverse_complement(dna: &str) -> String {
    dna.bytes()
        .rev()
        .map(|base| match base {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => unreachable!("artificial fixture uses only A/C/G/T"),
        })
        .collect()
}

fn background(length: usize, mut state: u64) -> String {
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state & 3) as usize] as char
        })
        .collect()
}
