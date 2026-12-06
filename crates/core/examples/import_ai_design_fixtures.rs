//! Import the public AI evaluation plasmids into inspectable native documents.
//! Usage: cargo run -p collagene-core --example import_ai_design_fixtures -- OUTPUT_DIR
use collagene_core::{formats::sequence::import_genbank, protocol};
use serde_json::{Value, json};
use std::{error::Error, fs, path::PathBuf};

fn main() -> Result<(), Box<dyn Error>> {
    let output = PathBuf::from(
        std::env::args_os()
            .nth(1)
            .ok_or("provide a new output directory")?,
    );
    // Refuse to replace an earlier import or unrelated directory.
    fs::create_dir(&output)?;
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/ai_design/addgene");
    let provenance: Value = serde_json::from_slice(&fs::read(root.join("provenance.json"))?)?;
    let mut inventory = Vec::new();
    for record in provenance["records"].as_array().ok_or("missing records")? {
        let id = record["addgene_id"].as_str().ok_or("missing ID")?;
        let filename = record["filename"].as_str().ok_or("missing filename")?;
        let text = fs::read_to_string(root.join(filename))?;
        let mut report = import_genbank(&text)?;
        if report.molecules.len() != 1 {
            return Err("expected one plasmid per fixture".into());
        }
        let mut molecule = report.molecules.remove(0);
        molecule.name = record["name"].as_str().ok_or("missing name")?.into();
        molecule.metadata.insert(
            "source:catalog_url".into(),
            record["catalog_url"].as_str().ok_or("missing URL")?.into(),
        );
        molecule.metadata.insert(
            "source:archive".into(),
            "Public Addgene-derived archive; current Addgene verification not established".into(),
        );
        molecule.validate()?;
        let bytes = protocol::save_document(&molecule)?;
        if protocol::load_document(&bytes)? != molecule {
            return Err("native round trip changed the imported molecule".into());
        }
        let native_file = format!("addgene_{id}.cg2");
        fs::write(output.join(&native_file), bytes)?;
        let features = molecule.features.iter().enumerate().map(|(index, feature)| json!({
            "index":index,"label":feature.label(),"kind":feature.kind,
            "spans_zero_based_half_open":feature.location.spans(),"needs_review":feature.needs_review,
        })).collect::<Vec<_>>();
        inventory.push(
            json!({"source_alias":id,"name":molecule.name,"revision":molecule.revision(),
            "length":molecule.sequence.len(),"topology":molecule.topology,"native_file":native_file,
            "features":features,"import_warnings":report.warnings}),
        );
        println!(
            "{}: {} bp → {}",
            molecule.name,
            molecule.sequence.len(),
            output.join(native_file).display()
        );
    }
    fs::write(
        output.join("sources.json"),
        serde_json::to_vec_pretty(&json!({"provenance":provenance,"sources":inventory}))?,
    )?;
    Ok(())
}
