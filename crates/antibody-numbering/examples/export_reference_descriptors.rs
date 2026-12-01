//! Regenerate the compact browser reference catalogue from validated native corpora.
//! Run from the repository root:
//! cargo run --offline -p collagene-antibody-numbering --example export_reference_descriptors -- crates/antibody-numbering/data/reference-descriptors.json
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let output = std::env::args_os()
        .nth(1)
        .ok_or("Expected descriptor output path")?;
    let summaries = collagene_antibody_numbering::references::installed()?;
    let mut bytes = serde_json::to_vec(&summaries)?;
    bytes.push(b'\n');
    std::fs::write(output, bytes)?;
    Ok(())
}
