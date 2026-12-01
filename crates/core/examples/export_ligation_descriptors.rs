//! Regenerate source-pinned ligation metadata using the native source owner.
//! cargo run --offline -p collagene-core --example export_ligation_descriptors -- data/pryor2020/profile-descriptors.json
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let output = std::env::args_os()
        .nth(1)
        .ok_or("Expected descriptor output path")?;
    let summaries = collagene_core::cloning::ligation::profiles::installed_source_summaries()?;
    let mut bytes = serde_json::to_vec(&summaries)?;
    bytes.push(b'\n');
    std::fs::write(output, bytes)?;
    Ok(())
}
