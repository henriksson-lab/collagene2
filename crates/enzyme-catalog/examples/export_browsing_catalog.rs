//! cargo run --offline -p collagene-enzyme-catalog --example export_browsing_catalog -- crates/enzyme-catalog/data/browsing-catalog.json
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let output = std::env::args_os()
        .nth(1)
        .ok_or("Expected browsing catalogue output path")?;
    let catalogue = collagene_enzyme_catalog::Catalog::builtin()?;
    let descriptor = collagene_enzyme_catalog::browsing::Descriptor::from_catalog(&catalogue);
    let mut bytes = serde_json::to_vec(&descriptor)?;
    bytes.push(b'\n');
    std::fs::write(output, bytes)?;
    Ok(())
}
