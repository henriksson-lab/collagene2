use collagene_enzyme_catalog::{Catalog, Edition, seal};
use std::io::Read;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("supply an independently curated proposal JSON path")?;
    let mut bytes = Vec::new();
    std::fs::File::open(&path)?
        .take((collagene_enzyme_catalog::MAX_JSON_BYTES + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() > collagene_enzyme_catalog::MAX_JSON_BYTES {
        return Err("proposal exceeds limit".into());
    }
    let proposal: Edition = serde_json::from_slice(&bytes)?;
    let sealed = seal(proposal)?;
    let bytes = serde_json::to_vec(&sealed)?;
    let catalog = Catalog::from_json(&bytes)?;
    std::fs::write(path, &bytes)?;
    println!("{} {}", catalog.edition().edition, catalog.content_hash());
    Ok(())
}
