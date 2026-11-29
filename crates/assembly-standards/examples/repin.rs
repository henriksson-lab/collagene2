//! Authoring tool: repin a complete installed-definition DAG to the current catalogue.
use collagene_assembly_standards::{
    profile::{CatalogPin, Definition, ProfileKind},
    rules::ProducerRef,
};
use collagene_enzyme_catalog::Catalog;
use std::{collections::BTreeMap, io::Read, path::PathBuf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let root = PathBuf::from(
        std::env::args()
            .nth(1)
            .ok_or("supply the definition data directory")?,
    );
    let catalogue = Catalog::builtin()?;
    let pin = CatalogPin::current(&catalogue);
    let mut definitions = BTreeMap::new();
    for entry in std::fs::read_dir(root)? {
        let path = entry?.path().join("profile.json");
        if !path.is_file() {
            continue;
        }
        let mut bytes = Vec::new();
        std::fs::File::open(&path)?
            .take((collagene_assembly_standards::MAX_PROFILE_BYTES + 1) as u64)
            .read_to_end(&mut bytes)?;
        if bytes.len() > collagene_assembly_standards::MAX_PROFILE_BYTES {
            return Err("definition exceeds its source byte limit".into());
        }
        let definition: Definition = serde_json::from_slice(&bytes)?;
        if definitions
            .insert(definition.id.clone(), (path, definition))
            .is_some()
        {
            return Err("duplicate definition identity".into());
        }
    }
    let mut identities = BTreeMap::<String, String>::new();
    while identities.len() < definitions.len() {
        let mut progressed = false;
        for (id, (_, definition)) in &mut definitions {
            if identities.contains_key(id) {
                continue;
            }
            let dependencies_ready = definition
                .phases
                .iter()
                .flat_map(|phase| &phase.prior_requirements)
                .flat_map(|prior| &prior.producers)
                .all(|producer| match producer {
                    ProducerRef::Installed { profile_id, .. } => {
                        identities.contains_key(profile_id)
                    }
                    ProducerRef::ThisDefinition { .. } => true,
                });
            if !dependencies_ready {
                continue;
            }
            for producer in definition
                .phases
                .iter_mut()
                .flat_map(|phase| &mut phase.prior_requirements)
                .flat_map(|prior| &mut prior.producers)
            {
                if let ProducerRef::Installed {
                    profile_id,
                    profile_identity,
                    ..
                } = producer
                {
                    *profile_identity = identities[profile_id].clone();
                }
            }
            definition.validate(&catalogue)?;
            identities.insert(
                id.clone(),
                definition.content_identity(ProfileKind::Builtin, &pin)?,
            );
            progressed = true;
        }
        if !progressed {
            return Err(
                "definition dependencies contain a cycle or an absent installed profile".into(),
            );
        }
    }
    // Admit every output before changing any file.
    let outputs = definitions
        .values()
        .map(|(path, definition)| {
            let mut bytes = serde_json::to_vec_pretty(definition)?;
            bytes.push(b'\n');
            if bytes.len() > collagene_assembly_standards::MAX_PROFILE_BYTES {
                return Err("repinned definition exceeds its source byte limit".into());
            }
            Ok((path, bytes))
        })
        .collect::<Result<Vec<_>, Box<dyn std::error::Error>>>()?;
    for (path, bytes) in outputs {
        std::fs::write(path, bytes)?;
    }
    println!(
        "Repinned {} definitions to {}",
        identities.len(),
        pin.edition
    );
    Ok(())
}
