//! Catalog updates must refresh installed producer identities through the full DAG.
use collagene_assembly_standards::profile::{BUILTIN_IDS, Profile};
use collagene_enzyme_catalog::Catalog;

#[test]
fn every_installed_definition_resolves_its_current_catalog_and_producers() {
    let catalog = Catalog::builtin().unwrap();
    for id in BUILTIN_IDS {
        Profile::builtin(id, &catalog).unwrap_or_else(|error| panic!("{id}: {error}"));
    }
}
