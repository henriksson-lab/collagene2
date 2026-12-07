//! Literal foreign object/reference inventory. These links never become native
//! history parents, material recipes or an assertion that a source is available.
use super::{bad, xml};
use collagene_model::Error;
use roxmltree::Node;
use serde::Serialize;
#[derive(Serialize)]
struct Object {
    member: String,
    ordinal: usize,
    class: String,
    identity: Option<String>,
    revision: Option<String>,
    references: Vec<String>,
}
fn identity(document: Node<'_, '_>) -> Result<Option<String>, Error> {
    let Some(fields) = xml::child(document, "fields")? else {
        return Ok(None);
    };
    xml::child(fields, "cache_urn")?
        .map(xml::value)
        .transpose()
        .map(|value| value.map(str::to_owned))
}
pub(super) fn references(document: Node<'_, '_>) -> Result<Vec<String>, Error> {
    let mut result = Vec::new();
    for node in document
        .descendants()
        .filter(|n| n.is_element() && n.tag_name().name() == "referenced_documents")
    {
        let value = xml::scalar(node)?;
        if value.len() > 4096 || value.chars().any(char::is_control) {
            return Err(bad("invalid foreign document reference"));
        }
        if result.len() >= 128 {
            return Err(Error::TooLarge);
        }
        result.push(value.into());
    }
    Ok(result)
}
pub(super) fn validate_inventory(root: Node<'_, '_>, member: &str) -> Result<(), Error> {
    let mut objects = Vec::new();
    for (ordinal, document) in root
        .children()
        .filter(|n| n.is_element() && n.tag_name().name() == "geneiousDocument")
        .enumerate()
    {
        if objects.len() >= 1000 {
            return Err(Error::TooLarge);
        }
        objects.push(Object {
            member: member.into(),
            ordinal,
            class: document.attribute("class").unwrap_or("").into(),
            identity: identity(document)?,
            revision: document.attribute("revisionNumber").map(str::to_owned),
            references: references(document)?,
        });
    }
    let encoded = serde_json::to_string(&objects).map_err(|_| bad("foreign object inventory"))?;
    if encoded.len() > 1 << 20 {
        return Err(Error::TooLarge);
    }
    Ok(())
}
pub(super) fn describe(
    document: Node<'_, '_>,
    molecule: &mut collagene_model::Molecule,
) -> Result<(), Error> {
    if let Some(identity) = identity(document)? {
        if identity.len() > 4096 {
            return Err(Error::TooLarge);
        }
        molecule
            .metadata
            .insert("source:geneious:object_identity".into(), identity);
    }
    if let Some(revision) = document.attribute("revisionNumber") {
        if revision.len() > 128 {
            return Err(Error::TooLarge);
        }
        molecule
            .metadata
            .insert("source:geneious:object_revision".into(), revision.into());
    }
    molecule.metadata.insert(
        "source:geneious:references".into(),
        serde_json::to_string(&references(document)?)
            .map_err(|_| bad("foreign reference inventory"))?,
    );
    Ok(())
}
