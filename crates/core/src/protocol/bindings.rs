//! Identities for worker requests whose sources span several scientific values.
use collagene_model::{Error, Molecule};
pub(super) fn profile_binding(
    revisions: &[String],
    reverse: &[bool],
    overlaps: &[usize],
    circular: bool,
    options: &crate::cloning::overlap::profiles::ProfileOptions,
) -> Result<String, Error> {
    if revisions.is_empty()
        || revisions.len() > 1000
        || reverse.len() != revisions.len()
        || overlaps.len() > 1000
    {
        return Err(Error::Format(
            "profile binding needs explicit bounded source/orientation lists".into(),
        ));
    }
    crate::encoding::bounded_json::hash(&(revisions, reverse, overlaps, circular, options))
}
pub fn overlap_profile_revision(
    molecules: &[Molecule],
    reverse: &[bool],
    overlaps: &[usize],
    circular: bool,
    options: &crate::cloning::overlap::profiles::ProfileOptions,
) -> Result<String, Error> {
    if molecules.is_empty() || molecules.len() > 1000 {
        return Err(Error::TooLarge);
    }
    profile_binding(
        &molecules.iter().map(Molecule::revision).collect::<Vec<_>>(),
        reverse,
        overlaps,
        circular,
        options,
    )
}

/// Exact immutable alignment content identity, including original source evidence.
pub fn alignment_revision(
    document: &crate::formats::alignment::AlignmentDocument,
) -> Result<String, Error> {
    document.validate_receipt()?;
    // Stream the exact current JSON archive encoding. Native save/load separately
    // validate the original file format and source-row correspondence.
    crate::encoding::bounded_json::hash(document)
}
