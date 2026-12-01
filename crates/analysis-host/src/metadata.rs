//! One immutable public descriptor snapshot, without lab or document state.
use collagene_analysis_transport::{ErrorCode, metadata as wire};
use std::sync::{Arc, OnceLock};

static RESPONSE: OnceLock<Result<Arc<[u8]>, ErrorCode>> = OnceLock::new();

pub fn cached_response() -> Option<Result<Arc<[u8]>, ErrorCode>> {
    RESPONSE.get().cloned()
}
/// Initial generation belongs on a native blocking lane. Later reads clone the
/// immutable backing allocation and perform no source parsing or execution.
pub fn response() -> Result<Arc<[u8]>, ErrorCode> {
    RESPONSE
        .get_or_init(|| {
            let antibody =
                collagene_core::antibody_numbering::references::descriptors::descriptor_bytes()
                    .map_err(|_| ErrorCode::Unavailable)?;
            let enzymes = collagene_enzyme_catalog::browsing::descriptor_bytes()
                .map_err(|_| ErrorCode::Unavailable)?;
            let ligation = collagene_core::cloning::ligation::profiles::descriptor_bytes()
                .map_err(|_| ErrorCode::Unavailable)?;
            let snapshot =
                wire::Snapshot::new(antibody, enzymes, ligation).map_err(|_| ErrorCode::Invalid)?;
            wire::encode_response(&snapshot)
                .map(Arc::from)
                .map_err(|_| ErrorCode::Invalid)
        })
        .clone()
}
