//! Native catalog snapshots initialize their domain owners before UI mounting.
use collagene_analysis_transport::metadata;

pub async fn initialize() -> Result<(), String> {
    let snapshot = if super::desktop_rpc::is_desktop() {
        super::desktop_rpc::metadata_request().await?
    } else {
        let bytes = super::http::get(
            metadata::PATH,
            metadata::MEDIA_TYPE,
            metadata::MAX_RESPONSE_BYTES,
        )
        .await?;
        metadata::decode_response(&bytes).map_err(|error| error.to_string())?
    };
    collagene_core::cloning::ligation::profiles::install_descriptors(&snapshot.ligation)
        .map_err(|error| error.to_string())?;
    collagene_enzyme_catalog::browsing::install_descriptors(&snapshot.enzymes)
        .map_err(|error| error.to_string())?;
    collagene_antibody_numbering::references::descriptors::install_descriptors(&snapshot.antibody)
        .map_err(|error| error.to_string())?;
    Ok(())
}
