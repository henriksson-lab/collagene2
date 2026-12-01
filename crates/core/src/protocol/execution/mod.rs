//! Bounded stateless worker entrypoint, typed domain routing and current response serialization.
mod assembly;
mod base_editing;
mod context;
mod design_checks;
mod documents;
mod ivt;
mod library;
mod material;
mod output;
mod preparation;
mod restriction;
mod review;
mod router;
mod sequence;
mod topology;
mod tracks;

use super::{request::Request, response::Response};
use collagene_model::Error;

pub fn process_request(bytes: &[u8]) -> Result<Vec<u8>, Error> {
    let Request { id, revision, job } = Request::decode(bytes)?;
    let context = context::RequestContext {
        revision: &revision,
    };
    let result = router::dispatch(job, &context)?;
    Response {
        id,
        revision,
        result,
    }
    .encode()
}
