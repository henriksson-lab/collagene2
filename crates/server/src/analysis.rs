//! Authenticated binary scientific sessions; no filesystem authority is exposed.
use super::*;
use collagene_analysis_transport as analysis;
struct CancelOnDrop {
    host: collagene_analysis_host::Host,
    owner: String,
    session: analysis::SessionId,
    armed: bool,
    cancelled: Arc<std::sync::atomic::AtomicBool>,
}
impl Drop for CancelOnDrop {
    fn drop(&mut self) {
        if self.armed {
            self.cancelled
                .store(true, std::sync::atomic::Ordering::Release);
            self.host.execute(
                &self.owner,
                &analysis::Request {
                    request_id: 1,
                    session: self.session,
                    command: analysis::Command::Close,
                },
            );
        }
    }
}
pub(super) async fn request(State(state): State<ServerState>, request: Request<Body>) -> Response {
    let headers = request.headers();
    let mut credentials = headers.get_all(header::AUTHORIZATION).iter();
    let Some(credential) = credentials.next().cloned() else {
        return rejection(StatusCode::UNAUTHORIZED);
    };
    if credentials.next().is_some() {
        return rejection(StatusCode::UNAUTHORIZED);
    }
    let Some(member) = state.0.members.authenticate(credential.as_bytes()) else {
        return rejection(StatusCode::UNAUTHORIZED);
    };
    if !state.0.origin.accepts(headers) {
        return rejection(StatusCode::FORBIDDEN);
    }
    if let Err(status) = expected_lab_pin(headers, state.0.access.lab_id().as_str(), true) {
        return rejection(status);
    }
    if request.uri().query().is_some()
        || request.uri().authority().is_some()
        || request.uri().scheme().is_some()
    {
        return rejection(StatusCode::BAD_REQUEST);
    }
    if headers.get_all(header::CONTENT_TYPE).iter().count() != 1
        || headers
            .get(header::CONTENT_TYPE)
            .is_none_or(|v| v.as_bytes() != analysis::MEDIA_TYPE.as_bytes())
        || headers.get_all(header::CONTENT_ENCODING).iter().count() > 1
        || headers
            .get(header::CONTENT_ENCODING)
            .is_some_and(|v| v.as_bytes() != b"identity")
    {
        return rejection(StatusCode::UNSUPPORTED_MEDIA_TYPE);
    }
    if headers.get_all(header::CONTENT_LENGTH).iter().count() > 1 {
        return rejection(StatusCode::BAD_REQUEST);
    }
    if let Some(length) = headers.get(header::CONTENT_LENGTH) {
        let Ok(length) = length.to_str().unwrap_or("").parse::<usize>() else {
            return rejection(StatusCode::BAD_REQUEST);
        };
        if length > analysis::MAX_REQUEST_BYTES {
            return rejection(StatusCode::PAYLOAD_TOO_LARGE);
        }
    }
    let Ok(ingress) = state.0.analysis_ingress.clone().try_acquire_owned() else {
        return rejection(StatusCode::TOO_MANY_REQUESTS);
    };
    let bytes = match tokio::time::timeout(
        state.0.limits.body_timeout,
        to_bytes(request.into_body(), analysis::MAX_REQUEST_BYTES),
    )
    .await
    {
        Ok(Ok(bytes)) => bytes,
        Ok(Err(_)) => return rejection(StatusCode::PAYLOAD_TOO_LARGE),
        Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
    };
    let decoded = if bytes.len() <= analysis::MAX_CONTROL_BYTES {
        let result = analysis::decode_request(&bytes);
        drop(ingress);
        result
    } else {
        match tokio::time::timeout(
            state.0.limits.body_timeout,
            tokio::task::spawn_blocking(move || {
                let _ingress = ingress;
                analysis::decode_request(&bytes)
            }),
        )
        .await
        {
            Ok(Ok(result)) => result,
            Ok(Err(_)) => return rejection(StatusCode::INTERNAL_SERVER_ERROR),
            Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
        }
    };
    let Ok(request) = decoded else {
        return rejection(StatusCode::BAD_REQUEST);
    };
    let owner = format!(
        "{}\0{}",
        state.0.access.lab_id().as_str(),
        member.author.id.as_str()
    );
    if state
        .0
        .members
        .authenticate(credential.as_bytes())
        .is_none_or(|m| m.author.id != member.author.id)
    {
        return rejection(StatusCode::UNAUTHORIZED);
    }
    if matches!(
        request.command,
        analysis::Command::Close | analysis::Command::KeepAlive
    ) {
        let response = state.0.analysis.execute(&owner, &request);
        return match analysis::encode_response_for(&response, &request) {
            Ok(bytes) => binary_response(bytes, analysis::MEDIA_TYPE),
            Err(_) => rejection(StatusCode::INTERNAL_SERVER_ERROR),
        };
    }
    let Ok(permit) = state.0.analysis_permits.clone().try_acquire_owned() else {
        return rejection(StatusCode::TOO_MANY_REQUESTS);
    };
    let permit = Arc::new(permit);
    let mut cancellation = CancelOnDrop {
        host: state.0.analysis.clone(),
        owner: owner.clone(),
        session: request.session,
        armed: true,
        cancelled: Arc::new(std::sync::atomic::AtomicBool::new(false)),
    };
    let cancelled = cancellation.cancelled.clone();
    let work_credential = credential.clone();
    let actor = member.author.id.clone();
    let work_state = state.clone();
    let work_permit = permit.clone();
    let work_owner = owner.clone();
    let work = tokio::task::spawn_blocking(move || {
        let _permit = work_permit;
        if cancelled.load(std::sync::atomic::Ordering::Acquire) {
            return Err(StatusCode::REQUEST_TIMEOUT);
        }
        if work_state
            .0
            .members
            .authenticate(work_credential.as_bytes())
            .is_none_or(|member| member.author.id != actor)
        {
            return Err(StatusCode::UNAUTHORIZED);
        }
        let response = work_state.0.analysis.execute(&work_owner, &request);
        analysis::encode_response_for(&response, &request)
            .map_err(|_| StatusCode::INTERNAL_SERVER_ERROR)
    });
    let response = match tokio::time::timeout(Duration::from_secs(30), work).await {
        Ok(Ok(Ok(bytes))) => bytes,
        Ok(Ok(Err(status))) => return rejection(status),
        Ok(Err(_)) => return rejection(StatusCode::INTERNAL_SERVER_ERROR),
        Err(_) => return rejection(StatusCode::REQUEST_TIMEOUT),
    };
    if state
        .0
        .members
        .authenticate(credential.as_bytes())
        .is_none_or(|m| m.author.id != member.author.id)
    {
        state.0.analysis.close_owner(&owner);
        return rejection(StatusCode::UNAUTHORIZED);
    }
    cancellation.armed = false;
    leased_response(response, permit, analysis::MEDIA_TYPE)
}
fn binary_response(bytes: Vec<u8>, media: &'static str) -> Response {
    let mut response = Response::new(Body::from(bytes));
    response
        .headers_mut()
        .insert(header::CONTENT_TYPE, HeaderValue::from_static(media));
    response
        .headers_mut()
        .insert(header::CACHE_CONTROL, HeaderValue::from_static("no-store"));
    response
}

/// Public immutable supplier/reference selector metadata; never lab data or a
/// scientific operation. A cold snapshot is generated once on a bounded lane.
pub(super) async fn metadata(request: Request<Body>) -> Response {
    use collagene_analysis_host::metadata as source;
    use collagene_analysis_transport::metadata as wire;
    static BUILD_PERMITS: Semaphore = Semaphore::const_new(2);
    // Like the public GUI assets, these source-independent catalogs are served
    // on every listener hostname. No lab state, credentials or CORS grant is
    // exposed; canonical-origin admission remains on authenticated APIs.
    if request.uri().query().is_some()
        || request.uri().authority().is_some()
        || request.uri().scheme().is_some()
    {
        return rejection(StatusCode::BAD_REQUEST);
    }
    let cached = if let Some(value) = source::cached_response() {
        value
    } else {
        let Ok(permit) = BUILD_PERMITS.try_acquire() else {
            return rejection(StatusCode::SERVICE_UNAVAILABLE);
        };
        match tokio::time::timeout(
            Duration::from_secs(30),
            tokio::task::spawn_blocking(move || {
                let _permit = permit;
                source::response()
            }),
        )
        .await
        {
            Ok(Ok(value)) => value,
            _ => return rejection(StatusCode::SERVICE_UNAVAILABLE),
        }
    };
    let Ok(bytes) = cached else {
        return rejection(StatusCode::SERVICE_UNAVAILABLE);
    };
    let mut response = Response::new(Body::from(Bytes::from_owner(bytes)));
    response.headers_mut().insert(
        header::CONTENT_TYPE,
        HeaderValue::from_static(wire::MEDIA_TYPE),
    );
    response.headers_mut().insert(
        header::CACHE_CONTROL,
        HeaderValue::from_static("public, max-age=0, must-revalidate"),
    );
    response
}
