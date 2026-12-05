//! SP-initiated SAML sign-in over Redirect/POST. The library owns XML and
//! cryptographic validation; only verified persistent subjects reach accounts.
use crate::oidc::{AuthorizationRedirect, Identity, LOGIN_TTL_SECONDS, OidcError};
use saml_rs::{
    AcsEndpoint, AssertionSignaturePolicy, AudienceValidationPolicy, BrowserInput, CertificatePem,
    ClockSkew, EntityId, FormField, IdpDescriptor, MetadataTrustPolicy, NameIdFormat,
    PendingAuthnRequest, RelayStateParam, ReplayCache, ReplayKey, ReplayPolicy, Saml, SamlError,
    SamlValidationContext, Sp, SpConfig, SpValidationPolicy, SsoResponse, SsoResponseBinding,
    StartSso, XmlPolicy, XmlSignatureProfile,
};
use std::{
    collections::HashMap,
    sync::Mutex,
    time::{Duration, Instant, SystemTime},
};

pub const BINDING_COOKIE_PATH: &str = "/auth/saml";
pub const MAX_RESPONSE_BYTES: usize = 1 << 20;
const MAX_PENDING: usize = 1024;
const MAX_REPLAYS: usize = 8192;

/// Operator-provided signed metadata and pinned X.509 certificate. These values
/// never come from the browser; this provider performs no metadata downloads.
#[derive(Clone)]
pub struct Config {
    pub idp_entity_id: String,
    pub metadata_xml: String,
    pub metadata_signing_certificate_pem: String,
    pub entity_id: String,
    pub acs_url: String,
}
impl Config {
    fn validate(&self) -> Result<(), OidcError> {
        if self.idp_entity_id.len() > 2043
            || self.entity_id.len() > 2048
            || self.metadata_xml.is_empty()
            || self.metadata_xml.len() > MAX_RESPONSE_BYTES
            || self.metadata_signing_certificate_pem.is_empty()
            || self.metadata_signing_certificate_pem.len() > 16384
        {
            return Err(OidcError::Configuration("invalid SAML configuration"));
        }
        for entity in [&self.idp_entity_id, &self.entity_id] {
            if entity.is_empty()
                || entity.chars().any(|c| c.is_whitespace() || c.is_control())
                || url::Url::parse(entity).is_err()
            {
                return Err(OidcError::Configuration("invalid SAML entity ID"));
            }
        }
        let acs = https_endpoint(&self.acs_url)?;
        if acs.query().is_some() || acs.path() != "/auth/saml/callback" {
            return Err(OidcError::Configuration("invalid SAML callback URL"));
        }
        Ok(())
    }
}
fn https_endpoint(value: &str) -> Result<url::Url, OidcError> {
    if value.len() > 16384 {
        return Err(OidcError::Configuration("invalid SAML endpoint"));
    }
    let url =
        url::Url::parse(value).map_err(|_| OidcError::Configuration("invalid SAML endpoint"))?;
    if url.scheme() != "https"
        || url.host_str().is_none()
        || !url.username().is_empty()
        || url.password().is_some()
        || url.fragment().is_some()
    {
        return Err(OidcError::Configuration("SAML endpoints require HTTPS"));
    }
    Ok(url)
}
struct Pending {
    request: PendingAuthnRequest,
    binding: blake3::Hash,
    started: Instant,
}
#[derive(Default)]
struct Replays {
    seen: HashMap<String, SystemTime>,
}
impl ReplayCache for Replays {
    fn check_and_store(&mut self, key: ReplayKey, expires_at: SystemTime) -> Result<(), SamlError> {
        let now = SystemTime::now();
        self.seen.retain(|_, expiry| *expiry > now);
        let key = key.cache_key();
        if self.seen.contains_key(&key) {
            return Err(SamlError::ReplayDetected { key });
        }
        if self.seen.len() >= MAX_REPLAYS || key.len() > 4096 || expires_at <= now {
            return Err(SamlError::Invalid("SAML replay admission failed".into()));
        }
        self.seen.insert(key, expires_at);
        Ok(())
    }
}
pub struct Provider {
    sp: Saml<Sp>,
    idp: IdpDescriptor,
    config: Config,
    issuer: String,
    pending: Mutex<HashMap<String, Pending>>,
    replays: Mutex<Replays>,
}
impl Provider {
    pub fn new(config: Config) -> Result<Self, OidcError> {
        config.validate()?;
        let cert = [CertificatePem::new(
            &config.metadata_signing_certificate_pem,
        )];
        let idp = IdpDescriptor::from_metadata_xml_for(
            EntityId::try_new(&config.idp_entity_id)
                .map_err(|_| OidcError::Configuration("invalid SAML IdP entity"))?,
            &config.metadata_xml,
            MetadataTrustPolicy::RequireSignature {
                trusted_certificates: &cert,
            },
        )
        .map_err(|_| {
            OidcError::Configuration("SAML metadata signature or entity could not be verified")
        })?;
        let validation = SpValidationPolicy {
            assertions: AssertionSignaturePolicy::RequireSigned,
            audience: AudienceValidationPolicy::Validate,
            xml_signatures: XmlSignatureProfile::StrictRsaSha2,
            ..SpValidationPolicy::recommended()
        };
        let mut xml = XmlPolicy::default();
        xml.limits.max_bytes = MAX_RESPONSE_BYTES;
        xml.limits.max_depth = 64;
        xml.limits.max_nodes = 16384;
        xml.limits.max_attributes_per_element = 32;
        xml.limits.max_attribute_value_bytes = 4096;
        xml.limits.max_text_bytes = 65536;
        let sp = Saml::sp(
            SpConfig::builder(
                EntityId::try_new(&config.entity_id)
                    .map_err(|_| OidcError::Configuration("invalid SAML SP entity"))?,
            )
            .acs_endpoint(
                AcsEndpoint::post(&config.acs_url)
                    .map_err(|_| OidcError::Configuration("invalid SAML callback"))?,
            )
            .name_id_format(NameIdFormat::Persistent)
            .validation(validation)
            .xml(xml)
            .build()
            .map_err(|_| OidcError::Configuration("invalid SAML SP configuration"))?,
        )
        .map_err(|_| OidcError::Configuration("SAML SP could not be initialized"))?;
        let issuer = format!("saml:{}", config.idp_entity_id);
        Ok(Self {
            sp,
            idp,
            config,
            issuer,
            pending: Mutex::new(HashMap::new()),
            replays: Mutex::new(Replays::default()),
        })
    }
    pub fn issuer(&self) -> &str {
        &self.issuer
    }
    pub fn metadata(&self) -> String {
        self.sp.metadata_xml().to_string()
    }
    pub fn begin(&self) -> Result<AuthorizationRedirect, OidcError> {
        let relay = random_token()?;
        let browser_binding = random_token()?;
        let started = self
            .sp
            .start_sso(
                &self.idp,
                StartSso::redirect()
                    .response_binding(SsoResponseBinding::Post)
                    .apply_web_browser_sso_generation_rules()
                    .relay_state(
                        RelayStateParam::try_from_option(Some(relay.clone()))
                            .map_err(|_| OidcError::Unavailable)?,
                    ),
            )
            .map_err(|_| {
                OidcError::Configuration("SAML provider does not support Redirect sign-in")
            })?;
        let url = started
            .outbound
            .redirect_url()
            .map_err(|_| OidcError::Unavailable)?
            .to_string();
        https_endpoint(&url)?;
        let now = Instant::now();
        let mut pending = self.pending.lock().map_err(|_| OidcError::Unavailable)?;
        pending.retain(|_, value| {
            now.saturating_duration_since(value.started) < Duration::from_secs(LOGIN_TTL_SECONDS)
        });
        if pending.len() >= MAX_PENDING {
            return Err(OidcError::Busy);
        }
        if pending.contains_key(&relay) {
            return Err(OidcError::Entropy);
        }
        pending.insert(
            relay,
            Pending {
                request: started.pending,
                binding: blake3::hash(browser_binding.as_bytes()),
                started: now,
            },
        );
        Ok(AuthorizationRedirect {
            url,
            browser_binding,
        })
    }
    fn take(&self, relay: &str, browser_binding: &str) -> Result<Pending, OidcError> {
        if !is_token(relay) || !is_token(browser_binding) {
            return Err(OidcError::UnknownState);
        }
        let now = Instant::now();
        let mut pending = self.pending.lock().map_err(|_| OidcError::Unavailable)?;
        pending.retain(|_, value| {
            now.saturating_duration_since(value.started) < Duration::from_secs(LOGIN_TTL_SECONDS)
        });
        let flow = pending.get(relay).ok_or(OidcError::UnknownState)?;
        // Fixed-size BLAKE3 equality is constant-time; a different browser cannot
        // consume the legitimate browser's pending authorization transaction.
        if flow.binding != blake3::hash(browser_binding.as_bytes()) {
            return Err(OidcError::UnknownState);
        }
        pending.remove(relay).ok_or(OidcError::UnknownState)
    }
    pub fn complete(
        &self,
        relay_state: &str,
        encoded_response: &str,
        browser_binding: &str,
    ) -> Result<Identity, OidcError> {
        self.complete_at(
            relay_state,
            encoded_response,
            browser_binding,
            SystemTime::now(),
        )
    }
    fn complete_at(
        &self,
        relay_state: &str,
        encoded_response: &str,
        browser_binding: &str,
        now: SystemTime,
    ) -> Result<Identity, OidcError> {
        if encoded_response.is_empty() || encoded_response.len() > MAX_RESPONSE_BYTES {
            return Err(OidcError::ResponseTooLarge);
        }
        let pending = self.take(relay_state, browser_binding)?;
        let mut replay = self.replays.lock().map_err(|_| OidcError::Unavailable)?;
        let session = self
            .sp
            .finish_sso(
                &self.idp,
                &pending.request,
                BrowserInput::<SsoResponse>::post(vec![
                    FormField::new("SAMLResponse", encoded_response),
                    FormField::new("RelayState", relay_state),
                ]),
                SamlValidationContext::new(now, ReplayPolicy::RequireCache(&mut *replay))
                    .with_clock_skew(ClockSkew::from_millis(-60000, 60000)),
            )
            .map_err(|_| OidcError::InvalidToken)?;
        let subject = session.name_id();
        if session.issuer().as_str() != self.config.idp_entity_id
            || session.in_response_to() != Some(pending.request.request_id())
            || subject.format() != Some(&NameIdFormat::Persistent)
            || subject
                .name_qualifier()
                .is_some_and(|value| value != self.config.idp_entity_id)
            || subject
                .sp_name_qualifier()
                .is_some_and(|value| value != self.config.entity_id)
            || subject.value().is_empty()
            || subject.value().len() > 512
            || subject.value().chars().any(char::is_control)
        {
            return Err(OidcError::InvalidToken);
        }
        Ok(Identity {
            issuer: self.issuer.clone(),
            subject: subject.value().to_string(),
        })
    }
}
fn is_token(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|byte| byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase())
}
fn random_token() -> Result<String, OidcError> {
    let mut bytes = [0u8; 32];
    getrandom::fill(&mut bytes).map_err(|_| OidcError::Entropy)?;
    Ok(bytes.iter().map(|byte| format!("{byte:02x}")).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use saml_rs::{
        AuthnRequest, Credentials, IdpConfig, IdpValidationPolicy, NameId, PrivateKeyPem,
        RespondSso, SpDescriptor, SsoEndpoint, Subject,
    };
    const KEY: &str = include_str!("../tests/data/saml/test-key.pem");
    const CERT: &str = include_str!("../tests/data/saml/test-certificate.pem");
    const IDP: &str = "https://idp.example.test/metadata";
    const SP: &str = "https://collagene.example.test/auth/saml/metadata";
    const ACS: &str = "https://collagene.example.test/auth/saml/callback";

    fn config() -> Config {
        use saml_rs::{
            constants::signature_algorithm::RSA_SHA256,
            crypto::{construct_saml_signature, keys::load_private_key},
            entity::{SignatureAction, SignatureConfig},
        };
        let xml = format!(
            r#"<md:EntityDescriptor xmlns:md="urn:oasis:names:tc:SAML:2.0:metadata" ID="_collagene_test_idp" entityID="{IDP}"><md:IDPSSODescriptor protocolSupportEnumeration="urn:oasis:names:tc:SAML:2.0:protocol"><md:KeyDescriptor use="signing"><ds:KeyInfo xmlns:ds="http://www.w3.org/2000/09/xmldsig#"><ds:X509Data><ds:X509Certificate>{}</ds:X509Certificate></ds:X509Data></ds:KeyInfo></md:KeyDescriptor><md:SingleSignOnService Binding="urn:oasis:names:tc:SAML:2.0:bindings:HTTP-Redirect" Location="https://idp.example.test/sso"/></md:IDPSSODescriptor></md:EntityDescriptor>"#,
            saml_rs::util::normalize_cert_string(CERT)
        );
        let signing = SignatureConfig {
            prefix: "ds".into(),
            reference: Some("/*[local-name(.)='EntityDescriptor']".into()),
            action: SignatureAction::Prepend,
        };
        let signed = construct_saml_signature(
            &xml,
            true,
            &load_private_key(KEY, None).unwrap(),
            CERT,
            RSA_SHA256,
            &[],
            Some(&signing),
        )
        .unwrap();
        Config {
            idp_entity_id: IDP.into(),
            metadata_xml: signed,
            metadata_signing_certificate_pem: CERT.into(),
            entity_id: SP.into(),
            acs_url: ACS.into(),
        }
    }
    fn response(provider: &Provider, redirect: &AuthorizationRedirect) -> (String, String) {
        let idp = Saml::idp(
            IdpConfig::builder(EntityId::try_new(IDP).unwrap())
                .sso_endpoint(SsoEndpoint::redirect("https://idp.example.test/sso").unwrap())
                .credentials(Credentials {
                    signing_key: Some(PrivateKeyPem::new(KEY)),
                    signing_certificate: Some(CertificatePem::new(CERT)),
                    ..Default::default()
                })
                .validation(IdpValidationPolicy::recommended())
                .build()
                .unwrap(),
        )
        .unwrap();
        // This is our locally generated SP metadata, not imported IdP trust.
        let descriptor = SpDescriptor::from_metadata_xml_for(
            EntityId::try_new(SP).unwrap(),
            &provider.metadata(),
            MetadataTrustPolicy::UnsignedForCompatibility,
        )
        .unwrap();
        let url = url::Url::parse(&redirect.url).unwrap();
        let relay = url
            .query_pairs()
            .find(|(name, _)| name == "RelayState")
            .unwrap()
            .1
            .into_owned();
        let mut replays = Replays::default();
        let received = idp
            .receive_sso(
                &descriptor,
                BrowserInput::<AuthnRequest>::redirect(url.query().unwrap()),
                SamlValidationContext::new(
                    SystemTime::now(),
                    ReplayPolicy::RequireCache(&mut replays),
                )
                .with_replay_retention(Duration::from_secs(LOGIN_TTL_SECONDS)),
            )
            .unwrap();
        let sent = idp
            .respond_sso(
                &descriptor,
                &received,
                Subject::new(
                    NameId::persistent("persistent-lab-user").unwrap(),
                    Vec::new(),
                ),
                RespondSso::post().apply_web_browser_sso_generation_rules(),
            )
            .unwrap();
        let encoded = sent
            .post_form()
            .unwrap()
            .value("SAMLResponse")
            .unwrap()
            .to_string();
        (relay, encoded)
    }
    #[test]
    fn signed_login_requires_browser_binding_and_consumes_the_flow_once() {
        let provider = Provider::new(config()).unwrap();
        let redirect = provider.begin().unwrap();
        let (relay, encoded) = response(&provider, &redirect);
        assert!(
            provider.complete(&relay, &encoded, &"0".repeat(64)) == Err(OidcError::UnknownState)
        );
        let identity = provider
            .complete(&relay, &encoded, &redirect.browser_binding)
            .unwrap();
        assert_eq!(identity.issuer, format!("saml:{IDP}"));
        assert_eq!(identity.subject, "persistent-lab-user");
        assert!(
            provider.complete(&relay, &encoded, &redirect.browser_binding)
                == Err(OidcError::UnknownState)
        );
    }
    #[test]
    fn modified_assertion_and_response_for_another_request_cannot_authenticate() {
        let provider = Provider::new(config()).unwrap();
        let first = provider.begin().unwrap();
        let (relay, encoded) = response(&provider, &first);
        let second = provider.begin().unwrap();
        let (other_relay, _) = response(&provider, &second);
        assert!(
            provider.complete(&other_relay, &encoded, &second.browser_binding)
                == Err(OidcError::InvalidToken)
        );
        let xml = String::from_utf8(saml_rs::binding::base64_decode(&encoded).unwrap()).unwrap();
        assert!(xml.contains("persistent-lab-user"));
        let modified = saml_rs::binding::base64_encode(
            xml.replace("persistent-lab-user", "untrusted-admin")
                .as_bytes(),
        );
        assert!(
            provider.complete(&relay, &modified, &first.browser_binding)
                == Err(OidcError::InvalidToken)
        );
    }
    #[test]
    fn signed_assertion_expiry_and_pending_flow_expiry_are_checked() {
        let provider = Provider::new(config()).unwrap();
        let redirect = provider.begin().unwrap();
        let (relay, encoded) = response(&provider, &redirect);
        assert!(
            provider.complete_at(
                &relay,
                &encoded,
                &redirect.browser_binding,
                SystemTime::now() + Duration::from_secs(3600)
            ) == Err(OidcError::InvalidToken)
        );
        let redirect = provider.begin().unwrap();
        let (relay, encoded) = response(&provider, &redirect);
        provider
            .pending
            .lock()
            .unwrap()
            .get_mut(&relay)
            .unwrap()
            .started = Instant::now() - Duration::from_secs(LOGIN_TTL_SECONDS + 1);
        assert!(
            provider.complete(&relay, &encoded, &redirect.browser_binding)
                == Err(OidcError::UnknownState)
        );
    }
    #[test]
    fn altered_metadata_and_unpinned_entities_are_rejected() {
        let mut altered = config();
        altered.metadata_xml = altered.metadata_xml.replace(
            "https://idp.example.test/sso",
            "https://attacker.example.test/sso",
        );
        assert!(Provider::new(altered).is_err());
        let mut wrong = config();
        wrong.idp_entity_id = "https://other.example.test/metadata".into();
        assert!(Provider::new(wrong).is_err());
        let mut http = config();
        http.acs_url = "http://collagene.example.test/auth/saml/callback".into();
        assert!(Provider::new(http).is_err());
    }
}
