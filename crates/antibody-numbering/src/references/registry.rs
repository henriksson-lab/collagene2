//! Finite current corpus installations. Imported reports never register references.
use super::*;
use std::sync::OnceLock;

struct Installed {
    corpus: Corpus,
    pin: CorpusPin,
    summary: CorpusSummary,
    diagnostics: Vec<String>,
}
fn entry(id: &str) -> Result<&'static Installed> {
    static HUMAN: OnceLock<Installed> = OnceLock::new();
    static MOUSE: OnceLock<Installed> = OnceLock::new();
    static LAMBDA: OnceLock<Installed> = OnceLock::new();
    static HUMAN_TCR: OnceLock<Installed> = OnceLock::new();
    static MOUSE_TCR: OnceLock<Installed> = OnceLock::new();
    static RHESUS: OnceLock<Installed> = OnceLock::new();
    static RAT_IG: OnceLock<Installed> = OnceLock::new();
    static RABBIT_IG: OnceLock<Installed> = OnceLock::new();
    static PIG_IG: OnceLock<Installed> = OnceLock::new();
    static MOUSE_IG: OnceLock<Installed> = OnceLock::new();
    static ALPACA_IG: OnceLock<Installed> = OnceLock::new();
    static RHESUS_IG: OnceLock<Installed> = OnceLock::new();
    let (slot, data, edition): (&OnceLock<Installed>, Option<&str>, &str) = match id {
        HUMAN_IG_ID => (
            &HUMAN,
            Some(include_str!("../../data/ogrdb-human-vj/references.json")),
            "OGRDB-G00060.10-G00061.5-G00062.4",
        ),
        MOUSE_IGH_ID => (
            &MOUSE,
            Some(include_str!(
                "../../data/ogrdb-mouse-c57bl6-igh-v5/references.json"
            )),
            "5",
        ),
        MOUSE_IGL_ID => (
            &LAMBDA,
            Some(include_str!(
                "../../data/ogrdb-mouse-c57bl6j-lambda-v1/references.json"
            )),
            "IGLV1-IGLJ1",
        ),
        HUMAN_TCR_ID => (
            &HUMAN_TCR,
            Some(include_str!(
                "../../data/imgt-human-tcr-202643-4/references.json"
            )),
            "202643-4",
        ),
        MOUSE_TCR_ID => (
            &MOUSE_TCR,
            Some(include_str!(
                "../../data/imgt-mouse-tcr-202643-4/references.json"
            )),
            "202643-4",
        ),
        rhesus_lambda::ID => (&RHESUS, None, rhesus_lambda::EDITION),
        imgt_ig::RAT_ID => (&RAT_IG, None, imgt_ig::EDITION),
        imgt_ig::RABBIT_ID => (&RABBIT_IG, None, imgt_ig::EDITION),
        imgt_ig::PIG_ID => (&PIG_IG, None, imgt_ig::EDITION),
        imgt_ig::MOUSE_ID => (&MOUSE_IG, None, imgt_ig::EDITION),
        imgt_ig::ALPACA_ID => (&ALPACA_IG, None, imgt_ig::EDITION),
        imgt_ig::RHESUS_ID => (&RHESUS_IG, None, imgt_ig::EDITION),
        _ => return Err(Error::Invalid("unsupported installed reference corpus")),
    };
    if let Some(installed) = slot.get() {
        return Ok(installed);
    }
    let corpus = if let Some(data) = data {
        if data.len() > MAX_CORPUS_BYTES {
            return Err(Error::Limit("embedded reference bytes"));
        }
        serde_json::from_str::<Corpus>(data)
            .map_err(|_| Error::Invalid("embedded reference JSON"))?
    } else {
        match id {
            rhesus_lambda::ID => rhesus_lambda::load()?,
            imgt_ig::RAT_ID
            | imgt_ig::RABBIT_ID
            | imgt_ig::PIG_ID
            | imgt_ig::MOUSE_ID
            | imgt_ig::ALPACA_ID
            | imgt_ig::RHESUS_ID => imgt_ig::load(id)?,
            _ => return Err(Error::Invalid("unsupported installed reference provider")),
        }
    };
    corpus.validate()?;
    if corpus.id != id || corpus.edition != edition {
        return Err(Error::Binding);
    }
    let pin = corpus.pin()?;
    let summary = corpus.summary_for_pin(pin.clone())?;
    let diagnostics = corpus.build_diagnostics()?;
    let _ = slot.set(Installed {
        corpus,
        pin,
        summary,
        diagnostics,
    });
    slot.get().ok_or(Error::Binding)
}
pub(super) fn load(pin: &CorpusPin) -> Result<&'static Corpus> {
    pin.validate()?;
    let installed = entry(&pin.id)?;
    if installed.pin != *pin {
        return Err(Error::Binding);
    }
    Ok(&installed.corpus)
}
pub(super) fn pin(id: &str) -> Result<CorpusPin> {
    Ok(entry(id)?.pin.clone())
}
pub(super) fn installed() -> Result<Vec<CorpusSummary>> {
    [
        HUMAN_IG_ID,
        MOUSE_IGH_ID,
        MOUSE_IGL_ID,
        HUMAN_TCR_ID,
        MOUSE_TCR_ID,
        rhesus_lambda::ID,
        imgt_ig::RAT_ID,
        imgt_ig::RABBIT_ID,
        imgt_ig::PIG_ID,
        imgt_ig::MOUSE_ID,
        imgt_ig::ALPACA_ID,
        imgt_ig::RHESUS_ID,
    ]
    .into_iter()
    .map(|id| Ok(entry(id)?.summary.clone()))
    .collect()
}

pub(super) fn diagnostics(pin: &CorpusPin) -> Result<&'static [String]> {
    pin.validate()?;
    let installed = entry(&pin.id)?;
    if installed.pin != *pin {
        return Err(Error::Binding);
    }
    Ok(&installed.diagnostics)
}
