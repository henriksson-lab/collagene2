//! Borrowed source admission and projection; no source field becomes native authority.
use super::bad;
use collagene_model::{Alphabet, Error, Feature, Location, Molecule, Sequence, Topology};
use serde_json::{Map, Value};
use std::collections::BTreeSet;

pub(super) fn object(v: &Value) -> Result<&Map<String, Value>, Error> {
    v.as_object()
        .ok_or_else(|| bad("sequence/annotation must be an object"))
}
pub(super) fn text<'a>(o: &'a Map<String, Value>, key: &str) -> Result<&'a str, Error> {
    o.get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| bad(format!("missing or nonstring {key}")))
}
fn bounded_text<'a>(o: &'a Map<String, Value>, key: &str, cap: usize) -> Result<&'a str, Error> {
    let value = text(o, key)?;
    if value.len() > cap {
        return Err(Error::TooLarge);
    }
    if value.contains('\0') {
        return Err(bad(format!("NUL in {key}")));
    }
    Ok(value)
}
fn integer(o: &Map<String, Value>, key: &str) -> Result<usize, Error> {
    o.get(key)
        .and_then(Value::as_u64)
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| bad(format!("missing or invalid integer {key}")))
}
fn array<'a>(o: &'a Map<String, Value>, key: &str) -> Result<Option<&'a Vec<Value>>, Error> {
    o.get(key)
        .map(|v| v.as_array().ok_or_else(|| bad(format!("nonarray {key}"))))
        .transpose()
}
pub(super) struct View<'a> {
    pub object: &'a Map<String, Value>,
    pub id: &'a str,
    pub name: &'a str,
    pub bases: &'a str,
    pub alphabet: Alphabet,
    pub topology: Topology,
    pub annotations: Option<&'a Vec<Value>>,
}
impl<'a> View<'a> {
    pub fn admit(o: &'a Map<String, Value>, alphabet: Alphabet) -> Result<Self, Error> {
        let id = bounded_text(o, "id", 128)?;
        if !id.starts_with("seq_")
            || id.len() <= 4
            || !id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
        {
            return Err(bad("sequence source ID is not the admitted seq_ token"));
        }
        let name = bounded_text(o, "name", 4096)?;
        if name.trim().is_empty() || name.chars().any(char::is_control) {
            return Err(bad("invalid sequence name"));
        }
        let bases = bounded_text(o, "bases", super::MAX_SOURCE_BYTES)?;
        if bases.is_empty() || !bases.is_ascii() || integer(o, "length")? != bases.len() {
            return Err(bad("nonempty literal bases must match declared length"));
        }
        let admitted = if alphabet == Alphabet::Dna {
            b"ACGTRYSWKMBDHVN".as_slice()
        } else {
            b"ACGURYSWKMBDHVN".as_slice()
        };
        if !bases
            .bytes()
            .all(|b| admitted.contains(&b.to_ascii_uppercase()))
        {
            return Err(bad(
                "bases contain gaps, whitespace or calls outside declared alphabet",
            ));
        }
        let circular = o
            .get("isCircular")
            .and_then(Value::as_bool)
            .ok_or_else(|| bad("explicit isCircular required"))?;
        let annotations = array(o, "annotations")?;
        if annotations.is_some_and(|a| a.len() > 4096) {
            return Err(Error::TooLarge);
        }
        for key in [
            "parts",
            "primers",
            "translations",
            "transcriptions",
            "aliases",
            "dnaAlignmentIds",
            "alignmentIds",
        ] {
            let _ = array(o, key)?;
        }
        for key in ["createdAt", "modifiedAt", "url", "webURL"] {
            if o.contains_key(key) {
                bounded_text(o, key, 4096)?;
            }
        }
        if let Some(value) = o.get("entityType") {
            let expected = if alphabet == Alphabet::Dna {
                "dna_sequence"
            } else {
                "rna_sequence"
            };
            if value.as_str() != Some(expected) {
                return Err(bad("entityType disagrees with source wrapper"));
            }
        }
        let view = Self {
            object: o,
            id,
            name,
            bases,
            alphabet,
            topology: if circular {
                Topology::Circular
            } else {
                Topology::Linear
            },
            annotations,
        };
        if let Some(annotations) = annotations {
            let mut qualifiers = 0usize;
            for annotation in annotations {
                let annotation = object(annotation)?;
                view.annotation(annotation)?;
                qualifiers += 4
                    + usize::from(annotation.contains_key("notes"))
                    + usize::from(annotation.contains_key("color"));
                if qualifiers > 16_384 {
                    return Err(Error::TooLarge);
                }
            }
        }
        Ok(view)
    }
    fn geometry(&self, o: &Map<String, Value>) -> Result<(usize, usize, i64), Error> {
        let start = integer(o, "start")?;
        let end = integer(o, "end")?;
        if start >= self.bases.len() || end >= self.bases.len() {
            return Err(bad(
                "v2 start/end outside sequence; the end sentinel must be 0, not length",
            ));
        }
        let strand = o
            .get("strand")
            .and_then(Value::as_i64)
            .ok_or_else(|| bad("explicit integer annotation strand required"))?;
        if !(-1..=1).contains(&strand) || (self.alphabet == Alphabet::Rna && strand < 0) {
            return Err(bad(
                "annotation strand outside the declared v2 alphabet schema",
            ));
        }
        if end > 0 && start > end && self.topology != Topology::Circular {
            return Err(bad("origin-spanning annotation on linear sequence"));
        }
        Ok((start, end, strand))
    }
    fn annotation(&self, o: &Map<String, Value>) -> Result<(), Error> {
        if bounded_text(o, "name", 8192)?.trim().is_empty()
            || text(o, "name")?.chars().count() > 2048
            || bounded_text(o, "type", 4096)?.trim().is_empty()
        {
            return Err(bad("annotation name/type must be nonblank"));
        }
        self.geometry(o)?;
        for key in ["notes", "color"] {
            if o.contains_key(key) {
                bounded_text(o, key, 64 * 1024)?;
            }
        }
        if o.get("notes")
            .and_then(Value::as_str)
            .is_some_and(|s| s.chars().count() > 10_000)
            || array(o, "customFields")?.is_some_and(|fields| fields.len() > 100)
        {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
    pub fn project(&self) -> Result<(Molecule, usize, BTreeSet<String>), Error> {
        let mut molecule = Molecule {
            name: self.name.into(),
            sequence: Sequence::new(self.alphabet, self.bases)?,
            topology: self.topology,
            features: Vec::new(),
            metadata: Default::default(),
            original_genbank: None,
        };
        let mut unresolved = 0;
        let mut unmapped = BTreeSet::new();
        let mapped = [
            "id",
            "name",
            "bases",
            "length",
            "isCircular",
            "annotations",
            "apiURL",
            "entityType",
        ];
        for (key, value) in self.object {
            if !mapped.contains(&key.as_str()) && meaningful(value) {
                unmapped.insert(key.clone());
            }
        }
        if self.annotations.is_none() {
            unmapped.insert("annotations absent (partial response)".into());
        }
        if let Some(annotations) = self.annotations {
            molecule.features = Vec::with_capacity(annotations.len());
            for value in annotations {
                let o = object(value)?;
                let (start, end, strand) = self.geometry(o)?;
                let mut qualifiers = vec![
                    ("label".into(), Some(text(o, "name")?.into())),
                    ("benchling:start".into(), Some(start.to_string())),
                    ("benchling:end".into(), Some(end.to_string())),
                    ("benchling:strand".into(), Some(strand.to_string())),
                ];
                for (key, qualifier) in [("notes", "note"), ("color", "benchling:color")] {
                    if let Some(value) = o.get(key) {
                        qualifiers.push((
                            qualifier.into(),
                            Some(
                                value
                                    .as_str()
                                    .ok_or_else(|| bad("annotation scalar changed"))?
                                    .into(),
                            ),
                        ));
                    }
                }
                if o.iter().any(|(k, v)| {
                    !matches!(
                        k.as_str(),
                        "name" | "type" | "start" | "end" | "strand" | "notes" | "color"
                    ) && meaningful(v)
                }) {
                    unmapped.insert("annotation custom/unrecognized fields".into());
                }
                let stop = if end == 0 { self.bases.len() } else { end };
                let location = if strand == 0 || start == end && end != 0 {
                    unresolved += 1;
                    Location::Unresolved("Benchling source interval is undirected or has ambiguous equal nonzero endpoints; see exact start/end/strand qualifiers".into())
                } else {
                    let range = if start < stop {
                        Location::range(start, stop)
                    } else {
                        Location::Join(vec![
                            Location::range(start, self.bases.len()),
                            Location::range(0, stop),
                        ])
                    };
                    if strand == -1 {
                        Location::Complement(Box::new(range))
                    } else {
                        range
                    }
                };
                molecule.features.push(Feature {
                    kind: text(o, "type")?.into(),
                    location,
                    qualifiers,
                    needs_review: true,
                });
            }
        }
        for (key, value) in [("profile", super::PROFILE), ("id", self.id)] {
            molecule
                .metadata
                .insert(format!("source:benchling:{key}"), value.into());
        }
        if let Some(url) = self.object.get("apiURL").and_then(Value::as_str) {
            molecule
                .metadata
                .insert("source:benchling:api_url".into(), url.into());
        }
        // An explicit source chemical notation is evidence of unmapped chemistry,
        // not permission to erase it or hydrate native modification state.
        if ["helm", "customNotation"]
            .iter()
            .any(|k| self.object.get(*k).is_some_and(meaningful))
        {
            molecule
                .metadata
                .insert("source:legacy:chemistry_unmapped".into(), "true".into());
        }
        molecule.validate()?;
        Ok((molecule, unresolved, unmapped))
    }
}
pub(super) fn meaningful(value: &Value) -> bool {
    match value {
        Value::Null => false,
        Value::Array(v) => !v.is_empty(),
        Value::Object(v) => !v.is_empty(),
        Value::String(v) => !v.is_empty(),
        _ => true,
    }
}
