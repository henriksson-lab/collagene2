//! Bounded construct requests lowered to the existing workflow builder and verifier.
//! Source contributions declare reference intent; native preparations implement it.
use super::{
    plan::PlanInput,
    workflow::{self, BuilderMethod, Placement, Workflow},
};
use crate::cloning::{overlap::profiles::OverlapMethod, pcr::mutagenesis::InversePcrOptions};
use collagene_model::{Alphabet, Error, Location, Molecule, Sequence, Topology};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const MAX_SOURCES: usize = 8;
pub const MAX_PARTS: usize = 32;
const MAX_BASES: usize = 500_000;
const MAX_LITERAL: usize = 200;

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(rename_all = "snake_case")]
pub enum Method {
    #[default]
    Auto,
    Gibson,
    #[serde(rename = "hifi")]
    HiFi,
    InFusion,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
/// Source coordinates are zero-based, half-open. Circular ranges may cross zero
/// with an end beyond the source length. Features follow their annotated strand.
pub enum Selector {
    Range {
        start: usize,
        end: usize,
    },
    Feature {
        index: usize,
    },
    NamedFeature {
        #[serde(deserialize_with = "bounded_text::<_,256>")]
        label: String,
    },
    /// The gap after the upstream feature and before the downstream feature,
    /// along their shared annotated strand. Excludes both features themselves.
    BetweenFeatures {
        upstream: usize,
        downstream: usize,
    },
    Whole,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Part {
    /// A contribution from an alias in the explicitly supplied source roster.
    Source {
        #[serde(deserialize_with = "bounded_text::<_,128>")]
        source: String,
        selection: Selector,
        #[serde(default)]
        reverse: bool,
        #[serde(default)]
        preparation: Option<Preparation>,
    },
    /// At most 200 primer-added DNA bases; this does not request gene synthesis.
    Literal {
        #[serde(deserialize_with = "bounded_text::<_,MAX_LITERAL>")]
        sequence: String,
    },
}
/// Optional constraints on an existing source preparation. Native simulation
/// still checks the selected interval, primers, digest geometry and chemistry.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Preparation {
    /// Reuse exact saved primer annotations from this source, by feature index.
    SavedPrimers { forward: usize, reverse: usize },
    /// Use a fragment from native digestion of the complete original source.
    /// IDs are exact catalog enzyme IDs; no buffer or methylation is inferred.
    Digest {
        #[serde(deserialize_with = "bounded_enzymes")]
        enzymes: Vec<String>,
        fragment_index: usize,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Product {
    Edit {
        #[serde(deserialize_with = "bounded_text::<_,128>")]
        backbone: String,
        region: Selector,
        #[serde(
            default,
            deserialize_with = "collagene_model::decode::bounded_vec::<_,Part,MAX_PARTS>"
        )]
        insert: Vec<Part>,
    },
    Assemble {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Part,MAX_PARTS>")]
        parts: Vec<Part>,
        circular: bool,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
/// Describe the desired product; the native builder chooses conventional steps.
pub struct Request {
    #[serde(deserialize_with = "bounded_text::<_,128>")]
    pub name: String,
    pub product: Product,
    #[serde(default)]
    pub method: Method,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ChosenMethod {
    InversePcr,
    Gibson,
    #[serde(rename = "hifi")]
    HiFi,
    InFusion,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SourceIdentity {
    pub id: String,
    pub revision: String,
    pub name: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResolvedContribution {
    pub source: String,
    pub revision: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
    pub component_id: String,
    /// Original ordered contribution indices; empty for the implicit retained backbone.
    pub request_parts: Vec<usize>,
}
/// Native reference-coordinate consequences of an explicit backbone edit.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResolvedEdit {
    pub source: String,
    pub revision: String,
    /// Zero-based half-open interval; circular end may extend beyond source length.
    pub start: usize,
    pub end: usize,
    pub removed_bases: usize,
    pub inserted_bases: usize,
    pub affected_features: Vec<FeatureEffect>,
    /// Annotations whose uncertain/compound geometry could not be assessed.
    pub unassessed_features: usize,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FeatureEffect {
    pub index: usize,
    pub label: String,
    pub kind: String,
    pub feature_bases: usize,
    pub removed_bases: usize,
    pub partly_removed: bool,
    pub inserted_inside: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Report {
    pub method: ChosenMethod,
    pub edit: Option<ResolvedEdit>,
    pub used_sources: Vec<SourceIdentity>,
    pub contributions: Vec<ResolvedContribution>,
    /// Computed from the declaration before any preparation or PCR execution.
    pub target: Molecule,
    pub resolved: workflow::ResolvedWorkflow,
    /// Fresh native findings, including alternative products. Serialized findings
    /// never substitute for replay when a product is reused elsewhere.
    pub verification: Option<crate::verification::evidence::VerificationReport>,
}
fn bounded_text<'de, D: serde::Deserializer<'de>, const MAX: usize>(
    deserializer: D,
) -> Result<String, D::Error> {
    struct Text<const MAX: usize>;
    impl<'de, const MAX: usize> serde::de::Visitor<'de> for Text<MAX> {
        type Value = String;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            write!(f, "at most {MAX} bytes of construct text")
        }
        fn visit_str<E: serde::de::Error>(self, text: &str) -> Result<String, E> {
            if text.len() > MAX {
                return Err(E::custom("construct text exceeds its field bound"));
            }
            Ok(text.to_owned())
        }
        fn visit_string<E: serde::de::Error>(self, text: String) -> Result<String, E> {
            if text.len() > MAX {
                return Err(E::custom("construct text exceeds its field bound"));
            }
            Ok(text)
        }
    }
    deserializer.deserialize_string(Text::<MAX>)
}
fn bounded_enzymes<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<Vec<String>, D::Error> {
    struct Enzyme;
    impl<'de> serde::de::DeserializeSeed<'de> for Enzyme {
        type Value = String;
        fn deserialize<D: serde::Deserializer<'de>>(self, d: D) -> Result<String, D::Error> {
            bounded_text::<D, 96>(d)
        }
    }
    struct Enzymes;
    impl<'de> serde::de::Visitor<'de> for Enzymes {
        type Value = Vec<String>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("one or two bounded enzyme IDs")
        }
        fn visit_seq<A: serde::de::SeqAccess<'de>>(
            self,
            mut sequence: A,
        ) -> Result<Vec<String>, A::Error> {
            let mut out = Vec::new();
            while let Some(enzyme) = sequence.next_element_seed(Enzyme)? {
                if out.len() == 2 {
                    return Err(serde::de::Error::custom("at most two digest enzymes"));
                }
                out.push(enzyme);
            }
            Ok(out)
        }
    }
    deserializer.deserialize_seq(Enzymes)
}
fn bad(message: impl Into<String>) -> Error {
    Error::Format(message.into())
}
fn token(value: &str, maximum: usize) -> Result<(), Error> {
    if value.trim().is_empty() || value.len() > maximum || value.chars().any(char::is_control) {
        return Err(bad(
            "Use a nonempty bounded source identity or construct name.",
        ));
    }
    Ok(())
}
struct Interval {
    start: usize,
    end: usize,
    reverse: bool,
}
impl Selector {
    fn resolve(&self, molecule: &Molecule, allow_empty: bool) -> Result<Interval, Error> {
        let n = molecule.sequence.len();
        let value = match self {
            Self::BetweenFeatures {
                upstream,
                downstream,
            } => between_features(molecule, *upstream, *downstream)?,
            Self::Range { start, end } => Interval {
                start: *start,
                end: *end,
                reverse: false,
            },
            Self::Whole => Interval {
                start: 0,
                end: n,
                reverse: false,
            },
            Self::Feature { index } => feature_interval(
                molecule,
                molecule.features.get(*index).ok_or_else(|| {
                    bad("The feature index is unavailable in this source revision.")
                })?,
            )?,
            Self::NamedFeature { label } => {
                token(label, 256)?;
                let mut matching = molecule
                    .features
                    .iter()
                    .filter(|feature| feature.label() == label);
                let feature = matching.next().ok_or_else(|| {
                    bad(format!(
                        "No source feature is named {label}. Inspect its feature list."
                    ))
                })?;
                if matching.next().is_some() {
                    return Err(bad(format!(
                        "Several source features are named {label}. Choose an exact feature index."
                    )));
                }
                feature_interval(molecule, feature)?
            }
        };
        let empty_caret = allow_empty && value.start == value.end && value.start <= n;
        if !empty_caret
            && (value.start >= n
                || value.end <= value.start
                || value.end - value.start > n
                || value.end > n && molecule.topology != Topology::Circular)
        {
            return Err(bad(
                "The selected interval must lie within one source turn; only circular sources may cross zero.",
            ));
        }
        Ok(value)
    }
}
fn between_features(
    molecule: &Molecule,
    upstream: usize,
    downstream: usize,
) -> Result<Interval, Error> {
    if upstream == downstream {
        return Err(bad("Choose two distinct flanking features."));
    }
    let feature = |index| {
        molecule
            .features
            .get(index)
            .ok_or_else(|| bad("A flanking feature index is unavailable in this source revision."))
    };
    let up = feature_interval(molecule, feature(upstream)?)?;
    let down = feature_interval(molecule, feature(downstream)?)?;
    if up.reverse != down.reverse {
        return Err(bad(
            "Flanking features have opposite strands. Choose the intended reference interval explicitly.",
        ));
    }
    let n = molecule.sequence.len();
    // Return a forward-reference interval even for reverse-strand features;
    // its orientation flag preserves biological direction for source parts.
    let (left, right) = if up.reverse {
        (&down, &up)
    } else {
        (&up, &down)
    };
    let start = left.end % n;
    let length = if molecule.topology == Topology::Circular {
        (right.start + n - start) % n
    } else {
        right.start.checked_sub(left.end).ok_or_else(|| {
            bad("Flanking features overlap or are not ordered along their annotated strand.")
        })?
    };
    if left.end - left.start + length + right.end - right.start > n {
        return Err(bad(
            "Flanking features overlap; they do not define an unambiguous gap.",
        ));
    }
    Ok(Interval {
        start,
        end: start + length,
        reverse: up.reverse,
    })
}

fn edit_summary(input: &PlanInput, selected: &Interval, inserted_bases: usize) -> ResolvedEdit {
    let n = input.molecule.sequence.len();
    let segments = |start: usize, end: usize| [(start, end.min(n)), (0, end.saturating_sub(n))];
    let deleted_segments = segments(selected.start, selected.end);
    let mut affected_features = Vec::new();
    let mut unassessed_features = 0;
    for (index, feature) in input.molecule.features.iter().enumerate() {
        let Ok(interval) = feature_interval(&input.molecule, feature) else {
            unassessed_features += 1;
            continue;
        };
        let feature_segments = segments(interval.start, interval.end);
        let mut removed_bases = 0;
        for (a, b) in deleted_segments {
            for (c, d) in feature_segments {
                removed_bases += b.min(d).saturating_sub(a.max(c));
            }
        }
        let feature_bases = interval.end - interval.start;
        let insertion_offset = (selected.start % n + n - interval.start) % n;
        let inserted_inside =
            inserted_bases > 0 && insertion_offset > 0 && insertion_offset < feature_bases;
        if removed_bases > 0 || inserted_inside {
            affected_features.push(FeatureEffect {
                index,
                label: feature.label().to_owned(),
                kind: feature.kind.clone(),
                feature_bases,
                removed_bases,
                partly_removed: removed_bases > 0 && removed_bases < feature_bases,
                inserted_inside,
            });
        }
    }
    ResolvedEdit {
        source: input.id.clone(),
        revision: input.revision.clone(),
        start: selected.start,
        end: selected.end,
        removed_bases: selected.end - selected.start,
        inserted_bases,
        affected_features,
        unassessed_features,
    }
}
fn feature_interval(
    molecule: &Molecule,
    feature: &collagene_model::Feature,
) -> Result<Interval, Error> {
    if feature.needs_review {
        return Err(bad(
            "Review this feature's coordinates before using it as a cloning component.",
        ));
    }
    let mut node = &feature.location;
    let mut reverse = false;
    while let Location::Complement(inner) = node {
        reverse = !reverse;
        node = inner;
    }
    let mut stack = vec![node];
    let mut spans = Vec::new();
    while let Some(node) = stack.pop() {
        match node {
            Location::Range {
                start,
                end,
                before: false,
                after: false,
            } if start < end => spans.push((*start, *end)),
            Location::Join(parts) => stack.extend(parts.iter().rev()),
            _ => {
                return Err(bad(
                    "Use an exact contiguous feature or an explicit source range. Fuzzy, remote, ordered or internally reversed locations are not joined automatically.",
                ));
            }
        }
        if spans.len() > 32 {
            return Err(bad(
                "This feature has too many intervals for a simple cloning selection.",
            ));
        }
    }
    let (start, _) = *spans
        .first()
        .ok_or_else(|| bad("The feature has no exact source interval."))?;
    let n = molecule.sequence.len();
    let mut length = 0usize;
    let mut previous = start;
    for (first, last) in spans {
        if first != previous % n {
            return Err(bad(
                "This feature contains separated source intervals. Choose the intended genomic span explicitly instead of silently splicing it.",
            ));
        }
        length = length
            .checked_add(last - first)
            .filter(|length| *length <= n)
            .ok_or(Error::TooLarge)?;
        previous = last;
    }
    Ok(Interval {
        start,
        end: start.checked_add(length).ok_or(Error::TooLarge)?,
        reverse,
    })
}
#[derive(Clone)]
enum ResolvedPart {
    Source {
        source: usize,
        start: usize,
        end: usize,
        reverse: bool,
        request_parts: Vec<usize>,
        preparation: Option<Preparation>,
    },
    Literal(String),
}
impl ResolvedPart {
    fn length(&self) -> usize {
        match self {
            Self::Source { start, end, .. } => end - start,
            Self::Literal(bases) => bases.len(),
        }
    }
}
fn find_source(inputs: &[PlanInput], id: &str) -> Result<usize, Error> {
    inputs
        .iter()
        .position(|source| source.id == id)
        .ok_or_else(|| {
            bad(format!(
                "Source {id} is not in the explicitly supplied source roster."
            ))
        })
}
fn resolve_parts(inputs: &[PlanInput], parts: &[Part]) -> Result<Vec<ResolvedPart>, Error> {
    if parts.len() > MAX_PARTS {
        return Err(Error::TooLarge);
    }
    let mut out = Vec::new();
    let mut total = 0usize;
    for (index, part) in parts.iter().enumerate() {
        let part = match part {
            Part::Source {
                source,
                selection,
                reverse,
                preparation,
            } => {
                let source = find_source(inputs, source)?;
                let selected = selection.resolve(&inputs[source].molecule, false)?;
                ResolvedPart::Source {
                    source,
                    start: selected.start,
                    end: selected.end,
                    reverse: selected.reverse ^ *reverse,
                    request_parts: vec![index],
                    preparation: preparation.clone(),
                }
            }
            Part::Literal { sequence } => {
                if sequence.is_empty() || sequence.len() > MAX_LITERAL {
                    return Err(bad(
                        "Literal additions must contain 1–200 DNA bases. Supply an existing donor for larger inserts; synthesis is not selected automatically.",
                    ));
                }
                ResolvedPart::Literal(Sequence::dna(sequence)?.as_str().to_owned())
            }
        };
        total = total
            .checked_add(part.length())
            .filter(|total| *total <= MAX_BASES)
            .ok_or(Error::TooLarge)?;
        out.push(part);
    }
    Ok(out)
}
fn combine(
    left: &ResolvedPart,
    right: &ResolvedPart,
    inputs: &[PlanInput],
) -> Option<ResolvedPart> {
    match (left, right) {
        (ResolvedPart::Literal(left), ResolvedPart::Literal(right)) => {
            let length = left.len().checked_add(right.len())?;
            (length <= MAX_LITERAL).then(|| ResolvedPart::Literal(format!("{left}{right}")))
        }
        (
            ResolvedPart::Source {
                source: a,
                start: a_start,
                end: a_end,
                reverse: a_reverse,
                request_parts: a_parts,
                preparation: None,
            },
            ResolvedPart::Source {
                source: b,
                start: b_start,
                end: b_end,
                reverse: b_reverse,
                request_parts: b_parts,
                preparation: None,
            },
        ) if a == b && a_reverse == b_reverse => {
            let n = inputs[*a].molecule.sequence.len();
            let length = (a_end - a_start).checked_add(b_end - b_start)?;
            if length > n {
                return None;
            }
            let adjacent = if *a_reverse {
                *b_end % n == *a_start
            } else {
                *a_end % n == *b_start
            };
            if !adjacent {
                return None;
            }
            let start = if *a_reverse { *b_start } else { *a_start };
            let end = start.checked_add(length)?;
            if end > n && inputs[*a].molecule.topology != Topology::Circular {
                return None;
            }
            let mut request_parts = a_parts.clone();
            request_parts.extend(b_parts);
            Some(ResolvedPart::Source {
                source: *a,
                start,
                end,
                reverse: *a_reverse,
                request_parts,
                preparation: None,
            })
        }
        _ => None,
    }
}
fn coalesce(parts: Vec<ResolvedPart>, inputs: &[PlanInput], circular: bool) -> Vec<ResolvedPart> {
    let mut out = Vec::new();
    for part in parts {
        if let Some(joined) = out.last().and_then(|last| combine(last, &part, inputs)) {
            *out.last_mut().unwrap() = joined;
        } else {
            out.push(part);
        }
    }
    // A circular product has no privileged seam. Rotate adjacent terminal
    // source ranges into one preparation instead of duplicating a backbone PCR.
    if circular && out.len() > 1 {
        if let Some(joined) = combine(out.last().unwrap(), &out[0], inputs) {
            out.pop();
            out[0] = joined;
        }
    }
    out
}
fn capture(
    workflow: &mut Workflow,
    inputs: &[PlanInput],
    parts: &[ResolvedPart],
) -> Result<Vec<ResolvedContribution>, Error> {
    let mut contributions = Vec::new();
    let mut roots: BTreeMap<usize, String> = BTreeMap::new();
    let mut arrangement = Vec::new();
    for part in parts {
        match part {
            ResolvedPart::Source {
                source,
                start,
                end,
                reverse,
                request_parts,
                ..
            } => {
                let input = &inputs[*source];
                workflow
                    .capture(
                        &input.molecule,
                        String::new(),
                        String::new(),
                        Some((*start, *end)),
                        *reverse,
                    )
                    .map_err(bad)?;
                let component = workflow.components.last_mut().unwrap();
                if let Some(root) = roots.get(source) {
                    component.parent_input = Some(root.clone());
                } else {
                    roots.insert(*source, component.id.clone());
                }
                arrangement.push(Placement::Component {
                    component: component.id.clone(),
                    reverse: *reverse,
                });
                contributions.push(ResolvedContribution {
                    source: input.id.clone(),
                    revision: input.revision.clone(),
                    start: *start,
                    end: *end,
                    reverse: *reverse,
                    component_id: component.id.clone(),
                    request_parts: request_parts.clone(),
                });
            }
            ResolvedPart::Literal(bases) => arrangement.push(Placement::Spacer {
                bases: bases.clone(),
            }),
        }
    }
    workflow.builder.as_mut().unwrap().arrangement = arrangement;
    Ok(contributions)
}
fn apply_preparations(
    workflow: &mut Workflow,
    inputs: &[PlanInput],
    parts: &[ResolvedPart],
    contributions: &[ResolvedContribution],
) -> Result<(), Error> {
    use workflow::preparation::{
        ComponentPreparation, OrderedPrimer, Preparation as Native, PrimerPair,
    };
    let Some(BuilderMethod::Overlap(settings)) =
        workflow.builder.as_mut().and_then(|b| b.method.as_mut())
    else {
        return Ok(());
    };
    let mut source_index = 0;
    for part in parts {
        let ResolvedPart::Source {
            source,
            preparation,
            ..
        } = part
        else {
            continue;
        };
        let contribution = &contributions[source_index];
        source_index += 1;
        let Some(preparation) = preparation else {
            continue;
        };
        let native = match preparation {
            Preparation::SavedPrimers { forward, reverse } => {
                let molecule = &inputs[*source].molecule;
                let f = crate::cloning::pcr::reuse::resolve(molecule, *forward)?;
                let r = crate::cloning::pcr::reuse::resolve(molecule, *reverse)?;
                for resolved in [&f, &r] {
                    let stored_ordered = molecule.features[resolved.feature_index]
                        .qualifiers
                        .iter()
                        .any(|(key, value)| {
                            key.eq_ignore_ascii_case("oligo_sequence")
                                && value.as_ref().is_some_and(|s| !s.is_empty())
                        });
                    if matches!(
                        resolved.sequence_origin,
                        crate::cloning::pcr::reuse::SequenceOrigin::CurrentLocation
                    ) && !stored_ordered
                    {
                        return Err(bad(
                            "This annotation contains only a primer binding site. Store the existing oligo sequence before choosing saved-primer reuse.",
                        ));
                    }
                }
                Native::Pcr {
                    tail: None,
                    phosphorylate: false,
                    primers: Some(PrimerPair {
                        forward: OrderedPrimer::from_primer(&f.primer).map_err(bad)?,
                        reverse: OrderedPrimer::from_primer(&r.primer).map_err(bad)?,
                    }),
                }
            }
            Preparation::Digest {
                enzymes,
                fragment_index,
            } => {
                if enzymes.is_empty() || enzymes.len() > 2 || *fragment_index >= 10_000 {
                    return Err(bad(
                        "Choose one or two exact digest enzyme IDs and an existing native fragment index.",
                    ));
                }
                for enzyme in enzymes {
                    token(enzyme, 96)?;
                }
                Native::Digest {
                    generation: None,
                    enzymes: enzymes.clone(),
                    fragment_index: *fragment_index,
                    conditions: None,
                    pcr: None,
                    product_flanks: None,
                    repair: None,
                    tail: None,
                    end_treatment: None,
                }
            }
        };
        native.validate().map_err(bad)?;
        settings
            .preparations
            .retain(|entry| entry.component != contribution.component_id);
        settings.preparations.push(ComponentPreparation {
            component: contribution.component_id.clone(),
            preparation: native,
        });
    }
    Ok(())
}
fn use_inverse(
    parts: &[ResolvedPart],
    circular: bool,
    method: &Method,
    inputs: &[PlanInput],
) -> Option<(usize, usize, usize, String)> {
    if !matches!(method, Method::Auto) || !circular {
        return None;
    }
    // One retained forward arc plus optional short primer-added bases is the
    // existing inverse-PCR builder, even when submitted as two coordinate rows.
    let [
        ResolvedPart::Source {
            source,
            start,
            end,
            reverse: false,
            preparation: None,
            ..
        },
        rest @ ..,
    ] = parts
    else {
        return None;
    };
    if inputs[*source].molecule.topology != Topology::Circular {
        return None;
    }
    let mut inserted = String::new();
    for part in rest {
        let ResolvedPart::Literal(bases) = part else {
            return None;
        };
        inserted.push_str(bases);
    }
    if inserted.len() > MAX_LITERAL || inserted.bytes().any(|base| !b"ACGT".contains(&base)) {
        return None;
    }
    let n = inputs[*source].molecule.sequence.len();
    let edit_start = *end % n;
    let edit_end = edit_start + n - (end - start);
    Some((*source, edit_start, edit_end, inserted))
}
fn validate_sources(inputs: &[PlanInput], request: &Request) -> Result<(), Error> {
    token(&request.name, 128)?;
    if inputs.is_empty() || inputs.len() > MAX_SOURCES {
        return Err(bad("Supply 1–8 explicitly selected source documents."));
    }
    collagene_model::bounds::model_preflight(
        &inputs
            .iter()
            .map(|source| &source.molecule)
            .collect::<Vec<_>>(),
    )?;
    crate::encoding::bounded_json::preflight(request, 64 << 10)?;
    let mut ids = BTreeSet::new();
    let mut total = 0usize;
    for source in inputs {
        token(&source.id, 128)?;
        if !ids.insert(&source.id) {
            return Err(bad(
                "Each source alias must identify exactly one immutable document.",
            ));
        }
        source.molecule.validate()?;
        if source.molecule.sequence.alphabet() != Alphabet::Dna {
            return Err(bad("Cloning sources must be DNA documents."));
        }
        total = total
            .checked_add(source.molecule.sequence.len())
            .filter(|n| *n <= MAX_BASES)
            .ok_or(Error::TooLarge)?;
        if source.revision.len() != 64 || source.revision != source.molecule.revision() {
            return Err(bad(format!(
                "Source {} changed revision. Refresh the explicitly selected source roster.",
                source.id
            )));
        }
    }
    Ok(())
}

/// Draft one sensible conventional preparation, then use the current native
/// compiler/verifier. An unresolved assessment stays unresolved with its reason.
#[cfg(not(target_arch = "wasm32"))]
pub fn plan(inputs: &[PlanInput], request: &Request) -> Result<Report, Error> {
    validate_sources(inputs, request)?;
    let mut edit = None;
    let (parts, circular) = match &request.product {
        Product::Assemble { parts, circular } => (resolve_parts(inputs, parts)?, *circular),
        Product::Edit {
            backbone,
            region,
            insert,
        } => {
            let source = find_source(inputs, backbone)?;
            let molecule = &inputs[source].molecule;
            if molecule.topology != Topology::Circular {
                return Err(bad(
                    "Backbone edits currently require a complete circular source. Use ordered contributions for a linear construct.",
                ));
            }
            let selected = region.resolve(molecule, true)?;
            let n = molecule.sequence.len();
            let deleted = selected.end - selected.start;
            if deleted >= n {
                return Err(bad(
                    "Retain part of the backbone; replacing the complete source is an ordered assembly.",
                ));
            }
            let start = selected.end % n;
            let mut parts = vec![ResolvedPart::Source {
                source,
                start,
                end: start + n - deleted,
                reverse: false,
                request_parts: vec![],
                preparation: None,
            }];
            let inserted = resolve_parts(inputs, insert)?;
            let inserted_bases = inserted.iter().map(ResolvedPart::length).sum();
            edit = Some(edit_summary(&inputs[source], &selected, inserted_bases));
            parts.extend(inserted);
            (parts, true)
        }
    };
    if parts.is_empty() || parts.len() > MAX_PARTS {
        return Err(bad("Arrange 1–32 desired contributions."));
    }
    let parts = coalesce(parts, inputs, circular);
    let target_bases = parts.iter().try_fold(0usize, |sum, part| {
        sum.checked_add(part.length())
            .filter(|n| *n <= MAX_BASES)
            .ok_or(Error::TooLarge)
    })?;
    if target_bases == 0 {
        return Err(bad("The intended construct must contain DNA."));
    }
    let mut workflow = Workflow::new(request.name.clone());
    workflow.builder.as_mut().unwrap().circular = circular;
    let (method, contributions) = if let Some((source, edit_start, edit_end, inserted)) =
        use_inverse(&parts, circular, &request.method, inputs)
    {
        if edit_start == edit_end && inserted.is_empty() {
            return Err(bad(
                "This is already the complete source vector; no cloning steps are required.",
            ));
        }
        let n = inputs[source].molecule.sequence.len();
        let full = vec![ResolvedPart::Source {
            source,
            start: 0,
            end: n,
            reverse: false,
            preparation: None,
            request_parts: parts
                .iter()
                .flat_map(|part| match part {
                    ResolvedPart::Source { request_parts, .. } => request_parts.clone(),
                    _ => vec![],
                })
                .collect(),
        }];
        let mut contributions = capture(&mut workflow, inputs, &full)?;
        if let ResolvedPart::Source { start, end, .. } = &parts[0] {
            contributions[0].start = *start;
            contributions[0].end = *end;
        }
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Mutagenesis(
            workflow::mutagenesis::Settings {
                component: workflow.components[0].id.clone(),
                options: InversePcrOptions {
                    edit_start,
                    edit_end,
                    reverse_tail_bases: inserted.len() / 2,
                    inserted,
                    ..Default::default()
                },
            },
        ));
        (ChosenMethod::InversePcr, contributions)
    } else {
        let contributions = capture(&mut workflow, inputs, &parts)?;
        if contributions.is_empty() {
            return Err(bad(
                "Provide an existing DNA source; a literal-only synthesis order is not a cloning workflow.",
            ));
        }
        let (chosen, overlap) = match request.method {
            Method::Auto | Method::HiFi => (ChosenMethod::HiFi, OverlapMethod::HiFi),
            Method::Gibson => (ChosenMethod::Gibson, OverlapMethod::Gibson),
            Method::InFusion => (ChosenMethod::InFusion, OverlapMethod::InFusion),
        };
        workflow.builder.as_mut().unwrap().method = Some(BuilderMethod::Overlap(
            workflow::overlap::Settings::new(overlap, 20),
        ));
        workflow.ensure_preparations();
        apply_preparations(&mut workflow, inputs, &parts, &contributions)?;
        (chosen, contributions)
    };
    // This target is independent of every generated primer and physical product.
    let target = workflow.target().map_err(bad)?;
    let used = contributions
        .iter()
        .map(|part| part.source.as_str())
        .collect::<BTreeSet<_>>();
    let used_sources = inputs
        .iter()
        .filter(|source| used.contains(source.id.as_str()))
        .map(|source| SourceIdentity {
            id: source.id.clone(),
            revision: source.revision.clone(),
            name: source.molecule.name.clone(),
        })
        .collect();
    let (resolved, evaluation) = workflow::resolve_for_protocol(workflow)?;
    if resolved.workflow.target().map_err(bad)?.revision() != target.revision() {
        return Err(bad(
            "The independently declared target changed during workflow compilation.",
        ));
    }
    let report = Report {
        method,
        edit,
        used_sources,
        contributions,
        target,
        resolved,
        verification: evaluation.map(|value| value.report),
    };
    crate::encoding::bounded_json::preflight(&report, 32 << 20)?;
    Ok(report)
}
