//! Documentary native-source export through the existing typed SBOL graph.
//! No chemistry runs here; no saved native event is automatically physical stock.
use crate::{
    cloning::assembly::{intent::Selector, recipe::Preparation},
    documents::workspace::Workspace,
    material::lineage::{self, EventBinding},
    planning::combinatorial::{self, Choice, Design, SelectedMatrix},
};
use collagene_design_exchange::{
    self as exchange, Alphabet, CIRCULAR, Component, Constraint, DNA, FeatureKind, FeatureRecord,
    INLINE, Identified, Issue, Kind, LINEAR, LocationKind, LocationRecord, NUCLEIC_ENCODING,
    Object, REVERSE, SBOL, SequenceRecord, Topology, workflow,
};
use collagene_model::{Error, Sequence};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

const DOMAIN: &str = "collagene-sbol-native-source-export-1";
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Ids {
    pub namespace: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct PhysicalImplementationClaim {
    pub event: EventBinding,
    /// An explicit user's documentary statement, never inferred from simulation.
    pub statement: String,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NativeExport {
    pub context_revision: String,
    pub report_revision: String,
    #[serde(
        serialize_with = "collagene_model::decode::serialize_bytes",
        deserialize_with = "collagene_model::decode::bounded_bytes::<_,16777216>"
    )]
    pub bytes: Vec<u8>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Issue,1000>")]
    pub issues: Vec<Issue>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,EventBinding,256>")]
    pub source_events: Vec<EventBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,String,256>")]
    pub derivations: Vec<String>,
}
fn failure(error: exchange::Error) -> Error {
    match error {
        exchange::Error::Limit => Error::TooLarge,
        exchange::Error::Native(error) => error,
        exchange::Error::Json(message) => Error::Format(format!("SBOL export: {message}")),
        exchange::Error::Invalid(message) => Error::Format(format!("SBOL export: {message}")),
        exchange::Error::Projection(message) => {
            Error::Unsupported(format!("SBOL export: {message}"))
        }
    }
}
fn unsupported(message: &str) -> Error {
    Error::Unsupported(format!("SBOL native source export: {message}"))
}
fn hash(value: &impl Serialize) -> Result<String, Error> {
    crate::encoding::bounded_json::hash(value)
}
impl Ids {
    fn validate(&self) -> Result<(), Error> {
        if self.namespace.len() > 1024
            || !self.namespace.ends_with('/')
            || !(self.namespace.starts_with("https://") || self.namespace.starts_with("http://"))
            || self
                .namespace
                .chars()
                .any(|c| c.is_whitespace() || c.is_control())
        {
            return Err(unsupported(
                "explicit bounded HTTP(S) namespace ending in / is required",
            ));
        }
        Ok(())
    }
}
impl NativeExport {
    fn revision(&self) -> Result<String, Error> {
        hash(&(
            DOMAIN,
            &self.context_revision,
            blake3::hash(&self.bytes).to_hex().to_string(),
            &self.issues,
            &self.source_events,
            &self.derivations,
        ))
    }
    pub fn validate_receipt(&self, context: &str) -> Result<(), Error> {
        if self.context_revision != context
            || context.len() != 64
            || !context
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
            || self.bytes.len() > exchange::MAX_BYTES
            || self.derivations.len() > combinatorial::MAX_SELECTED
            || self.source_events.len() > combinatorial::MAX_CHOICES
            || self.issues.len() > 1000
        {
            return Err(unsupported("source export context or size changed"));
        }
        if self.report_revision != self.revision()? {
            return Err(unsupported("export body or documentary binding changed"));
        }
        let events = self
            .source_events
            .iter()
            .map(|event| (&event.document_id, &event.event_id, &event.revision))
            .collect::<std::collections::BTreeSet<_>>();
        if events.len() != self.source_events.len()
            || self.issues.iter().any(|issue| {
                issue.subject.len() > 2048
                    || issue.code.is_empty()
                    || issue.code.len() > 96
                    || issue.message.len() > 4096
            })
        {
            return Err(unsupported(
                "invalid documentary source roster or issue bounds",
            ));
        }
        Ok(())
    }
    #[cfg(not(target_arch = "wasm32"))]
    pub fn validate_binding(&self, context: &str) -> Result<(), Error> {
        self.validate_receipt(context)?;
        let doc = exchange::import(&self.bytes).map_err(failure)?;
        let declared = self
            .derivations
            .iter()
            .collect::<std::collections::BTreeSet<_>>();
        let actual = doc
            .objects()
            .iter()
            .filter_map(|(id, object)| {
                if matches!(object.kind, Kind::CombinatorialDerivation(_)) {
                    Some(id)
                } else {
                    None
                }
            })
            .collect::<std::collections::BTreeSet<_>>();
        if declared.len() != self.derivations.len() || declared != actual {
            return Err(unsupported("exported derivation roster changed"));
        }
        Ok(())
    }
}
fn admission(workspace: &Workspace, design: &Design, ids: &Ids) -> Result<(), Error> {
    ids.validate()?;
    workspace.validate_receipt()?;
    design.validate()?;
    if !design.material_bindings.is_empty() {
        return Err(unsupported(
            "saved physical material domains need explicit supported structural projection; no origin replay occurs in export",
        ));
    }
    Ok(())
}
pub fn design_revision(workspace: &Workspace, design: &Design, ids: &Ids) -> Result<String, Error> {
    admission(workspace, design, ids)?;
    hash(&(
        DOMAIN,
        lineage::workspace_receipt_fingerprint(workspace)?,
        design,
        ids,
    ))
}
pub fn selected_revision(
    workspace: &Workspace,
    matrix: &SelectedMatrix,
    ids: &Ids,
) -> Result<String, Error> {
    admission(workspace, &matrix.design, ids)?;
    matrix.validate()?;
    for construct in &matrix.constructs {
        if let combinatorial::TargetDeclaration::Existing(event) = &construct.target {
            combinatorial::resolve_event(workspace, event)?;
        }
    }
    hash(&(
        DOMAIN,
        "selected",
        lineage::workspace_receipt_fingerprint(workspace)?,
        matrix,
        ids,
    ))
}
#[cfg(not(target_arch = "wasm32"))]
struct Builder<'a> {
    namespace: &'a str,
    scope: String,
    workspace: &'a Workspace,
    objects: Vec<Object>,
    events: BTreeMap<String, EventBinding>,
    sources: BTreeMap<String, (String, String)>,
    bases: usize,
    issues: Vec<Issue>,
    derivations: Vec<String>,
    activity: String,
}
#[cfg(not(target_arch = "wasm32"))]
impl<'a> Builder<'a> {
    fn new(workspace: &'a Workspace, ids: &'a Ids, context: &str) -> Result<Self, Error> {
        let mut this = Self {
            namespace: &ids.namespace,
            scope: format!("{}design/{context}/", ids.namespace),
            workspace,
            objects: vec![],
            events: BTreeMap::new(),
            sources: BTreeMap::new(),
            bases: 0,
            issues: vec![],
            derivations: vec![],
            activity: format!("{}export/{context}", ids.namespace),
        };
        this.push(
            this.activity.clone(),
            "Activity",
            Kind::Activity(workflow::Activity {
                used: vec![],
                associations: vec![],
                usages: vec![],
                informed_by: vec![],
            }),
            workflow::PROV,
            None,
        )?;
        Ok(this)
    }
    fn push(
        &mut self,
        id: String,
        class: &str,
        kind: Kind,
        prefix: &str,
        name: Option<String>,
    ) -> Result<(), Error> {
        if self.objects.len() >= exchange::MAX_OBJECTS {
            return Err(Error::TooLarge);
        }
        self.objects.push(Object {
            identity: Identified {
                iri: id,
                name,
                display_id: None,
                description: None,
            },
            classes: vec![format!("{prefix}{class}")],
            kind,
            provenance: workflow::Provenance::default(),
            retained_properties: BTreeMap::new(),
        });
        Ok(())
    }
    fn charge_bases(&mut self, n: usize) -> Result<(), Error> {
        self.bases = self
            .bases
            .checked_add(n)
            .filter(|v| *v <= exchange::MAX_SEQUENCE_BASES)
            .ok_or(Error::TooLarge)?;
        Ok(())
    }
    fn sequence(&mut self, id: String, sequence: &str) -> Result<(), Error> {
        self.push(
            id,
            "Sequence",
            Kind::Sequence(SequenceRecord {
                elements: Some(sequence.into()),
                encoding: Some(NUCLEIC_ENCODING.into()),
                namespace: self.namespace.into(),
            }),
            SBOL,
            None,
        )
    }
    fn component(
        &mut self,
        id: String,
        name: String,
        sequences: Vec<String>,
        features: Vec<String>,
        constraints: Vec<String>,
        circular: bool,
    ) -> Result<(), Error> {
        self.push(
            id,
            "Component",
            Kind::Component(Component {
                types: vec![
                    DNA.into(),
                    if circular {
                        CIRCULAR.into()
                    } else {
                        LINEAR.into()
                    },
                ],
                roles: vec![],
                sequences,
                features,
                constraints,
                namespace: self.namespace.into(),
            }),
            SBOL,
            Some(name),
        )
    }
    fn event(&mut self, event: &EventBinding) -> Result<(String, String), Error> {
        let key = hash(event)?;
        if let Some(ids) = self.sources.get(&key) {
            return Ok(ids.clone());
        }
        let source = combinatorial::resolve_event(self.workspace, event)?;
        collagene_model::bounds::model_preflight(&[source])?;
        crate::formats::fidelity::reference_export_guard(source)?;
        if source.sequence.alphabet() != Alphabet::Dna {
            return Err(unsupported("DNA source choices are required"));
        }
        self.charge_bases(source.sequence.len())?;
        // Source sizing happens before any source DNA/metadata clone.
        exchange::graph::preflight(&source).map_err(failure)?;
        let entity = format!("{}event/{key}", self.namespace);
        let component = format!("{entity}/component");
        let sequence = format!("{entity}/sequence");
        self.push(entity.clone(), "Entity", Kind::Entity, workflow::PROV, None)?;
        let node = self.objects.last_mut().unwrap();
        for (key, value) in [
            ("documentId", &event.document_id),
            ("eventId", &event.event_id),
            ("revision", &event.revision),
        ] {
            node.retained_properties.insert(
                format!("urn:collagene:sbol-export:{key}"),
                serde_json::json!([{"@value":value}]),
            );
        }
        self.sequence(sequence.clone(), source.sequence.as_str())?;
        self.component(
            component.clone(),
            source.name.clone(),
            vec![sequence.clone()],
            vec![],
            vec![],
            source.topology == Topology::Circular,
        )?;
        self.objects
            .last_mut()
            .unwrap()
            .provenance
            .derived_from
            .push(entity.clone());
        let Kind::Activity(activity) = &mut self.objects[0].kind else {
            unreachable!()
        };
        activity.used.push(entity);
        if !source.features.is_empty()
            || !source.metadata.is_empty()
            || source.original_genbank.is_some()
        {
            self.issues.push(Issue{subject:component.clone(),code:"native-source-fields-not-exported".into(),message:"Source annotations, native metadata and retained files remain native; the exact event and selected reference sequence are exported.".into()});
        }
        self.events.insert(key.clone(), event.clone());
        self.sources
            .insert(key, (component.clone(), sequence.clone()));
        Ok((component, sequence))
    }
    fn choice(&mut self, bin: usize, index: usize, choice: &Choice) -> Result<String, Error> {
        if !matches!(choice.preparation, None | Some(Preparation::WholeLinear))
            || choice.treatment.is_some()
            || choice.generation.is_some()
            || choice.anneal_bottom.is_some()
        {
            return Err(unsupported(
                "preparation, treatment, generation or paired-oligo choice cannot be silently converted to a source-only derivation",
            ));
        }
        let Selector::ReferenceRange {
            start,
            end,
            reverse,
        } = choice.selector
        else {
            return Err(unsupported(
                "material-strand choices require native strand projection; export does not hydrate it",
            ));
        };
        let source = combinatorial::resolve_event(self.workspace, &choice.source)?;
        let n = source.sequence.len();
        if matches!(choice.preparation, Some(Preparation::WholeLinear))
            && (source.topology != Topology::Linear || start != 0 || end != n)
        {
            return Err(unsupported(
                "WholeLinear equivalence requires the exact entire linear original reference",
            ));
        }
        let length = end
            .checked_sub(start)
            .filter(|v| *v > 0 && *v <= n)
            .ok_or_else(|| unsupported("invalid selected source interval"))?;
        if start >= n || (end > n && source.topology != Topology::Circular) {
            return Err(unsupported("source interval exceeds actual reference axis"));
        }
        self.charge_bases(length)?;
        let (parent, sequence) = self.event(&choice.source)?;
        let id = format!("{}choice/{bin}/{index}", self.scope);
        let selected_sequence = format!("{id}/sequence");
        let feature = format!("{id}/source");
        // The selector is the declared contribution orientation; physical row orientation
        // is a distinct native field, not a second sequence transformation.
        let reverse = reverse;
        let bases = source.sequence.as_str();
        let selected = if end <= n {
            bases[start..end].to_owned()
        } else {
            format!("{}{}", &bases[start..], &bases[..end - n])
        };
        let selected = if reverse {
            Sequence::dna(&selected)?
                .reverse_complement()?
                .as_str()
                .to_owned()
        } else {
            selected
        };
        self.sequence(selected_sequence.clone(), &selected)?;
        let mut locations = vec![];
        for (order, (a, b)) in [(start, end.min(n)), (0, end.saturating_sub(n))]
            .into_iter()
            .filter(|(a, b)| a < b)
            .enumerate()
        {
            let location = format!("{feature}/source-location/{order}");
            self.push(
                location.clone(),
                "Range",
                Kind::Location(LocationRecord {
                    kind: LocationKind::Range {
                        start: a + 1,
                        end: b,
                    },
                    sequence: sequence.clone(),
                    orientation: Some(INLINE.into()),
                    order: Some(order as i64 + 1),
                }),
                SBOL,
                None,
            )?;
            locations.push(location);
        }
        let target = format!("{feature}/location");
        self.push(
            target.clone(),
            "Range",
            Kind::Location(LocationRecord {
                kind: LocationKind::Range {
                    start: 1,
                    end: length,
                },
                sequence: selected_sequence.clone(),
                orientation: Some(if reverse {
                    REVERSE.into()
                } else {
                    INLINE.into()
                }),
                order: None,
            }),
            SBOL,
            None,
        )?;
        self.push(
            feature.clone(),
            "SubComponent",
            Kind::Feature(FeatureRecord {
                kind: FeatureKind::SubComponent {
                    instance_of: parent,
                    source_locations: locations,
                    role_integration: None,
                },
                roles: vec![],
                orientation: None,
                locations: vec![target],
            }),
            SBOL,
            None,
        )?;
        self.component(
            id.clone(),
            choice.label.clone(),
            vec![selected_sequence],
            vec![feature],
            vec![],
            length == n && source.topology == Topology::Circular,
        )?;
        Ok(id)
    }
    fn finish(mut self, context: String) -> Result<NativeExport, Error> {
        self.issues.push(Issue {
            subject: self.activity.clone(),
            code: "documentary-source-design-only".into(),
            message: "This export records authored source choices and software export provenance. Assembly method, physical preparation orientation, independent targets, native standard obligations and physical eligibility remain native; no assembly, experiment, success or stock verification is asserted.".into(),
        });
        let policy = format!("{}policy", self.scope);
        let agent = format!("{}software", self.scope);
        let association = format!("{}association", self.scope);
        self.push(
            policy.clone(),
            "Plan",
            Kind::Plan,
            workflow::PROV,
            Some("Documentary source-export policy and limitations".into()),
        )?;
        self.objects.last_mut().unwrap().retained_properties.insert(
            "urn:collagene:sbol-export:contextRevision".into(),
            serde_json::json!([{"@value":context}]),
        );
        self.objects.last_mut().unwrap().identity.description = Some(format!(
            "Native export context: {context}. This is a software export policy, not a native executable plan.\n{}",
            self.issues
                .iter()
                .map(|i| format!("{} [{}]: {}", i.code, i.subject, i.message))
                .collect::<Vec<_>>()
                .join("\n")
        ));
        self.push(
            agent.clone(),
            "Agent",
            Kind::Agent,
            workflow::PROV,
            Some("Collagene native SBOL source-design exporter".into()),
        )?;
        self.push(
            association.clone(),
            "Association",
            Kind::Association(workflow::Association {
                agent,
                plan: Some(policy),
                roles: vec![],
            }),
            workflow::PROV,
            None,
        )?;
        let Kind::Activity(activity) = &mut self.objects[0].kind else {
            unreachable!()
        };
        activity.associations.push(association);
        for object in &mut self.objects {
            if matches!(object.kind, Kind::CombinatorialDerivation(_)) {
                object.provenance.generated_by.push(self.activity.clone());
            }
        }
        let export = exchange::graph::export(&self.objects).map_err(failure)?;
        self.issues.extend(export.issues);
        let mut result = NativeExport {
            context_revision: context,
            report_revision: String::new(),
            bytes: export.bytes,
            issues: self.issues,
            source_events: self.events.into_values().collect(),
            derivations: self.derivations,
        };
        result.report_revision = result.revision()?;
        Ok(result)
    }
}
#[cfg(not(target_arch = "wasm32"))]
fn template(
    builder: &mut Builder<'_>,
    design: &Design,
    template_id: String,
    circular: bool,
    choices: &[Vec<String>],
) -> Result<Vec<String>, Error> {
    let id = template_id;
    let mut features = vec![];
    let mut constraints = vec![];
    for (i, bin) in design.bins.iter().enumerate() {
        let instance = choices[i]
            .first()
            .ok_or_else(|| unsupported("an empty bin cannot form a derivation"))?;
        let feature = format!("{id}/feature/{i}");
        builder.push(
            feature.clone(),
            "SubComponent",
            Kind::Feature(FeatureRecord {
                kind: FeatureKind::SubComponent {
                    instance_of: instance.clone(),
                    source_locations: vec![],
                    role_integration: None,
                },
                roles: vec![],
                orientation: Some(INLINE.into()),
                locations: vec![],
            }),
            SBOL,
            Some(bin.label.clone()),
        )?;
        features.push(feature);
        if i > 0 {
            let constraint = format!("{id}/constraint/{i}");
            builder.push(
                constraint.clone(),
                "Constraint",
                Kind::Constraint(Constraint {
                    subject: features[i - 1].clone(),
                    object: features[i].clone(),
                    restriction: format!("{SBOL}precedes"),
                }),
                SBOL,
                None,
            )?;
            constraints.push(constraint);
        }
    }
    builder.component(
        id,
        design.name.clone(),
        vec![],
        features.clone(),
        constraints,
        circular,
    )?;
    Ok(features)
}
#[cfg(not(target_arch = "wasm32"))]
fn derivation(
    builder: &mut Builder<'_>,
    id: String,
    name: String,
    template_id: &str,
    features: &[String],
    choices: &[Vec<String>],
) -> Result<(), Error> {
    let mut variables = vec![];
    for (i, (feature, variants)) in features.iter().zip(choices).enumerate() {
        let variable = format!("{id}/variable/{i}");
        builder.push(
            variable.clone(),
            "VariableFeature",
            Kind::VariableFeature(workflow::VariableFeature {
                variable: feature.clone(),
                cardinality: workflow::Cardinality::One,
                variants: variants.clone(),
                variant_collections: vec![],
                variant_derivations: vec![],
            }),
            SBOL,
            None,
        )?;
        variables.push(variable);
    }
    builder.push(
        id.clone(),
        "CombinatorialDerivation",
        Kind::CombinatorialDerivation(workflow::CombinatorialDerivation {
            namespace: builder.namespace.into(),
            template: template_id.into(),
            variables,
            strategy: Some(workflow::Strategy::Enumerate),
        }),
        SBOL,
        Some(name),
    )?;
    builder.derivations.push(id);
    Ok(())
}
/// Export the actual Cartesian source-choice domain; not selected construct recipes.
#[cfg(not(target_arch = "wasm32"))]
pub fn export_design(
    workspace: &Workspace,
    design: &Design,
    ids: &Ids,
) -> Result<NativeExport, Error> {
    workspace.validate()?;
    let context = design_revision(workspace, design, ids)?;
    let mut builder = Builder::new(workspace, ids, &context)?;
    let choices = design
        .bins
        .iter()
        .enumerate()
        .map(|(i, bin)| {
            bin.choices
                .iter()
                .enumerate()
                .map(|(j, c)| builder.choice(i, j, c))
                .collect()
        })
        .collect::<Result<Vec<Vec<_>>, Error>>()?;
    let template_id = format!("{}template", builder.scope);
    let features = template(
        &mut builder,
        design,
        template_id.clone(),
        design.circular,
        &choices,
    )?;
    let id = format!("{}derivation", builder.scope);
    derivation(
        &mut builder,
        id,
        design.name.clone(),
        &template_id,
        &features,
        &choices,
    )?;
    builder.finish(context)
}
/// Explicit authored tuples stay separate singleton derivations. There is no
/// implicit Cartesian closure over this selected, potentially correlated set.
#[cfg(not(target_arch = "wasm32"))]
pub fn export_selected(
    workspace: &Workspace,
    matrix: &SelectedMatrix,
    ids: &Ids,
) -> Result<NativeExport, Error> {
    workspace.validate()?;
    let context = selected_revision(workspace, matrix, ids)?;
    let mut builder = Builder::new(workspace, ids, &context)?;
    let mut selected = BTreeMap::<(usize, String), String>::new();
    let mut variants = vec![0usize; matrix.design.bins.len()];
    for (row_index, construct) in matrix.constructs.iter().enumerate() {
        let mut tuple = vec![];
        for (i, bin) in matrix.design.bins.iter().enumerate() {
            let selection = construct
                .choices
                .iter()
                .find(|c| c.bin_id == bin.id)
                .ok_or_else(|| unsupported("incomplete authored tuple"))?;
            let choice = bin
                .choices
                .iter()
                .find(|c| c.id == selection.choice_id)
                .ok_or_else(|| unsupported("selected choice missing"))?;
            let modification = combinatorial::preparation_override(construct, &bin.id);
            let preparation = modification
                .map(|p| p.preparation.as_ref())
                .unwrap_or(choice.preparation.as_ref());
            let treatment = modification
                .map(|p| p.treatment)
                .unwrap_or(choice.treatment);
            let generation = modification
                .map(|p| p.generation.as_ref())
                .unwrap_or(choice.generation.as_ref());
            if !matches!(preparation, None | Some(Preparation::WholeLinear))
                || treatment.is_some()
                || generation.is_some()
                || choice.anneal_bottom.is_some()
            {
                return Err(unsupported(
                    "selected construct contains a real preparation, treatment, generation or paired-source change not representable by source-only SBOL",
                ));
            }
            // Clone only the bounded reference-only source declaration after the
            // effective borrowed preparation has passed the explicit whitelist.
            let effective = Choice {
                id: choice.id.clone(),
                label: choice.label.clone(),
                source: choice.source.clone(),
                anneal_bottom: None,
                selector: choice.selector.clone(),
                preparation_reverse: modification
                    .map(|p| p.preparation_reverse)
                    .unwrap_or(choice.preparation_reverse),
                preparation: preparation.cloned(),
                treatment: None,
                generation: None,
            };
            let key = (i, hash(&effective)?);
            let id = if let Some(id) = selected.get(&key) {
                id.clone()
            } else {
                let id = builder.choice(i, variants[i], &effective)?;
                variants[i] += 1;
                selected.insert(key, id.clone());
                id
            };
            tuple.push(vec![id]);
        }
        let (_, circular) = combinatorial::effective(&matrix.design, construct);
        let template_id = format!("{}template/{row_index}", builder.scope);
        let features = template(
            &mut builder,
            &matrix.design,
            template_id.clone(),
            circular,
            &tuple,
        )?;
        let id = format!("{}derivation/{row_index}", builder.scope);
        derivation(
            &mut builder,
            id,
            construct.name.clone(),
            &template_id,
            &features,
            &tuple,
        )?;
    }
    builder.finish(context)
}
pub fn implementation_revision(
    workspace: &Workspace,
    claim: &PhysicalImplementationClaim,
    ids: &Ids,
) -> Result<String, Error> {
    ids.validate()?;
    workspace.validate_receipt()?;
    if claim.statement.trim().is_empty()
        || claim.statement.len() > 4096
        || claim.statement.chars().any(char::is_control)
    {
        return Err(unsupported(
            "explicit bounded physical implementation statement is required",
        ));
    }
    combinatorial::resolve_event(workspace, &claim.event)?;
    hash(&(
        DOMAIN,
        "implementation",
        lineage::workspace_receipt_fingerprint(workspace)?,
        claim,
        ids,
    ))
}
/// Explicit physical claim only. The caller's statement remains documentary;
/// native retention or computational verification does not prove fabrication.
#[cfg(not(target_arch = "wasm32"))]
pub fn export_implementation(
    workspace: &Workspace,
    claim: &PhysicalImplementationClaim,
    ids: &Ids,
) -> Result<NativeExport, Error> {
    workspace.validate()?;
    let context = implementation_revision(workspace, claim, ids)?;
    let mut builder = Builder::new(workspace, ids, &context)?;
    let (component, _) = builder.event(&claim.event)?;
    let id = format!("{}implementation", builder.scope);
    builder.push(
        id,
        "Implementation",
        Kind::Implementation(workflow::Implementation {
            namespace: ids.namespace.clone(),
            built: Some(component),
        }),
        SBOL,
        None,
    )?;
    builder.objects.last_mut().unwrap().identity.description = Some(format!(
        "Explicit unverified physical-material declaration: {}",
        claim.statement
    ));
    builder.finish(context)
}

#[cfg(test)]
mod tests;
