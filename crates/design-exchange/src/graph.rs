//! Export the one current typed exchange graph, without executing its derivations.
use crate::workflow::{Cardinality, PROV, Strategy};
use crate::*;
use serde::Serialize;
use std::collections::BTreeSet;
use std::io::Write;

struct Count(usize);
impl Write for Count {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0 = self
            .0
            .checked_add(bytes.len())
            .filter(|v| *v <= MAX_BYTES)
            .ok_or_else(|| std::io::Error::other("SBOL graph input bound"))?;
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
/// Borrowed aggregate admission before cloning node strings or retained values.
pub fn preflight(value: &impl Serialize) -> Result<()> {
    serde_json::to_writer(Count(0), value).map_err(|_| Error::Limit)
}
fn refs(
    node: &mut serde_json::Map<String, Value>,
    prefix: &str,
    name: &str,
    values: impl IntoIterator<Item = String>,
) {
    let values = values
        .into_iter()
        .map(|id| serde_json::json!({"@id":id}))
        .collect::<Vec<_>>();
    if !values.is_empty() {
        node.insert(format!("{prefix}{name}"), Value::Array(values));
    }
}
fn literal(node: &mut serde_json::Map<String, Value>, name: &str, value: impl Serialize) {
    node.insert(
        format!("{SBOL}{name}"),
        serde_json::json!([{"@value":value}]),
    );
}
fn encode(object: &Object) -> Result<Value> {
    let mut node = serde_json::Map::new();
    node.insert("@id".into(), Value::String(object.identity.iri.clone()));
    node.insert("@type".into(), serde_json::json!(object.classes));
    for (key, value) in [
        ("name", &object.identity.name),
        ("displayId", &object.identity.display_id),
        ("description", &object.identity.description),
    ] {
        if let Some(value) = value {
            literal(&mut node, key, value);
        }
    }
    refs(
        &mut node,
        PROV,
        "wasDerivedFrom",
        object.provenance.derived_from.clone(),
    );
    refs(
        &mut node,
        PROV,
        "wasGeneratedBy",
        object.provenance.generated_by.clone(),
    );
    match &object.kind {
        Kind::Component(c) => {
            refs(&mut node, SBOL, "hasNamespace", [c.namespace.clone()]);
            refs(&mut node, SBOL, "type", c.types.clone());
            refs(&mut node, SBOL, "role", c.roles.clone());
            refs(&mut node, SBOL, "hasSequence", c.sequences.clone());
            refs(&mut node, SBOL, "hasFeature", c.features.clone());
            refs(&mut node, SBOL, "hasConstraint", c.constraints.clone());
        }
        Kind::Sequence(s) => {
            refs(&mut node, SBOL, "hasNamespace", [s.namespace.clone()]);
            refs(&mut node, SBOL, "encoding", s.encoding.clone());
            if let Some(elements) = &s.elements {
                literal(&mut node, "elements", elements);
            }
        }
        Kind::Feature(f) => {
            refs(&mut node, SBOL, "role", f.roles.clone());
            refs(&mut node, SBOL, "orientation", f.orientation.clone());
            refs(&mut node, SBOL, "hasLocation", f.locations.clone());
            if let FeatureKind::SubComponent {
                instance_of,
                source_locations,
                role_integration,
            } = &f.kind
            {
                refs(&mut node, SBOL, "instanceOf", [instance_of.clone()]);
                refs(&mut node, SBOL, "sourceLocation", source_locations.clone());
                refs(&mut node, SBOL, "roleIntegration", role_integration.clone());
            }
        }
        Kind::Location(l) => {
            refs(&mut node, SBOL, "hasSequence", [l.sequence.clone()]);
            refs(&mut node, SBOL, "orientation", l.orientation.clone());
            if let Some(order) = l.order {
                literal(&mut node, "order", order);
            }
            match l.kind {
                LocationKind::Range { start, end } => {
                    literal(&mut node, "start", start);
                    literal(&mut node, "end", end);
                }
                LocationKind::Cut { at } => literal(&mut node, "at", at),
                LocationKind::EntireSequence => (),
            }
        }
        Kind::Constraint(c) => {
            refs(&mut node, SBOL, "subject", [c.subject.clone()]);
            refs(&mut node, SBOL, "object", [c.object.clone()]);
            refs(&mut node, SBOL, "restriction", [c.restriction.clone()]);
        }
        Kind::Collection { namespace, members } => {
            refs(&mut node, SBOL, "hasNamespace", [namespace.clone()]);
            refs(&mut node, SBOL, "member", members.clone());
        }
        Kind::CombinatorialDerivation(d) => {
            refs(&mut node, SBOL, "hasNamespace", [d.namespace.clone()]);
            refs(&mut node, SBOL, "template", [d.template.clone()]);
            refs(&mut node, SBOL, "hasVariableFeature", d.variables.clone());
            refs(
                &mut node,
                SBOL,
                "strategy",
                d.strategy.map(|s| {
                    format!(
                        "{SBOL}{}",
                        match s {
                            Strategy::Enumerate => "enumerate",
                            Strategy::Sample => "sample",
                        }
                    )
                }),
            );
        }
        Kind::VariableFeature(v) => {
            refs(&mut node, SBOL, "variable", [v.variable.clone()]);
            refs(
                &mut node,
                SBOL,
                "cardinality",
                [format!(
                    "{SBOL}{}",
                    match v.cardinality {
                        Cardinality::ZeroOrOne => "zeroOrOne",
                        Cardinality::One => "one",
                        Cardinality::ZeroOrMore => "zeroOrMore",
                        Cardinality::OneOrMore => "oneOrMore",
                    }
                )],
            );
            refs(&mut node, SBOL, "variant", v.variants.clone());
            refs(
                &mut node,
                SBOL,
                "variantCollection",
                v.variant_collections.clone(),
            );
            refs(
                &mut node,
                SBOL,
                "variantDerivation",
                v.variant_derivations.clone(),
            );
        }
        Kind::Implementation(i) => {
            refs(&mut node, SBOL, "hasNamespace", [i.namespace.clone()]);
            refs(&mut node, SBOL, "built", i.built.clone());
        }
        Kind::Activity(a) => {
            refs(&mut node, PROV, "used", a.used.clone());
            refs(&mut node, PROV, "qualifiedUsage", a.usages.clone());
            refs(
                &mut node,
                PROV,
                "qualifiedAssociation",
                a.associations.clone(),
            );
            refs(&mut node, PROV, "wasInformedBy", a.informed_by.clone());
        }
        Kind::Usage(u) => {
            refs(&mut node, PROV, "entity", [u.entity.clone()]);
            refs(&mut node, PROV, "hadRole", u.roles.clone());
        }
        Kind::Association(a) => {
            refs(&mut node, PROV, "agent", [a.agent.clone()]);
            refs(&mut node, PROV, "hadPlan", a.plan.clone());
            refs(&mut node, PROV, "hadRole", a.roles.clone());
        }
        Kind::Entity | Kind::Agent | Kind::Plan => (),
        Kind::Unsupported => return Err(Error::Projection(
            "opaque original objects require original/expanded export, not typed graph authoring"
                .into(),
        )),
    }
    for (key, value) in &object.retained_properties {
        if key.starts_with('@') || node.contains_key(key) {
            return Err(invalid("retained property shadows a typed graph property"));
        }
        crate::jsonld::iri(key)?;
        node.insert(key.clone(), value.clone());
    }
    Ok(Value::Object(node))
}
fn admit_properties(objects: &[Object]) -> Result<()> {
    let mut count = 0usize;
    for object in objects {
        let mut lengths = vec![
            object.classes.len(),
            object.provenance.derived_from.len(),
            object.provenance.generated_by.len(),
        ];
        match &object.kind {
            Kind::Component(c) => lengths.extend([
                c.types.len(),
                c.roles.len(),
                c.sequences.len(),
                c.features.len(),
                c.constraints.len(),
            ]),
            Kind::Feature(f) => {
                lengths.extend([f.roles.len(), f.locations.len()]);
                if let FeatureKind::SubComponent {
                    source_locations, ..
                } = &f.kind
                {
                    lengths.push(source_locations.len());
                }
            }
            Kind::Collection { members, .. } => lengths.push(members.len()),
            Kind::CombinatorialDerivation(d) => lengths.push(d.variables.len()),
            Kind::VariableFeature(v) => lengths.extend([
                v.variants.len(),
                v.variant_collections.len(),
                v.variant_derivations.len(),
            ]),
            Kind::Activity(a) => lengths.extend([
                a.used.len(),
                a.usages.len(),
                a.associations.len(),
                a.informed_by.len(),
            ]),
            Kind::Usage(u) => lengths.push(u.roles.len()),
            Kind::Association(a) => lengths.push(a.roles.len()),
            _ => (),
        }
        for length in lengths {
            count = count
                .checked_add(length)
                .filter(|n| *n <= MAX_VALUES)
                .ok_or(Error::Limit)?;
        }
        for value in object.retained_properties.values() {
            // Admission is borrowed and iterative before serde or Value::clone.
            let mut pending = vec![(value, 0usize)];
            while let Some((value, depth)) = pending.pop() {
                count = count
                    .checked_add(1)
                    .filter(|n| *n <= MAX_VALUES)
                    .ok_or(Error::Limit)?;
                if depth > 28 {
                    return Err(Error::Limit);
                }
                let children: Box<dyn Iterator<Item = &Value> + '_> = match value {
                    Value::Array(values) => Box::new(values.iter()),
                    Value::Object(values) => Box::new(values.values()),
                    _ => continue,
                };
                for child in children {
                    if pending.len() >= MAX_VALUES.saturating_sub(count) {
                        return Err(Error::Limit);
                    }
                    pending.push((child, depth + 1));
                }
            }
        }
    }
    Ok(())
}
/// Write and independently reparse the current external representation. All typed
/// fields must survive exactly; conflicting class tags cannot redefine a payload.
pub fn export(objects: &[Object]) -> Result<Export> {
    if objects.is_empty() || objects.len() > MAX_OBJECTS {
        return Err(Error::Limit);
    }
    admit_properties(objects)?;
    preflight(&objects)?;
    let mut ids = BTreeSet::new();
    for object in objects {
        crate::jsonld::iri(&object.identity.iri)?;
        if !ids.insert(&object.identity.iri) {
            return Err(invalid("duplicate export object identity"));
        }
    }
    let nodes = objects.iter().map(encode).collect::<Result<Vec<_>>>()?;
    let bytes = crate::write::encode(&serde_json::json!({"@graph":nodes}))?;
    let document = crate::import(&bytes)?;
    for object in objects {
        if document.objects().get(&object.identity.iri) != Some(object) {
            return Err(invalid(
                "class/properties do not exactly encode the typed export object",
            ));
        }
    }
    Ok(Export {
        bytes,
        issues: document.issues().to_vec(),
    })
}
