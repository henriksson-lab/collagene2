//! Typed documentary SBOL combinatorial and PROV-O graph semantics.
//! These objects neither execute a design nor attest physical material.
use crate::*;
use serde_json::Map;
use std::collections::{BTreeSet, VecDeque};

pub const PROV: &str = "http://www.w3.org/ns/prov#";

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct Provenance {
    pub derived_from: Vec<String>,
    pub generated_by: Vec<String>,
}
impl Provenance {
    pub fn is_empty(&self) -> bool {
        self.derived_from.is_empty() && self.generated_by.is_empty()
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Strategy {
    Enumerate,
    Sample,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Cardinality {
    ZeroOrOne,
    One,
    ZeroOrMore,
    OneOrMore,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CombinatorialDerivation {
    pub namespace: String,
    pub template: String,
    pub variables: Vec<String>,
    pub strategy: Option<Strategy>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VariableFeature {
    pub variable: String,
    pub cardinality: Cardinality,
    pub variants: Vec<String>,
    pub variant_collections: Vec<String>,
    pub variant_derivations: Vec<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Implementation {
    pub namespace: String,
    pub built: Option<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Activity {
    pub used: Vec<String>,
    pub associations: Vec<String>,
    pub usages: Vec<String>,
    pub informed_by: Vec<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Usage {
    pub entity: String,
    pub roles: Vec<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Association {
    pub agent: String,
    pub plan: Option<String>,
    pub roles: Vec<String>,
}

fn values<'a>(map: &'a Map<String, Value>, iri: &str) -> &'a [Value] {
    map.get(iri)
        .and_then(Value::as_array)
        .map(Vec::as_slice)
        .unwrap_or(&[])
}
fn reference(value: &Value) -> Result<String> {
    value
        .as_object()
        .filter(|v| v.len() == 1)
        .and_then(|v| v.get("@id"))
        .and_then(Value::as_str)
        .map(str::to_owned)
        .ok_or_else(|| invalid("workflow property requires an IRI reference"))
}
fn refs(map: &Map<String, Value>, iri: &str) -> Result<Vec<String>> {
    let out = values(map, iri)
        .iter()
        .map(reference)
        .collect::<Result<Vec<_>>>()?;
    if out.iter().collect::<BTreeSet<_>>().len() != out.len() {
        return Err(invalid("duplicate workflow reference"));
    }
    Ok(out)
}
pub(crate) fn provenance(map: &Map<String, Value>) -> Result<Provenance> {
    Ok(Provenance {
        derived_from: refs(map, &format!("{PROV}wasDerivedFrom"))?,
        generated_by: refs(map, &format!("{PROV}wasGeneratedBy"))?,
    })
}
pub(crate) fn parse(
    map: &Map<String, Value>,
    classes: &[String],
) -> Result<Option<(Kind, Vec<String>)>> {
    let supported = [
        format!("{SBOL}CombinatorialDerivation"),
        format!("{SBOL}VariableFeature"),
        format!("{SBOL}Implementation"),
        format!("{PROV}Entity"),
        format!("{PROV}Activity"),
        format!("{PROV}Agent"),
        format!("{PROV}Plan"),
        format!("{PROV}Usage"),
        format!("{PROV}Association"),
    ];
    let kinds = classes
        .iter()
        .filter(|v| supported.contains(v))
        .collect::<Vec<_>>();
    // A Plan is also an Entity in PROV. Explicit redundant superclass triples
    // are retained, but only one specific supported class defines this object.
    let specific = kinds
        .iter()
        .filter(|v| v.as_str() != format!("{PROV}Entity"))
        .collect::<Vec<_>>();
    if specific.len() > 1 || (specific.is_empty() && kinds.len() > 1) {
        return Err(invalid("conflicting workflow classes"));
    }
    let Some(class) = specific
        .first()
        .map(|v| v.as_str())
        .or_else(|| kinds.first().map(|v| v.as_str()))
    else {
        return Ok(None);
    };
    let mut consumed = vec![];
    let mut srefs = |name: &str| {
        let iri = format!("{SBOL}{name}");
        consumed.push(iri.clone());
        refs(map, &iri)
    };
    let kind = if class == format!("{SBOL}CombinatorialDerivation") {
        let template = srefs("template")?;
        if template.len() != 1 {
            return Err(invalid("derivation requires one template"));
        }
        let variables = srefs("hasVariableFeature")?;
        let strategy = srefs("strategy")?;
        if strategy.len() > 1 {
            return Err(invalid("derivation strategy cardinality"));
        }
        let strategy = strategy
            .first()
            .map(|v| match v.strip_prefix(SBOL) {
                Some("enumerate") => Ok(Strategy::Enumerate),
                Some("sample") => Ok(Strategy::Sample),
                _ => Err(invalid("unsupported derivation strategy")),
            })
            .transpose()?;
        consumed.push(format!("{SBOL}hasNamespace"));
        Kind::CombinatorialDerivation(CombinatorialDerivation {
            namespace: crate::jsonld::namespace(map, map["@id"].as_str().unwrap())?,
            template: template[0].clone(),
            variables,
            strategy,
        })
    } else if class == format!("{SBOL}VariableFeature") {
        let variable = srefs("variable")?;
        let cardinality = srefs("cardinality")?;
        if variable.len() != 1 || cardinality.len() != 1 {
            return Err(invalid("variable/cardinality requires one IRI"));
        }
        let cardinality = match cardinality[0].strip_prefix(SBOL) {
            Some("zeroOrOne") => Cardinality::ZeroOrOne,
            Some("one") => Cardinality::One,
            Some("zeroOrMore") => Cardinality::ZeroOrMore,
            Some("oneOrMore") => Cardinality::OneOrMore,
            _ => return Err(invalid("unsupported variable cardinality")),
        };
        Kind::VariableFeature(VariableFeature {
            variable: variable[0].clone(),
            cardinality,
            variants: srefs("variant")?,
            variant_collections: srefs("variantCollection")?,
            variant_derivations: srefs("variantDerivation")?,
        })
    } else if class == format!("{SBOL}Implementation") {
        let built = srefs("built")?;
        if built.len() > 1 {
            return Err(invalid("Implementation.built cardinality"));
        }
        consumed.push(format!("{SBOL}hasNamespace"));
        Kind::Implementation(Implementation {
            namespace: crate::jsonld::namespace(map, map["@id"].as_str().unwrap())?,
            built: built.into_iter().next(),
        })
    } else {
        drop(srefs);
        let mut p = |name: &str| {
            let iri = format!("{PROV}{name}");
            consumed.push(iri.clone());
            refs(map, &iri)
        };
        match class.strip_prefix(PROV).unwrap() {
            "Entity" => Kind::Entity,
            "Agent" => Kind::Agent,
            "Plan" => Kind::Plan,
            "Activity" => Kind::Activity(Activity {
                used: p("used")?,
                associations: p("qualifiedAssociation")?,
                usages: p("qualifiedUsage")?,
                informed_by: p("wasInformedBy")?,
            }),
            "Usage" => {
                let entity = p("entity")?;
                if entity.len() != 1 {
                    return Err(invalid("Usage.entity cardinality"));
                }
                Kind::Usage(Usage {
                    entity: entity[0].clone(),
                    roles: p("hadRole")?,
                })
            }
            "Association" => {
                let agent = p("agent")?;
                let plan = p("hadPlan")?;
                if agent.len() != 1 || plan.len() > 1 {
                    return Err(invalid("Association agent/plan cardinality"));
                }
                Kind::Association(Association {
                    agent: agent[0].clone(),
                    plan: plan.into_iter().next(),
                    roles: p("hadRole")?,
                })
            }
            _ => unreachable!(),
        }
    };
    Ok(Some((kind, consumed)))
}
fn entity(kind: &Kind) -> bool {
    matches!(
        kind,
        Kind::Component(_)
            | Kind::Sequence(_)
            | Kind::Feature(_)
            | Kind::Location(_)
            | Kind::Constraint(_)
            | Kind::VariableFeature(_)
            | Kind::Collection { .. }
            | Kind::CombinatorialDerivation(_)
            | Kind::Implementation(_)
            | Kind::Entity
            | Kind::Plan
    )
}
struct Validation<'a> {
    objects: &'a BTreeMap<String, Object>,
    unresolved: BTreeSet<String>,
    work: usize,
}
impl<'a> Validation<'a> {
    fn require(
        &mut self,
        id: &str,
        allowed: impl FnOnce(&Kind) -> bool,
    ) -> Result<Option<&'a Object>> {
        self.work = self
            .work
            .checked_add(1)
            .filter(|n| *n <= MAX_VALUES)
            .ok_or(Error::Limit)?;
        let Some(object) = self.objects.get(id) else {
            self.unresolved.insert(id.into());
            return Ok(None);
        };
        if !allowed(&object.kind) {
            return Err(invalid("workflow reference has wrong object class"));
        }
        Ok(Some(object))
    }
}
pub(crate) fn validate(objects: &BTreeMap<String, Object>, issues: &mut Vec<Issue>) -> Result<()> {
    let mut validation = Validation {
        objects,
        unresolved: BTreeSet::new(),
        work: 0,
    };
    let mut owners = BTreeSet::<&str>::new();
    let mut edges = BTreeMap::<&str, Vec<&str>>::new();
    for (id, object) in objects {
        for generated in &object.provenance.generated_by {
            validation.require(generated, |v| matches!(v, Kind::Activity(_)))?;
        }
        for derived in &object.provenance.derived_from {
            validation.require(derived, |v| entity(v) || matches!(v, Kind::Feature(_)))?;
        }
        match &object.kind {
            Kind::CombinatorialDerivation(d) => {
                let template =
                    validation.require(&d.template, |v| matches!(v, Kind::Component(_)))?;
                let template_features = template.and_then(|o| match &o.kind {
                    Kind::Component(c) => Some(
                        c.features
                            .iter()
                            .map(String::as_str)
                            .collect::<BTreeSet<_>>(),
                    ),
                    _ => None,
                });
                let mut variables = BTreeSet::new();
                let mut nested = vec![];
                for variable in &d.variables {
                    if !owners.insert(variable) {
                        return Err(invalid("VariableFeature has multiple derivation owners"));
                    }
                    let Some(variable) =
                        validation.require(variable, |k| matches!(k, Kind::VariableFeature(_)))?
                    else {
                        continue;
                    };
                    let Kind::VariableFeature(v) = &variable.kind else {
                        unreachable!()
                    };
                    if template_features
                        .as_ref()
                        .is_some_and(|features| !features.contains(v.variable.as_str()))
                        || !variables.insert(&v.variable)
                    {
                        return Err(invalid(
                            "variable must name one unique Feature of this template",
                        ));
                    }
                    if d.strategy == Some(Strategy::Enumerate)
                        && matches!(
                            v.cardinality,
                            Cardinality::ZeroOrMore | Cardinality::OneOrMore
                        )
                    {
                        return Err(invalid(
                            "enumerate cannot use unbounded variable cardinality",
                        ));
                    }
                    // Only present derivations participate in local cycle checks.
                    // Missing references remain explicitly unverified, never fetched.
                    nested.extend(
                        v.variant_derivations
                            .iter()
                            .filter(|name| objects.contains_key(*name))
                            .map(String::as_str),
                    );
                }
                edges.insert(id, nested);
            }
            Kind::VariableFeature(v) => {
                validation.require(&v.variable, |k| matches!(k, Kind::Feature(_)))?;
                for id in &v.variants {
                    validation.require(id, |k| matches!(k, Kind::Component(_)))?;
                }
                for id in &v.variant_derivations {
                    validation.require(id, |k| matches!(k, Kind::CombinatorialDerivation(_)))?;
                }
                let mut queue = VecDeque::from(
                    v.variant_collections
                        .iter()
                        .map(String::as_str)
                        .collect::<Vec<_>>(),
                );
                let mut visited = BTreeSet::new();
                while let Some(id) = queue.pop_front() {
                    if !visited.insert(id) {
                        continue;
                    }
                    let Some(object) =
                        validation.require(id, |k| matches!(k, Kind::Collection { .. }))?
                    else {
                        continue;
                    };
                    let Kind::Collection { members, .. } = &object.kind else {
                        unreachable!()
                    };
                    for member in members {
                        let object = validation.require(member, |k| {
                            matches!(k, Kind::Component(_) | Kind::Collection { .. })
                        })?;
                        if object.is_some_and(|o| matches!(o.kind, Kind::Collection { .. })) {
                            queue.push_back(member);
                        }
                    }
                }
            }
            Kind::Implementation(i) => {
                if let Some(id) = &i.built {
                    validation.require(id, |k| matches!(k, Kind::Component(_)))?;
                }
            }
            Kind::Activity(a) => {
                for id in &a.used {
                    validation.require(id, entity)?;
                }
                for id in &a.informed_by {
                    validation.require(id, |k| matches!(k, Kind::Activity(_)))?;
                }
                for id in &a.usages {
                    if !owners.insert(id) {
                        return Err(invalid("Usage has multiple activity owners"));
                    }
                    validation.require(id, |k| matches!(k, Kind::Usage(_)))?;
                }
                for id in &a.associations {
                    if !owners.insert(id) {
                        return Err(invalid("Association has multiple activity owners"));
                    }
                    validation.require(id, |k| matches!(k, Kind::Association(_)))?;
                }
            }
            Kind::Usage(u) => {
                validation.require(&u.entity, entity)?;
            }
            Kind::Association(a) => {
                validation.require(&a.agent, |k| matches!(k, Kind::Agent))?;
                if let Some(id) = &a.plan {
                    validation.require(id, |k| matches!(k, Kind::Plan))?;
                }
            }
            _ => (),
        }
    }
    for (id, object) in objects {
        if matches!(
            object.kind,
            Kind::VariableFeature(_) | Kind::Usage(_) | Kind::Association(_)
        ) && !owners.contains(id.as_str())
        {
            return Err(invalid("workflow child has no unique owner"));
        }
    }
    let mut incoming = edges
        .keys()
        .map(|id| (*id, 0usize))
        .collect::<BTreeMap<_, _>>();
    for children in edges.values() {
        for child in children {
            *incoming
                .get_mut(child)
                .ok_or_else(|| invalid("missing derivation"))? += 1;
        }
    }
    let mut queue = incoming
        .iter()
        .filter(|(_, n)| **n == 0)
        .map(|(id, _)| *id)
        .collect::<VecDeque<_>>();
    let mut visited = 0;
    while let Some(id) = queue.pop_front() {
        visited += 1;
        for child in &edges[id] {
            let n = incoming.get_mut(child).unwrap();
            *n -= 1;
            if *n == 0 {
                queue.push_back(*child);
            }
        }
    }
    if visited != edges.len() {
        return Err(invalid("cyclic combinatorial derivation"));
    }
    for reference in validation.unresolved {
        if issues.len() >= 1000 {
            return Err(Error::Limit);
        }
        issues.push(issue(&reference,"unresolved-workflow-reference","External workflow reference is retained but unverified; no document is fetched, derivation executed or material authority imported."));
    }
    Ok(())
}
