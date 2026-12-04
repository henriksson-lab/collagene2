//! Foreign source assertions only. These records cannot authorize PCR or native replay.
use super::compression::{self, Budget};
use super::{malformed, unsupported, xml};
use collagene_model::{Error, Topology};
use roxmltree::Node;
use serde::{Deserialize, Serialize};
pub const METADATA_KEY: &str = "source:snapgene:documentary";
const MAX_EVIDENCE_BYTES: usize = 1 << 20;

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Evidence {
    pub profile: String,
    pub source_blake3: String,
    pub source_length: usize,
    pub source_topology: Topology,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Primer,256>")]
    pub primers: Vec<Primer>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,HistoryNode,128>")]
    pub history: Vec<HistoryNode>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Snapshot,64>")]
    pub snapshots: Vec<Snapshot>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,String,16>")]
    pub losses: Vec<String>,
    pub authority: String,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Primer {
    pub name: String,
    /// Complete ordered source oligo; never inferred from its binding interval.
    pub sequence: String,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub description: Option<String>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Binding,32>")]
    pub bindings: Vec<Binding>,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Binding {
    /// Zero-based inclusive source endpoints, including circular origin wrap.
    pub start: usize,
    pub end_inclusive: usize,
    pub bound_strand: u8,
    pub simplified: bool,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub annealed_bases: Option<String>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,Component,256>")]
    pub components: Vec<Component>,
    /// Literal whole-oligo comparison only, not an annealing or PCR judgment.
    pub whole_oligo_matches_reference: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Component {
    /// Missing interval means source-declared nonhybridized/mismatched material;
    /// its role is not upgraded to a proven 5' tail or a physical synthesis event.
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub hybridized_range: Option<(usize, usize)>,
    pub bases: String,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct HistoryNode {
    pub id: String,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub parent: Option<usize>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub name: Option<String>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub sequence_type: Option<String>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub sequence_length: Option<usize>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub circular: Option<bool>,
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub operation: Option<String>,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Snapshot {
    pub node_id: u32,
    /// Original case is preserved here; no native molecule/material is minted.
    #[serde(deserialize_with = "crate::encoding::required_option")]
    pub dna: Option<String>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,String,16>")]
    pub losses: Vec<String>,
}
fn attribute(node: Node<'_, '_>, name: &str, maximum: usize) -> Result<Option<String>, Error> {
    node.attribute(name)
        .map(|s| {
            if s.len() > maximum {
                return Err(Error::TooLarge);
            }
            Ok(s.to_owned())
        })
        .transpose()
}
fn required(node: Node<'_, '_>, name: &str, maximum: usize) -> Result<String, Error> {
    attribute(node, name, maximum)?
        .ok_or_else(|| malformed(format!("SnapGene source assertion lacks {name}")))
}
fn endpoints(value: &str, length: usize, topology: Topology) -> Result<(usize, usize), Error> {
    let (a, b) = value
        .split_once('-')
        .ok_or_else(|| malformed("invalid SnapGene primer interval"))?;
    if a.is_empty() || b.is_empty() || !a.bytes().chain(b.bytes()).all(|c| c.is_ascii_digit()) {
        return Err(malformed("invalid primer endpoints"));
    }
    let a = a.parse::<usize>().map_err(|_| Error::TooLarge)?;
    let b = b.parse::<usize>().map_err(|_| Error::TooLarge)?;
    if a >= length || b >= length || (a > b && topology != Topology::Circular) {
        return Err(malformed("primer interval outside source topology"));
    }
    Ok((a, b))
}
fn literal_match(
    sequence: &str,
    oligo: &str,
    start: usize,
    end: usize,
    reverse: bool,
    budget: &mut Budget,
) -> Result<bool, Error> {
    let source = sequence.as_bytes();
    let count = if start <= end {
        end - start + 1
    } else {
        source.len() - start + end + 1
    };
    budget.charge(count)?;
    if count != oligo.len() {
        return Ok(false);
    }
    Ok(oligo.bytes().enumerate().all(|(i, call)| {
        let j = if reverse { count - 1 - i } else { i };
        let mut actual = source[(start + j) % source.len()].to_ascii_uppercase();
        if reverse {
            actual = match actual {
                b'A' => b'T',
                b'T' => b'A',
                b'G' => b'C',
                b'C' => b'G',
                _ => 0,
            };
        }
        matches!(actual, b'A' | b'C' | b'G' | b'T') && actual == call.to_ascii_uppercase()
    }))
}
fn primers(
    bytes: &[u8],
    sequence: &str,
    topology: Topology,
    budget: &mut Budget,
) -> Result<Vec<Primer>, Error> {
    if bytes.len() > 1 << 20 {
        return Err(Error::TooLarge);
    }
    budget.charge(bytes.len())?;
    let document = xml(bytes, "Primers")?;
    let mut result = Vec::new();
    for node in document
        .root_element()
        .children()
        .filter(|n| n.has_tag_name("Primer"))
    {
        if result.len() >= 256 {
            return Err(Error::TooLarge);
        }
        let name = required(node, "name", 1024)?;
        let oligo = required(node, "sequence", 10000)?;
        if oligo.is_empty()
            || !oligo
                .bytes()
                .all(|b| b"ACGTURYSWKMBDHVNacgturyswkmbdhvn".contains(&b))
        {
            return Err(unsupported("unsupported source primer alphabet"));
        }
        let mut bindings = Vec::new();
        for site in node.children().filter(|n| n.has_tag_name("BindingSite")) {
            if bindings.len() >= 32 {
                return Err(Error::TooLarge);
            }
            let (start, end) = endpoints(
                site.attribute("location")
                    .ok_or_else(|| malformed("missing primer location"))?,
                sequence.len(),
                topology,
            )?;
            let strand = match site.attribute("boundStrand") {
                Some("0") => 0,
                Some("1") => 1,
                _ => return Err(unsupported("unknown primer boundStrand")),
            };
            let simplified = match site.attribute("simplified") {
                None | Some("0") => false,
                Some("1") => true,
                _ => return Err(unsupported("unknown simplified primer flag")),
            };
            let mut components = Vec::new();
            for part in site.children().filter(|n| n.has_tag_name("Component")) {
                if components.len() >= 256 {
                    return Err(Error::TooLarge);
                }
                components.push(Component {
                    hybridized_range: part
                        .attribute("hybridizedRange")
                        .map(|s| endpoints(s, sequence.len(), topology))
                        .transpose()?,
                    bases: required(part, "bases", 10000)?,
                });
            }
            bindings.push(Binding {
                start,
                end_inclusive: end,
                bound_strand: strand,
                simplified,
                annealed_bases: attribute(site, "annealedBases", 10000)?,
                components,
                whole_oligo_matches_reference: literal_match(
                    sequence,
                    &oligo,
                    start,
                    end,
                    strand == 1,
                    budget,
                )?,
            });
        }
        result.push(Primer {
            name,
            sequence: oligo,
            description: attribute(node, "description", 8192)?,
            bindings,
        });
    }
    Ok(result)
}
fn history(bytes: &[u8], revision: u16, budget: &mut Budget) -> Result<Vec<HistoryNode>, Error> {
    let expanded;
    if revision == 15 && !bytes.starts_with(b"\xfd7zXZ\0") {
        return Err(unsupported(
            "SnapGene cloning history encoding is not the measured revision15 XZ stream; retained in original source only",
        ));
    }
    if revision != 15 && !bytes.starts_with(b"<") {
        return Err(unsupported(
            "SnapGene cloning history encoding is not measured XML; retained in original source only",
        ));
    }
    let bytes = if revision == 15 {
        expanded = compression::xz(bytes, budget)?;
        expanded.as_slice()
    } else {
        if bytes.len() > 1 << 20 {
            return Err(Error::TooLarge);
        }
        budget.charge(bytes.len())?;
        bytes
    };
    let document = xml(bytes, "HistoryTree")?;
    let nodes = document
        .descendants()
        .filter(|n| n.has_tag_name("Node"))
        .take(129)
        .collect::<Vec<_>>();
    if nodes.len() > 128 {
        return Err(Error::TooLarge);
    }
    let mut result = Vec::new();
    let mut ids = std::collections::BTreeSet::new();
    for node in &nodes {
        let id = required(*node, "ID", 128)?;
        if !ids.insert(id.clone()) {
            return Err(malformed("duplicate SnapGene history node ID"));
        }
        let parent = node
            .ancestors()
            .skip(1)
            .find(|n| n.has_tag_name("Node"))
            .map(|parent| nodes.iter().position(|n| *n == parent).unwrap());
        let sequence_length = node
            .attribute("seqLen")
            .map(|s| {
                s.parse::<usize>()
                    .map_err(|_| malformed("invalid history seqLen"))
            })
            .transpose()?;
        if sequence_length.is_some_and(|n| n > 32 << 20) {
            return Err(Error::TooLarge);
        }
        let circular = match node.attribute("circular") {
            None => None,
            Some("0") => Some(false),
            Some("1") => Some(true),
            _ => return Err(unsupported("unknown history circular assertion")),
        };
        result.push(HistoryNode {
            id,
            parent,
            name: attribute(*node, "name", 1024)?,
            sequence_type: attribute(*node, "type", 32)?,
            sequence_length,
            circular,
            operation: attribute(*node, "operation", 128)?,
        });
    }
    Ok(result)
}
fn snapshot(bytes: &[u8], budget: &mut Budget) -> Result<Snapshot, Error> {
    if bytes.len() > 2 << 20 {
        return Err(Error::TooLarge);
    }
    budget.charge(bytes.len())?;
    let node_id = u32::from_be_bytes(
        bytes
            .get(..4)
            .ok_or_else(|| malformed("snapshot lacks node ID"))?
            .try_into()
            .unwrap(),
    );
    let mut offset = 4usize;
    let mut result = Snapshot {
        node_id,
        dna: None,
        losses: Vec::new(),
    };
    let mut seen = std::collections::BTreeSet::new();
    while offset < bytes.len() {
        budget.packet()?;
        let header = bytes
            .get(offset..offset + 5)
            .ok_or_else(|| malformed("truncated snapshot packet"))?;
        let kind = header[0];
        let length = u32::from_be_bytes(header[1..5].try_into().unwrap()) as usize;
        let end = offset
            .checked_add(5)
            .and_then(|n| n.checked_add(length))
            .ok_or(Error::TooLarge)?;
        let data = bytes
            .get(offset + 5..end)
            .ok_or_else(|| malformed("snapshot packet exceeds source"))?;
        offset = end;
        if matches!(kind, 0 | 1 | 21 | 32) {
            if !seen.is_empty() {
                return Err(malformed("duplicate or mixed snapshot sequence packets"));
            }
            seen.insert(kind);
        }
        match kind {
            1 => {
                if result.dna.is_some() {
                    return Err(malformed("mixed snapshot sequence encodings"));
                }
                match compression::dna(data, budget) {
                    Ok(dna) => result.dna = Some(dna),
                    Err(Error::Unsupported(message)) => result.losses.push(message),
                    Err(error) => return Err(error),
                }
            }
            // Sequence descriptors and their flags outside the independently
            // paired compressed subset remain in the original foreign source.
            _ => {
                if result.losses.len() < 16 {
                    result.losses.push(format!("Snapshot packet {kind} retained in original source only; no replay/chemistry authority."));
                }
            }
        }
    }
    Ok(result)
}

pub(super) fn parse(
    packets: &[(u8, &[u8])],
    source: &[u8],
    sequence: &str,
    topology: Topology,
    revision: u16,
) -> Result<Evidence, Error> {
    let mut budget = Budget::default();
    let mut result = Evidence {
        profile: "snapgene-documentary-v1".into(),
        source_blake3: blake3::hash(source).to_hex().to_string(),
        source_length: sequence.len(),
        source_topology: topology,
        primers: Vec::new(),
        history: Vec::new(),
        snapshots: Vec::new(),
        losses: Vec::new(),
        authority: concat!(
            "Foreign source assertions only. Primer bindings are not annealing/PCR authority; ",
            "history and snapshots are not native verified runs, material or causal receipts."
        )
        .into(),
    };
    for &(kind, bytes) in packets {
        match kind {
            5 => result.primers = primers(bytes, sequence, topology, &mut budget)?,
            7 => match history(bytes, revision, &mut budget) {
                Ok(nodes) => result.history = nodes,
                Err(Error::Unsupported(reason)) => result.losses.push(reason),
                Err(error) => return Err(error),
            },
            11 => {
                if result.snapshots.len() >= 64 {
                    return Err(Error::TooLarge);
                }
                let value = snapshot(bytes, &mut budget)?;
                if result.snapshots.iter().any(|s| s.node_id == value.node_id) {
                    return Err(malformed("duplicate SnapGene snapshot node ID"));
                }
                result.snapshots.push(value);
            }
            _ => {}
        }
    }
    if packets.iter().any(|(kind, _)| *kind == 5) {
        result.losses.push("Primer hybridization settings, Tm, dates and unmapped attributes remain original-source evidence; no optimality or biochemical compatibility is inferred.".into());
    }
    if !result.history.is_empty() || !result.snapshots.is_empty() {
        result.losses.push("History operation parameters, external links, alignments, cached properties and snapshot annotations remain original-source evidence. Only the measured DNA snapshot encoding is decoded; no native history/replay was reconstructed.".into());
    }
    result.validate()?;
    Ok(result)
}
impl Evidence {
    pub fn validate(&self) -> Result<(), Error> {
        crate::encoding::bounded_json::preflight(self, MAX_EVIDENCE_BYTES)?;
        if self.profile != "snapgene-documentary-v1"
            || self.source_blake3.len() != 64
            || !self
                .source_blake3
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
            || self.source_length == 0
            || self.source_length > 32 << 20
            || self.primers.len() > 256
            || self.history.len() > 128
            || self.snapshots.len() > 64
            || self.losses.len() > 16
        {
            return Err(malformed("invalid SnapGene documentary roster"));
        }
        for primer in &self.primers {
            if primer.name.len() > 1024
                || primer.sequence.is_empty()
                || primer.sequence.len() > 10000
                || !primer
                    .sequence
                    .bytes()
                    .all(|b| b"ACGTURYSWKMBDHVNacgturyswkmbdhvn".contains(&b))
                || primer.bindings.len() > 32
                || primer.description.as_ref().is_some_and(|s| s.len() > 8192)
            {
                return Err(malformed("invalid SnapGene source oligo"));
            }
            for binding in &primer.bindings {
                let valid = |a: usize, b: usize| {
                    a < self.source_length
                        && b < self.source_length
                        && (a <= b || self.source_topology == Topology::Circular)
                };
                if binding.bound_strand > 1
                    || !valid(binding.start, binding.end_inclusive)
                    || binding.components.len() > 256
                    || binding
                        .annealed_bases
                        .as_ref()
                        .is_some_and(|s| s.len() > 10000)
                    || binding.components.iter().any(|c| {
                        c.bases.len() > 10000
                            || c.hybridized_range.is_some_and(|(a, b)| !valid(a, b))
                    })
                {
                    return Err(malformed("invalid SnapGene binding coordinates/components"));
                }
            }
        }
        let mut ids = std::collections::BTreeSet::new();
        for (index, node) in self.history.iter().enumerate() {
            if node.id.len() > 128
                || !ids.insert(&node.id)
                || node.parent.is_some_and(|i| i >= index)
                || node.name.as_ref().is_some_and(|s| s.len() > 1024)
                || node.sequence_type.as_ref().is_some_and(|s| s.len() > 32)
                || node.operation.as_ref().is_some_and(|s| s.len() > 128)
                || node.sequence_length.is_some_and(|n| n > 32 << 20)
            {
                return Err(malformed("invalid SnapGene imported history relationship"));
            }
        }
        let mut snapshots = std::collections::BTreeSet::new();
        for snapshot in &self.snapshots {
            if !snapshots.insert(snapshot.node_id)
                || snapshot.losses.len() > 16
                || snapshot
                    .dna
                    .as_ref()
                    .is_some_and(|s| s.is_empty() || !s.bytes().all(|b| b"ACGTacgt".contains(&b)))
            {
                return Err(malformed("invalid SnapGene source snapshot"));
            }
        }
        Ok(())
    }
    /// Inspect retained documentary fields. This validates their exact original
    /// source bytes by reusing the canonical importer; edits to the current
    /// molecule do not turn these source records into current binding evidence.
    pub fn from_original(molecule: &collagene_model::Molecule) -> Result<Self, Error> {
        let bytes = super::original_snapgene_bytes(molecule)?;
        let declared = match molecule
            .metadata
            .get("source:snapgene:import_topology")
            .map(String::as_str)
        {
            Some("linear") => Some(Topology::Linear),
            Some("circular") => Some(Topology::Circular),
            None => None,
            _ => return Err(malformed("invalid SnapGene import topology declaration")),
        };
        let imported = super::import_with_topology(&bytes, declared)?;
        let text = imported.molecules[0]
            .metadata
            .get(METADATA_KEY)
            .ok_or_else(|| malformed("no mapped SnapGene documentary evidence"))?;
        if text.len() > MAX_EVIDENCE_BYTES {
            return Err(Error::TooLarge);
        }
        serde_json::from_str(text).map_err(|e| malformed(e.to_string()))
    }
}
