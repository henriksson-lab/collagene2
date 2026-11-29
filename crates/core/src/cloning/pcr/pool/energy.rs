//! Reference-energy projection of the exact supplied occurrence roster.
//! All supported rows run through one existing native batch and one budget.
use super::model::Request;
use crate::{cloning::pcr::primers::thermodynamics::structure as native, encoding::bounded_json};
use collagene_model::Error;
use serde::{
    Deserialize, Serialize,
    ser::{SerializeSeq, SerializeStruct},
};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct StructureSettings {
    pub profile: native::Profile,
    pub conditions: native::Conditions,
    pub options: native::Options,
    pub limits: native::Limits,
    pub hairpin_three_prime: bool,
    pub dimer_ends: native::EndConstraint,
}
impl Default for StructureSettings {
    fn default() -> Self {
        Self {
            profile: native::Profile::PrimaryDnaUnbranched37V1,
            conditions: native::Conditions::reference(),
            options: native::Options {
                max_retained_structures: 1,
                ..Default::default()
            },
            limits: native::Limits::default(),
            hairpin_three_prime: false,
            dimer_ends: native::EndConstraint::None,
        }
    }
}
impl StructureSettings {
    pub fn validate(&self) -> Result<(), Error> {
        self.conditions.validate()?;
        self.limits.validate()?;
        if self.options.max_loop_unpaired > 200 || self.options.max_retained_structures > 100 {
            return Err(Error::TooLarge);
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StructureEdgeKind {
    Hairpin { oligo: usize },
    Dimer { a: usize, b: usize },
}
#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
pub enum StructureUnavailable {
    ParentOutput,
    BudgetLimit,
    NoSupportedRows,
}
impl StructureUnavailable {
    pub fn label(self) -> &'static str {
        match self {
            Self::ParentOutput => "Pool report allowance cannot retain this energy roster",
            Self::BudgetLimit => "Shared reference-energy allowance prevented assessment",
            Self::NoSupportedRows => "No supplied edge fits the concrete DNA reference profile",
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StructureUnsupported {
    AmbiguousCalls,
    OligoLength,
}
impl StructureUnsupported {
    pub fn label(self) -> &'static str {
        match self {
            Self::AmbiguousCalls => "Concrete unmodified DNA is required by the energy profile",
            Self::OligoLength => "The energy profile admits ordered oligos of at most 200 bases",
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub enum StructureResult {
    Assessed {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_,usize,8384>")]
        eligible_edges: Vec<usize>,
        batch: native::BatchReport,
    },
    Unavailable {
        reason: StructureUnavailable,
    },
}
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StructureReview {
    pub edge_count: usize,
    /// Requested limits remain in the parent request. These maxima additionally
    /// respect its remaining global work and retained-output allowances.
    pub effective_limits: native::Limits,
    pub limited_by_parent_work: bool,
    pub limited_by_parent_output: bool,
    pub usage: native::Usage,
    pub request_payload_bytes: usize,
    pub result: StructureResult,
}
pub enum StructureEdgeState<'a> {
    Native(&'a native::Row),
    Unsupported(StructureUnsupported),
    Unavailable(StructureUnavailable),
}
pub(super) fn structure_edge_count(n: usize) -> usize {
    n + n * (n + 1) / 2
}
pub fn structure_edge_kind(n: usize, index: usize) -> Option<StructureEdgeKind> {
    if n > super::MAX_OLIGOS {
        return None;
    }
    if index < n {
        return Some(StructureEdgeKind::Hairpin { oligo: index });
    }
    let mut offset = n;
    for a in 0..n {
        let width = n - a;
        if index < offset + width {
            return Some(StructureEdgeKind::Dimer {
                a,
                b: a + index - offset,
            });
        }
        offset += width;
    }
    None
}
fn unsupported(request: &Request, kind: StructureEdgeKind) -> Option<StructureUnsupported> {
    let (a, b) = match kind {
        StructureEdgeKind::Hairpin { oligo } => (oligo, oligo),
        StructureEdgeKind::Dimer { a, b } => (a, b),
    };
    for i in [a, b] {
        let o = &request.collection.oligos[i];
        if o.ordered.len() > 200 {
            return Some(StructureUnsupported::OligoLength);
        }
        if !o.ordered.as_str().bytes().all(|b| b"ACGT".contains(&b)) {
            return Some(StructureUnsupported::AmbiguousCalls);
        }
    }
    None
}
fn mode(settings: &StructureSettings, kind: StructureEdgeKind) -> native::Mode {
    match kind {
        StructureEdgeKind::Hairpin { .. } => native::Mode::Hairpin {
            three_prime: settings.hairpin_three_prime,
        },
        StructureEdgeKind::Dimer { .. } => native::Mode::Dimer {
            ends: settings.dimer_ends.clone(),
        },
    }
}
fn strands(kind: StructureEdgeKind) -> Vec<(usize, &'static str)> {
    match kind {
        StructureEdgeKind::Hairpin { oligo } => vec![(oligo, "a")],
        StructureEdgeKind::Dimer { a, b } => vec![(a, "a"), (b, "b")],
    }
}
fn owned_request(
    request: &Request,
    settings: &StructureSettings,
    limits: native::Limits,
    kind: StructureEdgeKind,
) -> native::Request {
    native::Request {
        profile: settings.profile.clone(),
        conditions: settings.conditions.clone(),
        strands: strands(kind)
            .into_iter()
            .map(|(i, copy)| {
                let o = &request.collection.oligos[i];
                native::Strand {
                    id: format!("pool-{i}-{copy}"),
                    ordered: o.ordered.clone(),
                    declared_tail_length: o.declared_tail_length,
                }
            })
            .collect(),
        mode: mode(settings, kind),
        options: settings.options.clone(),
        limits,
    }
}
// Borrow the exact current native request shape for byte admission, before the
// aggregate sequence copies. This is neither another plan nor scientific input.
#[derive(Serialize)]
struct StrandView<'a> {
    id: String,
    ordered: &'a collagene_model::Sequence,
    declared_tail_length: usize,
}
#[derive(Serialize)]
struct RequestView<'a> {
    profile: &'a native::Profile,
    conditions: &'a native::Conditions,
    strands: Vec<StrandView<'a>>,
    mode: native::Mode,
    options: &'a native::Options,
    limits: native::Limits,
}
struct BatchView<'a> {
    request: &'a Request,
    settings: &'a StructureSettings,
    limits: native::Limits,
    eligible: &'a [usize],
}
impl Serialize for BatchView<'_> {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        struct Rows<'a, 'b>(&'a BatchView<'b>);
        impl Serialize for Rows<'_, '_> {
            fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
                let v = self.0;
                let mut seq = serializer.serialize_seq(Some(v.eligible.len()))?;
                for index in v.eligible {
                    let kind = structure_edge_kind(v.request.collection.oligos.len(), *index)
                        .ok_or_else(|| serde::ser::Error::custom("energy edge outside roster"))?;
                    let value = RequestView {
                        profile: &v.settings.profile,
                        conditions: &v.settings.conditions,
                        strands: strands(kind)
                            .into_iter()
                            .map(|(i, copy)| {
                                let o = &v.request.collection.oligos[i];
                                StrandView {
                                    id: format!("pool-{i}-{copy}"),
                                    ordered: &o.ordered,
                                    declared_tail_length: o.declared_tail_length,
                                }
                            })
                            .collect(),
                        mode: mode(v.settings, kind),
                        options: &v.settings.options,
                        limits: v.limits,
                    };
                    seq.serialize_element(&value)?;
                }
                seq.end()
            }
        }
        let mut state = serializer.serialize_struct("BatchRequest", 1)?;
        state.serialize_field("requests", &Rows(self))?;
        state.end()
    }
}
impl StructureReview {
    pub fn edge<'a>(
        &'a self,
        request: &Request,
        index: usize,
    ) -> Result<StructureEdgeState<'a>, Error> {
        let kind =
            structure_edge_kind(request.collection.oligos.len(), index).ok_or(Error::TooLarge)?;
        if let Some(reason) = unsupported(request, kind) {
            return Ok(StructureEdgeState::Unsupported(reason));
        }
        match &self.result {
            StructureResult::Unavailable { reason } => Ok(StructureEdgeState::Unavailable(*reason)),
            StructureResult::Assessed {
                eligible_edges,
                batch,
            } => {
                let row = eligible_edges
                    .binary_search(&index)
                    .ok()
                    .and_then(|i| batch.rows.get(i))
                    .ok_or_else(|| {
                        Error::Unsupported("energy occurrence mapping differs".into())
                    })?;
                Ok(StructureEdgeState::Native(row))
            }
        }
    }
    pub(super) fn validate(&self, request: &Request) -> Result<(), Error> {
        let settings = request
            .structures
            .as_ref()
            .ok_or_else(|| Error::Unsupported("unrequested energy evidence".into()))?;
        self.effective_limits.validate()?;
        let effective = self.effective_limits;
        if self.request_payload_bytes > native::MAX_BATCH_BYTES {
            return Err(Error::TooLarge);
        }
        if self.edge_count != structure_edge_count(request.collection.oligos.len())
            || effective.max_work > settings.limits.max_work
            || effective.max_trace_bytes > settings.limits.max_trace_bytes
            || effective.max_evaluations != settings.limits.max_evaluations
            || effective.max_live_payload_bytes != settings.limits.max_live_payload_bytes
            || self.limited_by_parent_work != (effective.max_work < settings.limits.max_work)
            || self.limited_by_parent_output
                != (effective.max_trace_bytes < settings.limits.max_trace_bytes)
            || self.usage.work_charge > effective.max_work
            || self.usage.evaluations > effective.max_evaluations
            || self.usage.trace_bytes > effective.max_trace_bytes
            || self.usage.peak_live_payload_bytes > effective.max_live_payload_bytes
        {
            return Err(Error::Unsupported("energy limits/roster differ".into()));
        }
        if let StructureResult::Assessed {
            eligible_edges,
            batch,
        } = &self.result
        {
            if eligible_edges.len() > native::MAX_REQUESTS
                || batch.rows.len() != eligible_edges.len()
                || batch.limits != effective
                || batch.usage_before
                    != (native::Usage {
                        work_charge: self.request_payload_bytes as u64,
                        peak_live_payload_bytes: self.request_payload_bytes,
                        ..Default::default()
                    })
                || batch.usage_after != self.usage
            {
                return Err(Error::Unsupported(
                    "energy batch budget/mapping differs".into(),
                ));
            }
            batch.validate_binding(&batch.context_revision)?;
            let mut row = 0;
            for index in 0..self.edge_count {
                let kind = structure_edge_kind(request.collection.oligos.len(), index)
                    .ok_or(Error::TooLarge)?;
                if unsupported(request, kind).is_some() {
                    continue;
                }
                if eligible_edges.get(row) != Some(&index)
                    || batch.rows[row].request_revision
                        != owned_request(request, settings, effective, kind).revision()?
                {
                    return Err(Error::Unsupported(
                        "energy source, domain or objective differs".into(),
                    ));
                }
                row += 1;
            }
            if row != eligible_edges.len() {
                return Err(Error::Unsupported("energy occurrence count differs".into()));
            }
        }
        Ok(())
    }
    pub(super) fn pending(request: &Request) -> Option<Self> {
        request.structures.as_ref().map(|settings| Self {
            edge_count: structure_edge_count(request.collection.oligos.len()),
            effective_limits: settings.limits,
            limited_by_parent_work: false,
            limited_by_parent_output: false,
            usage: native::Usage::default(),
            request_payload_bytes: 0,
            result: StructureResult::Unavailable {
                reason: StructureUnavailable::ParentOutput,
            },
        })
    }
    pub fn search_complete(&self) -> bool {
        matches!(&self.result,StructureResult::Assessed{eligible_edges,batch} if eligible_edges.len()==self.edge_count && batch.search_complete)
    }
}
pub(super) fn assess(
    request: &Request,
    available_bytes: usize,
    remaining_work: usize,
) -> Result<StructureReview, Error> {
    let settings = request
        .structures
        .as_ref()
        .ok_or_else(|| Error::Unsupported("energy was not requested".into()))?;
    let mut effective = settings.limits;
    effective.max_work = effective.max_work.min(remaining_work as u64);
    effective.max_trace_bytes = effective
        .max_trace_bytes
        .min(available_bytes.saturating_sub(2048));
    let count = structure_edge_count(request.collection.oligos.len());
    let mut review = StructureReview {
        edge_count: count,
        effective_limits: effective,
        limited_by_parent_work: effective.max_work < settings.limits.max_work,
        limited_by_parent_output: effective.max_trace_bytes < settings.limits.max_trace_bytes,
        usage: native::Usage::default(),
        request_payload_bytes: 0,
        result: StructureResult::Unavailable {
            reason: StructureUnavailable::ParentOutput,
        },
    };
    // Native batch roster + explicit occurrence mapping and enclosing metadata.
    // If it cannot fit, the compact unavailable state covers every exact index.
    let minimum = count
        .checked_mul(384)
        .and_then(|n| n.checked_add(16384))
        .ok_or(Error::TooLarge)?;
    if minimum > available_bytes {
        return Ok(review);
    }
    let eligible: Vec<_> = (0..count)
        .filter(|i| {
            unsupported(
                request,
                structure_edge_kind(request.collection.oligos.len(), *i).unwrap(),
            )
            .is_none()
        })
        .collect();
    if eligible.is_empty() {
        review.result = StructureResult::Unavailable {
            reason: StructureUnavailable::NoSupportedRows,
        };
        return Ok(review);
    }
    // Mapping occupies parent bytes in addition to the one native trace budget.
    let mapping_bytes = bounded_json::size(&eligible, available_bytes)?;
    effective.max_trace_bytes = effective
        .max_trace_bytes
        .min(available_bytes.saturating_sub(mapping_bytes + 2048));
    review.effective_limits = effective;
    review.limited_by_parent_output = effective.max_trace_bytes < settings.limits.max_trace_bytes;
    if native::BatchRequest::roster_charges(eligible.len())?.0 > effective.max_trace_bytes {
        review.result = StructureResult::Unavailable {
            reason: StructureUnavailable::BudgetLimit,
        };
        return Ok(review);
    }
    let borrowed = BatchView {
        request,
        settings,
        limits: effective,
        eligible: &eligible,
    };
    let encoded = match bounded_json::size(&borrowed, native::MAX_BATCH_BYTES) {
        Ok(bytes) => bytes,
        Err(Error::TooLarge) => {
            review.result = StructureResult::Unavailable {
                reason: StructureUnavailable::BudgetLimit,
            };
            return Ok(review);
        }
        Err(error) => return Err(error),
    };
    let owned = std::mem::size_of::<native::BatchRequest>()
        + eligible
            .iter()
            .map(|i| {
                let kind = structure_edge_kind(request.collection.oligos.len(), *i).unwrap();
                std::mem::size_of::<native::Request>()
                    + strands(kind)
                        .iter()
                        .map(|(i, _)| {
                            std::mem::size_of::<native::Strand>()
                                + request.collection.oligos[*i].ordered.len()
                                + 64
                        })
                        .sum::<usize>()
            })
            .sum::<usize>();
    review.request_payload_bytes = encoded.max(owned);
    let mut budget = native::Budget::new(effective)?;
    let result = budget.with_input_payload(review.request_payload_bytes, |budget| {
        let batch = native::BatchRequest {
            requests: eligible
                .iter()
                .map(|i| {
                    owned_request(
                        request,
                        settings,
                        effective,
                        structure_edge_kind(request.collection.oligos.len(), *i).unwrap(),
                    )
                })
                .collect(),
        };
        native::assess(&batch, budget)
    });
    review.usage = budget.used();
    review.result = match result {
        Ok(batch) => StructureResult::Assessed {
            eligible_edges: eligible,
            batch,
        },
        Err(Error::TooLarge) => StructureResult::Unavailable {
            reason: StructureUnavailable::BudgetLimit,
        },
        Err(error) => return Err(error),
    };
    Ok(review)
}
