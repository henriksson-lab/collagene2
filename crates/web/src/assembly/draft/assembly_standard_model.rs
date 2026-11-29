//! Explicit original-source format declarations; no retained scientific authority.
use super::model::Draft;
use crate::cloning::preparation::cloning_methods_model::{MethodsState, OverlapPreparation};
use collagene_core::{
    cloning::assembly::{
        intent::Selector,
        standards::declaration::{
            Declaration, DeclaredContext, DeclaredItem, InputAnchor, PartAxis, PartInterval,
            PriorBinding, ProfileRef, ReviewDeclaration, ViewDeclaration,
        },
    },
    material::lineage::EventBinding,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SourceAnchor {
    pub input_id: String,
    pub event: EventBinding,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Row {
    pub id: String,
    pub included: bool,
    pub assembled_product: bool,
    pub role: String,
    pub input_id: String,
    pub event: EventBinding,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, SourceAnchor, 1>")]
    pub extra_sources: Vec<SourceAnchor>,
    pub selector: Selector,
    pub preparation: OverlapPreparation,
    pub preparation_reverse: bool,
    pub preparation_revision: String,
    pub geometry_revision: String,
    pub axis: PartAxis,
    pub part_reverse: bool,
    pub whole_axis: bool,
    pub interval_start: String,
    pub interval_length: String,
    pub slot: String,
    pub body_start: String,
    pub body_end: String,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ContextRow {
    pub class_id: String,
    pub view_id: String,
    pub whole_axis: bool,
    pub start: String,
    pub length: String,
    pub reverse: bool,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
    pub members: Vec<String>,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReviewDraft {
    pub id: String,
    pub profile: ProfileRef,
    pub phase_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Row, 128>")]
    pub rows: Vec<Row>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ContextRow, 16>")]
    pub contexts: Vec<ContextRow>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PriorBinding, 32>")]
    pub prior_bindings: Vec<PriorBinding>,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StandardDraft {
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReviewDraft, 16>")]
    pub reviews: Vec<ReviewDraft>,
}
impl Row {
    pub fn view_id(&self) -> String {
        format!(
            "{}-{}",
            if self.assembled_product {
                "assembled-product"
            } else {
                &self.input_id
            },
            match self.axis {
                PartAxis::OriginalReference => "reference",
                PartAxis::PreparedTop => "top",
                PartAxis::PreparedBottom => "bottom",
            }
        )
    }
}
impl StandardDraft {
    fn validate_review(review: &ReviewDraft) -> Result<(), String> {
        if review.id.is_empty()
            || review.id.len() > 128
            || review.phase_id.is_empty()
            || review.phase_id.len() > 128
            || review.contexts.len() > 16
            || review.prior_bindings.len() > 32
            || review.rows.len() > 128
            || review.profile.profile_id.is_empty()
            || review.profile.profile_id.len() > 128
            || review.profile.profile_identity.len() != 64
        {
            return Err("Invalid bounded standard declaration.".into());
        }
        for row in &review.rows {
            if row.extra_sources.len() > 1
                || row.extra_sources.iter().any(|source| {
                    source.input_id.is_empty()
                        || source.input_id.len() > 128
                        || source.event.document_id.len() > 128
                        || source.event.event_id.len() > 80
                        || source.event.revision.len() != 64
                })
            {
                return Err("Extra standard source bindings exceed their bounds.".into());
            }
            if row.id.is_empty()
                || row.id.len() > 128
                || row.role.is_empty()
                || row.role.len() > 128
                || row.input_id.is_empty()
                || row.input_id.len() > 128
                || row.slot.len() > 96
                || row.body_start.len() > 20
                || row.body_end.len() > 20
                || row.interval_start.len() > 20
                || row.interval_length.len() > 20
                || row.event.document_id.len() > 128
                || row.event.event_id.len() > 80
                || row.event.revision.len() != 64
                || row.geometry_revision.len() != 64
                || !row
                    .geometry_revision
                    .bytes()
                    .all(|byte| byte.is_ascii_hexdigit())
                || row.preparation_revision.len() != 64
                || !row
                    .preparation_revision
                    .bytes()
                    .all(|byte| byte.is_ascii_hexdigit())
            {
                return Err(
                    "Standard source/body declarations exceed their storage bounds.".into(),
                );
            }
        }
        for c in &review.contexts {
            if c.class_id.len() > 128
                || c.view_id.len() > 128
                || c.start.len() > 20
                || c.length.len() > 20
                || c.members.len() > 128
                || c.members.iter().any(|m| m.len() > 128)
            {
                return Err("Context declaration exceeds its bounds.".into());
            }
        }
        Ok(())
    }
    pub fn validate_storage(&self) -> Result<(), String> {
        collagene_core::encoding::bounded_json::preflight(self, 128 * 1024)
            .map_err(|e| e.to_string())?;
        if self.reviews.len() > 16 {
            return Err("At most 16 declared phase reviews.".into());
        }
        let mut rows = 0usize;
        let mut contexts = 0usize;
        let mut priors = 0usize;
        for review in &self.reviews {
            Self::validate_review(review)?;
            rows += review.rows.len();
            contexts += review.contexts.len();
            priors += review.prior_bindings.len();
        }
        if rows > 128 || contexts > 16 || priors > 32 {
            return Err("Aggregate declaration bounds exceeded.".into());
        }
        Ok(())
    }
    fn preparation_revision(
        preparation: &crate::cloning::preparation::cloning_methods_model::OverlapInput,
    ) -> Result<String, String> {
        if let Some(origin) = &preparation.run_origin {
            origin
                .validate_documentary()
                .map_err(|error| error.to_string())?;
        }
        // Document indexes locate a role in the current compiled input list.
        // They change on reorder; exact event identities are bound separately.
        // Destructure exhaustively so new preparation controls cannot silently
        // escape this stale-draft check.
        let crate::cloning::preparation::cloning_methods_model::OverlapInput {
            document: _,
            anneal_bottom_document: _,
            run_origin,
            source_generation,
            interval_start,
            interval_end,
            reverse,
            treatment,
            preparation,
            template_strand,
            overlap_extension_pcr,
            catalog_selection,
            reaction_conditions,
            left_terminus,
            right_terminus,
            enzymes,
            fragment,
            repair,
            forward_name,
            reverse_name,
            forward,
            reverse_primer,
            forward_tail,
            reverse_tail,
            mismatch_max_mismatches,
            mismatch_three_prime_exact,
            mismatch_max_hits,
            mismatch_max_work,
            mismatch_max_pairs,
            mismatch_max_products,
            mismatch_max_product_bases,
            right_fusion,
            anneal_options,
            anneal_candidate,
            anneal_source_context,
        } = preparation;
        Self::binding_revision(&(
            "assembly-standard-preparation-2",
            (
                run_origin,
                source_generation,
                interval_start,
                interval_end,
                reverse,
                treatment,
                preparation,
                template_strand,
                overlap_extension_pcr,
            ),
            (
                catalog_selection,
                reaction_conditions,
                left_terminus,
                right_terminus,
                enzymes,
                fragment,
                repair,
            ),
            (
                forward_name,
                reverse_name,
                forward,
                reverse_primer,
                forward_tail,
                reverse_tail,
            ),
            (
                mismatch_max_mismatches,
                mismatch_three_prime_exact,
                mismatch_max_hits,
                mismatch_max_work,
                mismatch_max_pairs,
                mismatch_max_products,
                mismatch_max_product_bases,
            ),
            (
                right_fusion,
                anneal_options,
                anneal_candidate,
                anneal_source_context,
            ),
        ))
    }
    fn geometry_revision(slot: &super::model::Slot) -> Result<String, String> {
        if let Some(origin) = &slot.material_origin {
            origin
                .validate_documentary()
                .map_err(|error| error.to_string())?;
        }
        Self::binding_revision(&(
            "assembly-standard-source-geometry-1",
            &slot.selector,
            &slot.material_origin,
            &slot.digest_geometry,
            slot.anneal_bottom
                .as_ref()
                .map(|bottom| &bottom.source.binding),
        ))
    }
    fn binding_revision(value: &impl Serialize) -> Result<String, String> {
        // UI stale-draft pins, never scientific state or physical authority.
        struct Binding {
            remaining: usize,
            hash: blake3::Hasher,
        }
        impl std::io::Write for Binding {
            fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
                self.remaining = self
                    .remaining
                    .checked_sub(bytes.len())
                    .ok_or_else(|| std::io::Error::other("standard preparation binding limit"))?;
                self.hash.update(bytes);
                Ok(bytes.len())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let mut binding = Binding {
            remaining: 32 * 1024 * 1024,
            hash: blake3::Hasher::new(),
        };
        serde_json::to_writer(&mut binding, value)
            .map_err(|_| "Preparation binding exceeds its resource limit.".to_string())?;
        Ok(binding.hash.finalize().to_hex().to_string())
    }
    fn extra_sources(
        methods: &MethodsState,
        index: usize,
        slot: &super::model::Slot,
    ) -> Result<Vec<SourceAnchor>, String> {
        let preparation = methods
            .rows
            .get(index)
            .ok_or("Declared preparation unavailable.")?;
        if preparation.preparation != OverlapPreparation::AnnealedOligos {
            return Ok(Vec::new());
        }
        let bottom = slot
            .anneal_bottom
            .as_ref()
            .ok_or("Capture the explicit bottom oligo before binding this phase.")?;
        Ok(vec![SourceAnchor {
            input_id: methods.bottom_input_id(index)?,
            event: bottom.source.binding.clone(),
        }])
    }
    fn validate_binding(
        row: &Row,
        slot: &super::model::Slot,
        preparation: &crate::cloning::preparation::cloning_methods_model::OverlapInput,
        revisions: &(String, String),
        extra_sources: &[SourceAnchor],
    ) -> Result<(), String> {
        if slot.captured.as_ref().map(|c| &c.source.binding) != Some(&row.event)
            || slot.selector != row.selector
            || preparation.preparation != row.preparation
            || preparation.reverse != row.preparation_reverse
            || revisions.0 != row.preparation_revision
            || revisions.1 != row.geometry_revision
            || row.extra_sources != extra_sources
        {
            return Err("A standard source event, interval, orientation or preparation changed; explicitly rebind or clear its declaration.".into());
        }
        Ok(())
    }
    pub fn validate_choices(
        &self,
        library: &super::assembly_alternatives::Library,
        construct: &super::assembly_alternatives::Construct,
    ) -> Result<(), String> {
        self.validate_storage()?;
        let roles = construct.edits.methods.role_ids(library.bins.len())?;
        let mut revisions = std::collections::BTreeMap::new();
        for review in &self.reviews {
            if roles.iter().any(|role| {
                !review.rows.iter().any(|row| {
                    !row.assembled_product && row.role == role.role && row.input_id == role.input_id
                })
            }) {
                return Err(
                    "The source roster changed; explicitly rebind the phase review.".into(),
                );
            }
            for row in &review.rows {
                let index = roles
                    .iter()
                    .position(|r| r.role == row.role && r.input_id == row.input_id)
                    .ok_or("Standard role changed; rebind or clear the declaration.")?;
                let bin = library
                    .bins
                    .get(index)
                    .ok_or("Standard source unavailable.")?;
                let choice_id = construct
                    .choices
                    .get(index)
                    .ok_or("Standard source choice unavailable.")?;
                let choice = bin
                    .choices
                    .iter()
                    .find(|c| &c.id == choice_id)
                    .ok_or("Declared source choice unavailable.")?;
                let preparation = construct
                    .edits
                    .methods
                    .rows
                    .get(index)
                    .ok_or("Declared preparation unavailable.")?;
                if !revisions.contains_key(&index) {
                    revisions.insert(
                        index,
                        (
                            Self::preparation_revision(preparation)?,
                            Self::geometry_revision(&choice.slot)?,
                        ),
                    );
                }
                let extra = Self::extra_sources(&construct.edits.methods, index, &choice.slot)?;
                Self::validate_binding(row, &choice.slot, preparation, &revisions[&index], &extra)?;
            }
        }
        Ok(())
    }

    pub fn capture(draft: &Draft, profile: ProfileRef, phase_id: String) -> Result<Self, String> {
        let roles = draft.methods.role_ids(draft.slots.len())?;
        let rows = draft
            .slots
            .iter()
            .zip(&draft.methods.rows)
            .zip(roles)
            .enumerate()
            .map(|(index, ((slot, preparation), role))| {
                let captured = slot
                    .captured
                    .as_ref()
                    .ok_or("Capture every declared source first.")?;
                Ok(Row {
                    id: role.role.clone(),
                    included: true,
                    assembled_product: false,
                    role: role.role,
                    input_id: role.input_id,
                    event: captured.source.binding.clone(),
                    extra_sources: Self::extra_sources(&draft.methods, index, slot)?,
                    selector: slot.selector.clone(),
                    preparation: preparation.preparation,
                    preparation_reverse: preparation.reverse,
                    preparation_revision: Self::preparation_revision(preparation)?,
                    geometry_revision: Self::geometry_revision(slot)?,
                    axis: PartAxis::OriginalReference,
                    part_reverse: match &slot.selector {
                        Selector::ReferenceRange { reverse, .. } => *reverse,
                        _ => false,
                    },
                    whole_axis: true,
                    interval_start: String::new(),
                    interval_length: String::new(),
                    slot: String::new(),
                    body_start: String::new(),
                    body_end: String::new(),
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        Ok(Self {
            reviews: vec![ReviewDraft {
                id: "review-1".into(),
                profile,
                phase_id,
                rows,
                contexts: Vec::new(),
                prior_bindings: Vec::new(),
            }],
        })
    }
    /// Reordering retains exact identities, but source/geometry changes need an
    /// explicit new binding; old numeric body offsets are never reinterpreted.
    pub fn validate_sources(&self, draft: &Draft) -> Result<(), String> {
        self.validate_storage()?;
        let roles = draft.methods.role_ids(draft.slots.len())?;
        let mut revisions = std::collections::BTreeMap::new();
        for review in &self.reviews {
            if roles.iter().any(|role| {
                !review.rows.iter().any(|row| {
                    !row.assembled_product && row.role == role.role && row.input_id == role.input_id
                })
            }) {
                return Err(
                    "The source roster changed; explicitly rebind the phase review.".into(),
                );
            }
            for row in &review.rows {
                let index = roles
                    .iter()
                    .position(|r| r.role == row.role && r.input_id == row.input_id)
                    .ok_or("A declared role was removed/reassigned; rebind or clear it.")?;
                let slot = draft
                    .slots
                    .get(index)
                    .ok_or("Declared source unavailable.")?;
                let preparation = draft
                    .methods
                    .rows
                    .get(index)
                    .ok_or("Declared preparation unavailable.")?;
                if !revisions.contains_key(&index) {
                    revisions.insert(
                        index,
                        (
                            Self::preparation_revision(preparation)?,
                            Self::geometry_revision(slot)?,
                        ),
                    );
                }
                let extra = Self::extra_sources(&draft.methods, index, slot)?;
                Self::validate_binding(row, slot, preparation, &revisions[&index], &extra)?;
            }
        }
        Ok(())
    }
    pub fn declaration(&self, methods: &MethodsState) -> Result<Declaration, String> {
        self.validate_storage()?;
        let roles = methods.role_ids(methods.rows.len())?;
        let preparation_revisions = methods
            .rows
            .iter()
            .map(Self::preparation_revision)
            .collect::<Result<Vec<_>, _>>()?;
        let mut reviews = Vec::new();
        for review in &self.reviews {
            let mut views = Vec::<ViewDeclaration>::new();
            let mut items = Vec::new();
            // Preserve assembly role order and each role's explicit item order.
            for (index, (role, preparation)) in roles.iter().zip(&methods.rows).enumerate() {
                for row in review
                    .rows
                    .iter()
                    .filter(|r| r.included && r.role == role.role && r.input_id == role.input_id)
                {
                    if row.preparation != preparation.preparation
                        || row.preparation_reverse != preparation.reverse
                        || preparation_revisions[index] != row.preparation_revision
                    {
                        return Err(
                            "A preparation changed; explicitly rebind the declaration.".into()
                        );
                    }
                    let view_id = row.view_id();
                    if !views.iter().any(|v| v.id == view_id) {
                        let roots = if row.assembled_product {
                            let mut anchors = review
                                .rows
                                .iter()
                                .filter(|r| !r.assembled_product)
                                .flat_map(|r| {
                                    std::iter::once(InputAnchor {
                                        input_id: r.input_id.clone(),
                                        source_revision: r.event.revision.clone(),
                                    })
                                    .chain(
                                        r.extra_sources.iter().map(|extra| InputAnchor {
                                            input_id: extra.input_id.clone(),
                                            source_revision: extra.event.revision.clone(),
                                        }),
                                    )
                                })
                                .collect::<Vec<_>>();
                            anchors.sort_by(|a, b| a.input_id.cmp(&b.input_id));
                            anchors.dedup();
                            anchors
                        } else {
                            let mut anchors = vec![InputAnchor {
                                input_id: row.input_id.clone(),
                                source_revision: row.event.revision.clone(),
                            }];
                            if row.axis != PartAxis::OriginalReference {
                                anchors.extend(row.extra_sources.iter().map(|extra| InputAnchor {
                                    input_id: extra.input_id.clone(),
                                    source_revision: extra.event.revision.clone(),
                                }));
                            }
                            anchors
                        };
                        if row.assembled_product && matches!(row.axis, PartAxis::OriginalReference)
                        {
                            return Err("An assembled product needs its actual prepared top or bottom strand.".into());
                        }
                        views.push(ViewDeclaration {
                            id: view_id.clone(),
                            role: if row.assembled_product {
                                collagene_core::cloning::assembly::standards::declaration::FINAL_PRODUCT_ROLE.into()
                            } else {
                                row.role.clone()
                            },
                            roots,
                            axis: row.axis.clone(),
                            prepared_source: None
                        });
                    }
                    let interval = match row.axis {
                        PartAxis::OriginalReference if row.whole_axis => {
                            let (start, end, _) = row
                                .selector
                                .reference_interval()
                                .map_err(|e| e.to_string())?;
                            PartInterval::Range {
                                start,
                                length: end.checked_sub(start).ok_or("Invalid source interval.")?,
                            }
                        }
                        _ if row.whole_axis => PartInterval::Full,
                        _ => PartInterval::Range {
                            start: number(&row.interval_start)?,
                            length: number(&row.interval_length)?,
                        },
                    };
                    items.push(DeclaredItem {
                        id: row.id.clone(),
                        slot: row.slot.clone(),
                        view_id,
                        interval,
                        reverse: row.part_reverse,
                        body_start: number(&row.body_start)?,
                        body_end: number(&row.body_end)?,
                    });
                }
            }
            if items.len() != review.rows.iter().filter(|r| r.included).count() {
                return Err("A declared source role no longer exists.".into());
            }
            let contexts = review
                .contexts
                .iter()
                .map(|c| {
                    Ok(DeclaredContext {
                        class_id: c.class_id.clone(),
                        view_id: c.view_id.clone(),
                        interval: if c.whole_axis {
                            PartInterval::Full
                        } else {
                            PartInterval::Range {
                                start: number(&c.start)?,
                                length: number(&c.length)?,
                            }
                        },
                        reverse: c.reverse,
                        members: c.members.clone(),
                    })
                })
                .collect::<Result<Vec<_>, String>>()?;
            reviews.push(ReviewDeclaration {
                id: review.id.clone(),
                profile: review.profile.clone(),
                phase_id: review.phase_id.clone(),
                views,
                items,
                contexts,
                prior_bindings: review.prior_bindings.clone(),
            });
        }
        let declaration = Declaration {
            reviews,
            limits: Default::default(),
        };
        declaration.validate().map_err(|e| e.to_string())?;
        Ok(declaration)
    }
}

/// Exact documentary pins also cover inactive construct declarations, including
/// roles whose current source choices were later removed. No equal-DNA relabeling.
pub(crate) fn declared_events(draft: &Draft) -> Vec<&EventBinding> {
    std::iter::once(&draft.methods)
        .chain(
            draft
                .alternatives
                .iter()
                .flat_map(|library| library.rows.iter().map(|row| &row.edits.methods)),
        )
        .flat_map(|methods| {
            methods.standard.iter().flat_map(|standard| {
                standard.reviews.iter().flat_map(|review| {
                    review.rows.iter().flat_map(|row| {
                        std::iter::once(&row.event)
                            .chain(row.extra_sources.iter().map(|source| &source.event))
                    })
                })
            })
        })
        .collect()
}

fn number(value: &str) -> Result<usize, String> {
    if value.is_empty() || value.len() > 20 || !value.bytes().all(|b| b.is_ascii_digit()) {
        return Err("Enter explicit zero-based interval/body coordinates.".into());
    }
    value
        .parse()
        .map_err(|_| "Coordinate exceeds the supported range.".into())
}
