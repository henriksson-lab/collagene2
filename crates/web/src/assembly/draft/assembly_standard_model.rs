//! Explicit original-source format declarations; no retained scientific authority.
use super::model::Draft;
use crate::cloning::preparation::cloning_methods_model::{MethodsState, OverlapPreparation};
use collagene_core::{
    cloning::assembly::{
        intent::Selector,
        standards::declaration::{
            Declaration, DeclaredContext, DeclaredItem, InputAnchor, PartAxis, PartInterval,
            PriorBinding, ProfileRef, ReviewDeclaration, ViewDeclaration, ViewRole,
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
pub struct SourceBinding {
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
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CapturedBinding {
    pub id: String,
    pub binding: SourceBinding,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Row {
    pub id: String,
    pub included: bool,
    pub assembled_product: bool,
    pub source_id: String,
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
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
    pub source_ids: Vec<String>,
    pub profile: ProfileRef,
    pub phase_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Row, 128>")]
    pub rows: Vec<Row>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ContextRow, 16>")]
    pub contexts: Vec<ContextRow>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PriorBinding, 64>")]
    pub prior_bindings: Vec<PriorBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ViewDeclaration, 128>")]
    pub retained_views: Vec<ViewDeclaration>,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StandardDraft {
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, CapturedBinding, 128>")]
    pub sources: Vec<CapturedBinding>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReviewDraft, 96>")]
    pub reviews: Vec<ReviewDraft>,
}
impl Row {
    pub fn view_id(&self, source: &SourceBinding) -> String {
        format!(
            "{}-{}",
            if self.assembled_product {
                "assembled-product"
            } else {
                &source.input_id
            },
            match self.axis {
                PartAxis::OriginalReference => "reference",
                PartAxis::PreparedTop => "top",
                PartAxis::PreparedBottom => "bottom",
            }
        )
    }
}
#[derive(Clone, Debug)]
pub(crate) struct RetainedChoice {
    pub key: String,
    pub label: String,
    pub view: ViewDeclaration,
}
impl ReviewDraft {
    pub(crate) fn set_prior(
        &mut self,
        binding: PriorBinding,
        view: Option<ViewDeclaration>,
    ) -> Result<(), String> {
        if binding.producer_index >= 4 {
            return Err("Choose a bounded explicit producer path.".into());
        }
        let replacing = self.prior_bindings.iter().any(|prior| {
            prior.requirement_id == binding.requirement_id
                && prior.consumer_item_id == binding.consumer_item_id
        });
        if self.prior_bindings.len() >= 64 && !replacing {
            return Err("At most 64 explicit prior bindings.".into());
        }
        if let Some(view) = view {
            if let Some(existing) = self
                .retained_views
                .iter()
                .find(|existing| existing.id == view.id)
            {
                if existing != &view {
                    return Err("The retained view identity has conflicting captured facts; clear it and choose the saved source again.".into());
                }
            } else {
                if self.retained_views.len() >= 128 {
                    return Err("Retained view limit reached.".into());
                }
                self.retained_views.push(view);
            }
        }
        self.prior_bindings.retain(|prior| {
            prior.requirement_id != binding.requirement_id
                || prior.consumer_item_id != binding.consumer_item_id
        });
        self.prior_bindings.push(binding);
        self.retained_views.retain(|view| {
            self.prior_bindings.iter().any(|prior| {
                matches!(
                    &prior.producer,
                    collagene_core::cloning::assembly::standards::declaration::ProducerBinding::Retained { view_id, .. }
                        if view_id == &view.id
                )
            })
        });
        Ok(())
    }
}
impl StandardDraft {
    pub(crate) fn source(&self, id: &str) -> Result<&SourceBinding, String> {
        self.sources
            .iter()
            .find(|entry| entry.id == id)
            .map(|entry| &entry.binding)
            .ok_or_else(|| "Captured source binding is missing; rebind the review.".into())
    }
    fn validate_review(&self, review: &ReviewDraft) -> Result<(), String> {
        if review.id.is_empty()
            || review.id.len() > 128
            || review.phase_id.is_empty()
            || review.phase_id.len() > 128
            || review.rows.len() > 128
            || review.contexts.len() > 16
            || review.prior_bindings.len() > 64
            || review
                .prior_bindings
                .iter()
                .any(|binding| binding.producer_index >= 4)
            || review.retained_views.len() > 128
            || review.profile.profile_id.is_empty()
            || review.profile.profile_id.len() > 128
            || review.profile.profile_identity.len() != 64
            || review.source_ids.is_empty()
            || review.source_ids.len() > 128
        {
            return Err("Invalid bounded standard phase declaration.".into());
        }
        let mut ids = std::collections::BTreeSet::new();
        let mut inputs = std::collections::BTreeSet::new();
        for id in &review.source_ids {
            if !ids.insert(id) || !inputs.insert(&self.source(id)?.input_id) {
                return Err("The captured review source roster repeats an identity.".into());
            }
        }
        let mut row_ids = std::collections::BTreeSet::new();
        for row in &review.rows {
            if row.id.is_empty()
                || row.id.len() > 128
                || !row_ids.insert(&row.id)
                || !ids.contains(&row.source_id)
                || row.slot.len() > 96
                || row.body_start.len() > 20
                || row.body_end.len() > 20
                || row.interval_start.len() > 20
                || row.interval_length.len() > 20
            {
                return Err("An item or its captured source reference exceeds its bounds.".into());
            }
        }
        for view in &review.retained_views {
            let ViewRole::RetainedOrigin { role, event } = &view.role else {
                return Err("Only explicit retained-origin views belong in this roster.".into());
            };
            if view.id.is_empty()
                || view.id.len() > 96
                || view.roots.len() != 1
                || view.prepared_source.is_some()
                || view.axis == PartAxis::OriginalReference
                || !review.source_ids.iter().any(|id| {
                    self.source(id).is_ok_and(|source| {
                        source.role == *role
                            && source.event == *event
                            && source.input_id == view.roots[0].input_id
                            && source.event.revision == view.roots[0].source_revision
                    })
                })
            {
                return Err(
                    "Retained-origin intent differs from its exact captured operand.".into(),
                );
            }
        }
        for context in &review.contexts {
            if context.class_id.len() > 128
                || context.view_id.len() > 128
                || context.start.len() > 20
                || context.length.len() > 20
                || context.members.len() > 128
                || context.members.iter().any(|member| member.len() > 128)
            {
                return Err("Context declaration exceeds its bounds.".into());
            }
        }
        Ok(())
    }
    pub fn validate_storage(&self) -> Result<(), String> {
        collagene_core::encoding::bounded_json::preflight(self, 128 * 1024)
            .map_err(|e| e.to_string())?;
        if self.sources.len() > 128 || self.reviews.len() > 96 {
            return Err("Captured source or phase-review roster exceeds its bound.".into());
        }
        let mut source_ids = std::collections::BTreeSet::new();
        for (index, entry) in self.sources.iter().enumerate() {
            if self.sources[..index]
                .iter()
                .any(|prior| prior.binding == entry.binding)
            {
                return Err("Repeated captured guard; one exact binding must be shared.".into());
            }
            if entry.id.is_empty() || entry.id.len() > 96 || !source_ids.insert(&entry.id) {
                return Err("Invalid or repeated captured source identity.".into());
            }
            let source = &entry.binding;
            if source.role.is_empty()
                || source.role.len() > 128
                || source.input_id.is_empty()
                || source.input_id.len() > 128
                || source.event.document_id.is_empty()
                || source.event.document_id.len() > 128
                || source.event.event_id.len() > 80
                || source.event.revision.len() != 64
                || source.extra_sources.len() > 1
                || source.extra_sources.iter().any(|extra| {
                    extra.input_id.is_empty()
                        || extra.input_id.len() > 128
                        || extra.event.document_id.len() > 128
                        || extra.event.event_id.len() > 80
                        || extra.event.revision.len() != 64
                })
                || [&source.preparation_revision, &source.geometry_revision]
                    .iter()
                    .any(|pin| pin.len() != 64 || !pin.bytes().all(|byte| byte.is_ascii_hexdigit()))
            {
                return Err("Captured source guards exceed their bounds.".into());
            }
        }
        let mut used = std::collections::BTreeSet::new();
        let mut review_ids = std::collections::BTreeSet::new();
        let (mut items, mut views, mut contexts, mut priors) = (0usize, 0usize, 0usize, 0usize);
        for review in &self.reviews {
            self.validate_review(review)?;
            if !review_ids.insert(&review.id) {
                return Err("Repeated phase-review identity.".into());
            }
            used.extend(review.source_ids.iter());
            items += review.rows.iter().filter(|row| row.included).count();
            let mut axis_ids = std::collections::BTreeSet::new();
            for row in review.rows.iter().filter(|row| row.included) {
                axis_ids.insert(row.view_id(self.source(&row.source_id)?));
            }
            axis_ids.extend(review.retained_views.iter().map(|view| view.id.clone()));
            views += axis_ids.len();
            contexts += review.contexts.len();
            priors += review.prior_bindings.len();
        }
        if used != source_ids {
            return Err("Captured source table is not a closed referenced roster.".into());
        }
        if items > 256 || views > 128 || contexts > 192 || priors > 96 {
            return Err("Aggregate standard declaration bounds exceeded.".into());
        }
        Ok(())
    }
    fn collect_sources(&mut self) {
        let used = self
            .reviews
            .iter()
            .flat_map(|review| review.source_ids.iter())
            .collect::<std::collections::BTreeSet<_>>();
        self.sources.retain(|entry| used.contains(&entry.id));
    }
    /// One atomic raw-state transaction, independent of scientific compilation.
    pub(crate) fn install_review(
        &mut self,
        captured: Self,
        replace: Option<usize>,
    ) -> Result<usize, String> {
        self.validate_storage()?;
        captured.validate_storage()?;
        if captured.reviews.len() != 1
            || replace.is_some_and(|index| index >= self.reviews.len())
            || replace.is_none() && self.reviews.len() >= 96
        {
            return Err("Choose one current bounded phase review.".into());
        }
        let mut staged = self.clone();
        let replaced_id = replace.map(|index| staged.reviews.remove(index).id);
        staged.collect_sources();
        let mut mapping = std::collections::BTreeMap::new();
        for entry in captured.sources {
            let id = if let Some(existing) = staged
                .sources
                .iter()
                .find(|existing| existing.binding == entry.binding)
            {
                existing.id.clone()
            } else {
                if staged.sources.len() >= 128 {
                    return Err("Captured source table limit reached.".into());
                }
                let mut ordinal = 0;
                while staged
                    .sources
                    .iter()
                    .any(|entry| entry.id == format!("source-{ordinal}"))
                {
                    ordinal += 1;
                }
                let id = format!("source-{ordinal}");
                staged.sources.push(CapturedBinding {
                    id: id.clone(),
                    binding: entry.binding,
                });
                id
            };
            mapping.insert(entry.id, id);
        }
        let mut review = captured
            .reviews
            .into_iter()
            .next()
            .ok_or("Missing captured phase review.")?;
        for id in &mut review.source_ids {
            *id = mapping
                .get(id)
                .ok_or("Missing captured source mapping.")?
                .clone();
        }
        for row in &mut review.rows {
            row.source_id = mapping
                .get(&row.source_id)
                .ok_or("Missing item source mapping.")?
                .clone();
        }
        let index = if let Some(index) = replace {
            review.id = replaced_id.ok_or("Missing replaced review identity.")?;
            staged.reviews.insert(index, review);
            index
        } else {
            let mut ordinal = 1;
            while staged
                .reviews
                .iter()
                .any(|review| review.id == format!("review-{ordinal}"))
            {
                ordinal += 1;
            }
            review.id = format!("review-{ordinal}");
            let index = staged.reviews.len();
            staged.reviews.push(review);
            index
        };
        staged.collect_sources();
        staged.validate_storage()?;
        *self = staged;
        Ok(index)
    }
    pub(crate) fn remove_review(&mut self, index: usize) -> Result<(), String> {
        self.validate_storage()?;
        if index >= self.reviews.len() {
            return Err("Choose a phase review.".into());
        }
        self.reviews.remove(index);
        self.collect_sources();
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
    fn validate_retained_view(
        view: &ViewDeclaration,
        input_id: &str,
        slot: &super::model::Slot,
        preparation: &crate::cloning::preparation::cloning_methods_model::OverlapInput,
    ) -> Result<(), String> {
        let ViewRole::RetainedOrigin { event, .. } = &view.role else {
            return Err("Select an actual saved-origin view.".into());
        };
        if view.roots.len() != 1 || view.roots[0].input_id != input_id {
            return Err("This operand has no explicitly selected saved origin; primary and bottom inputs stay distinct.".into());
        }
        let selected=slot.material_origin.as_ref().ok_or("Select a saved origin in the source controls first; original reference does not qualify.")?;
        if preparation.run_origin.as_ref() != Some(selected)
            || selected.event() != event
            || slot.captured.as_ref().map(|source| &source.source.binding) != Some(event)
            || view.roots[0].source_revision != event.revision
        {
            return Err(
                "The selected saved origin, exact event or operand changed; rebind the phase."
                    .into(),
            );
        }
        Ok(())
    }
    /// Cheap chooser metadata only; no workspace snapshot, molecule copy or replay.
    pub(crate) fn retained_choices(
        &self,
        draft: &Draft,
        index: usize,
    ) -> Result<Vec<RetainedChoice>, String> {
        let review = self.reviews.get(index).ok_or("Choose a phase review.")?;
        let roles = draft.methods.role_ids(draft.slots.len())?;
        let mut choices = Vec::new();
        for ((slot, preparation), role) in draft.slots.iter().zip(&draft.methods.rows).zip(roles) {
            let Some(selected) = &slot.material_origin else {
                continue;
            };
            let Some(captured) = &slot.captured else {
                continue;
            };
            if preparation.run_origin.as_ref() != Some(selected)
                || selected.event() != &captured.source.binding
                || !review.source_ids.iter().any(|id| {
                    self.source(id).is_ok_and(|source| {
                        source.role == role.role
                            && source.input_id == role.input_id
                            && source.event == captured.source.binding
                    })
                })
            {
                continue;
            }
            let key = Self::binding_revision(&(
                "retained-standard-choice-1",
                &role.role,
                &role.input_id,
                &captured.source.binding,
                selected.revision(),
            ))?;
            choices.push(RetainedChoice {
                label: format!(
                    "{} · {} · saved event {}",
                    captured.source.name,
                    role.role,
                    captured
                        .source
                        .binding
                        .event_id
                        .chars()
                        .take(12)
                        .collect::<String>()
                ),
                view: ViewDeclaration {
                    id: format!("retained-{key}"),
                    role: ViewRole::RetainedOrigin {
                        role: role.role,
                        event: captured.source.binding.clone(),
                    },
                    roots: vec![InputAnchor {
                        input_id: role.input_id,
                        source_revision: captured.source.binding.revision.clone(),
                    }],
                    axis: PartAxis::PreparedTop,
                    prepared_source: None,
                },
                key,
            });
        }
        Ok(choices)
    }
    pub(crate) fn current_prior(
        &self,
        draft: &Draft,
        index: usize,
        profiles: &[collagene_core::cloning::assembly::standards::ProfileSummary],
        requirement_id: &str,
        producer_index: usize,
        consumer_id: &str,
        producer_id: &str,
    ) -> Result<PriorBinding, String> {
        self.validate_sources(draft)?;
        let review = self.reviews.get(index).ok_or("Choose a phase review.")?;
        let profile = profiles
            .iter()
            .find(|profile| {
                profile.profile_id == review.profile.profile_id
                    && profile.profile_identity == review.profile.profile_identity
            })
            .ok_or("The exact profile changed; recapture the review.")?;
        let requirement = profile
            .definition
            .phases
            .iter()
            .find(|phase| phase.id == review.phase_id)
            .and_then(|phase| {
                phase
                    .prior_requirements
                    .iter()
                    .find(|requirement| requirement.id == requirement_id)
            })
            .ok_or("Choose a requirement from this exact phase.")?;
        let selected = requirement
            .producers
            .get(producer_index)
            .ok_or("Choose an allowed producer path.")?
            .resolve(&review.profile.profile_id, &review.profile.profile_identity);
        if !review.rows.iter().any(|row| {
            row.included && row.id == consumer_id && row.slot == requirement.consumer_slot
        }) {
            return Err("Choose a consumer item with the required slot.".into());
        }
        let actual = self
            .reviews
            .iter()
            .find(|review| review.id == producer_id)
            .ok_or("Choose an actual producer phase review.")?;
        if actual.profile.profile_id != selected.profile_id
            || actual.profile.profile_identity != selected.profile_identity
            || actual.phase_id != selected.phase_id
        {
            return Err("The selected review does not match the allowed producer path.".into());
        }
        Ok(PriorBinding {
            requirement_id: requirement_id.to_owned(),
            producer_index,
            consumer_item_id: consumer_id.to_owned(),
            producer:
                collagene_core::cloning::assembly::standards::declaration::ProducerBinding::Review {
                    review_id: producer_id.to_owned(),
                },
        })
    }
    pub(crate) fn retained_prior(
        &self,
        draft: &Draft,
        index: usize,
        profiles: &[collagene_core::cloning::assembly::standards::ProfileSummary],
        requirement_id: &str,
        producer_index: usize,
        consumer_id: &str,
        choice_key: &str,
    ) -> Result<(PriorBinding, ViewDeclaration), String> {
        self.validate_sources(draft)?;
        let review = self.reviews.get(index).ok_or("Choose a phase review.")?;
        let profile = profiles
            .iter()
            .find(|p| {
                p.profile_id == review.profile.profile_id
                    && p.profile_identity == review.profile.profile_identity
            })
            .ok_or("The exact profile changed; recapture the review.")?;
        let phase = profile
            .definition
            .phases
            .iter()
            .find(|p| p.id == review.phase_id)
            .ok_or("Choose a phase.")?;
        let requirement = phase
            .prior_requirements
            .iter()
            .find(|r| r.id == requirement_id)
            .ok_or("Choose a requirement.")?;
        if !review.rows.iter().any(|row| {
            row.included && row.id == consumer_id && row.slot == requirement.consumer_slot
        }) {
            return Err("Choose a consumer item with the required slot.".into());
        }
        let choice = self
            .retained_choices(draft, index)?
            .into_iter()
            .find(|c| c.key == choice_key)
            .ok_or("The saved source changed; choose it again.")?;
        let selected = requirement
            .producers
            .get(producer_index)
            .ok_or("Choose an allowed producer path.")?
            .resolve(&review.profile.profile_id, &review.profile.profile_identity);
        let profile = ProfileRef {
            profile_id: selected.profile_id.to_owned(),
            profile_identity: selected.profile_identity.to_owned(),
        };
        Ok((
            PriorBinding {
                requirement_id: requirement_id.to_owned(),
                producer_index,
                consumer_item_id: consumer_id.to_owned(),
                producer: collagene_core::cloning::assembly::standards::declaration::ProducerBinding::Retained {
                    view_id: choice.view.id.clone(),
                    profile,
                    phase_id: selected.phase_id.to_owned(),
                    output_context_id: selected.output_context_id.to_owned(),
                },
            },
            choice.view,
        ))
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
        source: &SourceBinding,
        slot: &super::model::Slot,
        preparation: &crate::cloning::preparation::cloning_methods_model::OverlapInput,
        revisions: &(String, String),
        extra_sources: &[SourceAnchor],
    ) -> Result<(), String> {
        if slot.captured.as_ref().map(|c| &c.source.binding) != Some(&source.event)
            || slot.selector != source.selector
            || preparation.preparation != source.preparation
            || preparation.reverse != source.preparation_reverse
            || revisions.0 != source.preparation_revision
            || revisions.1 != source.geometry_revision
            || source.extra_sources != extra_sources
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
            if review.retained_views.iter().any(|view|!matches!(&view.role,ViewRole::RetainedOrigin {role,..} if roles.iter().any(|r|&r.role==role))) {
                return Err("Retained producer role is no longer in the captured source roster.".into());
            }
            if roles.len() != review.source_ids.len()
                || roles.iter().any(|role| {
                    !review.source_ids.iter().any(|id| {
                        self.source(id).is_ok_and(|source| {
                            source.role == role.role && source.input_id == role.input_id
                        })
                    })
                })
            {
                return Err("The captured source roster changed; rebind the phase review.".into());
            }
            for id in &review.source_ids {
                let source = self.source(id)?;
                let index = roles
                    .iter()
                    .position(|r| r.role == source.role && r.input_id == source.input_id)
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
                for view in review.retained_views.iter().filter(|view|matches!(&view.role,ViewRole::RetainedOrigin {role,..} if role==&source.role)) {
                    Self::validate_retained_view(view,&source.input_id,&choice.slot,preparation)?;
                }
                let extra = Self::extra_sources(&construct.edits.methods, index, &choice.slot)?;
                Self::validate_binding(
                    source,
                    &choice.slot,
                    preparation,
                    &revisions[&index],
                    &extra,
                )?;
            }
        }
        Ok(())
    }

    pub fn capture(draft: &Draft, profile: ProfileRef, phase_id: String) -> Result<Self, String> {
        let roles = draft.methods.role_ids(draft.slots.len())?;
        let mut sources = Vec::new();
        let mut rows = Vec::new();
        for (index, ((slot, preparation), role)) in draft
            .slots
            .iter()
            .zip(&draft.methods.rows)
            .zip(roles)
            .enumerate()
        {
            let captured = slot
                .captured
                .as_ref()
                .ok_or("Capture every declared source first.")?;
            let id = format!("source-{index}");
            sources.push(CapturedBinding {
                id: id.clone(),
                binding: SourceBinding {
                    role: role.role.clone(),
                    input_id: role.input_id,
                    event: captured.source.binding.clone(),
                    extra_sources: Self::extra_sources(&draft.methods, index, slot)?,
                    selector: slot.selector.clone(),
                    preparation: preparation.preparation,
                    preparation_reverse: preparation.reverse,
                    preparation_revision: Self::preparation_revision(preparation)?,
                    geometry_revision: Self::geometry_revision(slot)?,
                },
            });
            rows.push(Row {
                id: role.role,
                included: true,
                assembled_product: false,
                source_id: id,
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
            });
        }
        let result = Self {
            reviews: vec![ReviewDraft {
                id: "review-1".into(),
                source_ids: sources.iter().map(|source| source.id.clone()).collect(),
                profile,
                phase_id,
                rows,
                contexts: Vec::new(),
                prior_bindings: Vec::new(),
                retained_views: Vec::new(),
            }],
            sources,
        };
        result.validate_storage()?;
        Ok(result)
    }
    /// Reordering retains exact identities, but source/geometry changes need an
    /// explicit new binding; old numeric body offsets are never reinterpreted.
    pub fn validate_sources(&self, draft: &Draft) -> Result<(), String> {
        self.validate_storage()?;
        let roles = draft.methods.role_ids(draft.slots.len())?;
        let mut revisions = std::collections::BTreeMap::new();
        for review in &self.reviews {
            if review.retained_views.iter().any(|view|!matches!(&view.role,ViewRole::RetainedOrigin {role,..} if roles.iter().any(|r|&r.role==role))) {
                return Err("Retained producer role is no longer in the captured source roster.".into());
            }
            if roles.len() != review.source_ids.len()
                || roles.iter().any(|role| {
                    !review.source_ids.iter().any(|id| {
                        self.source(id).is_ok_and(|source| {
                            source.role == role.role && source.input_id == role.input_id
                        })
                    })
                })
            {
                return Err("The captured source roster changed; rebind the phase review.".into());
            }
            for id in &review.source_ids {
                let source = self.source(id)?;
                let index = roles
                    .iter()
                    .position(|r| r.role == source.role && r.input_id == source.input_id)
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
                for view in review.retained_views.iter().filter(|view|matches!(&view.role,ViewRole::RetainedOrigin {role,..} if role==&source.role)) {
                    Self::validate_retained_view(view,&source.input_id,slot,preparation)?;
                }
                let extra = Self::extra_sources(&draft.methods, index, slot)?;
                Self::validate_binding(source, slot, preparation, &revisions[&index], &extra)?;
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
            // Every guard in the explicit capture roster remains binding,
            // including inactive items and every paired operand.
            for id in &review.source_ids {
                let source = self.source(id)?;
                let index = roles
                    .iter()
                    .position(|role| role.role == source.role && role.input_id == source.input_id)
                    .ok_or("A captured source role changed; rebind the phase.")?;
                let preparation = &methods.rows[index];
                if source.preparation != preparation.preparation
                    || source.preparation_reverse != preparation.reverse
                    || source.preparation_revision != preparation_revisions[index]
                {
                    return Err("A preparation changed; explicitly rebind the declaration.".into());
                }
            }
            // Preserve actual role order and each role's explicit item order.
            for role in &roles {
                for row in review.rows.iter().filter(|row| row.included) {
                    let source = self.source(&row.source_id)?;
                    if source.role != role.role || source.input_id != role.input_id {
                        continue;
                    }
                    let view_id = row.view_id(source);
                    if !views.iter().any(|view| view.id == view_id) {
                        let mut roots = if row.assembled_product {
                            // The final view's roots belong to THIS capture epoch,
                            // never all source-table entries or the current draft.
                            let mut roots = Vec::new();
                            for id in &review.source_ids {
                                let captured = self.source(id)?;
                                roots.push(InputAnchor {
                                    input_id: captured.input_id.clone(),
                                    source_revision: captured.event.revision.clone(),
                                });
                                roots.extend(captured.extra_sources.iter().map(|extra| {
                                    InputAnchor {
                                        input_id: extra.input_id.clone(),
                                        source_revision: extra.event.revision.clone(),
                                    }
                                }));
                            }
                            roots
                        } else {
                            let mut roots = vec![InputAnchor {
                                input_id: source.input_id.clone(),
                                source_revision: source.event.revision.clone(),
                            }];
                            if row.axis != PartAxis::OriginalReference {
                                roots.extend(source.extra_sources.iter().map(|extra| {
                                    InputAnchor {
                                        input_id: extra.input_id.clone(),
                                        source_revision: extra.event.revision.clone(),
                                    }
                                }));
                            }
                            roots
                        };
                        roots.sort_by(|left, right| left.input_id.cmp(&right.input_id));
                        roots.dedup();
                        if row.assembled_product && row.axis == PartAxis::OriginalReference {
                            return Err(
                                "An assembled product needs an actual native strand axis.".into()
                            );
                        }
                        views.push(ViewDeclaration {
                            id: view_id.clone(),
                            role: if row.assembled_product {
                                ViewRole::FinalProduct
                            } else {
                                ViewRole::Part(source.role.clone())
                            },
                            roots,
                            axis: row.axis,
                            prepared_source: None,
                        });
                    }
                    let interval = match row.axis {
                        PartAxis::OriginalReference if row.whole_axis => {
                            let (start, end, _) = source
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
            views.extend(review.retained_views.iter().cloned());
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
                standard.sources.iter().flat_map(|entry| {
                    std::iter::once(&entry.binding.event).chain(
                        entry
                            .binding
                            .extra_sources
                            .iter()
                            .map(|source| &source.event),
                    )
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
