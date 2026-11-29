use super::*;
value! {
    pub struct ProfileRef {
        pub profile_id: String,
        pub profile_identity: String,
    }
}
value! {
    #[derive(Copy)]
    pub enum PartAxis {
        OriginalReference,
        PreparedTop,
        PreparedBottom,
    }
}
value! {
    #[derive(Copy)]
    pub enum PartInterval {
        Full,
        Range { start: usize, length: usize },
    }
}
impl PartInterval {
    pub(super) fn resolve(self, length: usize) -> Span {
        match self {
            Self::Full => Span { start: 0, length },
            Self::Range { start, length } => Span { start, length },
        }
    }
}
value! {
    pub struct InputAnchor {
        pub input_id: String,
        pub source_revision: String,
    }
}
value! {
    pub enum ViewRole {
        Part(String),
        RetainedOrigin {
            role: String,
            event: crate::material::lineage::EventBinding,
        },
        FinalProduct,
    }
}
/// Actual compiler receipts for one role; not a serialized alternate plan.
pub(crate) struct CompiledRole<'a> {
    pub role: &'a str,
    pub prepared_source: &'a Source,
    pub first_step: Option<usize>,
}
impl CompiledRole<'_> {
    pub(super) fn retained_source(
        &self,
        plan: &DesignPlan,
        view: &ViewDeclaration,
    ) -> Option<Source> {
        let index = self.first_step?;
        if !view.retained_source_matches(plan, index) {
            return None;
        }
        Some(Source::Step(index))
    }
}
impl ViewDeclaration {
    pub(super) fn retained_source_matches(&self, plan: &DesignPlan, index: usize) -> bool {
        let ViewRole::RetainedOrigin { event, .. } = &self.role else {
            return false;
        };
        let Some(anchor) = self.roots.first() else {
            return false;
        };
        if self.roots.len() != 1 {
            return false;
        }
        let Some(input) = plan.inputs.iter().find(|input| input.id == anchor.input_id) else {
            return false;
        };
        if input.revision != anchor.source_revision || event.revision != anchor.source_revision {
            return false;
        }
        let (template, actual_event) = match plan.steps.get(index) {
            Some(crate::planning::plan::Operation::ReconstructRunProduct { template, origin }) => {
                (template, &origin.selection.event)
            }
            Some(crate::planning::plan::Operation::ReconstructMaterial { template, origin }) => {
                (template, &origin.product)
            }
            _ => return false,
        };
        template == &Source::Input(anchor.input_id.clone()) && actual_event == event
    }
}
impl ViewRole {
    fn validate(&self) -> Result<(), Error> {
        match self {
            Self::Part(role) => {
                if text(role, 96) {
                    Ok(())
                } else {
                    Err(bad("part role"))
                }
            }
            Self::RetainedOrigin { role, event } => {
                if !text(role, 96) {
                    return Err(bad("retained origin role"));
                }
                crate::material::run::event_shape(event)
            }
            Self::FinalProduct => Ok(()),
        }
    }
}
value! {
    pub struct ViewDeclaration {
        pub id: String,
        pub role: ViewRole,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, InputAnchor, 128>")]
        pub roots: Vec<InputAnchor>,
        pub axis: PartAxis,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub prepared_source: Option<Source>,
    }
}
value! {
    pub struct DeclaredItem {
        pub id: String,
        pub slot: String,
        pub view_id: String,
        pub interval: PartInterval,
        pub reverse: bool,
        pub body_start: usize,
        pub body_end: usize,
    }
}
value! {
    pub struct DeclaredContext {
        pub class_id: String,
        pub view_id: String,
        pub interval: PartInterval,
        pub reverse: bool,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
        pub members: Vec<String>,
    }
}
value! {
    pub enum ProducerBinding {
        Review {
            review_id: String,
        },
        Retained {
            view_id: String,
            profile: ProfileRef,
            phase_id: String,
            output_context_id: String,
        },
    }
}
value! {
    pub struct PriorBinding {
        pub requirement_id: String,
        pub consumer_item_id: String,
        pub producer_index: usize,
        pub producer: ProducerBinding,
    }
}
value! {
    pub struct ReviewDeclaration {
        pub id: String,
        pub profile: ProfileRef,
        pub phase_id: String,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ViewDeclaration, 128>")]
        pub views: Vec<ViewDeclaration>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, DeclaredItem, 128>")]
        pub items: Vec<DeclaredItem>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, DeclaredContext, 16>")]
        pub contexts: Vec<DeclaredContext>,
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, PriorBinding, 64>")]
        pub prior_bindings: Vec<PriorBinding>,
    }
}
value! {
    pub struct Declaration {
        #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, ReviewDeclaration, 96>")]
        pub reviews: Vec<ReviewDeclaration>,
        pub limits: DeclarationLimits,
    }
}
impl ProfileRef {
    pub fn validate(&self) -> Result<(), Error> {
        if !text(&self.profile_id, 128) || !hash(&self.profile_identity) {
            return Err(bad("profile identity"));
        }
        Ok(())
    }
}
fn source_shape(source: &Source) -> Result<(), Error> {
    match source {
        Source::Input(id) if text(id, 128) => Ok(()),
        Source::Step(index) if *index < 1000 => Ok(()),
        _ => Err(bad("native source locator")),
    }
}
impl Declaration {
    pub fn validate(&self) -> Result<(), Error> {
        if self.reviews.is_empty() || self.reviews.len() > 96 {
            return Err(Error::TooLarge);
        }
        bounded_json::preflight(self, MAX_DECLARATION_BYTES)?;
        self.limits.validate()?;
        let mut ids = BTreeSet::new();
        let (mut views, mut items, mut contexts, mut priors, mut roots) =
            (0usize, 0usize, 0usize, 0usize, 0usize);
        for review in &self.reviews {
            review.profile.validate()?;
            if !text(&review.id, 96)
                || !ids.insert(&review.id)
                || !text(&review.phase_id, 96)
                || review.views.is_empty()
                || review.views.len() > 128
                || review.items.is_empty()
                || review.items.len() > 128
                || review.contexts.len() > 16
                || review.prior_bindings.len() > 64
            {
                return Err(bad("phase review roster"));
            }
            views += review.views.len();
            items += review.items.len();
            contexts += review.contexts.len();
            priors += review.prior_bindings.len();
            let mut axes = BTreeSet::new();
            for view in &review.views {
                if !text(&view.id, 96)
                    || !axes.insert(&view.id)
                    || view.role.validate().is_err()
                    || view.roots.is_empty()
                    || view.roots.len() > 128
                    || (matches!(view.role, ViewRole::FinalProduct)
                        && view.axis == PartAxis::OriginalReference)
                {
                    return Err(bad("view roster/roots"));
                }
                roots += view.roots.len();
                let mut anchors = BTreeSet::new();
                for root in &view.roots {
                    if !text(&root.input_id, 128)
                        || !hash(&root.source_revision)
                        || !anchors.insert(&root.input_id)
                    {
                        return Err(bad("duplicate/invalid root anchor"));
                    }
                }
                if let ViewRole::RetainedOrigin { event, .. } = &view.role {
                    if view.roots.len() != 1
                        || view.axis == PartAxis::OriginalReference
                        || view.roots[0].source_revision != event.revision
                    {
                        return Err(bad(
                            "retained origin requires its exact single input/event and native axis",
                        ));
                    }
                }
                if view.axis == PartAxis::OriginalReference
                    && (view.roots.len() != 1 || view.prepared_source.is_some())
                {
                    return Err(bad("original view requires exactly one original root"));
                }
                if let Some(source) = &view.prepared_source {
                    source_shape(source)?;
                }
            }
            let mut item_ids = BTreeSet::new();
            for item in &review.items {
                if !text(&item.id, 96)
                    || !item_ids.insert(&item.id)
                    || !text(&item.slot, 96)
                    || !axes.contains(&item.view_id)
                {
                    return Err(bad("item identity/view"));
                }
            }
            let mut classes = BTreeSet::new();
            for context in &review.contexts {
                if !text(&context.class_id, 96)
                    || !classes.insert(&context.class_id)
                    || !axes.contains(&context.view_id)
                    || context.members.len() > 128
                {
                    return Err(bad("context identity/view"));
                }
                let mut members = BTreeSet::new();
                for member in &context.members {
                    if !item_ids.contains(member) || !members.insert(member) {
                        return Err(bad("context member identity"));
                    }
                }
            }
            let mut prior_ids = BTreeSet::new();
            for prior in &review.prior_bindings {
                if prior.producer_index >= 4
                    || !text(&prior.requirement_id, 96)
                    || !item_ids.contains(&prior.consumer_item_id)
                    || !prior_ids.insert((&prior.requirement_id, &prior.consumer_item_id))
                {
                    return Err(bad("prior binding"));
                }
                match &prior.producer {
                    ProducerBinding::Review { review_id } => {
                        if !text(review_id, 96) {
                            return Err(bad("producer review"));
                        }
                    }
                    ProducerBinding::Retained {
                        view_id,
                        profile,
                        phase_id,
                        output_context_id,
                    } => {
                        profile.validate()?;
                        if !text(phase_id, 96) || !text(output_context_id, 96) {
                            return Err(bad("retained producer phase"));
                        }
                        review
                            .views
                            .iter()
                            .find(|view| view.id == *view_id)
                            .ok_or_else(|| bad("retained producer view missing"))?;
                    }
                }
            }
        }
        if views > 128 || items > 256 || contexts > 192 || priors > 96 || roots > 1024 {
            return Err(Error::TooLarge);
        }
        // Declarative review dependencies are a finite DAG, not implicit execution order.
        let mut done = BTreeSet::new();
        while done.len() < self.reviews.len() {
            let before = done.len();
            for review in &self.reviews {
                if done.contains(&review.id) {
                    continue;
                }
                if review
                    .prior_bindings
                    .iter()
                    .all(|prior| match &prior.producer {
                        ProducerBinding::Review { review_id } => done.contains(review_id),
                        ProducerBinding::Retained { .. } => true,
                    })
                {
                    done.insert(&review.id);
                }
            }
            if before == done.len() {
                return Err(bad("missing/cyclic producer review"));
            }
        }
        Ok(())
    }
    pub fn revision(&self) -> Result<String, Error> {
        self.validate()?;
        bounded_json::hash(&(DECLARED_ENGINE, self))
    }
    pub fn remap_sources(&mut self, mapping: &[Option<usize>]) {
        for review in &mut self.reviews {
            for view in &mut review.views {
                if let Some(Source::Step(index)) = view.prepared_source.as_ref() {
                    view.prepared_source = mapping.get(*index).copied().flatten().map(Source::Step);
                }
            }
        }
    }
    pub fn bind_compiled_product(&mut self, plan: &DesignPlan) -> Result<(), Error> {
        self.validate()?;
        if !self.reviews.iter().any(|review| {
            review
                .views
                .iter()
                .any(|view| matches!(view.role, ViewRole::FinalProduct))
        }) {
            return Ok(());
        }
        let Some(index) = plan.steps.len().checked_sub(1) else {
            return Err(bad("compiled plan has no designated final product"));
        };
        let source = Source::Step(index);
        let roots = resolve::dependency_roots(plan, &source, &mut 0)?;
        for review in &self.reviews {
            for view in &review.views {
                if matches!(view.role, ViewRole::FinalProduct)
                    && (view.axis == PartAxis::OriginalReference
                        || !same_roots(&view.roots, &roots)
                        || view
                            .prepared_source
                            .as_ref()
                            .is_some_and(|bound| bound != &source))
                {
                    return Err(bad(
                        "assembled-product intent differs from actual final producer/roots",
                    ));
                }
            }
        }
        for review in &mut self.reviews {
            for view in &mut review.views {
                if matches!(view.role, ViewRole::FinalProduct) {
                    view.prepared_source = Some(source.clone());
                }
            }
        }
        Ok(())
    }
    pub(crate) fn bind_prepared_rows<'a>(
        &mut self,
        plan: &DesignPlan,
        rows: impl IntoIterator<Item = CompiledRole<'a>>,
    ) -> Result<(), Error> {
        self.validate()?;
        let mut bindings = BTreeMap::new();
        let mut work = 0;
        for row in rows {
            let roots = resolve::dependency_roots(plan, row.prepared_source, &mut work)?;
            if bindings.insert(row.role, (roots, row)).is_some() {
                return Err(bad("duplicate compiled role"));
            }
        }
        for review in &mut self.reviews {
            for view in &mut review.views {
                if view.axis == PartAxis::OriginalReference
                    || matches!(view.role, ViewRole::FinalProduct)
                {
                    continue;
                }
                let resolved = match &view.role {
                    ViewRole::Part(role) => match bindings.get(role.as_str()) {
                        Some((roots, row)) if same_roots(&view.roots, roots) => {
                            Some(row.prepared_source.clone())
                        }
                        Some(_) => {
                            return Err(bad("prepared intent differs from exact compiler roots"));
                        }
                        None => None,
                    },
                    ViewRole::RetainedOrigin { role, .. } => bindings
                        .get(role.as_str())
                        .and_then(|(_, row)| row.retained_source(plan, view)),
                    ViewRole::FinalProduct => continue,
                };
                if view
                    .prepared_source
                    .as_ref()
                    .is_some_and(|actual| Some(actual) != resolved.as_ref())
                {
                    return Err(bad(
                        "declared source differs from actual canonical role stage",
                    ));
                }
                view.prepared_source = resolved;
            }
        }
        Ok(())
    }
    pub(crate) fn validate_prepared_rows<'a>(
        &self,
        plan: &DesignPlan,
        rows: impl IntoIterator<Item = CompiledRole<'a>>,
    ) -> Result<(), Error> {
        self.validate()?;
        let mut expected = self.clone();
        expected.bind_prepared_rows(plan, rows)?;
        if expected != *self {
            return Err(bad("compiled locators differ from actual role stages"));
        }
        Ok(())
    }
    pub fn validate_compiled_intent(&self, intent: &Self, plan: &DesignPlan) -> Result<(), Error> {
        self.validate()?;
        intent.validate()?;
        let mut unbound = self.clone();
        let mut work = 0;
        for (review, expected) in unbound.reviews.iter_mut().zip(&intent.reviews) {
            for (view, expected) in review.views.iter_mut().zip(&expected.views) {
                if let Some(source) = &view.prepared_source {
                    let roots = resolve::dependency_roots(plan, source, &mut work)?;
                    if !same_roots(&roots, &view.roots) {
                        return Err(bad("compiled view has foreign roots"));
                    }
                }
                if expected.prepared_source.is_none() {
                    view.prepared_source = None;
                }
            }
        }
        if unbound != *intent {
            return Err(bad("compiled phase/context intent changed"));
        }
        Ok(())
    }
}
pub(super) fn same_roots(left: &[InputAnchor], right: &[InputAnchor]) -> bool {
    left.len() == right.len() && left.iter().all(|a| right.contains(a))
}
value! {
    pub struct DuplexGeometry {
        pub top_length: usize,
        pub bottom_length: usize,
        pub bottom_start: i64,
        pub nick_count: usize,
    }
}
value! {
    pub enum CoordinateBinding {
        OriginalReference {
            view_id: String,
            axis_id: String,
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, InputAnchor, 128>")]
            roots: Vec<InputAnchor>,
            source_revision: String,
            source_length: usize,
            topology: Topology,
        },
        PreparedStrand {
            view_id: String,
            axis_id: String,
            #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, InputAnchor, 128>")]
            roots: Vec<InputAnchor>,
            step_index: usize,
            product_revision: String,
            state_revision: String,
            view_revision: String,
            strand: Strand,
            source_length: usize,
            topology: Topology,
            geometry: DuplexGeometry,
        },
    }
}
impl CoordinateBinding {
    pub fn view_id(&self) -> &str {
        match self {
            Self::OriginalReference { view_id, .. } | Self::PreparedStrand { view_id, .. } => {
                view_id
            }
        }
    }
    pub fn axis_id(&self) -> &str {
        match self {
            Self::OriginalReference { axis_id, .. } | Self::PreparedStrand { axis_id, .. } => {
                axis_id
            }
        }
    }
    pub fn roots(&self) -> &[InputAnchor] {
        match self {
            Self::OriginalReference { roots, .. } | Self::PreparedStrand { roots, .. } => roots,
        }
    }
    pub fn source_length(&self) -> usize {
        match self {
            Self::OriginalReference { source_length, .. }
            | Self::PreparedStrand { source_length, .. } => *source_length,
        }
    }
    pub fn topology(&self) -> Topology {
        match self {
            Self::OriginalReference { topology, .. } | Self::PreparedStrand { topology, .. } => {
                *topology
            }
        }
    }
    pub fn view_revision(&self) -> &str {
        match self {
            Self::OriginalReference {
                source_revision, ..
            } => source_revision,
            Self::PreparedStrand { view_revision, .. } => view_revision,
        }
    }
    pub fn axis(&self) -> PartAxis {
        match self {
            Self::OriginalReference { .. } => PartAxis::OriginalReference,
            Self::PreparedStrand {
                strand: Strand::Top,
                ..
            } => PartAxis::PreparedTop,
            Self::PreparedStrand {
                strand: Strand::Bottom,
                ..
            } => PartAxis::PreparedBottom,
        }
    }
    pub fn native_source(&self) -> Source {
        match self {
            Self::OriginalReference { roots, .. } => Source::Input(roots[0].input_id.clone()),
            Self::PreparedStrand { step_index, .. } => Source::Step(*step_index),
        }
    }
    pub(super) fn validate(&self) -> Result<(), Error> {
        if !text(self.view_id(), 96)
            || !text(self.axis_id(), 96)
            || self.roots().is_empty()
            || self.roots().len() > 128
            || self.source_length() == 0
            || self.source_length() > collagene_model::MAX_SEQUENCE_LEN
            || !hash(self.view_revision())
        {
            return Err(bad("coordinate axis"));
        }
        if self.axis_id() != axis_id(&self.native_source(), self.axis())? {
            return Err(bad("canonical native axis identity"));
        }
        let mut roots = BTreeSet::new();
        for anchor in self.roots() {
            if !text(&anchor.input_id, 128)
                || !hash(&anchor.source_revision)
                || !roots.insert(&anchor.input_id)
            {
                return Err(bad("coordinate roots"));
            }
        }
        if let Self::PreparedStrand {
            step_index,
            product_revision,
            state_revision,
            strand,
            geometry,
            ..
        } = self
        {
            let n = if *strand == Strand::Top {
                geometry.top_length
            } else {
                geometry.bottom_length
            };
            if *step_index >= 1000
                || !hash(product_revision)
                || !hash(state_revision)
                || n != self.source_length()
                || geometry.top_length > 1_000_000
                || geometry.bottom_length > 1_000_000
                || geometry.bottom_start.unsigned_abs() > collagene_model::MAX_SEQUENCE_LEN as u64
                || geometry.nick_count > 10_000
            {
                return Err(bad("coordinate native geometry"));
            }
        } else if self.roots().len() != 1 {
            return Err(bad("original coordinate roots"));
        }
        Ok(())
    }
    pub(super) fn validate_view(&self, view: &ViewDeclaration) -> Result<(), Error> {
        self.validate()?;
        if self.view_id() != view.id
            || self.axis() != view.axis
            || !same_roots(self.roots(), &view.roots)
            || (view.axis != PartAxis::OriginalReference
                && view.prepared_source.as_ref() != Some(&self.native_source()))
        {
            return Err(bad("coordinate view changed"));
        }
        Ok(())
    }
}
value! {
    pub struct MappedInterval {
        pub review_index: usize,
        #[serde(deserialize_with = "crate::encoding::required_option")]
        #[cfg_attr(feature = "json-schema", schemars(required))]
        pub item_index: Option<usize>,
        pub view_id: String,
        pub axis: PartAxis,
        pub start: usize,
        pub end: usize,
        pub reverse: bool,
    }
}

pub(super) fn axis_id(source: &Source, axis: PartAxis) -> Result<String, Error> {
    Ok(format!(
        "axis-{}",
        bounded_json::hash(&(DECLARED_ENGINE, source, axis))?
    ))
}
