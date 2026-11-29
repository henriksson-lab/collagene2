//! One bounded position/length solver over the actual selected stored source axis.
use super::{
    ComplementarityReport, MAX_OLIGO, PrimerAnalysis, ThermoConditions, analyze_primer,
    checked_primer, heterodimer, mapped_location,
};
use crate::{
    encoding::bounded_json,
    sequence::analysis::{Primer, TemplateView},
};
use collagene_model::{Alphabet, Error, Location, Molecule, Topology};
use serde::{Deserialize, Serialize};
pub const ENGINE: &str = "native-constrained-primer-design-1";
macro_rules! dto {
    ($item:item) => {
        #[derive(Debug, Clone, Serialize, Deserialize)]
        #[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
        #[serde(deny_unknown_fields)]
        $item
    };
}
fn bad(message: &str) -> Error {
    Error::Unsupported(message.into())
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub struct Span {
        pub start: usize,
        pub length: usize,
    }
}
impl Span {
    pub fn end(&self) -> Result<usize, Error> {
        self.start.checked_add(self.length).ok_or(Error::TooLarge)
    }
    fn contains(&self, other: Span) -> Result<bool, Error> {
        Ok(self.start <= other.start && other.end()? <= self.end()?)
    }
    fn overlaps(&self, other: Span) -> Result<bool, Error> {
        Ok(self.start < other.end()? && other.start < self.end()?)
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub struct BoundaryRange {
        pub min: usize,
        pub max: usize,
    }
}
dto! {
    #[derive(PartialEq)]
    pub enum AnnealingChoice {
        Search {
            five_prime_boundaries: BoundaryRange,
            min_length: usize,
            max_length: usize,
            tail: String,
        },
        Forced {
            primer: Primer,
            site: Span,
        },
    }
}
dto! {
    #[derive(PartialEq, Eq)]
    pub enum AllowedRegions {
        Window,
        Union(#[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Span,32>")] Vec<Span>),
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub struct Junction {
        pub boundary: usize,
        pub minimum_before: usize,
        pub minimum_after: usize,
    }
}
dto! {
    #[derive(PartialEq)]
    pub struct EndDesign {
        pub choice: AnnealingChoice,
        pub allowed: AllowedRegions,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Span,32>")]
        pub required_annealing_regions: Vec<Span>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Span,32>")]
        pub excluded_annealing_regions: Vec<Span>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Junction,16>")]
        pub junctions: Vec<Junction>,
    }
}
impl EndDesign {
    pub fn search(boundary: usize, min_length: usize, max_length: usize) -> Self {
        Self {
            choice: AnnealingChoice::Search {
                five_prime_boundaries: BoundaryRange {
                    min: boundary,
                    max: boundary,
                },
                min_length,
                max_length,
                tail: String::new(),
            },
            allowed: AllowedRegions::Window,
            required_annealing_regions: vec![],
            excluded_annealing_regions: vec![],
            junctions: vec![],
        }
    }
    pub fn minimum_length(&self) -> usize {
        match &self.choice {
            AnnealingChoice::Search { min_length, .. } => *min_length,
            AnnealingChoice::Forced { primer, .. } => primer.annealing.len(),
        }
    }
    pub fn maximum_length(&self) -> usize {
        match &self.choice {
            AnnealingChoice::Search { max_length, .. } => *max_length,
            AnnealingChoice::Forced { primer, .. } => primer.annealing.len(),
        }
    }
    pub fn tail(&self) -> &str {
        match &self.choice {
            AnnealingChoice::Search { tail, .. } => tail,
            AnnealingChoice::Forced { primer, .. } => &primer.tail,
        }
    }
    pub fn set_tail(&mut self, value: String) -> Result<(), Error> {
        if value.len() > MAX_OLIGO {
            return Err(Error::TooLarge);
        }
        match &mut self.choice {
            AnnealingChoice::Search { tail, .. } => {
                *tail = value;
                Ok(())
            }
            _ => Err(bad("cannot overwrite a forced ordered oligo")),
        }
    }
    pub fn limit_maximum_length(&mut self, maximum: usize) -> Result<(), Error> {
        match &mut self.choice {
            AnnealingChoice::Search {
                min_length,
                max_length,
                ..
            } if maximum >= *min_length => {
                *max_length = (*max_length).min(maximum);
                Ok(())
            }
            _ => Err(bad(
                "no searched length fits actual added bases; forced oligos cannot be resized",
            )),
        }
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub enum LengthScope {TemplateSpan, OrderedProduct}
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub struct ProductSize {
        pub scope: LengthScope,
        pub min: usize,
        pub max: usize,
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub struct DesignLimits {
        pub max_placements: usize,
        pub max_work: usize,
        pub max_materialized_bytes: usize,
        pub max_end_candidates: usize,
        pub max_report_bytes: usize,
    }
}
impl Default for DesignLimits {
    fn default() -> Self {
        Self {
            max_placements: 20000,
            max_work: 100_000_000,
            max_materialized_bytes: 2 << 20,
            max_end_candidates: 1024,
            max_report_bytes: 4 << 20,
        }
    }
}
dto! {
    #[derive(PartialEq)]
    pub struct Criteria {
        pub target_tm_c: f64,
        pub max_tm_difference_c: f64,
        pub min_gc_fraction: f64,
        pub max_gc_fraction: f64,
        pub max_homopolymer: usize,
        pub max_three_prime_complementarity: usize,
        pub conditions: ThermoConditions,
        pub max_pairs: usize,
        pub limits: DesignLimits,
    }
}
impl Default for Criteria {
    fn default() -> Self {
        Self {
            target_tm_c: 60.,
            max_tm_difference_c: 5.,
            min_gc_fraction: 0.2,
            max_gc_fraction: 0.8,
            max_homopolymer: 5,
            max_three_prime_complementarity: 3,
            conditions: ThermoConditions::default(),
            max_pairs: 20,
            limits: DesignLimits::default(),
        }
    }
}
impl Criteria {
    pub fn validate(&self) -> Result<(), Error> {
        self.conditions.validate()?;
        let limits = self.limits;
        if self.max_pairs == 0
            || self.max_pairs > 100
            || limits.max_placements == 0
            || limits.max_placements > 100000
            || limits.max_work == 0
            || limits.max_work > 200_000_000
            || limits.max_materialized_bytes == 0
            || limits.max_materialized_bytes > 16 << 20
            || limits.max_end_candidates == 0
            || limits.max_end_candidates > 4096
            || limits.max_report_bytes < 4096
            || limits.max_report_bytes > 4 << 20
            || !self.target_tm_c.is_finite()
            || !(-50.0..=100.).contains(&self.target_tm_c)
            || !self.max_tm_difference_c.is_finite()
            || !(0.0..=100.).contains(&self.max_tm_difference_c)
            || !self.min_gc_fraction.is_finite()
            || !self.max_gc_fraction.is_finite()
            || !(0.0..=1.).contains(&self.min_gc_fraction)
            || !(self.min_gc_fraction..=1.).contains(&self.max_gc_fraction)
            || self.max_homopolymer == 0
            || self.max_homopolymer > MAX_OLIGO
            || self.max_three_prime_complementarity > MAX_OLIGO
        {
            return Err(bad("invalid primer ranking criteria/resources"));
        }
        Ok(())
    }
}
dto! {
    #[derive(PartialEq)]
    pub struct PrimerSearchSettings {
        pub min_length: usize,
        pub max_length: usize,
        pub criteria: Criteria,
    }
}
impl Default for PrimerSearchSettings {
    fn default() -> Self {
        Self {
            min_length: 18,
            max_length: 30,
            criteria: Criteria::default(),
        }
    }
}
impl PrimerSearchSettings {
    pub fn validate(&self) -> Result<(), Error> {
        if self.min_length < 8
            || self.max_length > 80
            || self.min_length > self.max_length
            || self.max_length - self.min_length > 63
        {
            return Err(bad("invalid synthesis primer search lengths"));
        }
        self.criteria.validate()?;
        bounded_json::preflight(self, 64 << 10)
    }
    pub fn fixed_interval(
        &self,
        start: usize,
        end: usize,
        forward_tail: String,
        reverse_tail: String,
    ) -> Result<DesignOptions, Error> {
        let length = end
            .checked_sub(start)
            .filter(|n| *n > 0)
            .ok_or_else(|| bad("empty manufacture interval"))?;
        let mut forward = EndDesign::search(start, self.min_length, self.max_length);
        let mut reverse = EndDesign::search(end, self.min_length, self.max_length);
        forward.set_tail(forward_tail)?;
        reverse.set_tail(reverse_tail)?;
        let options = DesignOptions {
            window: Span { start, length },
            forward,
            reverse,
            required_product_regions: vec![],
            product_size: ProductSize {
                scope: LengthScope::TemplateSpan,
                min: length,
                max: length,
            },
            criteria: self.criteria.clone(),
        };
        options.validate_shape()?;
        Ok(options)
    }
}
dto! {
    #[derive(PartialEq)]
    pub struct DesignOptions {
        pub window: Span,
        pub forward: EndDesign,
        pub reverse: EndDesign,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Span,32>")]
        pub required_product_regions: Vec<Span>,
        pub product_size: ProductSize,
        pub criteria: Criteria,
    }
}
impl Default for DesignOptions {
    fn default() -> Self {
        Self {
            window: Span {
                start: 0,
                length: 100,
            },
            forward: EndDesign::search(0, 18, 30),
            reverse: EndDesign::search(100, 18, 30),
            required_product_regions: vec![],
            product_size: ProductSize {
                scope: LengthScope::TemplateSpan,
                min: 100,
                max: 100,
            },
            criteria: Criteria::default(),
        }
    }
}
impl DesignOptions {
    pub fn minimum_length(&self) -> usize {
        self.forward
            .minimum_length()
            .min(self.reverse.minimum_length())
    }
    pub fn maximum_length(&self) -> usize {
        self.forward
            .maximum_length()
            .max(self.reverse.maximum_length())
    }
    pub fn limit_maximum_length(&mut self, maximum: usize) -> Result<(), Error> {
        self.forward.limit_maximum_length(maximum)?;
        self.reverse.limit_maximum_length(maximum)
    }
    pub fn set_length_range(&mut self, min: usize, max: usize) -> Result<(), Error> {
        if !(8..=80).contains(&min) || max < min || max > 80 || max - min > 63 {
            return Err(bad("invalid searched length range"));
        }
        if !matches!(&self.forward.choice, AnnealingChoice::Search { .. })
            || !matches!(&self.reverse.choice, AnnealingChoice::Search { .. })
        {
            return Err(bad("forced primers cannot be resized"));
        }
        for end in [&mut self.forward, &mut self.reverse] {
            if let AnnealingChoice::Search {
                min_length,
                max_length,
                ..
            } = &mut end.choice
            {
                *min_length = min;
                *max_length = max;
            }
        }
        Ok(())
    }
    pub fn validate_shape(&self) -> Result<(), Error> {
        self.criteria.validate()?;
        if self.window.length == 0
            || self.window.length > collagene_model::MAX_SEQUENCE_LEN
            || self.window.end().is_err()
            || self.required_product_regions.len() > 32
            || self.product_size.min == 0
            || self.product_size.min > self.product_size.max
        {
            return Err(bad("invalid constrained-primer window/product bounds"));
        }
        for region in &self.required_product_regions {
            if region.length == 0 || !self.window.contains(*region)? {
                return Err(bad("required product region outside design window"));
            }
        }
        for end in [&self.forward, &self.reverse] {
            if end.required_annealing_regions.len() > 32
                || end.excluded_annealing_regions.len() > 32
                || end.junctions.len() > 16
            {
                return Err(Error::TooLarge);
            }
            let allowed = match &end.allowed {
                AllowedRegions::Window => &[][..],
                AllowedRegions::Union(regions) => {
                    if regions.is_empty() || regions.len() > 32 {
                        return Err(bad("allowed union must be nonempty and bounded"));
                    }
                    regions.as_slice()
                }
            };
            for region in allowed
                .iter()
                .chain(&end.required_annealing_regions)
                .chain(&end.excluded_annealing_regions)
            {
                if region.length == 0 || !self.window.contains(*region)? {
                    return Err(bad("annealing constraint outside design window"));
                }
            }
            for j in &end.junctions {
                if j.minimum_before == 0
                    || j.minimum_after == 0
                    || j.boundary <= self.window.start
                    || j.boundary >= self.window.end()?
                    || j.minimum_before
                        .checked_add(j.minimum_after)
                        .is_none_or(|n| n > MAX_OLIGO)
                {
                    return Err(bad("invalid literal source junction"));
                }
            }
            match &end.choice {
                AnnealingChoice::Search {
                    five_prime_boundaries,
                    min_length,
                    max_length,
                    tail,
                } => {
                    if *min_length < 8
                        || *max_length > 80
                        || min_length > max_length
                        || max_length - min_length > 63
                        || five_prime_boundaries.min > five_prime_boundaries.max
                        || five_prime_boundaries.min < self.window.start
                        || five_prime_boundaries.max > self.window.end()?
                    {
                        return Err(bad("invalid searched placement/length domain"));
                    }
                    checked_primer(&Primer::new("search", "ACGTACGT", tail)?)?;
                    if max_length
                        .checked_add(tail.len())
                        .is_none_or(|n| n > MAX_OLIGO)
                    {
                        return Err(Error::TooLarge);
                    }
                }
                AnnealingChoice::Forced { primer, site } => {
                    if checked_primer(primer)? != *primer {
                        return Err(bad(
                            "forced primer must retain canonical declared DNA domains",
                        ));
                    }
                    if site.length != primer.annealing.len()
                        || site.length < 8
                        || !self.window.contains(*site)?
                    {
                        return Err(bad("invalid forced annealing site/length"));
                    }
                }
            }
        }
        bounded_json::preflight(self, 64 << 10)
    }
}
/// Nested calls lend the same monotonic actual job allowance.
pub trait WorkBudget {
    fn reserve_work(&mut self, amount: usize) -> bool;
    fn reserve_material(&mut self, amount: usize) -> bool;
}
pub struct DesignBudget {
    pub work: usize,
    pub materialized_bytes: usize,
    pub max_work: usize,
    pub max_materialized_bytes: usize,
}
impl Default for DesignBudget {
    fn default() -> Self {
        Self {
            work: 0,
            materialized_bytes: 0,
            max_work: 200_000_000,
            max_materialized_bytes: 16 << 20,
        }
    }
}
impl WorkBudget for DesignBudget {
    fn reserve_work(&mut self, amount: usize) -> bool {
        let Some(n) = self
            .work
            .checked_add(amount)
            .filter(|n| *n <= self.max_work)
        else {
            return false;
        };
        self.work = n;
        true
    }
    fn reserve_material(&mut self, amount: usize) -> bool {
        let Some(n) = self
            .materialized_bytes
            .checked_add(amount)
            .filter(|n| *n <= self.max_materialized_bytes)
        else {
            return false;
        };
        self.materialized_bytes = n;
        true
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub enum SearchLimit {
        Placements,
        Work,
        Material,
        EndCandidates,
        PairWork,
        ReportBytes,
    }
}
dto! {
    #[derive(Copy, PartialEq, Eq)]
    pub enum RejectionReason {
        OutsideWindow,
        AllowedRegion,
        RequiredAnnealing,
        ExcludedAnnealing,
        Junction,
        ForcedMismatch,
        TmUnavailable,
        Gc,
        Homopolymer,
        Hairpin,
        Homodimer,
        Overlap,
        RequiredProduct,
        ProductSize,
        PairTm,
        PairDimer,
    }
}
dto! {
    pub struct Rejection {
        pub reason: RejectionReason,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema", schemars(schema_with = "crate::encoding::schema::required_nullable::<bool>"))]
        pub reverse: Option<bool>,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema", schemars(schema_with = "crate::encoding::schema::required_nullable::<Span>"))]
        pub site: Option<Span>,
    }
}
dto! {
    pub struct RejectionCount {
        pub reason: RejectionReason,
        pub count: usize,
    }
}
dto! {
    pub struct PrimerCandidate {
        pub primer: Primer,
        pub site: Span,
        pub location: Location,
        #[cfg_attr(feature="json-schema",schemars(with="serde_json::Value"))]
        pub analysis: PrimerAnalysis,
    }
}
dto! {
    pub struct PrimerPair {
        pub candidate_id: String,
        pub forward: PrimerCandidate,
        pub reverse: PrimerCandidate,
        #[cfg_attr(feature="json-schema",schemars(with="serde_json::Value"))]
        pub heterodimer: ComplementarityReport,
        pub tm_difference_c: f64,
        pub score: f64,
        pub template_span_length: usize,
        pub ordered_product_length: usize,
    }
}
dto! {
    pub struct DesignReport {
        pub engine_version: String,
        pub context_revision: String,
        pub report_revision: String,
        pub template_strand: crate::chemistry::Strand,
        pub source_revision: String,
        pub options: DesignOptions,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,PrimerPair,100>")]
        pub pairs: Vec<PrimerPair>,
        pub placements_examined: usize,
        pub single_analyses: usize,
        pub evaluated_pairs: usize,
        pub rejected_pairs: usize,
        pub feasible_pairs: usize,
        pub work_used: usize,
        pub materialized_bytes: usize,
        pub search_complete: bool,
        #[serde(deserialize_with="crate::encoding::required_option")]
        #[cfg_attr(feature="json-schema", schemars(schema_with = "crate::encoding::schema::required_nullable::<SearchLimit>"))]
        pub limit: Option<SearchLimit>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,RejectionCount,16>")]
        pub rejection_counts: Vec<RejectionCount>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,Rejection,32>")]
        pub rejection_examples: Vec<Rejection>,
        #[serde(deserialize_with="collagene_model::decode::bounded_vec::<_,String,16>")]
        pub warnings: Vec<String>,
    }
}
impl DesignReport {
    fn reject(&mut self, reason: RejectionReason, reverse: Option<bool>, site: Option<Span>) {
        if let Some(c) = self
            .rejection_counts
            .iter_mut()
            .find(|r| r.reason == reason)
        {
            c.count += 1;
        } else {
            self.rejection_counts
                .push(RejectionCount { reason, count: 1 });
        }
        if self.rejection_examples.len() < 32 {
            let example = Rejection {
                reason,
                reverse,
                site,
            };
            if bounded_json::preflight(
                &(&self, &example),
                self.options
                    .criteria
                    .limits
                    .max_report_bytes
                    .saturating_sub(1024),
            )
            .is_ok()
            {
                self.rejection_examples.push(example);
            } else {
                self.stop(SearchLimit::ReportBytes);
            }
        }
    }
    fn stop(&mut self, reason: SearchLimit) {
        self.search_complete = false;
        if self.limit.is_none() {
            self.limit = Some(reason);
        }
    }
    fn work(&mut self, amount: usize, budget: &mut impl WorkBudget) -> bool {
        let Some(n) = self
            .work_used
            .checked_add(amount)
            .filter(|n| *n <= self.options.criteria.limits.max_work)
        else {
            self.stop(SearchLimit::Work);
            return false;
        };
        if !budget.reserve_work(amount) {
            self.stop(SearchLimit::Work);
            return false;
        }
        self.work_used = n;
        true
    }
    fn material(&mut self, amount: usize, budget: &mut impl WorkBudget) -> bool {
        let Some(n) = self
            .materialized_bytes
            .checked_add(amount)
            .filter(|n| *n <= self.options.criteria.limits.max_materialized_bytes)
        else {
            self.stop(SearchLimit::Material);
            return false;
        };
        if !budget.reserve_material(amount) {
            self.stop(SearchLimit::Material);
            return false;
        }
        self.materialized_bytes = n;
        true
    }

    pub fn rename_pair(
        &mut self,
        index: usize,
        forward: String,
        reverse: String,
    ) -> Result<(), Error> {
        self.validate_binding(&self.context_revision)?;
        if forward.len() > 1024 || reverse.len() > 1024 {
            return Err(Error::TooLarge);
        }
        let pair = self
            .pairs
            .get_mut(index)
            .ok_or_else(|| bad("no selected design pair"))?;
        pair.forward.primer.name = forward.clone();
        pair.forward.analysis.name = forward;
        pair.reverse.primer.name = reverse.clone();
        pair.reverse.analysis.name = reverse;
        pair.candidate_id = bounded_json::hash(&(
            &self.context_revision,
            pair.forward.site,
            pair.reverse.site,
            &pair.forward.primer,
            &pair.reverse.primer,
        ))?;
        self.report_revision = self.identity()?;
        self.validate_binding(&self.context_revision)
    }
    fn identity(&self) -> Result<String, Error> {
        bounded_json::hash(&(
            &self.engine_version,
            &self.context_revision,
            &self.template_strand,
            &self.source_revision,
            &self.options,
            &self.pairs,
            (
                self.placements_examined,
                self.single_analyses,
                self.evaluated_pairs,
                self.rejected_pairs,
                self.feasible_pairs,
                self.work_used,
                self.materialized_bytes,
                self.search_complete,
            ),
            (
                &self.limit,
                &self.rejection_counts,
                &self.rejection_examples,
                &self.warnings,
            ),
        ))
    }
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.options.validate_shape()?;
        if self.context_revision != expected
            || self.engine_version != ENGINE
            || self.pairs.len() > self.options.criteria.max_pairs
            || self.placements_examined > self.options.criteria.limits.max_placements
            || self.work_used > self.options.criteria.limits.max_work
            || self.materialized_bytes > self.options.criteria.limits.max_materialized_bytes
            || self.search_complete != self.limit.is_none()
            || self.rejected_pairs > self.evaluated_pairs
            || self.feasible_pairs > self.evaluated_pairs
            || self.single_analyses > self.placements_examined
            || self.evaluated_pairs > self.options.criteria.limits.max_end_candidates.pow(2)
            || self
                .rejected_pairs
                .checked_add(self.feasible_pairs)
                .is_none_or(|n| n > self.evaluated_pairs)
            || [
                &self.source_revision,
                &self.context_revision,
                &self.report_revision,
            ]
            .iter()
            .any(|s| {
                s.len() != 64
                    || !s
                        .bytes()
                        .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
            })
            || self.rejection_examples.len() > 32
            || self.rejection_counts.len() > 16
            || self.warnings.len() > 16
            || self.warnings.iter().any(|s| s.len() > 8192)
        {
            return Err(bad("invalid constrained-primer report counters/binding"));
        }
        let mut models = collagene_model::bounds::ModelBudget::default();
        for pair in &self.pairs {
            models.location(&pair.forward.location)?;
            models.location(&pair.reverse.location)?;
        }
        bounded_json::preflight(self, self.options.criteria.limits.max_report_bytes)?;
        for pair in &self.pairs {
            if !pair.score.is_finite()
                || !pair.tm_difference_c.is_finite()
                || !self.options.window.contains(pair.forward.site)?
                || !self.options.window.contains(pair.reverse.site)?
                || pair.forward.site.end()? > pair.reverse.site.start
                || pair.template_span_length != pair.reverse.site.end()? - pair.forward.site.start
                || pair.ordered_product_length
                    != pair
                        .template_span_length
                        .checked_add(pair.forward.primer.tail.len())
                        .and_then(|n| n.checked_add(pair.reverse.primer.tail.len()))
                        .ok_or(Error::TooLarge)?
                || pair.candidate_id
                    != bounded_json::hash(&(
                        &self.context_revision,
                        pair.forward.site,
                        pair.reverse.site,
                        &pair.forward.primer,
                        &pair.reverse.primer,
                    ))?
            {
                return Err(bad(
                    "invalid constrained-primer candidate geometry/identity",
                ));
            }
        }
        bounded_json::preflight(self, self.options.criteria.limits.max_report_bytes)?;
        if self.report_revision != self.identity()? {
            return Err(bad("constrained-primer report changed"));
        }
        Ok(())
    }
    pub fn validate_request(
        &self,
        molecule: &Molecule,
        options: &DesignOptions,
    ) -> Result<(), Error> {
        let mut models = collagene_model::bounds::ModelBudget::default();
        models.molecule(molecule)?;
        self.validate_view(
            TemplateView::reference(molecule),
            &bounded_json::hash(molecule)?,
            options,
        )
    }

    pub fn validate_source_binding(&self, source_revision: &str) -> Result<(), Error> {
        if self.source_revision != source_revision {
            return Err(bad("primer design source changed"));
        }
        self.validate_binding(&self.context_revision)
    }
    pub fn validate_view(
        &self,
        view: TemplateView<'_>,
        source_revision: &str,
        options: &DesignOptions,
    ) -> Result<(), Error> {
        if self.options != *options
            || self.source_revision != source_revision
            || self.template_strand != view.template_strand
        {
            return Err(bad("primer design options/source axis changed"));
        }
        self.validate_binding(&view_revision(view, options, source_revision)?)?;
        for pair in &self.pairs {
            for (candidate, end, reverse) in [
                (&pair.forward, &options.forward, false),
                (&pair.reverse, &options.reverse, true),
            ] {
                if geometry(options, end, candidate.site)?.is_some() {
                    return Err(bad("candidate violates authored source geometry"));
                }
                let location = mapped_location(
                    candidate.site.start % view.sequence.len(),
                    candidate.site.length,
                    view.sequence.len(),
                    reverse,
                );
                if candidate.location != location
                    || candidate.primer.annealing.as_str() != location.extract(view.sequence)?
                {
                    return Err(bad(
                        "candidate does not match actual selected stored source",
                    ));
                }
                match &end.choice {
                    AnnealingChoice::Forced { primer, site }
                        if candidate.primer.annealing != primer.annealing
                            || candidate.primer.tail != primer.tail
                            || candidate.site != *site =>
                    {
                        return Err(bad("forced primer/site changed"));
                    }
                    AnnealingChoice::Search {
                        five_prime_boundaries,
                        min_length,
                        max_length,
                        tail,
                    } => {
                        let boundary = if reverse {
                            candidate.site.end()?
                        } else {
                            candidate.site.start
                        };
                        if !(five_prime_boundaries.min..=five_prime_boundaries.max)
                            .contains(&boundary)
                            || !(*min_length..=*max_length).contains(&candidate.site.length)
                            || candidate.primer.tail != Primer::new("tail", "ACGTACGT", tail)?.tail
                        {
                            return Err(bad("candidate outside searched domain"));
                        }
                    }
                    _ => {}
                }
            }
        }
        Ok(())
    }
}

fn geometry(
    options: &DesignOptions,
    end: &EndDesign,
    site: Span,
) -> Result<Option<RejectionReason>, Error> {
    if !options.window.contains(site)? {
        return Ok(Some(RejectionReason::OutsideWindow));
    }
    if let AllowedRegions::Union(regions) = &end.allowed {
        let mut covered = site.start;
        while covered < site.end()? {
            let mut next = covered;
            for region in regions {
                if region.start <= covered && region.end()? > covered {
                    next = next.max(region.end()?);
                }
            }
            if next == covered {
                return Ok(Some(RejectionReason::AllowedRegion));
            }
            covered = next;
        }
    }
    for r in &end.required_annealing_regions {
        if !site.contains(*r)? {
            return Ok(Some(RejectionReason::RequiredAnnealing));
        }
    }
    for r in &end.excluded_annealing_regions {
        if site.overlaps(*r)? {
            return Ok(Some(RejectionReason::ExcludedAnnealing));
        }
    }
    for j in &end.junctions {
        if site
            .start
            .checked_add(j.minimum_before)
            .is_none_or(|n| n > j.boundary)
            || j.boundary
                .checked_add(j.minimum_after)
                .is_none_or(|n| n > site.end().unwrap_or(0))
        {
            return Ok(Some(RejectionReason::Junction));
        }
    }
    Ok(None)
}
fn ends(
    view: TemplateView<'_>,
    end: &EndDesign,
    reverse: bool,
    report: &mut DesignReport,
    budget: &mut impl WorkBudget,
) -> Result<Vec<PrimerCandidate>, Error> {
    let mut found = Vec::new();
    let (first, last, min, max) = match &end.choice {
        AnnealingChoice::Search {
            five_prime_boundaries,
            min_length,
            max_length,
            ..
        } => (
            five_prime_boundaries.min,
            five_prime_boundaries.max,
            *min_length,
            *max_length,
        ),
        AnnealingChoice::Forced { site, .. } => (site.start, site.start, site.length, site.length),
    };
    'positions: for boundary in first..=last {
        for length in min..=max {
            if report.placements_examined == report.options.criteria.limits.max_placements {
                report.stop(SearchLimit::Placements);
                break 'positions;
            }
            if !report.work(
                1 + end.required_annealing_regions.len()
                    + end.excluded_annealing_regions.len()
                    + end.junctions.len()
                    + match &end.allowed {
                        AllowedRegions::Window => 0,
                        AllowedRegions::Union(regions) => regions.len() * (regions.len() + 1),
                    },
                budget,
            ) {
                break 'positions;
            }
            report.placements_examined += 1;
            let site = match &end.choice {
                AnnealingChoice::Forced { site, .. } => *site,
                AnnealingChoice::Search { .. } => {
                    let start = if reverse {
                        match boundary.checked_sub(length) {
                            Some(s) => s,
                            None => {
                                report.reject(RejectionReason::OutsideWindow, Some(reverse), None);
                                continue;
                            }
                        }
                    } else {
                        boundary
                    };
                    Span { start, length }
                }
            };
            if let Some(reason) = geometry(&report.options, end, site)? {
                report.reject(reason, Some(reverse), Some(site));
                continue;
            }
            let ordered = length
                .checked_add(end.tail().len())
                .ok_or(Error::TooLarge)?;
            let cost = ordered
                .checked_mul(ordered)
                .and_then(|n| n.checked_mul(8))
                .ok_or(Error::TooLarge)?;
            if !report.work(cost, budget) || !report.material(ordered + length, budget) {
                break 'positions;
            }
            let location = mapped_location(
                site.start % view.sequence.len(),
                length,
                view.sequence.len(),
                reverse,
            );
            let annealing = location.extract(view.sequence)?;
            let primer = match &end.choice {
                AnnealingChoice::Search { tail, .. } => Primer::new(
                    if reverse { "reverse" } else { "forward" },
                    &annealing,
                    tail,
                )?,
                AnnealingChoice::Forced { primer, .. } => {
                    if primer.annealing.as_str() != annealing
                        || !annealing.bytes().all(|b| b"ACGT".contains(&b))
                    {
                        report.reject(RejectionReason::ForcedMismatch, Some(reverse), Some(site));
                        continue;
                    }
                    primer.clone()
                }
            };
            report.single_analyses += 1;
            let analysis = analyze_primer(&primer, &report.options.criteria.conditions)?;
            let o = &report.options;
            let reason = if analysis.tm.is_none() {
                Some(RejectionReason::TmUnavailable)
            } else if analysis.annealing_gc.minimum_fraction < o.criteria.min_gc_fraction
                || analysis.annealing_gc.maximum_fraction > o.criteria.max_gc_fraction
            {
                Some(RejectionReason::Gc)
            } else if analysis.homopolymer_run > o.criteria.max_homopolymer {
                Some(RejectionReason::Homopolymer)
            } else if analysis.hairpin.max_three_prime_run
                > o.criteria.max_three_prime_complementarity
            {
                Some(RejectionReason::Hairpin)
            } else if analysis.homodimer.max_three_prime_run
                > o.criteria.max_three_prime_complementarity
            {
                Some(RejectionReason::Homodimer)
            } else {
                None
            };
            if let Some(reason) = reason {
                report.reject(reason, Some(reverse), Some(site));
                continue;
            }
            if found.len() == o.criteria.limits.max_end_candidates {
                report.stop(SearchLimit::EndCandidates);
                break 'positions;
            }
            let retained_bytes = bounded_json::size(
                &(&primer, site, &location, &analysis),
                report.options.criteria.limits.max_report_bytes,
            )?;
            if !report.material(retained_bytes, budget) {
                break 'positions;
            }
            found.push(PrimerCandidate {
                primer,
                site,
                location,
                analysis,
            });
        }
    }
    Ok(found)
}
pub fn revision(molecule: &Molecule, options: &DesignOptions) -> Result<String, Error> {
    collagene_model::bounds::model_preflight(&[molecule])?;
    options.validate_shape()?;
    view_revision(
        TemplateView::reference(molecule),
        options,
        &bounded_json::hash(molecule)?,
    )
}
pub fn design_primers(molecule: &Molecule, options: &DesignOptions) -> Result<DesignReport, Error> {
    collagene_model::bounds::model_preflight(&[molecule])?;
    molecule.validate()?;
    design_primers_view(
        TemplateView::reference(molecule),
        options,
        &bounded_json::hash(molecule)?,
        &mut DesignBudget::default(),
    )
}
pub fn design_primers_view(
    view: TemplateView<'_>,
    options: &DesignOptions,
    source_revision: &str,
    budget: &mut impl WorkBudget,
) -> Result<DesignReport, Error> {
    options.validate_shape()?;
    validate_frame(view, options, source_revision)?;
    let context_revision = view_revision(view, options, source_revision)?;
    let mut report = DesignReport {
        engine_version: ENGINE.into(),
        context_revision,
        report_revision: String::new(),
        template_strand: view.template_strand,
        source_revision: source_revision.into(),
        options: options.clone(),
        pairs: vec![],
        placements_examined: 0,
        single_analyses: 0,
        evaluated_pairs: 0,
        rejected_pairs: 0,
        feasible_pairs: 0,
        work_used: 0,
        materialized_bytes: 0,
        search_complete: true,
        limit: None,
        rejection_counts: vec![],
        rejection_examples: vec![],
        warnings: vec![
            "Declared Tm/complementarity heuristic, not PCR success probability or binding uniqueness. Inspect actual native PCR alternatives before application.".into(),
            "Coordinates refer to the selected stored strand; literal tails/junction declarations do not establish biological manufacture or experimental success.".into(),
        ],
    };
    bounded_json::preflight(
        &report,
        options
            .criteria
            .limits
            .max_report_bytes
            .saturating_sub(2048),
    )?;
    let forward = ends(view, &options.forward, false, &mut report, budget)?;
    let reverse = ends(view, &options.reverse, true, &mut report, budget)?;
    let mut pair_work = 0usize;
    'pairs: for f in &forward {
        for r in &reverse {
            if !report.work(1 + options.required_product_regions.len(), budget) {
                break 'pairs;
            }
            report.evaluated_pairs += 1;
            if f.site.end()? > r.site.start {
                report.rejected_pairs += 1;
                report.reject(RejectionReason::Overlap, None, None);
                continue;
            }
            let size = r
                .site
                .end()?
                .checked_sub(f.site.start)
                .ok_or_else(|| bad("invalid opposed-primer geometry"))?;
            let span = Span {
                start: f.site.start,
                length: size,
            };
            if options
                .required_product_regions
                .iter()
                .any(|region| !span.contains(*region).unwrap_or(false))
            {
                report.rejected_pairs += 1;
                report.reject(RejectionReason::RequiredProduct, None, None);
                continue;
            }
            let product = size
                .checked_add(f.primer.tail.len())
                .and_then(|n| n.checked_add(r.primer.tail.len()))
                .ok_or(Error::TooLarge)?;
            let requested = match options.product_size.scope {
                LengthScope::TemplateSpan => size,
                LengthScope::OrderedProduct => product,
            };
            if !(options.product_size.min..=options.product_size.max).contains(&requested) {
                report.rejected_pairs += 1;
                report.reject(RejectionReason::ProductSize, None, None);
                continue;
            }
            let difference =
                (f.analysis.tm.as_ref().unwrap().tm_c - r.analysis.tm.as_ref().unwrap().tm_c).abs();
            if difference > options.criteria.max_tm_difference_c {
                report.rejected_pairs += 1;
                report.reject(RejectionReason::PairTm, None, None);
                continue;
            }
            let cost = f
                .analysis
                .ordered_sequence
                .len()
                .checked_mul(r.analysis.ordered_sequence.len())
                .and_then(|n| n.checked_mul(2))
                .ok_or(Error::TooLarge)?;
            let Some(next) = pair_work.checked_add(cost).filter(|n| *n <= 20_000_000) else {
                report.stop(SearchLimit::PairWork);
                break 'pairs;
            };
            if !report.work(cost, budget) {
                break 'pairs;
            }
            pair_work = next;
            let heterodimer = heterodimer(&f.primer, &r.primer)?;
            if heterodimer.max_three_prime_run > options.criteria.max_three_prime_complementarity {
                report.rejected_pairs += 1;
                report.reject(RejectionReason::PairDimer, None, None);
                continue;
            }
            report.feasible_pairs += 1;
            let score = (f.analysis.tm.as_ref().unwrap().tm_c - options.criteria.target_tm_c).abs()
                + (r.analysis.tm.as_ref().unwrap().tm_c - options.criteria.target_tm_c).abs()
                + difference;
            let candidate_id = bounded_json::hash(&(
                &report.context_revision,
                f.site,
                r.site,
                &f.primer,
                &r.primer,
            ))?;
            let tie = (f.site.start, r.site.start, f.site.length, r.site.length);
            let insert = report.pairs.partition_point(|p| {
                p.score < score
                    || (p.score == score
                        && (
                            p.forward.site.start,
                            p.reverse.site.start,
                            p.forward.site.length,
                            p.reverse.site.length,
                        ) <= tie)
            });
            if insert < options.criteria.max_pairs {
                if bounded_json::preflight(
                    &(&report, f, r, &heterodimer),
                    options
                        .criteria
                        .limits
                        .max_report_bytes
                        .saturating_sub(1024),
                )
                .is_err()
                {
                    report.stop(SearchLimit::ReportBytes);
                    break 'pairs;
                }
                let bytes = bounded_json::size(
                    &(f, r, &heterodimer),
                    options.criteria.limits.max_report_bytes,
                )?;
                if !report.material(bytes, budget) {
                    break 'pairs;
                }
                let pair = PrimerPair {
                    candidate_id,
                    forward: f.clone(),
                    reverse: r.clone(),
                    heterodimer,
                    tm_difference_c: difference,
                    score,
                    template_span_length: size,
                    ordered_product_length: product,
                };
                report.pairs.insert(insert, pair);
                report.pairs.truncate(options.criteria.max_pairs);
            }
        }
    }
    if report.pairs.is_empty() {
        report
            .warnings
            .push("No visited pair passed. A limited search does not prove no pair exists.".into());
    }
    report.report_revision = report.identity()?;
    report.validate_binding(&report.context_revision)?;
    Ok(report)
}

/// Exact borrowed stored-axis/settings context; no geometry or ancestry is
/// inferred from an independently supplied intended product.
fn validate_frame(
    view: TemplateView<'_>,
    options: &DesignOptions,
    source_revision: &str,
) -> Result<(), Error> {
    let n = view.sequence.len();
    if source_revision.len() != 64
        || !source_revision
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        || n > collagene_model::MAX_SEQUENCE_LEN
        || view.sequence.alphabet() != Alphabet::Dna
        || options.window.start >= n
        || options.window.length > n
        || (view.topology == Topology::Linear && options.window.end()? > n)
    {
        return Err(bad("window must occupy at most one actual stored DNA turn"));
    }
    Ok(())
}
pub fn view_revision(
    view: TemplateView<'_>,
    options: &DesignOptions,
    source_revision: &str,
) -> Result<String, Error> {
    options.validate_shape()?;
    validate_frame(view, options, source_revision)?;
    bounded_json::hash(&(
        ENGINE,
        source_revision,
        view.sequence,
        view.topology,
        view.template_strand,
        options,
    ))
}

impl SearchLimit {
    pub fn label(self) -> &'static str {
        match self {
            Self::Placements => "Placement limit reached",
            Self::Work => "Shared analysis work limit reached",
            Self::Material => "Sequence/evidence copy limit reached",
            Self::EndCandidates => "Annealing candidate limit reached",
            Self::PairWork => "Pair interaction work limit reached",
            Self::ReportBytes => "Retained report limit reached",
        }
    }
}
impl RejectionReason {
    pub fn label(self) -> &'static str {
        match self {
            Self::OutsideWindow => "Outside the selected source window",
            Self::AllowedRegion => "Outside allowed annealing regions",
            Self::RequiredAnnealing => "Does not cover required annealing bases",
            Self::ExcludedAnnealing => "Touches excluded annealing bases",
            Self::Junction => "Does not span the declared junction",
            Self::ForcedMismatch => "Forced primer does not match its declared source site",
            Self::TmUnavailable => "Melting model unavailable",
            Self::Gc => "Outside the chosen GC bounds",
            Self::Homopolymer => "Homopolymer filter",
            Self::Hairpin => "Hairpin complementarity filter",
            Self::Homodimer => "Homodimer complementarity filter",
            Self::Overlap => "Annealing domains overlap",
            Self::RequiredProduct => "Required product bases are not covered",
            Self::ProductSize => "Outside the chosen product size range",
            Self::PairTm => "Pair melting-temperature difference filter",
            Self::PairDimer => "Pair complementarity filter",
        }
    }
}
