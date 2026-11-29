//! Documentary bounds and geometry for the one native Golden Gate report.
//! Validating public data never restores physical substrate or selected material.
use super::*;
fn digest(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}
fn texts(values: &[String]) -> Result<(), Error> {
    if values.len() > 10_000 || values.iter().any(|value| value.len() > 8192) {
        return Err(Error::TooLarge);
    }
    Ok(())
}
impl GoldenGateReport {
    pub fn validate_documentary(&self) -> Result<(), Error> {
        crate::encoding::bounded_json::preflight(self, 32 << 20)?;
        self.options.validate()?;
        let pool = self;
        if pool.profile_revision != crate::chemistry::tracked_duplex::profile_revision()
            || pool.comparisons > 100_000_000
        {
            return Err(bad("checked cleavage profile/budget differs"));
        }
        for source in &pool.source_cleavage {
            source.validate()?;
        }
        for candidate in &pool.candidates {
            candidate.cleavage.validate()?;
        }
        let n = pool.sources.len();
        if n == 0
            || n > 32
            || pool.source_cleavage.len() != n
            || pool.model != MODEL
            || pool.fragments.len() > MAX_POOL
            || pool.candidates.len() > pool.options.max_products
            || pool.states_examined > pool.options.max_states
            || pool.exhaustive_mixture_search
            || pool.enumeration_complete != pool.truncation_reasons.is_empty()
            || (!pool.products_determined
                && (!pool.fragments.is_empty() || !pool.candidates.is_empty()))
        {
            return Err(bad("invalid finite pool report shape or options"));
        }
        texts(&pool.warnings)?;
        texts(&pool.truncation_reasons)?;
        for (index, source) in pool.sources.iter().enumerate() {
            if source.source_index != index
                || source.name.len() > 4096
                || !digest(&source.revision)
                || source.recognition_sites.len() > 1_000_000
            {
                return Err(bad("invalid pool source identity"));
            }
        }
        let mut material = 0usize;
        for f in &pool.fragments {
            if f.source_index >= n
                || f.fragment_index >= 128
                || f.source_revision != pool.sources[f.source_index].revision
                || f.top_start > collagene_model::MAX_SEQUENCE_LEN
            {
                return Err(bad("invalid pool source/fragment binding"));
            }
            f.duplex.validate()?;
            material = material
                .checked_add(f.duplex.top.len())
                .and_then(|n| n.checked_add(f.duplex.bottom.len()))
                .filter(|n| *n <= 16 << 20)
                .ok_or(Error::TooLarge)?;
            match f.duplex.topology {
                Topology::Linear => {
                    let (left, right) = f.duplex.ends()?;
                    if f.left_end.as_ref() != Some(&left) || f.right_end.as_ref() != Some(&right) {
                        return Err(bad(
                            "fragment endpoint summaries disagree with retained duplex geometry",
                        ));
                    }
                }
                Topology::Circular => {
                    if f.left_end.is_some() || f.right_end.is_some() {
                        return Err(bad(
                            "uncut circular carryover has no linear endpoint summaries",
                        ));
                    }
                }
            }
        }
        let mut carry = BTreeSet::new();
        for i in &pool.carryover_sources {
            if *i >= n || !carry.insert(*i) {
                return Err(bad("invalid carryover source index"));
            }
        }
        let mut stable = BTreeSet::new();
        for c in &pool.candidates {
            if c.path.len() < pool.options.min_fragments
                || c.path.len() > pool.options.max_fragments
                || c.duplex.topology
                    != if pool.options.circular {
                        Topology::Circular
                    } else {
                        Topology::Linear
                    }
                || c.recut_sites.len() > 1_000_000
                || c.restriction_site_free != (c.cleavage.complete && c.cleavage.sites.is_empty())
                || !c.duplex.nicks.is_empty()
            {
                return Err(bad("invalid candidate path/topology/recut shape"));
            }
            let mut used = BTreeSet::new();
            for part in &c.path {
                if part.fragment >= pool.fragments.len()
                    || !used.insert(part.fragment)
                    || part.reverse && !pool.options.both_orientations
                {
                    return Err(bad("candidate violates one-copy/raw-orientation scope"));
                }
            }
            c.duplex.validate()?;
            material = material
                .checked_add(c.duplex.top.len())
                .and_then(|n| n.checked_add(c.duplex.bottom.len()))
                .filter(|n| *n <= 16 << 20)
                .ok_or(Error::TooLarge)?;
            let (directed, physical) = super::sequence_keys(&c.duplex)?;
            if c.directed_sequence_key != directed || c.physical_sequence_key != physical {
                return Err(bad(
                    "candidate sequence keys disagree with its actual retained reference",
                ));
            }
            for s in &c.recut_sites {
                if s.recognition_start >= c.duplex.top.len()
                    || s.top_cut.unsigned_abs() > c.duplex.top.len() as u64 + 16
                    || s.bottom_cut.unsigned_abs() > c.duplex.top.len() as u64 + 16
                {
                    return Err(bad("invalid recut coordinates"));
                }
            }
            if c.restriction_site_free {
                stable.insert(&c.physical_sequence_key);
            }
        }
        if pool.stable_physical_product_count != stable.len() {
            return Err(bad("physical product group count changed"));
        }
        Ok(())
    }
    pub fn validate_sources(
        &self,
        sources: &[&Molecule],
        options: &GoldenGateOptions,
    ) -> Result<(), Error> {
        self.validate_documentary()?;
        if self.options != *options || self.sources.len() != sources.len() {
            return Err(bad("pool source roster or options changed"));
        }
        let motif = options.enzyme.profile().recognition.len();
        for (index, (source, actual)) in self.sources.iter().zip(sources).enumerate() {
            if source.source_index != index
                || source.revision != actual.revision()
                || source.name != actual.name.chars().take(1024).collect::<String>()
                || source
                    .recognition_sites
                    .iter()
                    .any(|hit| hit.start >= actual.sequence.len() || hit.length != motif)
            {
                return Err(bad(
                    "pool sources differ from actual ordered native references",
                ));
            }
        }
        if self
            .fragments
            .iter()
            .any(|fragment| fragment.top_start > sources[fragment.source_index].sequence.len())
        {
            return Err(bad("pool fragment starts outside its actual source"));
        }
        Ok(())
    }
}
