use super::*;
use crate::encoding::bounded_json;
use collagene_model::{Molecule, Topology};
pub fn revision(source: &Molecule, target: &Molecule, request: &Request) -> Result<String, Error> {
    source::bind(source, target, request)?;
    bounded_json::hash(&(
        ENGINE_VERSION,
        source.revision(),
        target.revision(),
        request,
    ))
}
fn reverse_template(mut calls: Vec<(u8, Origin)>) -> Result<Vec<(u8, Origin)>, Error> {
    calls.reverse();
    for (base, origin) in &mut calls {
        *base = source::complement(*base)?;
        match origin {
            Origin::SourceCall { reverse, .. } | Origin::Replacement { reverse, .. } => {
                *reverse = !*reverse
            }
            Origin::ProfileScaffold { .. } => {
                return Err(bad("scaffold cannot be a source primer or RTT call"));
            }
        }
    }
    Ok(calls)
}
fn append(
    rna: &mut String,
    components: &mut Vec<Component>,
    kind: ComponentKind,
    calls: Vec<(u8, Origin)>,
) -> Result<(), Error> {
    let start = rna.len();
    if calls.len() > MAX_RNA_BASES.saturating_sub(start) {
        return Err(Error::TooLarge);
    }
    let mut origins = Vec::with_capacity(calls.len());
    for (base, origin) in calls {
        rna.push(if base == b'T' { 'U' } else { char::from(base) });
        origins.push(origin);
    }
    components.push(Component {
        kind,
        start,
        end: rna.len(),
        origins,
    });
    Ok(())
}
fn dna(sequence: &str) -> String {
    sequence.replace('U', "T")
}
fn decoded_template(sequence: &str) -> Result<String, Error> {
    sequence
        .bytes()
        .rev()
        .map(|base| source::complement(if base == b'U' { b'T' } else { base }).map(char::from))
        .collect()
}
pub fn assess(source: &Molecule, target: &Molecule, request: &Request) -> Result<Report, Error> {
    let bound = source::bind(source, target, request)?;
    let context_revision = bounded_json::hash(&(
        ENGINE_VERSION,
        source.revision(),
        target.revision(),
        request,
    ))?;
    let mut work = Work::new(request.limits.max_work);
    let mut rna = String::with_capacity(
        20 + bound.profile.scaffold_rna.len() + request.rtt_length + request.pbs_length,
    );
    let mut components = Vec::with_capacity(4);
    let mut spacer = Vec::with_capacity(20);
    for position in 0..20 {
        spacer.push(bound.original(
            position as i64 - bound.profile.nick_offset as i64,
            &mut work,
        )?);
    }
    append(&mut rna, &mut components, ComponentKind::Spacer, spacer)?;
    let mut scaffold = Vec::with_capacity(bound.profile.scaffold_rna.len());
    for (offset, byte) in bound.profile.scaffold_rna.bytes().enumerate() {
        work.take()?;
        scaffold.push((byte, Origin::ProfileScaffold { offset }));
    }
    append(&mut rna, &mut components, ComponentKind::Scaffold, scaffold)?;
    let mut extension = Vec::with_capacity(request.rtt_length);
    for position in 0..request.rtt_length {
        extension.push(bound.extension(position, &mut work)?);
    }
    let encoded_extension_dna = extension
        .iter()
        .map(|(byte, _)| char::from(*byte))
        .collect::<String>();
    append(
        &mut rna,
        &mut components,
        ComponentKind::Rtt,
        reverse_template(extension)?,
    )?;
    let mut primer = Vec::with_capacity(request.pbs_length);
    for position in 0..request.pbs_length {
        primer.push(bound.original(position as i64 - request.pbs_length as i64, &mut work)?);
    }
    let primer_dna = primer
        .iter()
        .map(|(byte, _)| char::from(*byte))
        .collect::<String>();
    append(
        &mut rna,
        &mut components,
        ComponentKind::Pbs,
        reverse_template(primer)?,
    )?;
    // Exact edited stored axis, including the source owner's origin-removal rule.
    // No target-derived rotation or alignment chooses the generated RNA/DNA.
    let mut intended_target_matches =
        source.topology == target.topology && bound.edited.len() == target.sequence.len();
    if intended_target_matches {
        for (position, expected) in target.sequence.as_str().bytes().enumerate() {
            work.take()?;
            intended_target_matches &= bound.edited.call(position)? == expected;
        }
    }
    let mut reference_changes = source.sequence.len() != bound.edited.len();
    if !reference_changes {
        for (position, old) in source.sequence.as_str().bytes().enumerate() {
            work.take()?;
            reference_changes |= bound.edited.call(position)? != old;
        }
    }
    let mut post_edit_homology_matches = true;
    let tail_start = request.rtt_length - request.post_edit_homology;
    let old_start = bound.old_rtt_end - request.post_edit_homology;
    for offset in 0..request.post_edit_homology {
        let actual = bound.extension(tail_start + offset, &mut work)?;
        let expected = bound.original((old_start + offset) as i64, &mut work)?;
        post_edit_homology_matches &= actual == expected;
    }
    let rtt = &components[2];
    let pbs = &components[3];
    let checks = Checks {
        pbs_complement_matches: decoded_template(&rna[pbs.start..pbs.end])? == primer_dna,
        rtt_reverse_transcription_matches: decoded_template(&rna[rtt.start..rtt.end])?
            == encoded_extension_dna,
        entire_edit_covered: bound.edit_distance + bound.edited.replacement().len()
            <= request.rtt_length,
        post_edit_homology_matches,
        intended_target_matches,
        reference_changes,
    };
    let mut report = Report {
        engine_version: ENGINE_VERSION.into(),
        context_revision,
        request: request.clone(),
        profile: bound.profile,
        source: ReferencePin {
            revision: source.revision(),
            length: source.sequence.len(),
            topology: source.topology,
        },
        intended_target: ReferencePin {
            revision: target.revision(),
            length: target.sequence.len(),
            topology: target.topology,
        },
        nick: bound.nick,
        dna_encoding: dna(&rna),
        rna,
        components,
        encoded_extension_dna,
        checks,
        work_used: work.used,
        statement: STATEMENT.into(),
        report_revision: String::new(),
    };
    bounded_json::preflight(&report, request.limits.max_report_bytes)?;
    report.report_revision = bounded_json::hash(&report)?;
    bounded_json::preflight(&report, request.limits.max_report_bytes)?;
    Ok(report)
}
impl Report {
    pub fn validate_binding(&self, expected: &str) -> Result<(), Error> {
        self.request.validate_shape()?;
        bounded_json::preflight(self, self.request.limits.max_report_bytes)?;
        if self.engine_version != ENGINE_VERSION
            || self.context_revision != expected
            || !digest(expected)
            || self.statement != STATEMENT
            || self.profile != self.request.profile.resolve()?
            || self.source.revision != self.request.source_revision
            || self.intended_target.revision != self.request.intended_target_revision
            || self.source.length == 0
            || self.source.length > 1_000_000
            || self.intended_target.length > 1_001_000
            || self.rna.len() > MAX_RNA_BASES
            || self.dna_encoding != dna(&self.rna)
            || !self.rna.bytes().all(|b| b"ACGU".contains(&b))
            || self.work_used > self.request.limits.max_work
            || self.components.len() != 4
            || self.nick.primer_three_prime_position >= self.source.length
            || match self.source.topology {
                Topology::Linear => self.nick.stored_boundary > self.source.length,
                Topology::Circular => self.nick.stored_boundary >= self.source.length,
            }
        {
            return Err(bad("report source/profile/context/shape changed"));
        }
        if self.context_revision
            != bounded_json::hash(&(
                ENGINE_VERSION,
                &self.source.revision,
                &self.intended_target.revision,
                &self.request,
            ))?
        {
            return Err(bad("retained source/target/request context changed"));
        }
        let lengths = [
            20,
            self.profile.scaffold_rna.len(),
            self.request.rtt_length,
            self.request.pbs_length,
        ];
        let kinds = [
            ComponentKind::Spacer,
            ComponentKind::Scaffold,
            ComponentKind::Rtt,
            ComponentKind::Pbs,
        ];
        let replacement_length = self.request.edit.replacement_sequence()?.len();
        let edited_length = self
            .source
            .length
            .checked_sub(self.request.edit.delete_length)
            .and_then(|length| length.checked_add(replacement_length))
            .ok_or(Error::TooLarge)?;
        let mut minimum_work = 20
            + self.profile.scaffold_rna.len()
            + self.request.rtt_length
            + self.request.pbs_length
            + 2 * self.request.post_edit_homology;
        if self.source.topology == self.intended_target.topology
            && edited_length == self.intended_target.length
        {
            minimum_work += self.intended_target.length;
        }
        if self.source.length == edited_length {
            minimum_work += self.source.length;
        }
        if self.request.edit.delete_length >= self.source.length || self.work_used < minimum_work {
            return Err(bad(
                "edit extent or reported actual comparison work changed",
            ));
        }
        let mut at = 0;
        for ((component, length), kind) in self.components.iter().zip(lengths).zip(kinds) {
            if component.kind != kind
                || component.start != at
                || component.end != at + length
                || component.origins.len() != length
                || component.end > self.rna.len()
                || component.origins.iter().any(|origin| match origin {
                    Origin::SourceCall { position, .. } => *position >= self.source.length,
                    Origin::Replacement { offset, .. } => *offset >= replacement_length,
                    Origin::ProfileScaffold { offset } => {
                        *offset >= self.profile.scaffold_rna.len()
                    }
                })
            {
                return Err(bad("component interval or original-call bounds changed"));
            }
            at = component.end;
        }
        if at != self.rna.len()
            || self.rna[self.components[1].start..self.components[1].end]
                != self.profile.scaffold_rna
            || decoded_template(&self.rna[self.components[2].start..self.components[2].end])?
                != self.encoded_extension_dna
            || self.encoded_extension_dna.len() != self.request.rtt_length
            || !self.checks.pbs_complement_matches
            || !self.checks.rtt_reverse_transcription_matches
            || !self.checks.entire_edit_covered
            || !self.checks.post_edit_homology_matches
        {
            return Err(bad("RNA component geometry or internal checks changed"));
        }
        let mut copy = self.clone();
        copy.report_revision.clear();
        if bounded_json::hash(&copy)? != self.report_revision {
            return Err(bad("report revision changed"));
        }
        Ok(())
    }
    /// Documentary binding to exact supplied sources; no candidate scan/repair replay.
    pub fn validate_request(
        &self,
        source: &Molecule,
        target: &Molecule,
        request: &Request,
    ) -> Result<(), Error> {
        let bound = source::bind(source, target, request)?;
        let context = bounded_json::hash(&(
            ENGINE_VERSION,
            source.revision(),
            target.revision(),
            request,
        ))?;
        self.validate_binding(&context)?;
        if &self.request != request
            || self.source.length != source.sequence.len()
            || self.source.topology != source.topology
            || self.intended_target.length != target.sequence.len()
            || self.intended_target.topology != target.topology
        {
            return Err(bad("source/request association changed"));
        }
        if self.nick != bound.nick {
            return Err(bad("actual nick/primer coordinate changed"));
        }
        let mut work = Work::new(MAX_WORK);
        for (component_index, component) in self.components.iter().enumerate() {
            for (index, origin) in component.origins.iter().enumerate() {
                let (mut byte, mut expected) = match component_index {
                    0 => bound
                        .original(index as i64 - bound.profile.nick_offset as i64, &mut work)?,
                    1 => (
                        bound.profile.scaffold_rna.as_bytes()[index],
                        Origin::ProfileScaffold { offset: index },
                    ),
                    2 => bound.extension(request.rtt_length - 1 - index, &mut work)?,
                    3 => bound.original(-1 - index as i64, &mut work)?,
                    _ => return Err(bad("unexpected component")),
                };
                if component_index >= 2 {
                    byte = source::complement(byte)?;
                    match &mut expected {
                        Origin::SourceCall { reverse, .. }
                        | Origin::Replacement { reverse, .. } => *reverse = !*reverse,
                        _ => return Err(bad("invalid template origin")),
                    }
                }
                if byte == b'T' {
                    byte = b'U';
                }
                if origin != &expected || self.rna.as_bytes()[component.start + index] != byte {
                    return Err(bad("RNA call/source-coordinate correspondence changed"));
                }
            }
        }
        let mut target_matches =
            source.topology == target.topology && bound.edited.len() == target.sequence.len();
        if target_matches {
            for (position, expected) in target.sequence.as_str().bytes().enumerate() {
                work.take()?;
                target_matches &= bound.edited.call(position)? == expected;
            }
        }
        let mut reference_changes = source.sequence.len() != bound.edited.len();
        if !reference_changes {
            for (position, old) in source.sequence.as_str().bytes().enumerate() {
                work.take()?;
                reference_changes |= bound.edited.call(position)? != old;
            }
        }
        if self.checks.intended_target_matches != target_matches
            || self.checks.reference_changes != reference_changes
        {
            return Err(bad(
                "independent-target or original-reference comparison changed",
            ));
        }
        Ok(())
    }
    pub fn validate_for(
        &self,
        source: &Molecule,
        target: &Molecule,
        request: &Request,
    ) -> Result<(), Error> {
        if self != &assess(source, target, request)? {
            return Err(bad("fresh geometry assessment differs"));
        }
        Ok(())
    }
}
