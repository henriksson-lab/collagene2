use super::*;
use crate::{
    chemistry::Strand,
    encoding::bounded_json,
    sequence::{crispr, literal_edit},
};
use collagene_model::{Alphabet, Molecule, Topology};
pub(super) struct Bound<'a> {
    pub source: &'a Molecule,
    pub edited: literal_edit::Resolved<'a>,
    pub profile: Profile,
    pub nick: Nick,
    pub reverse: bool,
    pub oriented_nick: usize,
    pub edited_boundary: usize,
    pub edit_distance: usize,
    pub old_rtt_end: usize,
}
impl Request {
    pub fn validate_shape(&self) -> Result<(), Error> {
        self.limits.validate()?;
        self.edit.validate()?;
        if !digest(&self.source_revision)
            || !digest(&self.intended_target_revision)
            || self.profile.id.len() > 128
            || !digest(&self.profile.revision)
            || !(1..=100).contains(&self.pbs_length)
            || !(1..=1000).contains(&self.rtt_length)
            || self.post_edit_homology == 0
            || self.post_edit_homology > self.rtt_length
            || self.edit.replacement.len() > 2000
            || self.edit.replacement_sequence()?.len() > 1000
        {
            return Err(bad(
                "bounded explicit source, guide, edit, PBS, RTT and post-edit homology are required",
            ));
        }
        bounded_json::preflight(self, MAX_REQUEST_BYTES)?;
        Ok(())
    }
    pub fn preflight(&self, source: &Molecule, target: &Molecule) -> Result<(), Error> {
        self.validate_shape()?;
        collagene_model::bounds::model_preflight(&[source, target])?;
        if source.sequence.len() > literal_edit::MAX_SOURCE_BASES
            || target.sequence.len() > literal_edit::MAX_SOURCE_BASES + 1000
        {
            return Err(Error::TooLarge);
        }
        source.validate()?;
        target.validate()?;
        if source.revision() != self.source_revision
            || target.revision() != self.intended_target_revision
            || source.sequence.is_empty()
            || source.sequence.alphabet() != Alphabet::Dna
            || target.sequence.alphabet() != Alphabet::Dna
            || !target
                .sequence
                .as_str()
                .bytes()
                .all(|b| b"ACGT".contains(&b))
        {
            return Err(bad(
                "exact source and independent concrete DNA target are required",
            ));
        }
        Ok(())
    }
}
pub(super) fn bind<'a>(
    source: &'a Molecule,
    target: &'a Molecule,
    request: &Request,
) -> Result<Bound<'a>, Error> {
    request.preflight(source, target)?;
    let profile = request.profile.resolve()?;
    if request.guide.options.profile != crispr::spcas9() {
        return Err(bad(
            "only the exact admitted SpCas9/NGG guide geometry supports this H840A profile",
        ));
    }
    crispr::validate_candidate(source, &request.guide.options, &request.guide.candidate)?;
    if !request.guide.candidate.concrete || !request.guide.candidate.pam_certain {
        return Err(bad(
            "uncertain guide/PAM geometry cannot certify a concrete RNA design",
        ));
    }
    let edited = request.edit.resolve(source)?;
    let n = source.sequence.len();
    let reverse = request.guide.candidate.reverse;
    let first = *request
        .guide
        .candidate
        .guide_positions
        .first()
        .ok_or_else(|| bad("missing guide call"))?;
    let guide_start = if reverse { n - 1 - first } else { first };
    let unwrapped_nick = guide_start
        .checked_add(profile.nick_offset)
        .ok_or(Error::TooLarge)?;
    let c = match source.topology {
        Topology::Linear if unwrapped_nick > n => return Err(bad("nick outside linear source")),
        Topology::Linear => unwrapped_nick,
        Topology::Circular => unwrapped_nick % n,
    };
    let edit_end = request
        .edit
        .start
        .checked_add(request.edit.delete_length)
        .ok_or(Error::TooLarge)?;
    let oriented_edit_start = if reverse {
        match source.topology {
            Topology::Linear => n
                .checked_sub(edit_end)
                .ok_or_else(|| bad("edit outside linear source"))?,
            Topology::Circular => (n - edit_end % n) % n,
        }
    } else {
        request.edit.start
    };
    let distance = match source.topology {
        Topology::Linear => oriented_edit_start
            .checked_sub(c)
            .ok_or_else(|| bad("edit begins before the primer-bearing nick boundary"))?,
        Topology::Circular => (oriented_edit_start + n - c) % n,
    };
    let replacement_len = edited.replacement().len();
    let edited_end = distance
        .checked_add(replacement_len)
        .ok_or(Error::TooLarge)?;
    if edited_end
        .checked_add(request.post_edit_homology)
        .is_none_or(|end| end > request.rtt_length)
    {
        return Err(bad(
            "RTT must cover the entire edit and all explicitly chosen post-edit homology",
        ));
    }
    let old_rtt_end = request
        .rtt_length
        .checked_sub(replacement_len)
        .and_then(|end| end.checked_add(request.edit.delete_length))
        .ok_or(Error::TooLarge)?;
    if match source.topology {
        Topology::Linear => {
            c < request.pbs_length || c.checked_add(old_rtt_end).is_none_or(|end| end > n)
        }
        Topology::Circular => request
            .pbs_length
            .checked_add(old_rtt_end)
            .is_none_or(|length| length > n),
    } {
        return Err(bad(
            "PBS and RTT must fit one distinct source traversal without crossing the nick",
        ));
    }
    let primer_oriented = if c == 0 { n - 1 } else { c - 1 };
    let primer = if reverse {
        n - 1 - primer_oriented
    } else {
        primer_oriented
    };
    let primer_edited = edited
        .destination_position(primer)
        .ok_or_else(|| bad("the literal edit removes the primer-bearing three-prime call"))?;
    let edited_boundary = if reverse {
        primer_edited
    } else {
        primer_edited + 1
    };
    let stored_boundary = if reverse { n - c } else { c };
    let stored_boundary = if source.topology == Topology::Circular {
        stored_boundary % n
    } else {
        stored_boundary
    };
    Ok(Bound {
        source,
        edited,
        profile,
        reverse,
        oriented_nick: c,
        edited_boundary,
        edit_distance: distance,
        old_rtt_end,
        nick: Nick {
            strand: if reverse { Strand::Bottom } else { Strand::Top },
            stored_boundary,
            primer_three_prime_position: primer,
        },
    })
}
pub(super) fn complement(base: u8) -> Result<u8, Error> {
    match base {
        b'A' => Ok(b'T'),
        b'T' => Ok(b'A'),
        b'C' => Ok(b'G'),
        b'G' => Ok(b'C'),
        _ => Err(bad("concrete DNA call required")),
    }
}
impl Bound<'_> {
    pub fn original(&self, relative: i64, work: &mut Work) -> Result<(u8, Origin), Error> {
        work.take()?;
        let n = self.source.sequence.len();
        let ordinal = self.oriented_nick as i64 + relative;
        let ordinal = match self.source.topology {
            Topology::Linear if ordinal < 0 || ordinal >= n as i64 => {
                return Err(bad("primer/extension call outside linear source"));
            }
            Topology::Linear => ordinal as usize,
            Topology::Circular => ordinal.rem_euclid(n as i64) as usize,
        };
        let position = if self.reverse {
            n - 1 - ordinal
        } else {
            ordinal
        };
        let byte = self.source.sequence.as_str().as_bytes()[position];
        Ok((
            if self.reverse {
                complement(byte)?
            } else {
                byte
            },
            Origin::SourceCall {
                position,
                reverse: self.reverse,
            },
        ))
    }
    pub fn extension(&self, relative: usize, work: &mut Work) -> Result<(u8, Origin), Error> {
        work.take()?;
        let n = self.edited.len();
        let ordinal = if self.reverse {
            self.edited_boundary as i64 - 1 - relative as i64
        } else {
            self.edited_boundary as i64 + relative as i64
        };
        let position = match self.source.topology {
            Topology::Linear if ordinal < 0 || ordinal >= n as i64 => {
                return Err(bad("RTT call outside linear edited reference"));
            }
            Topology::Linear => ordinal as usize,
            Topology::Circular => ordinal.rem_euclid(n as i64) as usize,
        };
        let origin = match self.edited.source_position(position)? {
            Some(position) => Origin::SourceCall {
                position,
                reverse: self.reverse,
            },
            None => Origin::Replacement {
                offset: position - self.edited.replacement_start(),
                reverse: self.reverse,
            },
        };
        let byte = self.edited.call(position)?;
        Ok((
            if self.reverse {
                complement(byte)?
            } else {
                byte
            },
            origin,
        ))
    }
}
