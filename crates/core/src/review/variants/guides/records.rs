//! Typed VCF/BCF access; normalized display columns never select genotype alleles.
use super::{CalledAllele, ContextRequest, Edit, Mapping, PhaseIdentity, PhasePolicy, bad};
use crate::review::variants::reference::exchange;
use collagene_model::{Error, Molecule};
use exchange::vcf::variant::record::samples::series::{Value, value::genotype::Phasing};
use std::collections::BTreeSet;

pub(super) struct Plan {
    pub haplotype: Option<usize>,
    pub phase: Option<PhaseIdentity>,
    pub calls: Vec<CalledAllele>,
    pub edits: Vec<Edit>,
}
pub(super) struct DecodeBudget {
    pub allele_bases: usize,
    pub record_admission_bytes: usize,
    pub max_allele_bases: usize,
    pub max_record_admission_bytes: usize,
}
fn record<'a>(
    c: &'a exchange::Collection,
    index: usize,
    budget: &mut DecodeBudget,
) -> Result<&'a dyn exchange::vcf::variant::Record, Error> {
    let record = c
        .record(index)
        .ok_or_else(|| bad("selected record is unavailable"))?;
    budget.record_admission_bytes = budget
        .record_admission_bytes
        .checked_add(c.record_byte_limit())
        .filter(|n| *n <= budget.max_record_admission_bytes)
        .ok_or(Error::TooLarge)?;
    Ok(record)
}
fn field<'a>(
    sample: &'a dyn exchange::vcf::variant::record::samples::Sample,
    header: &'a exchange::vcf::Header,
    key: &str,
) -> Result<Option<Value<'a>>, Error> {
    sample
        .get(header, key)
        .transpose()
        .map_err(|e| bad(e.to_string()))
        .map(Option::flatten)
}
fn called(
    c: &exchange::Collection,
    indices: &[usize],
    sample_name: &str,
    policy: &PhasePolicy,
    contig: &str,
    budget: &mut DecodeBudget,
) -> Result<(PhaseIdentity, Vec<Vec<CalledAllele>>), Error> {
    let sample_index = c
        .header()
        .sample_names()
        .iter()
        .position(|s| s == sample_name)
        .ok_or_else(|| bad("selected sample is unavailable"))?;
    let mut phase = None;
    let mut haplotypes: Vec<Vec<CalledAllele>> = Vec::new();
    for &index in indices {
        let record = record(c, index, budget)?;
        if record
            .reference_sequence_name(c.header())
            .map_err(|e| bad(e.to_string()))?
            != contig
        {
            return Err(bad("phase set cannot join different contigs"));
        }
        let samples = record.samples().map_err(|e| bad(e.to_string()))?;
        let sample = samples
            .iter()
            .nth(sample_index)
            .ok_or_else(|| bad("record has no selected sample"))?;
        for key in ["PSL", "PSO", "PSQ"] {
            if field(sample.as_ref(), c.header(), key)?.is_some() {
                return Err(bad(
                    "per-allele phase lists are not interpreted as a PS block",
                ));
            }
        }
        let Some(Value::Genotype(gt)) = field(sample.as_ref(), c.header(), "GT")? else {
            return Err(bad("sample GT is missing or not a typed genotype"));
        };
        let mut alleles = Vec::new();
        for result in gt.iter() {
            if alleles.len() >= 8 {
                return Err(Error::TooLarge);
            }
            let (allele, phasing) = result.map_err(|e| bad(e.to_string()))?;
            let allele = allele
                .ok_or_else(|| bad("missing or partial GT does not establish a haplotype"))?;
            if phasing != Phasing::Phased {
                return Err(bad(
                    "unphased or partially phased GT cannot establish this combined context",
                ));
            }
            if allele > 64 {
                return Err(Error::TooLarge);
            }
            alleles.push(allele);
        }
        if alleles.is_empty() {
            return Err(bad("empty genotype"));
        }
        let current = match field(sample.as_ref(), c.header(), "PS")? {
            Some(Value::Integer(ps)) if ps >= 0 => PhaseIdentity::Explicit {
                sample: sample_name.into(),
                contig: contig.into(),
                ps,
            },
            None if *policy == PhasePolicy::AllowImplicitContigPhaseSet => {
                PhaseIdentity::Implicit {
                    sample: sample_name.into(),
                    contig: contig.into(),
                }
            }
            None => return Err(bad("explicit PS required by selected phase policy")),
            _ => return Err(bad("PS must be a nonnegative integer")),
        };
        if phase.as_ref().is_some_and(|p| p != &current) {
            return Err(bad(
                "selected records do not share one sample/contig phase set",
            ));
        }
        phase = Some(current);
        if haplotypes.is_empty() {
            haplotypes.resize_with(alleles.len(), Vec::new);
        }
        if haplotypes.len() != alleles.len() {
            return Err(bad("unequal ploidy is not joined"));
        }
        for (haplotype, allele_index) in haplotypes.iter_mut().zip(alleles) {
            haplotype.push(CalledAllele {
                record_index: index,
                allele_index,
            });
        }
    }
    Ok((phase.ok_or_else(|| bad("empty record roster"))?, haplotypes))
}
fn allele(
    c: &exchange::Collection,
    source: &Molecule,
    mapping: &Mapping,
    call: &CalledAllele,
    budget: &mut DecodeBudget,
) -> Result<Edit, Error> {
    let record = record(c, call.record_index, budget)?;
    let name = record
        .reference_sequence_name(c.header())
        .map_err(|e| bad(e.to_string()))?;
    if name != mapping.reference_name {
        return Err(bad("record differs from the explicit contig mapping"));
    }
    let bases = record.reference_bases();
    if bases.len() == 0 || bases.len() > 65_536 {
        return Err(Error::TooLarge);
    }
    let alternatives = record.alternate_bases();
    let alternative = if call.allele_index == 0 {
        None
    } else {
        Some(
            alternatives
                .iter()
                .nth(call.allele_index - 1)
                .transpose()
                .map_err(|e| bad(e.to_string()))?
                .ok_or_else(|| bad("selected allele is unavailable"))?,
        )
    };
    let alt_len = alternative.as_ref().map_or(bases.len(), |s| s.len());
    if alt_len == 0 || alt_len > 65_536 {
        return Err(Error::TooLarge);
    }
    budget.allele_bases = budget
        .allele_bases
        .checked_add(bases.len())
        .and_then(|n| n.checked_add(alt_len))
        .filter(|n| *n <= budget.max_allele_bases)
        .ok_or(Error::TooLarge)?;
    let mut reference = String::with_capacity(bases.len());
    for base in bases.iter() {
        let base = base.map_err(|e| bad(e.to_string()))?.to_ascii_uppercase();
        if !matches!(base, b'A' | b'C' | b'G' | b'T') {
            return Err(bad("ambiguous REF is unsupported"));
        }
        reference.push(base as char);
    }
    if reference.len() != bases.len() {
        return Err(bad("REF length disagrees with its calls"));
    }
    let alternative = alternative.map_or_else(|| reference.clone(), |s| s.to_ascii_uppercase());
    if !alternative
        .bytes()
        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    {
        return Err(bad(
            "symbolic, breakend, spanning, missing or ambiguous ALT is unsupported",
        ));
    }
    let start = record
        .variant_start()
        .transpose()
        .map_err(|e| bad(e.to_string()))?
        .map(|p| usize::from(p) - 1)
        .ok_or_else(|| bad("record has no usable position"))? as u64;
    let end = start
        .checked_add(reference.len() as u64)
        .ok_or(Error::TooLarge)?;
    if c.header()
        .contigs()
        .get(name)
        .and_then(|v| v.length())
        .is_some_and(|n| end > n as u64)
    {
        return Err(bad("record lies beyond the declared contig length"));
    }
    let local = start
        .checked_sub(mapping.source_start)
        .and_then(|v| usize::try_from(v).ok())
        .ok_or_else(|| bad("record precedes supplied reference window"))?;
    let local_end = local.checked_add(reference.len()).ok_or(Error::TooLarge)?;
    if source.sequence.as_str().get(local..local_end) != Some(reference.as_str()) {
        return Err(bad(
            "concrete REF does not match the exact supplied reference window",
        ));
    }
    Ok(Edit {
        record_index: call.record_index,
        allele_index: call.allele_index,
        reference_start: start,
        reference_end: end,
        reference,
        alternative,
    })
}
pub(super) fn plans(
    c: &exchange::Collection,
    source: &Molecule,
    mapping: &Mapping,
    request: &ContextRequest,
    budget: &mut DecodeBudget,
) -> Result<Vec<Plan>, Error> {
    let source_end = mapping
        .source_start
        .checked_add(source.sequence.len() as u64)
        .ok_or(Error::TooLarge)?;
    if c.header()
        .contigs()
        .get(&mapping.reference_name)
        .and_then(|v| v.length())
        .is_some_and(|n| source_end > n as u64)
    {
        return Err(bad(
            "supplied window exceeds the file-declared contig extent; no corrected build is inferred",
        ));
    }
    let raw = match request {
        ContextRequest::Allele {
            record_index,
            alternative_index,
            ..
        } => vec![(
            None,
            None,
            vec![CalledAllele {
                record_index: *record_index,
                allele_index: *alternative_index,
            }],
        )],
        ContextRequest::Phased {
            sample,
            record_indices,
            policy,
            ..
        } => {
            if record_indices.is_empty()
                || record_indices.len() > 64
                || record_indices
                    .iter()
                    .copied()
                    .collect::<BTreeSet<_>>()
                    .len()
                    != record_indices.len()
            {
                return Err(bad("record roster must be nonempty, bounded and unique"));
            }
            let (phase, haplotypes) = called(
                c,
                record_indices,
                sample,
                policy,
                &mapping.reference_name,
                budget,
            )?;
            haplotypes
                .into_iter()
                .enumerate()
                .map(|(i, calls)| (Some(i), Some(phase.clone()), calls))
                .collect()
        }
    };
    let mut out = Vec::new();
    for (haplotype, phase, calls) in raw {
        let mut edits = calls
            .iter()
            .map(|call| allele(c, source, mapping, call, budget))
            .collect::<Result<Vec<_>, _>>()?;
        edits.sort_by_key(|edit| (edit.reference_start, edit.reference_end));
        if edits
            .windows(2)
            .any(|p| p[0].reference_end > p[1].reference_start)
        {
            return Err(bad(
                "overlapping records require a separately modeled allele representation",
            ));
        }
        out.push(Plan {
            haplotype,
            phase,
            calls,
            edits,
        });
    }
    Ok(out)
}
