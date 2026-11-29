//! Actual inherited-strand composition. Reference annotation co-sourcing never
//! enters this boundary. All coordinates come from same-invocation graph capture.
use super::*;
use chemistry::{Duplex, Nick, Strand, Terminus};
use collagene_model::Topology;

pub(super) fn admit(inputs: &[reference::Input], sources: &[&TrackedDuplex]) -> Result<(), Error> {
    if inputs.len() != sources.len() || !(2..=5).contains(&sources.len()) {
        return Err(format("native operand count differs"));
    }
    let mut total = 0usize;
    for (input, source) in inputs.iter().zip(sources) {
        source.validate()?;
        total = total
            .checked_add(source.top.len())
            .and_then(|n| n.checked_add(source.bottom.len()))
            .filter(|n| *n <= 4_000_000)
            .ok_or(Error::TooLarge)?;
        if source.duplex.top != input.molecule.sequence
            || source.topology != input.molecule.topology
        {
            return Err(format("actual native strand/reference binding differs"));
        }
        if source.bottom_start != 0 || source.top.len() != source.bottom.len() {
            return Err(unsupported(
                "complete aligned paired input extents required; ragged or unrepresented strands cannot be inferred",
            ));
        }
    }
    Ok(())
}
pub(super) fn crossover_nicks(
    sources: &[&TrackedDuplex],
    sites: &[reference::SiteHit],
) -> Result<(), Error> {
    for site in sites {
        let source = sources
            .get(site.input)
            .ok_or_else(|| format("site source absent"))?;
        let n = source.top.len() as i64;
        let left = site.switch_boundary as i64 - if site.reverse { 7 } else { 0 };
        for nick in &source.nicks {
            let in_domain = (0..=7).any(|k| {
                let position = left + k;
                if source.topology == Topology::Circular {
                    position.rem_euclid(n) == nick.position.rem_euclid(n)
                } else {
                    position == nick.position
                }
            });
            if in_domain {
                return Err(unsupported(
                    "a nick at a crossover domain or scissile boundary has unsupported linkage chemistry",
                ));
            }
        }
    }
    Ok(())
}
fn strand(s: reference::physical::Strand) -> Strand {
    match s {
        reference::physical::Strand::Top => Strand::Top,
        reference::physical::Strand::Bottom => Strand::Bottom,
    }
}
fn end(source: &TrackedDuplex, s: Strand, five_prime: bool) -> (bool, Terminus) {
    let left = (s == Strand::Top) == five_prime;
    (left, if left { source.left } else { source.right })
}
fn ends(
    sources: &[&TrackedDuplex],
    maps: &[SourceMapping],
    length: usize,
) -> Result<(Terminus, Terminus), Error> {
    let endpoint = |product_strand: Strand,
                    five_prime: bool|
     -> Result<(usize, bool, Terminus), Error> {
        let m = maps
            .iter()
            .find(|m| {
                m.mapping.product_strand == product_strand
                    && if five_prime {
                        m.mapping.product_start == 0
                    } else {
                        m.mapping.product_end == length
                    }
            })
            .ok_or_else(|| format("linear exterior ancestry absent"))?;
        let s = sources[m.input];
        let own = &m.mapping;
        let source_length = if own.source_strand == Strand::Top {
            s.top.len()
        } else {
            s.bottom.len()
        };
        if (five_prime && own.source_start != 0) || (!five_prime && own.source_end != source_length)
        {
            return Err(unsupported(
                "linear product exterior does not inherit an actual source terminus",
            ));
        }
        let (left, chemistry) = end(s, own.source_strand, five_prime);
        Ok((m.input, left, chemistry))
    };
    let left = endpoint(Strand::Top, true)?;
    let left_complement = endpoint(Strand::Bottom, false)?;
    let right = endpoint(Strand::Top, false)?;
    let right_complement = endpoint(Strand::Bottom, true)?;
    if left != left_complement || right != right_complement {
        return Err(unsupported(
            "product exterior would mix unrepresented terminal chemistries",
        ));
    }
    Ok((left.2, right.2))
}
pub(super) fn compose(
    sources: &[&TrackedDuplex],
    product: &reference::Product,
    map: &reference::physical::ProductMap,
) -> Result<(TrackedDuplex, Vec<SourceMapping>, Vec<ExchangeBond>), Error> {
    let n = product.molecule.sequence.len();
    let mut mappings = Vec::new();
    let mut bonds = Vec::new();
    for (native, output) in [
        (reference::physical::Strand::Top, Strand::Top),
        (reference::physical::Strand::Bottom, Strand::Bottom),
    ] {
        for m in map.segments(native) {
            if mappings.len() >= 1024 {
                return Err(Error::TooLarge);
            }
            mappings.push(SourceMapping {
                input: m.input,
                mapping: chemistry::StrandMapping {
                    source_strand: strand(m.source_strand),
                    source_start: m.source_start,
                    source_end: m.source_end,
                    product_strand: output,
                    product_start: m.output_start,
                    product_end: m.output_end,
                    reverse: false,
                    synthesized: false,
                },
            });
        }
        for b in map.exchange_bonds(native) {
            if bonds.len() >= 256 {
                return Err(Error::TooLarge);
            }
            let endpoint = |p: reference::physical::Endpoint| Endpoint {
                input: p.input,
                strand: strand(p.strand),
                boundary: p.boundary,
            };
            bonds.push(ExchangeBond {
                strand: output,
                boundary: b.output_boundary,
                from: endpoint(b.from),
                to: endpoint(b.to),
                subtype: b.subtype,
            });
        }
    }
    let mut nicks = Vec::new();
    for m in &mappings {
        let source = sources[m.input];
        let own = &m.mapping;
        for nick in &source.nicks {
            if nick.strand != own.source_strand {
                continue;
            }
            let source_n = source.top.len() as i64;
            let stored = if nick.strand == Strand::Top {
                nick.position
            } else {
                source_n - nick.position
            };
            let stored = if source.topology == Topology::Circular {
                stored.rem_euclid(source_n)
            } else {
                stored
            };
            let Ok(stored) = usize::try_from(stored) else {
                return Err(format("native nick boundary outside stored source"));
            };
            if own.source_start <= stored && stored < own.source_end {
                if nicks.len() >= 10_000 {
                    return Err(Error::TooLarge);
                }
                let stored = own.product_start + stored - own.source_start;
                let position = if own.product_strand == Strand::Top {
                    stored as i64
                } else {
                    n as i64 - stored as i64
                };
                let position = if product.molecule.topology == Topology::Circular {
                    position.rem_euclid(n as i64)
                } else {
                    position
                };
                nicks.push(Nick {
                    chemistry: nick.chemistry,
                    strand: own.product_strand,
                    position,
                });
            }
        }
    }
    let (left, right) = if product.molecule.topology == Topology::Linear {
        ends(sources, &mappings, n)?
    } else {
        (Terminus::UNKNOWN, Terminus::UNKNOWN)
    };
    let duplex = Duplex {
        top: product.molecule.sequence.clone(),
        bottom: product.molecule.sequence.reverse_complement()?,
        bottom_start: 0,
        topology: product.molecule.topology,
        left,
        right,
        nicks,
    };
    let pieces = mappings
        .iter()
        .map(|m| {
            let own = &m.mapping;
            tracked_duplex::Piece {
                source: sources[m.input],
                strand: own.source_strand,
                start: own.source_start,
                len: own.source_end - own.source_start,
                destination: own.product_strand,
                offset: own.product_start,
            }
        })
        .collect::<Vec<_>>();
    let state = TrackedDuplex::from_inherited_pieces(duplex, &pieces)?;
    Ok((state, mappings, bonds))
}
