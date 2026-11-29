//! Readable rendering of native cut events; no cleavage geometry is inferred here.
use collagene_model::restriction::{Cleavage, CutPlacement, CutStrand, Mechanism};

pub(crate) fn cleavage(cut: Cleavage) -> String {
    match cut {
        Cleavage::Paired(pair) => {
            format!("paired break: top {} / bottom {}", pair.top, pair.bottom)
        }
        Cleavage::Nick { strand, boundary } => format!(
            "{} nick: {}",
            if strand == CutStrand::Top {
                "top"
            } else {
                "bottom"
            },
            boundary
        ),
    }
}

pub(crate) fn placements(cuts: &[CutPlacement]) -> String {
    if cuts.is_empty() {
        return "Cut mechanism unavailable".into();
    }
    cuts.iter()
        .map(|cut| match cut.bounded {
            Some(bounded) => format!("Cut {} · {}", cut.cut_index + 1, cleavage(bounded)),
            None => format!(
                "Cut {} · outside source ({})",
                cut.cut_index + 1,
                cleavage(cut.raw)
            ),
        })
        .collect::<Vec<_>>()
        .join("; ")
}

pub(crate) fn mechanism(value: &Mechanism) -> String {
    match value {
        Mechanism::Deterministic { cuts } => cuts
            .iter()
            .copied()
            .map(cleavage)
            .collect::<Vec<_>>()
            .join("; "),
        Mechanism::Unsupported(_) => "Cut mechanism unavailable; review source limitations".into(),
    }
}

pub(crate) fn bonds(cuts: &[CutPlacement]) -> impl Iterator<Item = (usize, bool)> + '_ {
    cuts.iter()
        .filter_map(|cut| cut.bounded)
        .flat_map(Cleavage::bonds)
        .filter_map(|(strand, boundary)| {
            usize::try_from(boundary)
                .ok()
                .map(|boundary| (boundary, strand == CutStrand::Bottom))
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_model::restriction::PairedBreak;

    #[test]
    fn display_preserves_both_sided_cut_ordinals_and_every_strand_marker() {
        let cuts = [(10, 8), (34, 32)]
            .into_iter()
            .enumerate()
            .map(|(cut_index, (top, bottom))| {
                let raw = Cleavage::Paired(PairedBreak { top, bottom });
                CutPlacement {
                    cut_index,
                    raw,
                    bounded: Some(raw),
                }
            })
            .collect::<Vec<_>>();
        assert_eq!(
            bonds(&cuts).collect::<Vec<_>>(),
            [(10, false), (8, true), (34, false), (32, true)]
        );
        let label = placements(&cuts);
        assert!(label.contains("Cut 1 · paired break: top 10 / bottom 8"));
        assert!(label.contains("Cut 2 · paired break: top 34 / bottom 32"));
    }

    #[test]
    fn nick_and_unavailable_pair_never_display_a_fabricated_second_strand() {
        let nick = Cleavage::Nick {
            strand: CutStrand::Bottom,
            boundary: 7,
        };
        let cuts = vec![
            CutPlacement {
                cut_index: 0,
                raw: nick,
                bounded: Some(nick),
            },
            CutPlacement {
                cut_index: 1,
                raw: Cleavage::Paired(PairedBreak { top: -2, bottom: 2 }),
                bounded: None,
            },
        ];
        assert_eq!(bonds(&cuts).collect::<Vec<_>>(), [(7, true)]);
        let label = placements(&cuts);
        assert!(label.contains("bottom nick: 7"));
        assert!(label.contains("Cut 2 · outside source"));
    }
}
