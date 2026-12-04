//! Prepared partial-primer glyphs shared by sequence and map views. Pairing is
//! already explicit in annotation metadata; scrolling never aligns sequences.
use collagene_core::cloning::pcr::primer_mapping::{ALIGNMENT_QUALIFIER, Alignment, Event};
use collagene_model::Molecule;
use std::collections::BTreeMap;
#[cfg(target_arch = "wasm32")]
use web_sys::CanvasRenderingContext2d as Ctx;

pub const LANE_HEIGHT: f64 = 42.;
const MAX_PRIMERS: usize = 2048;
const MAX_EVENTS: usize = 200_000;
#[derive(Clone, Debug, PartialEq, Eq)]
struct Prepared {
    events: Vec<Event>,
    length: usize,
}
#[derive(Clone, Default, Debug, PartialEq, Eq)]
pub struct Cache {
    features: BTreeMap<usize, Result<Prepared, String>>,
}
impl Cache {
    pub fn prepare(source: &Molecule) -> Self {
        if source.features.len() > super::sequence::annotation_geometry::MAX_FEATURES {
            return Self::default();
        }
        let mut features = BTreeMap::new();
        let mut events = 0usize;
        let mut primers = 0usize;
        for (index, feature) in source.features.iter().enumerate() {
            if !feature
                .qualifiers
                .iter()
                .any(|(key, _)| key == ALIGNMENT_QUALIFIER)
            {
                continue;
            }
            primers += 1;
            let mapped = if primers > MAX_PRIMERS {
                Err("Primer display limit exceeded".into())
            } else {
                Alignment::from_feature(feature, source)
                    .map_err(|error| error.to_string())
                    .and_then(|alignment| {
                        alignment.ok_or_else(|| "Primer mapping is missing".into())
                    })
                    .and_then(|alignment| {
                        let mut mapped = alignment
                            .events(source)
                            .map_err(|error| error.to_string())?;
                        if alignment.reverse
                            && source.topology == collagene_model::Topology::Circular
                        {
                            for event in &mut mapped {
                                if let Event::Inserted { boundary, .. }
                                | Event::Deleted { boundary, .. } = event
                                {
                                    if *boundary == 0 {
                                        *boundary = source.sequence.len();
                                    }
                                }
                            }
                        }
                        events = events
                            .checked_add(mapped.len())
                            .ok_or("Primer display limit exceeded")?;
                        if events > MAX_EVENTS {
                            return Err("Primer display limit exceeded".into());
                        }
                        Ok(Prepared {
                            events: mapped,
                            length: source.sequence.len(),
                        })
                    })
            };
            features.insert(index, mapped);
        }
        Self { features }
    }
    pub fn contains(&self, index: usize) -> bool {
        self.features.contains_key(&index)
    }
    pub fn has_visible(&self, hidden: &std::collections::BTreeSet<usize>) -> bool {
        self.features.keys().any(|index| !hidden.contains(index))
    }

    #[cfg(target_arch = "wasm32")]
    pub fn draw_sequence(&self, ctx: &Ctx, index: usize, label: &str, row: Row) -> bool {
        let Some(prepared) = self.features.get(&index) else {
            return false;
        };
        ctx.save();
        ctx.set_text_align("left");
        ctx.set_text_baseline("alphabetic");
        let label = label.chars().take(160).collect::<String>();
        match prepared {
            Err(_) => {
                ctx.set_fill_style_str("#b53333");
                ctx.set_font("11px system-ui");
                let _ = ctx.fill_text_with_max_width(
                    &format!("{label} (?)"),
                    row.x,
                    row.y + 12.,
                    row.width,
                );
            }
            Ok(prepared) => {
                let left = prepared
                    .events
                    .iter()
                    .filter_map(|event| match event {
                        Event::Base { position, .. }
                            if row.start <= *position && *position < row.end =>
                        {
                            Some(*position)
                        }
                        _ => None,
                    })
                    .min()
                    .unwrap_or(row.start);
                ctx.set_fill_style_str("#284d6b");
                ctx.set_font("10px system-ui");
                let label_x = row.x + (left - row.start) as f64 * row.cell;
                let _ = ctx.fill_text_with_max_width(
                    &label,
                    label_x,
                    row.y - 3.,
                    (row.width - (label_x - row.x)).max(0.),
                );
                ctx.set_font("12px monospace");
                for event in &prepared.events {
                    match event {
                        Event::Base {
                            position,
                            base,
                            substitution,
                        } if row.start <= *position && *position < row.end => {
                            let x = row.x + (*position - row.start) as f64 * row.cell;
                            if *substitution {
                                ctx.set_fill_style_str("#fbe1df");
                                ctx.fill_rect(x, row.y + 1., row.cell, 14.);
                            }
                            ctx.set_fill_style_str(if *substitution {
                                "#b52e32"
                            } else {
                                "#24527a"
                            });
                            let _ = ctx.fill_text(&(*base as char).to_string(), x, row.y + 12.);
                        }
                        Event::Inserted { boundary, bases }
                            if row.start <= *boundary
                                && (*boundary < row.end
                                    || *boundary == row.end && row.end == prepared.length) =>
                        {
                            let x = row.x + (*boundary - row.start) as f64 * row.cell;
                            ctx.set_stroke_style_str("#b52e32");
                            ctx.set_line_width(1.2);
                            ctx.begin_path();
                            ctx.move_to(x - 3., row.y + 16.);
                            ctx.line_to(x, row.y + 12.);
                            ctx.line_to(x + 3., row.y + 16.);
                            ctx.stroke();
                            ctx.set_fill_style_str("#b52e32");
                            ctx.set_font("10px monospace");
                            let short = bases.chars().take(12).collect::<String>();
                            let text = if bases.len() > 12 {
                                format!("+{short}… ({} nt)", bases.len())
                            } else {
                                format!("+{short}")
                            };
                            let text_x = if *boundary == prepared.length {
                                (x - text.len() as f64 * 6.).max(row.x)
                            } else {
                                x
                            };
                            let _ = ctx.fill_text_with_max_width(
                                &text,
                                text_x,
                                row.y + 25.,
                                (row.width - (text_x - row.x)).max(0.),
                            );
                            ctx.set_font("12px monospace");
                        }
                        Event::Deleted { boundary, length }
                            if row.start <= *boundary
                                && (*boundary < row.end
                                    || *boundary == row.end && row.end == prepared.length) =>
                        {
                            let x = row.x + (*boundary - row.start) as f64 * row.cell;
                            ctx.set_stroke_style_str("#b52e32");
                            ctx.set_line_width(1.2);
                            ctx.begin_path();
                            ctx.move_to(x - 3., row.y + 3.);
                            ctx.line_to(x + 3., row.y + 9.);
                            ctx.move_to(x - 3., row.y + 9.);
                            ctx.line_to(x + 3., row.y + 3.);
                            ctx.stroke();
                            ctx.set_fill_style_str("#b52e32");
                            ctx.set_font("10px monospace");
                            let text = format!("−{length} nt");
                            let text_x = if *boundary == prepared.length {
                                (x - text.len() as f64 * 6.).max(row.x)
                            } else {
                                x
                            };
                            let _ = ctx.fill_text_with_max_width(
                                &text,
                                text_x,
                                row.y + 25.,
                                (row.width - (text_x - row.x)).max(0.),
                            );
                            ctx.set_font("12px monospace");
                        }
                        _ => (),
                    }
                }
            }
        }
        ctx.restore();
        true
    }
    /// A mark is a changed base or indel junction, not a new annealing claim.
    #[cfg(target_arch = "wasm32")]
    pub fn draw_map(
        &self,
        ctx: &Ctx,
        index: usize,
        lane: usize,
        view: super::map::map_labels::View,
        length: usize,
        fallback_position: usize,
    ) {
        use std::f64::consts::{PI, TAU};
        let Some(prepared) = self.features.get(&index) else {
            return;
        };
        if length == 0 {
            return;
        }
        let radius = super::map::map_labels::radius(view);
        let (cx, cy) = (view.width / 2., view.height / 2.);
        let circular = view.topology == collagene_model::Topology::Circular;
        let (inner, outer) = collagene_map_label_layout::radial::feature_band(lane);
        let r = (inner + outer) / 2.;
        ctx.save();
        ctx.set_stroke_style_str("#b52e32");
        ctx.set_fill_style_str("#b52e32");
        ctx.set_line_width(1.6);
        let prepared = match prepared {
            Ok(prepared) => prepared,
            Err(_) => {
                let fraction = fallback_position.min(length) as f64 / length as f64;
                let (x, y) = if circular {
                    let angle = fraction * TAU - PI / 2. + view.rotation;
                    (cx + angle.cos() * radius * r, cy + angle.sin() * radius * r)
                } else {
                    (
                        cx + (fraction * 1.6 - 0.8) * radius,
                        cy - (-0.10 - lane as f64 * 0.07 + 0.0275) * radius,
                    )
                };
                ctx.set_font("bold 12px system-ui");
                let _ = ctx.fill_text("?", x, y);
                ctx.restore();
                return;
            }
        };
        for event in &prepared.events {
            let (position, kind) = match event {
                Event::Base {
                    position,
                    substitution: true,
                    ..
                } => (*position, 0),
                Event::Inserted { boundary, .. } => (*boundary, 1),
                Event::Deleted { boundary, .. } => (*boundary, 2),
                _ => continue,
            };
            let fraction =
                (position.min(length) as f64 + if kind == 0 { 0.5 } else { 0. }) / length as f64;
            let (x, y, dx, dy) = if circular {
                let angle = fraction * TAU - PI / 2. + view.rotation;
                (
                    cx + angle.cos() * radius * r,
                    cy + angle.sin() * radius * r,
                    angle.cos(),
                    angle.sin(),
                )
            } else {
                (
                    cx + (fraction * 1.6 - 0.8) * radius,
                    cy - (-0.10 - lane as f64 * 0.07 + 0.0275) * radius,
                    0.,
                    1.,
                )
            };
            ctx.begin_path();
            if kind == 0 {
                ctx.move_to(x - dx * 4., y - dy * 4.);
                ctx.line_to(x + dx * 4., y + dy * 4.);
                ctx.stroke();
            } else if kind == 1 {
                ctx.move_to(x + dx * 5., y + dy * 5.);
                ctx.line_to(x - dy * 4. - dx * 3., y + dx * 4. - dy * 3.);
                ctx.line_to(x + dy * 4. - dx * 3., y - dx * 4. - dy * 3.);
                ctx.close_path();
                ctx.fill();
            } else {
                ctx.move_to(x - 3., y - 3.);
                ctx.line_to(x + 3., y + 3.);
                ctx.move_to(x - 3., y + 3.);
                ctx.line_to(x + 3., y - 3.);
                ctx.stroke();
            }
        }
        ctx.restore();
    }
}
#[cfg(target_arch = "wasm32")]
#[derive(Clone, Copy)]
pub struct Row {
    pub start: usize,
    pub end: usize,
    pub x: f64,
    pub cell: f64,
    pub y: f64,
    pub width: f64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use collagene_core::cloning::pcr::primer_mapping::SEQUENCE_QUALIFIER;
    use collagene_model::{Feature, Location, Sequence, Topology};
    #[test]
    fn reverse_origin_tail_stays_beside_its_last_row_binding_domain() {
        let mut source = Molecule::dna(
            "Plasmid",
            "ACGTACGTGCTAGACCTGATCGTACGATCCTAGGATCGTT",
            Topology::Circular,
        )
        .unwrap();
        let n = source.sequence.len();
        let domain = Sequence::dna(&source.sequence.as_str()[n - 8..])
            .unwrap()
            .reverse_complement()
            .unwrap();
        source.features.push(Feature {
            kind: "primer_bind".into(),
            location: Location::Complement(Box::new(Location::range(n - 8, n))),
            qualifiers: vec![
                ("label".into(), Some("Origin_rev".into())),
                (
                    SEQUENCE_QUALIFIER.into(),
                    Some(format!("GA{}", domain.as_str())),
                ),
                (ALIGNMENT_QUALIFIER.into(), Some("1:0:-:2I8M".into())),
            ],
            needs_review: false,
        });
        let cache = Cache::prepare(&source);
        let prepared = cache.features[&0].as_ref().unwrap();
        assert_eq!(prepared.length, n);
        assert!(
            matches!(&prepared.events[0],Event::Inserted {boundary,bases} if *boundary==n && bases=="GA")
        );
        assert!(matches!(&prepared.events[1],Event::Base {position,..} if *position==n-1));
    }
}
