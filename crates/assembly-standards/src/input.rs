//! One bounded source-axis roster and explicit oriented item/context intervals.
use crate::{Error, Result, assessment::Limits, require, text};
use collagene_model::{Alphabet, Sequence, Topology, complement};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Span {
    pub start: usize,
    pub length: usize,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Axis {
    pub id: String,
    pub sequence: Sequence,
    pub topology: Topology,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Item {
    pub id: String,
    pub slot: String,
    pub axis_id: String,
    pub interval: Span,
    pub reverse: bool,
    pub body_start: usize,
    pub body_end: usize,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Context {
    pub class_id: String,
    pub axis_id: String,
    pub interval: Span,
    pub reverse: bool,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, String, 128>")]
    pub members: Vec<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[cfg_attr(feature = "json-schema", derive(schemars::JsonSchema))]
#[serde(deny_unknown_fields)]
pub struct Input {
    pub phase_id: String,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Axis, 128>")]
    pub axes: Vec<Axis>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Item, 128>")]
    pub items: Vec<Item>,
    #[serde(deserialize_with = "collagene_model::decode::bounded_vec::<_, Context, 16>")]
    pub contexts: Vec<Context>,
}
impl Span {
    fn validate(self, axis: &Axis) -> Result<()> {
        let n = axis.sequence.len();
        require(
            self.length > 0
                && self.start < n
                && self.length <= n
                && (axis.topology == Topology::Circular || self.length <= n - self.start),
            "axis interval",
        )
    }
}
impl Input {
    pub fn validate(&self, limits: &Limits) -> Result<()> {
        limits.validate()?;
        if self.axes.len() > 128 || self.items.len() > limits.max_parts || self.contexts.len() > 16
        {
            return Err(Error::Limit("input roster"));
        }
        require(text(&self.phase_id, 96), "phase identity")?;
        let mut ids = std::collections::BTreeSet::new();
        let mut bases = 0_usize;
        for axis in &self.axes {
            require(
                text(&axis.id, 96)
                    && ids.insert(axis.id.as_str())
                    && axis.sequence.alphabet() == Alphabet::Dna
                    && !axis.sequence.is_empty(),
                "axis identity/alphabet",
            )?;
            bases = bases
                .checked_add(axis.sequence.len())
                .ok_or(Error::Limit("axis bases"))?;
            if bases > limits.max_bases {
                return Err(Error::Limit("aggregate source bases"));
            }
        }
        ids.clear();
        let mut selected_bases = 0usize;
        for item in &self.items {
            require(
                text(&item.id, 96)
                    && ids.insert(item.id.as_str())
                    && text(&item.slot, 96)
                    && text(&item.axis_id, 96),
                "item identity",
            )?;
            let axis = self
                .axis(&item.axis_id)
                .ok_or(Error::Invalid("unknown item axis"))?;
            item.interval.validate(axis)?;
            selected_bases = selected_bases
                .checked_add(item.interval.length)
                .ok_or(Error::Limit("selected item bases"))?;
            if selected_bases > limits.max_bases {
                return Err(Error::Limit("aggregate selected item bases"));
            }
            require(
                item.body_start < item.body_end && item.body_end <= item.interval.length,
                "item body interval",
            )?;
        }
        let mut classes = std::collections::BTreeSet::new();
        for context in &self.contexts {
            require(
                text(&context.class_id, 96)
                    && classes.insert(context.class_id.as_str())
                    && text(&context.axis_id, 96)
                    && context.members.len() <= 128,
                "context identity",
            )?;
            context.interval.validate(
                self.axis(&context.axis_id)
                    .ok_or(Error::Invalid("unknown context axis"))?,
            )?;
            let mut members = std::collections::BTreeSet::new();
            for id in &context.members {
                require(
                    text(id, 96) && ids.contains(id.as_str()) && members.insert(id),
                    "context member identity",
                )?;
            }
        }
        Ok(())
    }
    pub(crate) fn axis(&self, id: &str) -> Option<&Axis> {
        self.axes.iter().find(|axis| axis.id == id)
    }
    pub(crate) fn item(&self, id: &str) -> Option<&Item> {
        self.items.iter().find(|item| item.id == id)
    }
    pub(crate) fn context(&self, id: &str) -> Option<&Context> {
        self.contexts.iter().find(|context| context.class_id == id)
    }
    pub(crate) fn item_view(&self, item: &Item) -> View<'_> {
        View {
            axis: self.axis(&item.axis_id).unwrap(),
            span: item.interval,
            reverse: item.reverse,
            offset: 0,
            length: item.interval.length,
            circular: false,
        }
    }
    pub(crate) fn context_view(&self, context: &Context) -> View<'_> {
        let axis = self.axis(&context.axis_id).unwrap();
        View {
            axis,
            span: context.interval,
            reverse: context.reverse,
            offset: 0,
            length: context.interval.length,
            circular: axis.topology == Topology::Circular
                && context.interval.length == axis.sequence.len(),
        }
    }
    /// Position and length of an item's whole interval/body along a context axis.
    /// None means a different axis or noncontained interval, never a DNA mismatch search.
    pub(crate) fn placed(
        &self,
        context: &Context,
        item: &Item,
        body: bool,
    ) -> Option<(usize, usize)> {
        if context.axis_id != item.axis_id {
            return None;
        }
        let n = self.axis(&context.axis_id)?.sequence.len();
        let (start, length) = if body {
            let offset = if item.reverse {
                item.interval.length - item.body_end
            } else {
                item.body_start
            };
            (
                (item.interval.start + offset) % n,
                item.body_end - item.body_start,
            )
        } else {
            (item.interval.start, item.interval.length)
        };
        let at = (start + n - context.interval.start) % n;
        let full_circle = self.axis(&context.axis_id)?.topology == Topology::Circular
            && context.interval.length == n;
        if !full_circle && at.checked_add(length)? > context.interval.length {
            return None;
        }
        let oriented = if context.reverse {
            if full_circle {
                (n - (at + length) % n) % n
            } else {
                context.interval.length - at - length
            }
        } else {
            at
        };
        Some((oriented, length))
    }
}
#[derive(Clone, Copy)]
pub(crate) struct View<'a> {
    pub axis: &'a Axis,
    pub span: Span,
    pub reverse: bool,
    pub offset: usize,
    pub length: usize,
    pub circular: bool,
}
impl View<'_> {
    pub fn at(self, position: usize) -> u8 {
        let local = self.offset + position % self.length;
        let offset = if self.reverse {
            self.span.length - 1 - local
        } else {
            local
        };
        let byte = self.axis.sequence.as_str().as_bytes()
            [(self.span.start + offset) % self.axis.sequence.len()];
        if self.reverse {
            complement(byte, Alphabet::Dna)
        } else {
            byte
        }
    }
    pub fn sub(self, start: usize, end: usize) -> Self {
        Self {
            offset: self.offset + start,
            length: end - start,
            circular: false,
            ..self
        }
    }
}
