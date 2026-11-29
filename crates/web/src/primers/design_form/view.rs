//! Compact typed placement controls; no payload editor or internal identifiers.
use super::*;
use leptos::prelude::*;

#[derive(Clone, Copy)]
enum Field {
    WindowStart,
    WindowEnd,
    ProductMin,
    ProductMax,
    PositionStart(bool),
    PositionEnd(bool),
    MinLength(bool),
    MaxLength(bool),
    Name(bool),
    Annealing(bool),
    Tail(bool),
    SiteStart(bool),
    SiteEnd(bool),
}
impl Field {
    fn value(self, draft: &Draft) -> &str {
        match self {
            Self::WindowStart => &draft.window.start,
            Self::WindowEnd => &draft.window.end,
            Self::ProductMin => &draft.product_min,
            Self::ProductMax => &draft.product_max,
            Self::PositionStart(r) => &draft.end(r).positions.start,
            Self::PositionEnd(r) => &draft.end(r).positions.end,
            Self::MinLength(r) => &draft.end(r).min_length,
            Self::MaxLength(r) => &draft.end(r).max_length,
            Self::Name(r) => &draft.end(r).name,
            Self::Annealing(r) => &draft.end(r).annealing,
            Self::Tail(r) => &draft.end(r).tail,
            Self::SiteStart(r) => &draft.end(r).site.start,
            Self::SiteEnd(r) => &draft.end(r).site.end,
        }
    }
    fn set(self, draft: &mut Draft, value: String) {
        let field = match self {
            Self::WindowStart => &mut draft.window.start,
            Self::WindowEnd => &mut draft.window.end,
            Self::ProductMin => &mut draft.product_min,
            Self::ProductMax => &mut draft.product_max,
            Self::PositionStart(r) => &mut draft.end_mut(r).positions.start,
            Self::PositionEnd(r) => &mut draft.end_mut(r).positions.end,
            Self::MinLength(r) => &mut draft.end_mut(r).min_length,
            Self::MaxLength(r) => &mut draft.end_mut(r).max_length,
            Self::Name(r) => &mut draft.end_mut(r).name,
            Self::Annealing(r) => &mut draft.end_mut(r).annealing,
            Self::Tail(r) => &mut draft.end_mut(r).tail,
            Self::SiteStart(r) => &mut draft.end_mut(r).site.start,
            Self::SiteEnd(r) => &mut draft.end_mut(r).site.end,
        };
        *field = value;
    }
    fn is_text(self) -> bool {
        matches!(self, Self::Name(_) | Self::Annealing(_) | Self::Tail(_))
    }
}
#[component]
fn TextField(draft: RwSignal<Draft>, field: Field, label: &'static str) -> impl IntoView {
    view! {
        <label>{label}
            <input type=if field.is_text() { "text" } else { "number" }
                maxlength=if field.is_text() { "200" } else { "16" }
                prop:value=move || draft.with(|value| field.value(value).to_owned())
                on:input=move |event| draft.update(|value| field.set(value, event_target_value(&event)))/>
        </label>
    }
}
#[component]
pub(crate) fn DesignPlacementEditor(draft: RwSignal<Draft>) -> impl IntoView {
    view! {
        <section class="primer-placement">
            <div class="primer-grid">
                <TextField draft field=Field::WindowStart label="Search from base"/>
                <TextField draft field=Field::WindowEnd label="Through base"/>
                <TextField draft field=Field::ProductMin label="Minimum product (bp)"/>
                <TextField draft field=Field::ProductMax label="Maximum product (bp)"/>
            </div>
            <label class="primer-check"><input type="checkbox"
                prop:checked=move || draft.with(|value| value.include_tails)
                on:change=move |event| draft.update(|value| value.include_tails = event_target_checked(&event))/>
                "Include added tails in product length"
            </label>
            <details><summary>"Regions the product must contain"</summary>
                <RegionEditor draft end=None/>
            </details>
            <EndEditor draft reverse=false/>
            <EndEditor draft reverse=true/>
        </section>
    }
}
#[component]
fn EndEditor(draft: RwSignal<Draft>, reverse: bool) -> impl IntoView {
    let title = if reverse {
        "Reverse primer"
    } else {
        "Forward primer"
    };
    view! {
        <details open>
            <summary>{title}</summary>
            <label class="primer-check"><input type="checkbox"
                prop:checked=move || draft.with(|value| value.end(reverse).forced)
                on:change=move |event| draft.update(|value| value.end_mut(reverse).forced = event_target_checked(&event))/>
                "Use a fixed primer sequence"
            </label>
            <Show when=move || !draft.with(|value| value.end(reverse).forced)>
                <div class="primer-grid">
                    <TextField draft field=Field::PositionStart(reverse)
                        label=if reverse { "Earliest binding end (base)" } else { "Earliest binding start (base)" }/>
                    <TextField draft field=Field::PositionEnd(reverse)
                        label=if reverse { "Latest binding end (base)" } else { "Latest binding start (base)" }/>
                    <TextField draft field=Field::MinLength(reverse) label="Minimum annealing length"/>
                    <TextField draft field=Field::MaxLength(reverse) label="Maximum annealing length"/>
                </div>
            </Show>
            <Show when=move || draft.with(|value| value.end(reverse).forced)>
                <TextField draft field=Field::Name(reverse) label="Primer name"/>
                <TextField draft field=Field::Annealing(reverse) label="Annealing sequence (5′–3′)"/>
                <div class="primer-grid">
                    <TextField draft field=Field::SiteStart(reverse) label="Binds from base"/>
                    <TextField draft field=Field::SiteEnd(reverse) label="Through base"/>
                </div>
            </Show>
            <TextField draft field=Field::Tail(reverse) label="Added 5′ tail"/>
            <details><summary>"Binding regions and junctions"</summary>
                <RegionEditor draft end=Some(reverse)/>
                <JunctionEditor draft reverse/>
            </details>
        </details>
    }
}
#[component]
fn RegionEditor(draft: RwSignal<Draft>, end: Option<bool>) -> impl IntoView {
    view! {
        <For each=move || draft.with(|value| value.regions(end).to_vec()) key=|row| row.key
            children=move |row| view! { <RegionRow draft end row_key=row.key/> }/>
        <button class="text-tool" disabled=move || draft.with(|value| value.regions(end).len() >= 32)
            on:click=move |_| draft.update(|value| value.add_region(end))>"Add region"</button>
    }
}
#[component]
fn RegionRow(draft: RwSignal<Draft>, end: Option<bool>, row_key: u64) -> impl IntoView {
    let kind = move || {
        draft.with(|value| {
            value
                .regions(end)
                .iter()
                .find(|row| row.key == row_key)
                .map(|row| match row.kind {
                    RegionKind::Allowed => "allowed",
                    RegionKind::Required => "required",
                    RegionKind::Excluded => "excluded",
                })
                .unwrap_or("required")
        })
    };
    view! {
        <div class="primer-region-row">
            <Show when=move || end.is_some()>
                <label>"Binding region"<select prop:value=kind on:change=move |event| {
                    let selected = match event_target_value(&event).as_str() {
                        "allowed" => RegionKind::Allowed, "required" => RegionKind::Required,
                        "excluded" => RegionKind::Excluded, _ => return,
                    };
                    draft.update(|value| { if let Some(row) = value.regions_mut(end).iter_mut().find(|row| row.key == row_key) { row.kind = selected; } });
                }>
                    <option value="allowed">"Allowed region"</option>
                    <option value="required">"Must cover region"</option>
                    <option value="excluded">"Must avoid region"</option>
                </select></label>
            </Show>
            <div class="primer-grid">
                {[false, true].into_iter().map(move |last| view! {
                    <label>{if last { "Through base" } else { "From base" }}
                        <input type="number" min="1" maxlength="16"
                            prop:value=move || draft.with(|value| value.regions(end).iter().find(|row| row.key == row_key)
                                .map(|row| if last { row.interval.end.clone() } else { row.interval.start.clone() }).unwrap_or_default())
                            on:input=move |event| draft.update(|value| {
                                if let Some(row) = value.regions_mut(end).iter_mut().find(|row| row.key == row_key) {
                                    if last { row.interval.end = event_target_value(&event); } else { row.interval.start = event_target_value(&event); }
                                }
                            })/>
                    </label>
                }).collect_view()}
            </div>
            <button class="text-tool" on:click=move |_| draft.update(|value| value.regions_mut(end).retain(|row| row.key != row_key))>"Remove region"</button>
        </div>
    }
}
#[component]
fn JunctionEditor(draft: RwSignal<Draft>, reverse: bool) -> impl IntoView {
    view! {
        <For each=move || draft.with(|value| value.end(reverse).junctions.clone()) key=|row| row.key
            children=move |row| {
                let key = row.key;
                view! {
                    <fieldset><legend>"Anneal across junction"</legend>
                        {[0u8, 1, 2].into_iter().map(move |field| view! {
                            <label>{match field { 0 => "Junction after base", 1 => "Minimum bases before", _ => "Minimum bases after" }}
                                <input type="number" min="1" maxlength="16"
                                    prop:value=move || draft.with(|value| value.end(reverse).junctions.iter().find(|row| row.key == key)
                                        .map(|row| match field { 0 => row.after_base.clone(), 1 => row.before.clone(), _ => row.after.clone() }).unwrap_or_default())
                                    on:input=move |event| draft.update(|value| {
                                        if let Some(row) = value.end_mut(reverse).junctions.iter_mut().find(|row| row.key == key) {
                                            let text = event_target_value(&event);
                                            match field { 0 => row.after_base = text, 1 => row.before = text, _ => row.after = text }
                                        }
                                    })/>
                            </label>
                        }).collect_view()}
                        <button class="text-tool" on:click=move |_| draft.update(|value| value.end_mut(reverse).junctions.retain(|row| row.key != key))>"Remove junction"</button>
                    </fieldset>
                }
            }/>
        <button class="text-tool" disabled=move || draft.with(|value| value.end(reverse).junctions.len() >= 16)
            on:click=move |_| draft.update(|value| value.add_junction(reverse))>"Add junction"</button>
    }
}
