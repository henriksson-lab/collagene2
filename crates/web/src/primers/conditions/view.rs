use super::{Draft, Field, Mode};
use leptos::prelude::*;

#[component]
pub fn ConditionsEditor(
    value: Memo<Draft>,
    on_change: Callback<Draft>,
    #[prop(optional)] compact: bool,
) -> impl IntoView {
    view! {
        <label>"Duplex salt model"
            <select aria-label="Duplex salt model"
                prop:value=move || match value.get().mode { Mode::Sodium=>"sodium",Mode::MixedFree=>"mixed-free",Mode::MixedEstimated=>"mixed-estimated" }
                on:change=move |event| {
                    let mut next=value.get_untracked();
                    next.mode=match event_target_value(&event).as_str() {
                        "mixed-free"=>Mode::MixedFree,
                        "mixed-estimated"=>Mode::MixedEstimated,
                        "sodium"=>Mode::Sodium,
                        _=>return,
                    };
                    on_change.run(next);
                }>
                <option value="sodium">"Sodium — SantaLucia 1998"</option>
                <option value="mixed-free">"Mixed ions — declared free magnesium"</option>
                <option value="mixed-estimated">"Mixed ions — estimate free magnesium from total Mg/dNTP"</option>
            </select>
        </label>
        <div class="primer-grid">
            <ConditionField value on_change field=Field::Sodium/>
            <ConditionField value on_change field=Field::Strands/>
            <Show when=move || value.get().mode!=Mode::Sodium>
                <ConditionField value on_change field=Field::Potassium/>
                <ConditionField value on_change field=Field::Tris/>
                <ConditionField value on_change field=Field::Magnesium/>
            </Show>
            <Show when=move || value.get().mode==Mode::MixedEstimated>
                <ConditionField value on_change field=Field::Dntp/>
            </Show>
        </div>
        <Show when=move || !compact>
        <p class="helper">"Total strand concentration includes both complementary strands."</p>
        <details><summary>"Duplex model assumptions"</summary>
            <p>"Tm is a duplex estimate. Folding energies use a separate model."</p>
            <Show when=move || { value.get().mode == Mode::MixedFree }>
                <p>"Enter free magnesium. The mixed-ion model covers concrete, non-self-complementary 9–60-base duplexes; extrapolation beyond primary length/GC ranges is reported."</p>
            </Show>
            <Show when=move || { value.get().mode == Mode::MixedEstimated }>
                <p>"The dNTP association estimate requires 0 mM sodium, 50 mM potassium and 5 mM protonated Tris. Enter total magnesium and the sum of all four dNTPs. Other chelators and changes during PCR are outside this estimate."</p>
            </Show>
        </details>
        </Show>
    }
}
#[component]
fn ConditionField(value: Memo<Draft>, on_change: Callback<Draft>, field: Field) -> impl IntoView {
    view! {
        <label>{field.label()}
            <input type="number" aria-label=field.label() maxlength="64"
                prop:value=move || value.with(|draft|draft.value(field).to_string())
                on:input=move |event| {
                    let mut next=value.get_untracked();
                    next.set(field,event_target_value(&event));
                    on_change.run(next);
                }/>
        </label>
    }
}
