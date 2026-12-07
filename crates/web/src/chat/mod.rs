//! Current-document AI conversation; inference and credentials stay on the host.
mod client;
mod desktop_client;
mod divider;
mod markdown;
mod models;
mod panel;
mod personal;
mod preferences;
mod settings;
mod sources;

pub(crate) use divider::ChatDivider;
pub(crate) use panel::ChatPanel;
pub(crate) use settings::AiSettings;
pub(crate) use sources::SourceOption;

use leptos::prelude::{ArcRwSignal, Get, Update};
thread_local! {
    static SETTINGS_REVISION: ArcRwSignal<u64> = ArcRwSignal::new(0);
}
fn settings_revision() -> u64 {
    SETTINGS_REVISION.with(|value| value.get())
}
fn settings_changed() {
    SETTINGS_REVISION.with(|value| value.update(|value| *value = value.wrapping_add(1)));
}
