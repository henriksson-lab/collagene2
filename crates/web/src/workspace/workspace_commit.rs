//! Validate a complete scientific edit before its caller installs it atomically.
use collagene_core::documents::workspace::Workspace;
use leptos::prelude::*;

pub fn prepare(
    next: Workspace,
    validate: Callback<Workspace, Result<(), String>>,
    guard: impl Fn() -> Result<(), String>,
) -> Result<Workspace, String> {
    guard()?;
    validate.run(next.clone())?;
    guard()?;
    Ok(next)
}
