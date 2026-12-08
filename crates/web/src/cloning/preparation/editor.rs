//! Preparation forms edit either a transient analysis or the admitted assembly draft.
use super::cloning_methods_model::MethodsState;
use crate::{assembly::draft::model::Draft, workspace::drafts::State};
use leptos::prelude::*;

#[derive(Clone, Copy)]
pub(crate) enum Editor {
    Analysis(RwSignal<MethodsState>),
    Assembly(State<Draft>),
}
impl Editor {
    pub(crate) fn get(self) -> MethodsState {
        self.with(Clone::clone)
    }
    pub(crate) fn get_untracked(self) -> MethodsState {
        self.with_untracked(Clone::clone)
    }
    pub(crate) fn with<R>(self, read: impl FnOnce(&MethodsState) -> R) -> R {
        match self {
            Self::Analysis(value) => value.with(read),
            Self::Assembly(draft) => draft.with(|draft| read(&draft.methods)),
        }
    }
    pub(crate) fn with_untracked<R>(self, read: impl FnOnce(&MethodsState) -> R) -> R {
        match self {
            Self::Analysis(value) => value.with_untracked(read),
            Self::Assembly(draft) => draft.with_untracked(|draft| read(&draft.methods)),
        }
    }
    pub(crate) fn try_with_untracked<R>(self, read: impl FnOnce(&MethodsState) -> R) -> Option<R> {
        match self {
            Self::Analysis(value) => value.try_with_untracked(read),
            Self::Assembly(draft) => draft.try_with_untracked(|draft| read(&draft.methods)),
        }
    }
    pub(crate) fn replace(self, value: MethodsState) -> Result<(), String> {
        match self {
            Self::Analysis(state) => {
                state.set(value);
                Ok(())
            }
            Self::Assembly(draft) => {
                let mut next = draft.get_untracked();
                next.methods = value;
                next.sync_rows();
                draft.replace(next)
            }
        }
    }
    pub(crate) fn edit(self, change: impl FnOnce(&mut MethodsState)) -> Result<(), String> {
        match self {
            Self::Analysis(value) => {
                value.update(change);
                Ok(())
            }
            Self::Assembly(draft) => draft.edit(|draft| {
                change(&mut draft.methods);
                draft.sync_rows();
            }),
        }
    }
    pub(crate) fn input(
        self,
        event: &web_sys::Event,
        accepted: impl ToString,
        change: impl FnOnce(&mut MethodsState),
    ) {
        crate::workspace::form::control_result(self.edit(change), || {
            crate::workspace::form::restore_control(event, accepted)
        });
    }
}
