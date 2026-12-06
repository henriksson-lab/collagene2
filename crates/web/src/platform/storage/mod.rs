//! Small view preferences. Document persistence belongs to the library record saver.
mod browser;
use crate::platform::desktop_rpc;
use collagene_desktop_protocol as wire;
use futures_util::lock::Mutex;
use std::rc::Rc;

#[derive(Clone)]
pub enum Database {
    Browser(web_sys::IdbDatabase),
    Native {
        state: Rc<Mutex<Option<wire::library::Digest>>>,
    },
}
impl Database {
    pub fn close(&self) {
        if let Self::Browser(database) = self {
            database.close();
        }
    }
}
pub async fn open() -> Result<Database, String> {
    if desktop_rpc::is_desktop() {
        match desktop_rpc::call(wire::Command::Bootstrap).await? {
            wire::Success::Bootstrap(value) => Ok(Database::Native {
                state: Rc::new(Mutex::new(value.preferences.version)),
            }),
            _ => Err("Could not open view preferences.".into()),
        }
    } else {
        browser::open().await.map(Database::Browser)
    }
}
pub async fn load_view_preferences(db: &Database) -> Result<Option<Vec<u8>>, String> {
    match db {
        Database::Browser(db) => browser::load_view_preferences(db).await,
        Database::Native { state, .. } => {
            let mut state = state.lock().await;
            match desktop_rpc::call(wire::Command::ReadPreferences).await? {
                wire::Success::Preferences(p) => {
                    *state = p.version.clone();
                    Ok(p.version.map(|_| p.bytes.to_vec()))
                }
                _ => Err("Unexpected display preferences".into()),
            }
        }
    }
}
pub async fn save_view_preferences(db: &Database, bytes: &[u8]) -> Result<(), String> {
    match db {
        Database::Browser(db) => browser::save_view_preferences(db, bytes).await,
        Database::Native { state, .. } => {
            let mut state = state.lock().await;
            match desktop_rpc::call(wire::Command::SavePreferences {
                expected_version: state.clone(),
                bytes: wire::library::Blob::new(bytes.to_vec()).map_err(|e| e.to_string())?,
            })
            .await?
            {
                wire::Success::Preferences(p) => {
                    *state = p.version;
                    Ok(())
                }
                _ => Err("Unexpected preference save response".into()),
            }
        }
    }
}
