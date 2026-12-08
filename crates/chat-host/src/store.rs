//! One private, atomic configuration store for lab and desktop inference hosts.
use crate::Config;
use cap_fs_ext::{FollowSymlinks, OpenOptionsFollowExt};
use cap_std::{ambient_authority, fs::Dir};
use serde::{Deserialize, Serialize};
use std::{
    io::{Read, Write},
    path::Path,
    sync::atomic::{AtomicU64, Ordering},
};

const FILE: &str = "ai-chat.json";
const LIMIT: usize = 128 * 1024;
static NEXT: AtomicU64 = AtomicU64::new(1);
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Saved {
    version: u16,
    config: Config,
}
pub struct ConfigStore {
    directory: Dir,
}
impl ConfigStore {
    fn open_lock(&self, name: &str) -> Result<std::fs::File, String> {
        let mut options = cap_std::fs::OpenOptions::new();
        options
            .read(true)
            .write(true)
            .create(true)
            .follow(FollowSymlinks::No);
        #[cfg(unix)]
        {
            use cap_std::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        self.directory
            .open_with(name, &options)
            .map(|file| file.into_std())
            .map_err(|_| "Cannot lock personal AI settings.".into())
    }
    /// A short, nonblocking configuration edit. Token network I/O never owns this lock.
    pub(crate) fn lock(&self, name: &str) -> Result<std::fs::File, String> {
        use fs2::FileExt;
        let file = self.open_lock(name)?;
        file.try_lock_exclusive().map_err(
            |_| "Personal AI settings are in use by another Collagene instance. Try again shortly.",
        )?;
        Ok(file)
    }
    pub(crate) fn wait_lock(&self, name: &str) -> Result<std::fs::File, String> {
        use fs2::FileExt;
        let file = self.open_lock(name)?;
        file.lock_exclusive()
            .map_err(|_| "Cannot lock personal AI settings.".to_owned())?;
        Ok(file)
    }
    /// Complete an owned storage operation off the async runtime. Capture any
    /// transaction guards in the action so cancellation cannot unlock its I/O.
    pub async fn access<T: Send + 'static>(
        self: &std::sync::Arc<Self>,
        action: impl FnOnce(&Self) -> Result<T, String> + Send + 'static,
    ) -> Result<T, String> {
        let store = self.clone();
        tokio::task::spawn_blocking(move || action(&store))
            .await
            .map_err(|_| "Private AI settings operation stopped.".to_owned())?
    }
    pub fn open(root: &Path) -> Result<Self, String> {
        let metadata = std::fs::symlink_metadata(root)
            .map_err(|_| "Cannot open private AI settings directory.")?;
        if !metadata.is_dir() || metadata.file_type().is_symlink() {
            return Err("AI settings require a real private directory.".into());
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if metadata.mode() & 0o077 != 0 {
                return Err("AI settings directory must be owner-only.".into());
            }
        }
        Ok(Self {
            directory: Dir::open_ambient_dir(root, ambient_authority())
                .map_err(|_| "Cannot open AI settings directory.")?,
        })
    }
    pub fn load(&self) -> Result<Option<Config>, String> {
        let Some(bytes) = self.read_bytes(FILE, LIMIT)? else {
            return Ok(None);
        };
        #[derive(Deserialize)]
        struct Header {
            version: u16,
        }
        let header: Header =
            serde_json::from_slice(&bytes).map_err(|_| "Invalid AI settings file.")?;
        if header.version != 2 {
            return Err("Unsupported AI settings version.".into());
        }
        let saved: Saved =
            serde_json::from_slice(&bytes).map_err(|_| "Invalid AI settings file.")?;
        saved.config.validate()?;
        Ok(Some(saved.config))
    }
    pub fn save(&self, config: &Config) -> Result<(), String> {
        config.validate()?;
        let bytes = serde_json::to_vec(&Saved {
            version: 2,
            config: config.clone(),
        })
        .map_err(|_| "Cannot encode AI settings.")?;
        if bytes.len() > LIMIT {
            return Err("AI settings exceed their size limit.".into());
        }
        self.write_bytes(FILE, &bytes)
    }
    pub fn load_user_preferences(&self, owner: &str) -> Result<String, String> {
        let filename = user_filename(owner)?;
        let Some(bytes) = self.read_bytes(&filename, 32 * 1024)? else {
            return Ok(collagene_chat_protocol::DEFAULT_PLANNING_INSTRUCTION.into());
        };
        #[derive(Deserialize)]
        struct Header {
            version: u16,
        }
        let header: Header =
            serde_json::from_slice(&bytes).map_err(|_| "Invalid personal AI settings.")?;
        if header.version != 1 {
            return Err("Unsupported personal AI settings version.".into());
        }
        let saved: UserPreferences =
            serde_json::from_slice(&bytes).map_err(|_| "Invalid personal AI settings.")?;
        if saved.owner != owner {
            return Err("Personal AI settings belong to another account.".into());
        }
        collagene_chat_protocol::validate_planning_instruction(&saved.planning_instruction)
            .map_err(|_| "Invalid planning instructions.")?;
        Ok(saved.planning_instruction)
    }
    pub fn save_user_preferences(
        &self,
        owner: &str,
        planning_instruction: &str,
    ) -> Result<String, String> {
        let filename = user_filename(owner)?;
        collagene_chat_protocol::validate_planning_instruction(planning_instruction).map_err(
            |_| "Planning instructions exceed their limit or contain invalid characters.",
        )?;
        let bytes = serde_json::to_vec(&UserPreferences {
            version: 1,
            owner: owner.into(),
            planning_instruction: planning_instruction.into(),
        })
        .map_err(|_| "Cannot encode personal AI settings.")?;
        self.write_bytes(&filename, &bytes)?;
        Ok(planning_instruction.into())
    }
    pub(crate) fn read_bytes(
        &self,
        filename: &str,
        limit: usize,
    ) -> Result<Option<Vec<u8>>, String> {
        let mut options = cap_std::fs::OpenOptions::new();
        options.read(true).follow(FollowSymlinks::No);
        let mut file = match self.directory.open_with(filename, &options) {
            Ok(file) => file.into_std(),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(_) => return Err("Cannot read private AI settings.".into()),
        };
        let metadata = file.metadata().map_err(|_| "Cannot inspect AI settings.")?;
        if !metadata.is_file() || metadata.len() > limit as u64 {
            return Err("Invalid AI settings file.".into());
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if metadata.mode() & 0o077 != 0 {
                return Err("AI settings file must be owner-only.".into());
            }
        }
        let mut bytes = Vec::new();
        Read::by_ref(&mut file)
            .take(limit as u64 + 1)
            .read_to_end(&mut bytes)
            .map_err(|_| "Cannot read AI settings.")?;
        if bytes.len() > limit {
            return Err("AI settings exceed their size limit.".into());
        }

        Ok(Some(bytes))
    }
    pub(crate) fn write_bytes(&self, filename: &str, bytes: &[u8]) -> Result<(), String> {
        if bytes.len() >= LIMIT {
            return Err("Private AI settings exceed their size limit.".into());
        }
        let temporary = format!(
            ".ai-chat-{}-{}.tmp",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        );
        let mut options = cap_std::fs::OpenOptions::new();
        options
            .write(true)
            .create_new(true)
            .follow(FollowSymlinks::No);
        #[cfg(unix)]
        {
            use cap_std::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let result = (|| -> Result<(), std::io::Error> {
            let mut file = self.directory.open_with(&temporary, &options)?;
            file.write_all(&bytes)?;
            file.write_all(b"\n")?;
            file.sync_all()?;
            drop(file);
            self.directory
                .rename(&temporary, &self.directory, filename)?;
            #[cfg(unix)]
            self.directory.open(".")?.sync_all()?;
            Ok(())
        })();
        if result.is_err() {
            let _ = self.directory.remove_file(&temporary);
        }
        result.map_err(|_| "Could not save private AI settings.".into())
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct UserPreferences {
    version: u16,
    owner: String,
    planning_instruction: String,
}
fn user_filename(owner: &str) -> Result<String, String> {
    if owner.is_empty() || owner.len() > 128 || owner.chars().any(char::is_control) {
        return Err("Invalid AI settings account.".into());
    }
    Ok(format!(
        "ai-user-{}.json",
        blake3::hash(owner.as_bytes()).to_hex()
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    struct Root(std::path::PathBuf);
    impl Root {
        fn new() -> Self {
            let root = std::env::temp_dir().join(format!(
                "collagene-user-ai-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            let mut builder = std::fs::DirBuilder::new();
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt;
                builder.mode(0o700);
            }
            builder.create(&root).unwrap();
            Self(root)
        }
    }
    impl Drop for Root {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    #[test]
    fn personal_instructions_are_private_persistent_and_account_scoped() {
        let root = Root::new();
        let store = ConfigStore::open(&root.0).unwrap();
        let default = collagene_chat_protocol::DEFAULT_PLANNING_INSTRUCTION;
        assert_eq!(store.load_user_preferences("alice").unwrap(), default);
        store
            .save_user_preferences("alice", "Prefer one PCR when practical.")
            .unwrap();
        assert_eq!(
            ConfigStore::open(&root.0)
                .unwrap()
                .load_user_preferences("alice")
                .unwrap(),
            "Prefer one PCR when practical."
        );
        assert_eq!(store.load_user_preferences("bob").unwrap(), default);
        store.save_user_preferences("alice", "").unwrap();
        assert_eq!(store.load_user_preferences("alice").unwrap(), "");
        store.save_user_preferences("alice", default).unwrap();
        assert_eq!(store.load_user_preferences("alice").unwrap(), default);
        assert!(
            store
                .save_user_preferences("alice", &"x".repeat(4097))
                .is_err()
        );
        assert_eq!(store.load_user_preferences("alice").unwrap(), default);
        let path = root.0.join(user_filename("alice").unwrap());
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            assert_eq!(path.metadata().unwrap().permissions().mode() & 0o077, 0);
        }
        let mut saved: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        saved["owner"] = serde_json::json!("bob");
        std::fs::write(&path, serde_json::to_vec(&saved).unwrap()).unwrap();
        assert!(store.load_user_preferences("alice").is_err());
        saved["owner"] = serde_json::json!("alice");
        saved["version"] = serde_json::json!(2);
        std::fs::write(&path, serde_json::to_vec(&saved).unwrap()).unwrap();
        assert!(
            store
                .load_user_preferences("alice")
                .unwrap_err()
                .contains("Unsupported")
        );
    }
}
