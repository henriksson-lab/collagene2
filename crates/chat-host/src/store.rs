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
        let mut options = cap_std::fs::OpenOptions::new();
        options.read(true).follow(FollowSymlinks::No);
        let mut file = match self.directory.open_with(FILE, &options) {
            Ok(file) => file.into_std(),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(_) => return Err("Cannot read private AI settings.".into()),
        };
        let metadata = file.metadata().map_err(|_| "Cannot inspect AI settings.")?;
        if !metadata.is_file() || metadata.len() > LIMIT as u64 {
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
            .take(LIMIT as u64 + 1)
            .read_to_end(&mut bytes)
            .map_err(|_| "Cannot read AI settings.")?;
        if bytes.len() > LIMIT {
            return Err("AI settings exceed their size limit.".into());
        }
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
            self.directory.rename(&temporary, &self.directory, FILE)?;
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
