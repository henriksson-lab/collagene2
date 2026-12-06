//! Operator-only CLI; no browser endpoint exposes diagnostic histories.
use crate::{Error, ExportFormat, Filter, Result, Store, export_story};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
    path::Path,
};
pub fn run(command: &str, options: &BTreeMap<String, String>) -> Result<()> {
    let permitted = match command {
        "history-list" => &[
            "--storage-root",
            "--user",
            "--model",
            "--status",
            "--since",
            "--limit",
        ][..],
        "history-show" => &["--storage-root", "--story"][..],
        "history-export" => &[
            "--storage-root",
            "--story",
            "--format",
            "--output",
            "--approved-rounds",
        ][..],
        "history-prune" => &["--storage-root", "--older-than-days", "--user", "--compact"][..],
        _ => return Err(Error::Invalid("Unknown AI history command")),
    };
    if options.keys().any(|key| !permitted.contains(&key.as_str())) {
        return Err(Error::Invalid("Unknown AI history option"));
    }
    let store = Store::open(Path::new(required(options, "--storage-root")?))?;
    match command {
        "history-list" => {
            let filter = Filter {
                owner: options.get("--user").cloned(),
                model: options.get("--model").cloned(),
                status: options.get("--status").cloned(),
                since: options
                    .get("--since")
                    .map(|v| {
                        v.parse()
                            .map_err(|_| Error::Invalid("--since must be Unix seconds"))
                    })
                    .transpose()?,
                limit: options
                    .get("--limit")
                    .map(|v| {
                        v.parse()
                            .map_err(|_| Error::Invalid("Invalid history list limit"))
                    })
                    .transpose()?
                    .unwrap_or(50),
            };
            println!(
                "STORY\tOWNER\tCREATED\tUPDATED\tMATCHING TURNS\tACTIVE\tFAILED/PARTIAL\tMODELS"
            );
            for story in store.list(&filter)? {
                println!(
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    story.id,
                    story.owner,
                    story.created_at,
                    story.updated_at,
                    story.turns,
                    story.running,
                    story.incomplete,
                    story.models.escape_default()
                );
            }
        }
        "history-show" => {
            let mut output = std::io::stdout().lock();
            export_story(
                &store,
                story_id(options)?,
                &mut output,
                ExportFormat::Text,
                None,
            )?;
        }
        "history-export" => {
            let format = match options
                .get("--format")
                .map(String::as_str)
                .unwrap_or("text")
            {
                "text" => ExportFormat::Text,
                "jsonl" => ExportFormat::Jsonl,
                "trl-sft" => ExportFormat::TrlSft,
                _ => {
                    return Err(Error::Invalid(
                        "Choose text, jsonl or trl-sft history export",
                    ));
                }
            };
            let approved = options
                .get("--approved-rounds")
                .map(|path| approval_ids(Path::new(path)))
                .transpose()?;
            if approved.is_some() && !matches!(format, ExportFormat::TrlSft) {
                return Err(Error::Invalid(
                    "Round filtering is available for trl-sft exports",
                ));
            }
            let path = Path::new(required(options, "--output")?);
            let mut file = create_private(path)?;
            let report = export_story(
                &store,
                story_id(options)?,
                &mut file,
                format,
                approved.as_ref(),
            )?;
            file.flush()?;
            file.sync_all()?;
            println!(
                "Exported {} records; rejected {} incomplete/invalid rounds. {} examples are unreviewed.",
                report.exported, report.rejected, report.unreviewed
            );
            for reason in report.reasons {
                eprintln!("Skipped {reason}");
            }
        }
        "history-prune" => {
            let days: u64 = required(options, "--older-than-days")?
                .parse()
                .map_err(|_| Error::Invalid("Invalid history age"))?;
            if days == 0 {
                return Err(Error::Invalid(
                    "History pruning age must be at least one day",
                ));
            }
            let age = days
                .checked_mul(86400)
                .and_then(|n| i64::try_from(n).ok())
                .ok_or(Error::Invalid("History age exceeds its bound"))?;
            let cutoff = crate::storage::now()?.saturating_sub(age);
            let removed = store.prune(cutoff, options.get("--user").map(String::as_str))?;
            println!(
                "Removed {} conversations, {} turns, {} events. Active conversations were preserved.",
                removed.stories, removed.turns, removed.events
            );
            if options.contains_key("--compact") {
                store.compact()?;
                println!("AI history database compacted.");
            }
        }
        _ => unreachable!(),
    }
    Ok(())
}
fn required<'a>(options: &'a BTreeMap<String, String>, key: &str) -> Result<&'a str> {
    options
        .get(key)
        .map(String::as_str)
        .filter(|v| !v.is_empty())
        .ok_or(Error::Invalid("Missing AI history option"))
}
fn story_id(options: &BTreeMap<String, String>) -> Result<i64> {
    required(options, "--story")?
        .parse()
        .ok()
        .filter(|n| *n > 0)
        .ok_or(Error::Invalid("Invalid AI history story ID"))
}
fn create_private(path: &Path) -> Result<std::fs::File> {
    let mut options = std::fs::OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    Ok(options.open(path)?)
}
fn approval_ids(path: &Path) -> Result<BTreeSet<String>> {
    use std::io::Read;
    let file = std::fs::File::open(path)?;
    if file.metadata()?.len() > 1 << 20 {
        return Err(Error::Limit("approved round list"));
    }
    let mut text = String::new();
    file.take((1 << 20) + 1).read_to_string(&mut text)?;
    if text.len() > 1 << 20 {
        return Err(Error::Limit("approved round list"));
    }
    let mut ids = BTreeSet::new();
    for id in text.lines().map(str::trim).filter(|s| !s.is_empty()) {
        let Some((turn, round)) = id.split_once(':') else {
            return Err(Error::Invalid("Round IDs must be TURN_ID:CALL_ID"));
        };
        if turn.parse::<u64>().ok().is_none_or(|n| n == 0)
            || round.parse::<u64>().ok().is_none_or(|n| n == 0)
        {
            return Err(Error::Invalid("Round IDs must be positive TURN_ID:CALL_ID"));
        }
        ids.insert(id.to_owned());
    }
    Ok(ids)
}
