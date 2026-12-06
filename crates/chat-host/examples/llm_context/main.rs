//! Evaluate the current application harness; no second conversation/tool runner.
//! Expected/native baselines are saved for evaluators and never added to prompts.
mod fixtures;

use collagene_chat_host::{Config, ConfigStore, DEFAULT_MODEL, Host, TraceEvent};
use collagene_chat_protocol::{DEFAULT_PLANNING_INSTRUCTION, Message, ModelChoice, Role};
use collagene_core::{formats::sequence::import_genbank, sequence::translation::translate_cds};
use collagene_model::Molecule;
use serde_json::{Value, json};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
    time::Instant,
};

struct Arguments {
    out: PathBuf,
    config_root: Option<PathBuf>,
    model: String,
    connection: Option<String>,
    cases: Vec<String>,
    input: Option<PathBuf>,
    question: Option<String>,
    offline: bool,
    models: bool,
}
impl Arguments {
    fn parse() -> Result<Self, String> {
        let mut value = Self {
            out: PathBuf::new(),
            config_root: None,
            model: DEFAULT_MODEL.into(),
            connection: None,
            cases: vec![
                "forward_reference".into(),
                "reverse_reference".into(),
                "single_base_insertion".into(),
            ],
            input: None,
            question: None,
            offline: false,
            models: false,
        };
        let mut args = std::env::args().skip(1);
        while let Some(flag) = args.next() {
            match flag.as_str() {
                "--offline" => value.offline = true,
                "--models" => value.models = true,
                "--out" => value.out = args.next().ok_or("--out needs a new directory")?.into(),
                "--config-root" => {
                    value.config_root =
                        Some(args.next().ok_or("--config-root needs a directory")?.into())
                }
                "--model" => value.model = args.next().ok_or("--model needs an ID")?,
                "--connection" => {
                    value.connection = Some(args.next().ok_or("--connection needs an ID")?)
                }
                "--cases" => {
                    value.cases = args
                        .next()
                        .ok_or("--cases needs names")?
                        .split(',')
                        .map(str::to_owned)
                        .collect()
                }
                "--input" => {
                    value.input = Some(args.next().ok_or("--input needs a GenBank path")?.into())
                }
                "--question" => value.question = Some(args.next().ok_or("--question needs text")?),
                _ => {
                    return Err(format!(
                        "Unknown argument {flag}. Use --out NEW_DIR [--offline] [--config-root DIR] [--model ID] [--connection ID] [--cases NAMES | --input GENBANK --question TEXT] [--models]."
                    ));
                }
            }
        }
        if !value.models && value.out.as_os_str().is_empty() {
            return Err("Supply an explicit new --out directory.".into());
        }
        if value.input.is_some() != value.question.is_some()
            || value.cases.is_empty()
            || value.cases.len() > 10
        {
            return Err(
                "Use --input and --question together, or select 1–10 named fixture cases.".into(),
            );
        }
        Ok(value)
    }
}
struct Case {
    name: String,
    molecule: Molecule,
    question: String,
    feature: Option<usize>,
    expected: Value,
    native: Value,
}
fn import(text: &str) -> Result<Molecule, String> {
    let mut report = import_genbank(text).map_err(|error| error.to_string())?;
    if report.molecules.len() != 1 {
        return Err("Use one complete GenBank record.".into());
    }
    let molecule = report.molecules.remove(0);
    molecule.validate().map_err(|error| error.to_string())?;
    Ok(molecule)
}
fn cases(args: &Arguments) -> Result<Vec<Case>, String> {
    if let Some(path) = &args.input {
        if fs::metadata(path).map_err(|error| error.to_string())?.len() > 8 << 20 {
            return Err("Input exceeds the 8 MiB evaluation-file bound.".into());
        }
        return Ok(vec![Case {
            name: "input".into(),
            molecule: import(&fs::read_to_string(path).map_err(|error| error.to_string())?)?,
            question: args.question.clone().ok_or("Missing question")?,
            feature: None,
            expected: Value::Null,
            native: Value::Null,
        }]);
    }
    let fixtures = fixtures::cases();
    for name in &args.cases {
        if !fixtures.iter().any(|case| case.name == name) {
            return Err(format!("Unknown fixture {name}"));
        }
    }
    fixtures
        .into_iter()
        .filter(|case| args.cases.iter().any(|name| name == case.name))
        .map(|case| {
            let molecule = import(&case.genbank)?;
            let native = translate_cds(&molecule, &molecule.features[0])
                .map_err(|error| error.to_string())?;
            if json!(native.complete_under_model) != case.expected["complete_under_model"]
                || json!(native.stored_translation_matches)
                    != case.expected["stored_translation_matches"]
                || native.internal_stops
                    < case.expected["minimum_internal_stops"]
                        .as_u64()
                        .unwrap_or_default() as usize
            {
                return Err(format!("Native fixture baseline differs in {}", case.name));
            }
            Ok(Case {
                name: case.name.into(),
                molecule,
                question: case.question,
                feature: Some(0),
                expected: case.expected,
                native: serde_json::to_value(native).map_err(|error| error.to_string())?,
            })
        })
        .collect()
}
fn private_output(path: &Path) -> Result<(), String> {
    let mut directory = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        directory.mode(0o700);
    }
    directory.create(path).map_err(|error| error.to_string())
}
fn save(root: &Path, name: &str, value: &Value) -> Result<(), String> {
    let mut options = fs::OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    let mut file = options
        .open(root.join(name))
        .map_err(|error| error.to_string())?;
    // The operator owns this private output; bound the complete diagnostic file.
    let bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    if bytes.len() > 64 << 20 {
        return Err("Evaluation trace exceeds 64 MiB.".into());
    }
    file.write_all(&bytes).map_err(|error| error.to_string())
}
#[tokio::main]
async fn main() {
    if let Err(error) = run().await {
        eprintln!("Evaluation failed: {error}");
        std::process::exit(1);
    }
}
async fn run() -> Result<(), String> {
    let args = Arguments::parse()?;
    if args.offline {
        let cases = cases(&args)?;
        private_output(&args.out)?;
        for case in cases {
            save(
                &args.out,
                &format!("{}-baseline.json", case.name),
                &json!({"expected":case.expected,"native":case.native}),
            )?;
        }
        return Ok(());
    }
    let config = if let Some(root) = &args.config_root {
        ConfigStore::open(root)?
            .load()?
            .ok_or("No saved AI configuration in --config-root")?
    } else {
        Config::from_environment()?
    };
    let choice = ModelChoice {
        connection_id: args
            .connection
            .clone()
            .or_else(|| config.default_connection.clone())
            .ok_or("Choose --connection")?,
        model: args.model.clone(),
    };
    let host = Host::new(config)?;
    if args.models {
        println!(
            "{}",
            serde_json::to_string_pretty(&host.models(true).await)
                .map_err(|error| error.to_string())?
        );
        return Ok(());
    }
    let cases = cases(&args)?;
    private_output(&args.out)?;
    for case in cases {
        // These baselines never enter Host::chat or the provider's context.
        save(
            &args.out,
            &format!("{}-baseline.json", case.name),
            &json!({"expected":case.expected,"native":case.native}),
        )?;
        if args.offline {
            continue;
        }
        let trace = Arc::new(Mutex::new(Vec::<TraceEvent>::new()));
        let events = trace.clone();
        let truncated = Arc::new(AtomicBool::new(false));
        let dropped = truncated.clone();
        let observer = Arc::new(move |event: TraceEvent| {
            if let Ok(mut events) = events.lock() {
                if events.len() < 512 {
                    events.push(event);
                } else {
                    dropped.store(true, Ordering::Relaxed);
                }
            }
        });
        let started = Instant::now();
        let response = host
            .chat(
                case.molecule,
                None,
                case.feature,
                vec![Message {
                    role: Role::User,
                    content: case.question.clone(),
                }],
                choice.clone(),
                DEFAULT_PLANNING_INSTRUCTION.into(),
                Arc::new(|_| {}),
                observer,
            )
            .await;
        let events = trace
            .lock()
            .map_err(|_| "Evaluation trace is unavailable")?;
        let provider_requests = events
            .iter()
            .filter(|event| event.kind == "provider_request")
            .count();
        let tool_errors = events
            .iter()
            .filter(|event| event.kind == "tool_error")
            .count();
        let report = json!({"case":case.name,"question":case.question,"model":choice.model,"elapsed_seconds":started.elapsed().as_secs_f64(),"provider_requests":provider_requests,"tool_errors":tool_errors,"response":response,"trace_complete":!truncated.load(Ordering::Relaxed),"trace":&*events});
        save(
            &args.out,
            &format!("{}-conversation.json", case.name),
            &report,
        )?;
        println!(
            "{}",
            json!({"case":case.name,"provider_requests":provider_requests,"tool_errors":tool_errors,"response":report["response"]})
        );
    }
    Ok(())
}
