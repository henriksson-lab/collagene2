//! Development-only context experiment; all MCP work stays in process.
mod fixtures;

use collagene_chat_host::catalog::Catalog;
use collagene_chat_host::provider::Provider;
use collagene_mcp::server::CollageneServer;
use rmcp::{RoleClient, ServiceExt, model::CallToolRequestParams, service::RunningService};
use serde_json::{Value, json};
use std::{collections::BTreeSet, path::PathBuf, time::Instant};

type Client = RunningService<RoleClient, ()>;
const SYSTEM: &str = "Answer the question about the bound current plasmid. Use native analysis tools for sequence-dependent claims; reading frame is not established by length alone. The declared gene and CDS refer to the current source, not a proven biological function. Tool results contain computed findings; annotations are source claims. Retrieve only what is needed, then give a concise conclusion and supporting facts. If tool categories are offered, ask discover_tools for a category before using its tools. Discovery categories replace each other and take effect on the next request. Do not invent tools or pretend you have run them.";

struct Arguments {
    out: PathBuf,
    model: String,
    cases: Vec<String>,
    modes: Vec<String>,
    offline: bool,
    models: bool,
    max_tokens: u32,
}
impl Arguments {
    fn parse() -> Result<Self, String> {
        let mut result = Self {
            out: PathBuf::new(),
            model: String::new(),
            cases: vec!["forward_reference".into()],
            modes: vec!["focused".into(), "staged".into()],
            offline: false,
            models: false,
            max_tokens: 2048,
        };
        let mut args = std::env::args().skip(1);
        while let Some(argument) = args.next() {
            match argument.as_str() {
                "--offline" => result.offline = true,
                "--models" => result.models = true,
                "--out" => result.out = PathBuf::from(args.next().ok_or("--out needs a path")?),
                "--model" => result.model = args.next().ok_or("--model needs an ID")?,
                "--cases" => {
                    result.cases = args
                        .next()
                        .ok_or("--cases needs names")?
                        .split(',')
                        .map(str::to_owned)
                        .collect()
                }
                "--modes" => {
                    result.modes = args
                        .next()
                        .ok_or("--modes needs names")?
                        .split(',')
                        .map(str::to_owned)
                        .collect()
                }
                "--max-tokens" => {
                    result.max_tokens = args
                        .next()
                        .ok_or("--max-tokens needs a number")?
                        .parse()
                        .map_err(|_| "Invalid token budget")?
                }
                _ => {
                    return Err(format!(
                        "Unknown argument {argument}. Use --out PATH [--offline | --models | --model ID] [--cases forward_reference,reverse_reference,single_base_insertion] [--modes focused,staged,broad] [--max-tokens N]."
                    ));
                }
            }
        }
        if result.models {
            return Ok(result);
        }
        if result.out.as_os_str().is_empty() {
            return Err("Supply an explicit --out directory.".into());
        }
        if !result.offline && result.model.is_empty() {
            return Err("Supply an explicit discovered --model ID.".into());
        }
        if result.cases.is_empty()
            || result.cases.len() > 3
            || result.modes.is_empty()
            || result.modes.len() > 3
            || result
                .modes
                .iter()
                .any(|mode| !matches!(mode.as_str(), "focused" | "staged" | "broad"))
            || !(128..=4096).contains(&result.max_tokens)
        {
            return Err("Invalid experiment cases, modes or token budget.".into());
        }
        Ok(result)
    }
}

async fn call(client: &Client, name: &str, arguments: Value) -> Result<Value, String> {
    let arguments = arguments
        .as_object()
        .ok_or("Tool arguments must be an object")?
        .clone();
    let response = client
        .call_tool(CallToolRequestParams::new(name.to_owned()).with_arguments(arguments))
        .await
        .map_err(|error| error.to_string())?;
    if response.is_error == Some(true) {
        return Err(serde_json::to_string(&response.content).map_err(|error| error.to_string())?);
    }
    response
        .structured_content
        .ok_or("Native tool returned no structured result".into())
}

async fn read_report(client: &Client, artifact: &Value) -> Result<Value, String> {
    let mut text = String::new();
    let mut start = 0;
    loop {
        let page = call(
            client,
            "read_artifact",
            json!({"artifact_id":artifact,"start":start,"max_bytes":16384}),
        )
        .await?;
        let part = page["text"].as_str().ok_or("Missing artifact text")?;
        if text.len().saturating_add(part.len()) > 128 * 1024 {
            return Err("CDS report exceeds experiment budget".into());
        }
        text.push_str(part);
        if page["done"] == true {
            break;
        }
        let next = page["next_start"]
            .as_u64()
            .ok_or("Missing artifact continuation")?;
        if next <= start {
            return Err("Non-progressing artifact read".into());
        }
        start = next;
    }
    serde_json::from_str(&text).map_err(|error| error.to_string())
}

async fn cds_card(client: &Client, summary: Value) -> Result<Value, String> {
    let report = read_report(client, &summary["artifact_id"]).await?;
    let cds = &report["cds"];
    if !cds.is_object() {
        return Err("Missing native CDS report".into());
    }
    Ok(
        json!({"document":summary["document"],"feature_index":summary["feature_index"],
        "location":cds["location"],"genetic_code":summary["code"],"codon_start":cds["codon_start"],
        "protein_length":summary["amino_acids"],"has_terminal_stop":cds["has_terminal_stop"],
        "internal_stops":cds["internal_stops"],"trailing_bases":cds["translation"]["trailing_bases"],
        "unresolved_codons":cds["translation"]["unresolved_codons"],"possible_stop_codons":cds["translation"]["possible_stop_codons"],
        "complete_under_model":cds["complete_under_model"],"stored_translation_matches":cds["stored_translation_matches"],
        "warnings":cds["warnings"],"artifact_id":summary["artifact_id"]}),
    )
}

fn save(out: &std::path::Path, name: &str, report: &Value) -> Result<(), String> {
    use std::io::Write;
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join(name))
        .map_err(|error| error.to_string())?;
    let mut bytes = serde_json::to_vec_pretty(report).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    file.write_all(&bytes).map_err(|error| error.to_string())
}

async fn conversation(
    client: &Client,
    definitions: &[Value],
    context: &Value,
    provider: &Provider,
    mode: &str,
) -> Value {
    let mut catalog = match Catalog::new(definitions.to_vec()) {
        Ok(catalog) => catalog,
        Err(error) => return json!({"error":error}),
    };
    let selected = match mode {
        "focused" => catalog.set_focused("translation"),
        "broad" => catalog.set_broad(),
        _ => Ok(()),
    };
    if let Err(error) = selected {
        return json!({"error":error});
    }
    let mut messages = vec![
        json!({"role":"system","content":SYSTEM}),
        json!({"role":"user","content":context.to_string()}),
    ];
    let mut trace = Vec::new();
    let mut answer = Value::Null;
    let mut failure = Value::Null;
    for round in 0..6 {
        let tools = catalog.active_tools();
        let exposed: BTreeSet<_> = tools
            .iter()
            .filter_map(|tool| tool["name"].as_str().map(str::to_owned))
            .collect();
        let metric = catalog.metrics().unwrap_or(Value::Null);
        let started = Instant::now();
        let response = match provider.chat(&messages, &tools).await {
            Ok(response) => response,
            Err(error) => {
                failure = json!(error);
                break;
            }
        };
        let choice = &response["choices"][0];
        let message = &choice["message"];
        if !message.is_object() {
            failure = json!("Provider returned no assistant message");
            break;
        }
        let calls = message["tool_calls"]
            .as_array()
            .cloned()
            .unwrap_or_default();
        trace.push(json!({"round":round,"elapsed_ms":started.elapsed().as_millis(),"metrics":metric,
            "messages_json_bytes":serde_json::to_vec(&messages).map(|bytes|bytes.len()).unwrap_or_default(),
            "usage":response["usage"],"finish_reason":choice["finish_reason"],
            "assistant_content":message["content"],"tool_calls":calls}));
        let mut assistant = json!({"role":"assistant","content":message["content"]});
        if !calls.is_empty() {
            assistant["tool_calls"] = json!(calls);
        }
        if let Some(reasoning) = message.get("reasoning_content") {
            assistant["reasoning_content"] = reasoning.clone();
        }
        messages.push(assistant);
        if calls.is_empty() {
            if choice["finish_reason"] == "length" {
                failure = json!("Generation truncated before a complete answer");
            } else {
                answer = message["content"].clone();
            }
            break;
        }
        if calls.len() > 8 {
            failure = json!("Too many tool calls in one response");
            break;
        }
        for tool in &calls {
            let name = tool["function"]["name"].as_str().unwrap_or("");
            let id = tool["id"].as_str().unwrap_or("");
            let arguments = tool["function"]["arguments"]
                .as_str()
                .and_then(|text| serde_json::from_str::<Value>(text).ok());
            // Authorization uses the schemas sent BEFORE this response, even if discovery occurs in this batch.
            let output = if !exposed.contains(name) {
                Err("Tool was not exposed in this request; discover a category and wait for the next turn.".into())
            } else if !catalog.allows(name) && name != "discover_tools" {
                // The request snapshot remains authoritative after a category replacement.
                execute_native(client, name, arguments).await
            } else if name == "discover_tools" {
                arguments
                    .ok_or("Invalid discovery argument JSON".into())
                    .and_then(|args| catalog.activate_arguments(&args))
            } else {
                execute_native(client, name, arguments).await
            };
            let result = match output {
                Ok(result) => result,
                Err(error) => json!({"error":error}),
            };
            trace.push(json!({"tool":name,"result":result}));
            messages.push(json!({"role":"tool","tool_call_id":id,"content":result.to_string()}));
        }
    }
    if answer.is_null() && failure.is_null() {
        failure = json!("Tool-round budget exhausted");
    }
    json!({"model":provider.model,"provider":provider.configuration(),"system_prompt":SYSTEM,
        "engine_version":collagene_core::verification::ENGINE_VERSION,"mode":mode,"answer":answer,"error":failure,"trace":trace})
}

async fn execute_native(
    client: &Client,
    name: &str,
    arguments: Option<Value>,
) -> Result<Value, String> {
    let result = call(client, name, arguments.ok_or("Invalid tool argument JSON")?).await?;
    let result = if name == "translate_cds" {
        cds_card(client, result).await?
    } else {
        result
    };
    if serde_json::to_vec(&result)
        .map_err(|error| error.to_string())?
        .len()
        > 16384
    {
        return Err(
            "Native result exceeds the context-card budget; request a focused result.".into(),
        );
    }
    Ok(result)
}

#[tokio::main(flavor = "multi_thread", worker_threads = 2)]
async fn main() -> Result<(), String> {
    let arguments = Arguments::parse()?;
    if arguments.models {
        println!(
            "{}",
            serde_json::to_string(
                &Provider::from_environment(String::new(), arguments.max_tokens)?
                    .models()
                    .await?
            )
            .map_err(|error| error.to_string())?
        );
        return Ok(());
    }
    let cases = fixtures::cases();
    if arguments
        .cases
        .iter()
        .any(|name| !cases.iter().any(|case| case.name == name))
    {
        return Err("Unknown fixture case".into());
    }
    std::fs::create_dir_all(&arguments.out).map_err(|error| error.to_string())?;
    let provider = if arguments.offline {
        None
    } else {
        Some(Provider::from_environment(
            arguments.model,
            arguments.max_tokens,
        )?)
    };
    let mut baselines = Vec::new();
    for case in cases
        .into_iter()
        .filter(|case| arguments.offline || arguments.cases.iter().any(|name| name == case.name))
    {
        let (server_io, client_io) = tokio::io::duplex(65536);
        let server = tokio::spawn(async move {
            let service = CollageneServer::default()
                .serve(server_io)
                .await
                .map_err(|error| error.to_string())?;
            service.waiting().await.map_err(|error| error.to_string())
        });
        let client = ().serve(client_io).await.map_err(|error| error.to_string())?;
        let definitions = client
            .list_tools(Default::default())
            .await
            .map_err(|error| error.to_string())?
            .tools;
        let definitions = definitions
            .iter()
            .map(|tool| serde_json::to_value(tool).map_err(|error| error.to_string()))
            .collect::<Result<Vec<_>, _>>()?;
        let imported = call(&client, "import_document", json!({"text":case.genbank})).await?;
        let document = &imported["documents"][0];
        let reference = json!({"id":document["id"],"revision":document["revision"]});
        let summary = call(
            &client,
            "translate_cds",
            json!({"document":reference,"feature_index":0}),
        )
        .await?;
        let baseline = cds_card(&client, summary).await?;
        for key in ["complete_under_model", "stored_translation_matches"] {
            if baseline[key] != case.expected[key] {
                return Err(format!("Native fixture {key} mismatch in {}", case.name));
            }
        }
        if baseline["internal_stops"].as_u64().unwrap_or_default()
            < case.expected["minimum_internal_stops"]
                .as_u64()
                .unwrap_or_default()
        {
            return Err("Fixture internal-stop expectation failed".into());
        }
        let context = json!({"question":case.question,"current_document":{"reference":reference,"name":document["name"],
            "topology":"circular","alphabet":"DNA","length":document["length"]},
            "focus":{"annotation":"reporter","kind":"CDS","feature_index":0},
            "context_complete":false,"note":"Sequence and detailed CDS findings are available through native tools, not included in this initial card."});
        let metrics = Catalog::new(definitions.clone())?.metrics()?;
        baselines.push(
            json!({"case":case.name,"expected":case.expected,"native":baseline,"catalog":metrics}),
        );
        if let Some(provider) = &provider {
            for mode in &arguments.modes {
                eprintln!("Running {} / {} / {}", provider.model, case.name, mode);
                let mut report =
                    conversation(&client, &definitions, &context, provider, mode).await;
                report["case"] = json!(case.name);
                report["initial_context"] = context.clone();
                report["native_expected"] = baseline.clone();
                save(
                    &arguments.out,
                    &format!("{}-{mode}.json", case.name),
                    &report,
                )?;
                println!(
                    "{}",
                    json!({"case":case.name,"mode":mode,"answer":report["answer"],"error":report["error"]})
                );
                if !report["error"].is_null() {
                    return Err("Stopped after recorded provider/protocol failure; inspect the saved report.".into());
                }
            }
        }
        client.cancel().await.map_err(|error| error.to_string())?;
        server.await.map_err(|error| error.to_string())??;
    }
    save(
        &arguments.out,
        "native-baselines.json",
        &json!({"cases":baselines,"inference":provider.is_some()}),
    )?;
    Ok(())
}
