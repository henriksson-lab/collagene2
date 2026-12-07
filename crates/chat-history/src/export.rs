use crate::{Error, Result, Store};
use rusqlite::OptionalExtension;
use serde::Serialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
};

#[derive(Clone, Copy)]
pub enum ExportFormat {
    Text,
    Jsonl,
    TrlSft,
}
#[derive(Default, Serialize)]
pub struct ExportReport {
    pub exported: usize,
    pub rejected: usize,
    pub unreviewed: usize,
    pub reasons: Vec<String>,
}
impl ExportReport {
    fn reject(&mut self, turn: i64, call: u64, reason: &str) {
        self.rejected += 1;
        if self.reasons.len() < 128 {
            self.reasons.push(format!("{turn}:{call}: {reason}"));
        }
    }
}
/// JSONL retains original events. TRL is an explicit derived view, never stored
/// as the current internal representation. `approved` is an optional ID filter.
pub fn export_story(
    store: &Store,
    story: i64,
    output: &mut impl Write,
    format: ExportFormat,
    approved: Option<&BTreeSet<String>>,
) -> Result<ExportReport> {
    store.with(|db|{
        let identity:Option<(String,i64,i64)>=db.query_row("SELECT owner,created_at,updated_at FROM story WHERE id=?1",[story],|r|Ok((r.get(0)?,r.get(1)?,r.get(2)?))).optional()?;
        let (owner,created,updated)=identity.ok_or(Error::Invalid("AI history story not found"))?;
        let mut report=ExportReport::default();
        match format {
            ExportFormat::Text=>writeln!(output,"Conversation {story}\nOwner: {owner}\nCreated: {created}\nUpdated: {updated}\n")?,
            ExportFormat::Jsonl=>line(output,&json!({"type":"story","id":story,"owner":owner,"created_at":created,"updated_at":updated}))?,
            ExportFormat::TrlSft=>{},
        }
        let mut turns=db.prepare("SELECT id,started_at,ended_at,status,metadata FROM turn WHERE story_id=?1 ORDER BY id")?;
        let mut rows=turns.query([story])?;
        while let Some(row)=rows.next()? {
            let turn:i64=row.get(0)?;let started:i64=row.get(1)?;let ended:Option<i64>=row.get(2)?;let status:String=row.get(3)?;
            let metadata:Value=serde_json::from_str(&row.get::<_,String>(4)?)?;
            match format {
                ExportFormat::Text=>{writeln!(output,"Turn {turn} — {status}\nStarted: {started}\nEnded: {ended:?}")?; pretty(output,&metadata)?;}
                ExportFormat::Jsonl=>line(output,&json!({"type":"turn","id":turn,"story_id":story,"started_at":started,"ended_at":ended,"status":status,"metadata":metadata}))?,
                ExportFormat::TrlSft=>{},
            }
            // Request bodies are held only until their matching response. Chat
            // performs one provider round at a time; each request is <=512KiB.
            let mut pending=BTreeMap::<u64,Value>::new();
            let mut seen=BTreeSet::new();
            let mut events=db.prepare("SELECT seq,at,kind,payload FROM event WHERE turn_id=?1 ORDER BY seq")?;
            let mut events=events.query([turn])?;
            while let Some(event)=events.next()? {
                let seq:i64=event.get(0)?;let at:i64=event.get(1)?;let kind:String=event.get(2)?;
                let payload:Value=serde_json::from_str(&event.get::<_,String>(3)?)?;
                match format {
                    ExportFormat::Text=>{writeln!(output,"\n[{seq}] {kind} ({at})")?; readable(output,&kind,&payload)?;report.exported+=1;}
                    ExportFormat::Jsonl=>{line(output,&json!({"type":"event","turn_id":turn,"seq":seq,"at":at,"kind":kind,"payload":payload}))?;report.exported+=1;}
                    ExportFormat::TrlSft=>{
                        if matches!(kind.as_str(),"provider_request"|"provider_response") && payload["format"]!=1 {report.reject(turn,payload["call_id"].as_u64().unwrap_or(0),"unsupported inference exchange version; raw JSONL remains available");continue;}
                        if kind=="provider_request" {
                            let Some(call)=payload["call_id"].as_u64() else {report.reject(turn,0,"request has no call ID");continue};
                            if !seen.insert(call) {report.reject(turn,call,"duplicate provider request");continue;}
                            if pending.len()>=8 {report.reject(turn,call,"too many unmatched provider requests");continue;}
                            pending.insert(call,payload["request"].clone());
                        }else if kind=="provider_response" {
                            let Some(call)=payload["call_id"].as_u64() else {report.reject(turn,0,"response has no call ID");continue};
                            let Some(request)=pending.remove(&call) else {report.reject(turn,call,"response has no matching request");continue};
                            if approved.is_some_and(|ids|!ids.contains(&format!("{turn}:{call}"))){continue;}
                            if matches!(status.as_str(),"running"|"cancelled"|"interrupted"|"incomplete") {report.reject(turn,call,"incomplete turn");continue;}
                            match training_example(&request,&payload["response"]) {
                                Ok(example)=>{line(output,&example)?;report.exported+=1;if approved.is_none(){report.unreviewed+=1;}}
                                Err(reason)=>report.reject(turn,call,reason),
                            }
                        }else if kind=="provider_error" {
                            if let Some(call)=payload["call_id"].as_u64(){pending.remove(&call);report.reject(turn,call,"provider request failed");}
                        }
                    }
                }
            }
            for call in pending.keys(){report.reject(turn,*call,"provider response missing");}
        }
        Ok(report)
    })
}
fn line(output: &mut impl Write, value: &Value) -> Result<()> {
    serde_json::to_writer(&mut *output, value)?;
    writeln!(output)?;
    Ok(())
}
fn pretty(output: &mut impl Write, value: &Value) -> Result<()> {
    serde_json::to_writer_pretty(&mut *output, value)?;
    writeln!(output)?;
    Ok(())
}
fn readable(output: &mut impl Write, kind: &str, payload: &Value) -> Result<()> {
    let messages = if kind == "provider_request" {
        payload["request"]["messages"].as_array().cloned()
    } else if kind == "provider_response" {
        payload["response"]
            .get("message")
            .filter(|message| message.is_object())
            .map(|message| vec![message.clone()])
    } else {
        None
    };
    if let Some(messages) = messages {
        if kind == "provider_request" {
            if let Some(model) = payload["request"]["model"].as_str() {
                writeln!(output, "Model: {}", terminal_text(model))?;
            }
            writeln!(output, "Available tools:")?;
            pretty(output, &payload["request"]["tools"])?;
        }
        for message in messages {
            writeln!(
                output,
                "\n{}",
                terminal_text(message["role"].as_str().unwrap_or("message"))
            )?;
            if let Some(content) = message["content"].as_str() {
                writeln!(output, "{}", terminal_text(content))?;
            }
            if let Some(reasoning) = message["reasoning_content"].as_str() {
                writeln!(output, "Provider reasoning:\n{}", terminal_text(reasoning))?;
            }
            if let Some(calls) = message.get("tool_calls") {
                pretty(output, calls)?;
            }
            if let Some(id) = message["tool_call_id"].as_str() {
                writeln!(output, "Tool call: {}", terminal_text(id))?;
            }
        }
        Ok(())
    } else {
        pretty(output, payload)
    }
}
fn training_example(request: &Value, response: &Value) -> std::result::Result<Value, &'static str> {
    let prefix = request["messages"]
        .as_array()
        .ok_or("request messages missing")?;
    if prefix.is_empty() {
        return Err("request messages empty");
    }
    let tools = request["tools"]
        .as_array()
        .ok_or("request tool schemas missing")?;
    let mut schemas = BTreeSet::new();
    for tool in tools {
        if tool["type"] != "function" || !tool["function"]["parameters"].is_object() {
            return Err("malformed tool schema");
        }
        let name = tool["function"]["name"]
            .as_str()
            .filter(|name| !name.is_empty())
            .ok_or("tool schema name missing")?;
        if !schemas.insert(name) {
            return Err("duplicate tool schema name");
        }
    }
    let choice = response;
    if !choice["message"].is_object() {
        return Err("unsupported inference exchange; raw JSONL remains available");
    }
    if !matches!(
        choice["finish_reason"].as_str(),
        Some("stop" | "tool_calls")
    ) {
        return Err("incomplete assistant target");
    }
    let mut target = choice["message"].clone();
    if target["role"] != "assistant" {
        return Err("assistant target missing");
    }
    let mut messages = prefix.clone();
    messages.push(target.take());
    let mut calls = BTreeMap::<String, String>::new();
    for (index, message) in messages.iter_mut().enumerate() {
        let role = message["role"]
            .as_str()
            .ok_or("message role missing")?
            .to_owned();
        if !matches!(role.as_str(), "system" | "user" | "assistant" | "tool") {
            return Err("unsupported message role");
        }
        if role == "tool" {
            let id = message["tool_call_id"]
                .as_str()
                .ok_or("tool response call ID missing")?;
            let name = calls
                .remove(id)
                .ok_or("unmatched or repeated tool response")?;
            if message["name"]
                .as_str()
                .is_some_and(|reported| reported != name)
            {
                return Err("tool response name mismatch");
            }
            if !message["content"].is_string() {
                return Err("tool response content is not text");
            }
            message["name"] = Value::String(name);
        } else {
            if !calls.is_empty() {
                return Err("tool results missing before next message");
            }
            if let Some(functions) = message.get_mut("tool_calls") {
                if role != "assistant" {
                    return Err("tool calls outside assistant message");
                }
                let functions = functions
                    .as_array_mut()
                    .filter(|calls| !calls.is_empty())
                    .ok_or("tool calls malformed")?;
                for call in functions {
                    let id = call["id"]
                        .as_str()
                        .filter(|id| !id.is_empty())
                        .ok_or("tool call ID missing")?
                        .to_owned();
                    if call["type"] != "function" {
                        return Err("tool call type unsupported");
                    }
                    let name = call["function"]["name"]
                        .as_str()
                        .ok_or("tool call name missing")?
                        .to_owned();
                    if index == prefix.len() && !schemas.contains(name.as_str()) {
                        return Err("target tool was not advertised");
                    }
                    let arguments = call["function"]["arguments"]
                        .as_str()
                        .ok_or("tool arguments not API JSON text")?;
                    let arguments: Value = serde_json::from_str(arguments)
                        .map_err(|_| "invalid tool argument JSON")?;
                    if !arguments.is_object() {
                        return Err("tool arguments are not an object");
                    }
                    call["function"]["arguments"] = arguments;
                    if calls.insert(id, name).is_some() {
                        return Err("duplicate tool call ID");
                    }
                }
            } else if index == prefix.len()
                && message["content"]
                    .as_str()
                    .is_none_or(|s| s.trim().is_empty())
            {
                return Err("empty assistant target");
            }
        }
    }
    let target = messages.pop().ok_or("assistant target missing")?;
    Ok(json!({"prompt":messages,"completion":[target],"tools":tools}))
}

fn terminal_text(text: &str) -> String {
    text.chars()
        .flat_map(|ch| {
            if ch.is_control() && !matches!(ch, '\n' | '\t') {
                ch.escape_default().collect::<Vec<_>>()
            } else {
                vec![ch]
            }
        })
        .collect()
}
