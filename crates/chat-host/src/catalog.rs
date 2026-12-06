//! Compact chat definitions with a stable basic set and one advanced category.
use crate::tools::{self, BASIC_TOOLS};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

const MAX_NATIVE_TOOLS: usize = 4096;
const MAX_NATIVE_DEFINITION_BYTES: usize = 16 * 1024 * 1024;
const MAX_ACTIVE_TOOLS: usize = 32;
const DISCOVERY_NAME: &str = "discover_tools";

struct Category {
    name: &'static str,
    description: &'static str,
    tools: &'static [&'static str],
}

const CATEGORIES: &[Category] = &[
    Category {
        name: "inspection",
        description: "List the available source documents.",
        tools: &["list_documents"],
    },
    Category {
        name: "translation",
        description: "Whole-sequence translation and ORF prediction.",
        tools: &["translate_sequence", "find_orfs"],
    },
    Category {
        name: "restriction",
        description: "Read formulation-specific buffer, temperature and methylation evidence.",
        tools: &["resolve_enzyme_evidence"],
    },
    Category {
        name: "primers",
        description: "Resolve, analyze and design primers; reconstruct exact PCR candidates.",
        tools: &[
            "resolve_primer",
            "analyze_primer",
            "design_primers",
            "simulate_pcr",
        ],
    },
    Category {
        name: "cloning",
        description: "Inspect a supported digest-fragment end-repair preparation.",
        tools: &["simulate_end_repair"],
    },
];

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DiscoveryArguments {
    category: String,
}

pub struct Catalog {
    definitions: BTreeMap<String, Value>,
    active: Vec<&'static str>,
    discovery_enabled: bool,
    native_tool_count: usize,
    native_catalog_json_bytes: usize,
    native_input_schemas_json_bytes: usize,
}

impl Catalog {
    /// Basic inspections are available immediately; discovery changes only advanced tools.
    pub fn new(tools: Vec<Value>) -> Result<Self, String> {
        if tools.len() > MAX_NATIVE_TOOLS {
            return Err("The native tool catalog exceeds the supported size limit.".into());
        }
        let native_catalog_json_bytes = json_bytes(&tools)?;
        if native_catalog_json_bytes > MAX_NATIVE_DEFINITION_BYTES {
            return Err("The native tool definitions exceed 16 MiB.".into());
        }
        let native_tool_count = tools.len();
        let schemas = tools
            .iter()
            .map(|tool| {
                tool.get("inputSchema")
                    .filter(|schema| schema.is_object())
                    .ok_or_else(|| "Native MCP tool has no object inputSchema.".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let native_input_schemas_json_bytes = json_bytes(&schemas)?;
        let allowed: BTreeSet<_> = CATEGORIES
            .iter()
            .flat_map(|category| category.tools.iter().copied())
            .chain(BASIC_TOOLS.iter().copied())
            .collect();
        let mut definitions = BTreeMap::new();
        let mut seen = BTreeSet::new();
        for tool in tools {
            let name = tool
                .get("name")
                .and_then(Value::as_str)
                .filter(|name| !name.is_empty() && name.len() <= 128)
                .ok_or("Native MCP tool has an invalid name.")?;
            if name == DISCOVERY_NAME || !seen.insert(name.to_owned()) {
                return Err(format!("Duplicate or reserved native tool name: {name}"));
            }
            if allowed.contains(name) {
                definitions.insert(name.to_owned(), tools::definition(name, &tool)?);
            }
        }
        for name in allowed {
            if !definitions.contains_key(name) {
                return Err(format!("Required chat tool is unavailable: {name}"));
            }
        }
        Ok(Self {
            definitions,
            active: Vec::new(),
            discovery_enabled: true,
            native_tool_count,
            native_catalog_json_bytes,
            native_input_schemas_json_bytes,
        })
    }

    pub fn discovery_tool() -> Value {
        let categories: Vec<_> = CATEGORIES.iter().map(|category| category.name).collect();
        let descriptions = CATEGORIES
            .iter()
            .map(|category| format!("{}: {}", category.name, category.description))
            .collect::<Vec<_>>()
            .join(" ");
        json!({
            "name": DISCOVERY_NAME,
            "description": format!("Basic inspection tools are already available and stay available. Choose an advanced category for the next request; it replaces only the previous advanced group. {descriptions}"),
            "inputSchema": {
                "type": "object",
                "properties": {
                    "category": {"type": "string", "enum": categories}
                },
                "required": ["category"],
                "additionalProperties": false
            }
        })
    }

    /// Validate the complete model argument object, including unknown fields.
    pub fn activate_arguments(&mut self, arguments: &Value) -> Result<Value, String> {
        let arguments: DiscoveryArguments = serde_json::from_value(arguments.clone())
            .map_err(|error| format!("Invalid discover_tools arguments: {error}"))?;
        self.activate(&arguments.category)
    }

    pub fn activate(&mut self, category: &str) -> Result<Value, String> {
        if !self.discovery_enabled {
            return Err("Tool discovery is disabled in this session.".into());
        }
        self.select(category)?;
        let tools: Vec<_> = self
            .names()
            .map(|name| {
                let description = self.definitions[name]
                    .get("description")
                    .and_then(Value::as_str)
                    .unwrap_or_default()
                    .chars()
                    .take(160)
                    .collect::<String>();
                json!({"name": name, "description": description})
            })
            .collect();
        Ok(json!({
            "category": category,
            "tools": tools,
            "available_on": "next_model_request",
            "replaces_previous_advanced_category": true,
            "basic_tools_remain_available": true
        }))
    }

    /// Focused baseline: the same category definitions, without discovery.
    pub fn set_focused(&mut self, category: &str) -> Result<(), String> {
        self.select(category)?;
        self.discovery_enabled = false;
        Ok(())
    }

    pub fn active_tools(&self) -> Vec<Value> {
        let mut tools = Vec::with_capacity(
            BASIC_TOOLS.len() + self.active.len() + usize::from(self.discovery_enabled),
        );
        if self.discovery_enabled {
            tools.push(Self::discovery_tool());
        }
        tools.extend(self.names().map(|name| self.definitions[name].clone()));
        tools
    }

    /// The host must check this before forwarding a model call to native MCP.
    pub fn allows(&self, name: &str) -> bool {
        (self.discovery_enabled && name == DISCOVERY_NAME)
            || BASIC_TOOLS.contains(&name)
            || self.active.contains(&name)
    }

    /// Byte counts describe serialized JSON, not estimated model token counts.
    pub fn metrics(&self) -> Result<Value, String> {
        let active = self.active_tools();
        Ok(json!({
            "native_tool_count": self.native_tool_count,
            "native_catalog_json_bytes": self.native_catalog_json_bytes,
            "native_input_schemas_json_bytes": self.native_input_schemas_json_bytes,
            "active_tool_count": active.len(),
            "active_tool_definition_json_bytes": json_bytes(&active)?
        }))
    }

    fn names(&self) -> impl Iterator<Item = &'static str> + '_ {
        BASIC_TOOLS
            .iter()
            .copied()
            .chain(self.active.iter().copied())
    }

    fn select(&mut self, name: &str) -> Result<(), String> {
        let category = CATEGORIES
            .iter()
            .find(|category| category.name == name)
            .ok_or_else(|| format!("Unknown tool category: {name}"))?;
        if category.tools.len() + BASIC_TOOLS.len() + 1 > MAX_ACTIVE_TOOLS {
            return Err("The selected chat tool set exceeds its size limit.".into());
        }
        self.active = category
            .tools
            .iter()
            .copied()
            .filter(|name| !BASIC_TOOLS.contains(name))
            .collect();
        Ok(())
    }
}

fn json_bytes(value: &impl serde::Serialize) -> Result<usize, String> {
    serde_json::to_vec(value)
        .map(|bytes| bytes.len())
        .map_err(|error| format!("Could not serialize tool definitions: {error}"))
}

#[cfg(test)]
mod tests;
