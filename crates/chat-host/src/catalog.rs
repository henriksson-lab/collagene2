//! Static, read-only tool groups for the development context experiment.
//!
//! Definitions keep their native MCP shape. The provider adapter alone converts
//! them to its function-call representation. Discovery changes the next request's
//! definitions; its result never repeats their argument schemas.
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
        description: "Inspect the imported plasmids, annotations, sequence regions and saved primers.",
        tools: &[
            "list_documents",
            "view_tracks",
            "read_sequence_region",
            "search_document",
            "read_artifact",
        ],
    },
    Category {
        name: "translation",
        description: "Translate an annotated CDS or selected DNA and inspect reading frames and ORFs.",
        tools: &[
            "view_tracks",
            "read_sequence_region",
            "translate_cds",
            "translate_sequence",
            "find_orfs",
            "read_artifact",
        ],
    },
    Category {
        name: "restriction",
        description: "Look up restriction enzymes and inspect cuts, diagnostic digests and reaction conditions.",
        tools: &[
            "lookup_enzyme_catalog",
            "inspect_restriction",
            "design_diagnostic_digest",
            "predict_gel",
            "assess_restriction_conditions",
            "read_artifact",
        ],
    },
    Category {
        name: "primers",
        description: "Resolve and analyze primers, design primer candidates and simulate PCR products.",
        tools: &[
            "resolve_primer",
            "analyze_primer",
            "design_primers",
            "simulate_pcr",
            "read_sequence_region",
            "read_artifact",
        ],
    },
    Category {
        name: "cloning",
        description: "Preview overlap compatibility and supported cloning reactions without editing or saving a workflow.",
        tools: &[
            "check_overlap_profile",
            "simulate_golden_gate",
            "simulate_tailing",
            "simulate_end_repair",
            "simulate_oligo_annealing",
            "read_artifact",
        ],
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
    /// A new staged session exposes only discover_tools, not the native catalog.
    pub fn new(tools: Vec<Value>) -> Result<Self, String> {
        if tools.len() > MAX_NATIVE_TOOLS {
            return Err("The native tool catalog exceeds the experiment's size limit.".into());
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
                definitions.insert(name.to_owned(), tool);
            }
        }
        for name in allowed {
            if !definitions.contains_key(name) {
                return Err(format!("Required experiment tool is unavailable: {name}"));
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
            "description": format!("Choose one category of native Collagene tools to expose on the next model request. The chosen category replaces the previous category. {descriptions}"),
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
            return Err("discover_tools is not available in this baseline mode.".into());
        }
        self.select(category)?;
        let tools: Vec<_> = self
            .active
            .iter()
            .map(|name| {
                let description = self.definitions[*name]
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
            "replaces_previous_category": true
        }))
    }

    /// Focused baseline: the same category definitions, without discovery.
    pub fn set_focused(&mut self, category: &str) -> Result<(), String> {
        self.select(category)?;
        self.discovery_enabled = false;
        Ok(())
    }

    /// Broad baseline deliberately omits the large cloning-reaction schemas.
    pub fn set_broad(&mut self) -> Result<(), String> {
        let names = CATEGORIES
            .iter()
            .filter(|category| category.name != "cloning")
            .flat_map(|category| category.tools.iter().copied())
            .collect::<BTreeSet<_>>();
        if names.len() > MAX_ACTIVE_TOOLS {
            return Err("The broad experiment tool set exceeds its size limit.".into());
        }
        self.active = names.into_iter().collect();
        self.discovery_enabled = false;
        Ok(())
    }

    pub fn active_tools(&self) -> Vec<Value> {
        let mut tools = Vec::with_capacity(self.active.len() + usize::from(self.discovery_enabled));
        if self.discovery_enabled {
            tools.push(Self::discovery_tool());
        }
        tools.extend(
            self.active
                .iter()
                .map(|name| self.definitions[*name].clone()),
        );
        tools
    }

    /// The host must check this before forwarding a model call to native MCP.
    pub fn allows(&self, name: &str) -> bool {
        (self.discovery_enabled && name == DISCOVERY_NAME) || self.active.contains(&name)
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

    fn select(&mut self, name: &str) -> Result<(), String> {
        let category = CATEGORIES
            .iter()
            .find(|category| category.name == name)
            .ok_or_else(|| format!("Unknown tool category: {name}"))?;
        if category.tools.len() + 1 > MAX_ACTIVE_TOOLS {
            return Err("The selected experiment tool set exceeds its size limit.".into());
        }
        self.active = category.tools.to_vec();
        Ok(())
    }
}

fn json_bytes(value: &impl serde::Serialize) -> Result<usize, String> {
    serde_json::to_vec(value)
        .map(|bytes| bytes.len())
        .map_err(|error| format!("Could not serialize tool definitions: {error}"))
}
