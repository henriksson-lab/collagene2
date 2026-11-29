pub mod catalog_tools;
mod reaction_conditions;

use crate::server::CollageneServer;

use crate::server::response::output;
use rmcp::ErrorData;
use rmcp::handler::server::wrapper::Parameters;
use rmcp::model::CallToolResult;
use rmcp::tool;
use rmcp::tool_router;

#[tool_router(router = catalog_router, vis = "pub(crate)")]
impl CollageneServer {
    #[tool(
        description = "Assess documentary supplier conditions for an explicit pinned restriction-enzyme selection and declared formulation/buffer/temperature/incubation options. Enumerates shared buffer/temperature activity observations and bounded non-exhaustive sequential stage-cover alternatives, with per-product contexts and source-backed heat/cleanup actions. Sequential results are reviewed recommendations only; no operations are inserted and cleanup/removal remains unestablished. Missing formulation choices, untested contexts, absent facts and conflicts remain distinct. Returns a bounded summary and complete source-cited JSON artifact; vendor activity is not cleavage efficiency or experimental success. This does not inspect a sequence, edit documents, run a digest or grant methylation permission."
    )]
    pub(crate) async fn assess_restriction_conditions(
        &self,
        Parameters(args): Parameters<reaction_conditions::AssessmentRequest>,
    ) -> Result<CallToolResult, ErrorData> {
        reaction_conditions::assess(self, args).await
    }
    #[tool(
        description = "Search or exactly look up the embedded versioned restriction catalog. Returns edition/hash, stable enzyme geometry identities, separate formulation records, aliases and documentary source citations. Returned DpnI search matches and unique DpnI/NEB R0176 lookups additionally expose ready validated parental_template_treatment_profiles for inverse-PCR options; unrelated or ambiguous exact matches return an empty profile list. A profile pin does not establish methylation, template removal or successful treatment. Search/exact ambiguity pages are bounded to 100 records. Optional edition/hash pin rejects stale editions. Enzyme identity and formulation assay facts are distinct; lookup does not predict cleavage or transfer supplier conditions between related enzymes."
    )]
    pub(crate) fn lookup_enzyme_catalog(
        &self,
        Parameters(args): Parameters<catalog_tools::LookupQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        output(catalog_tools::lookup(args)?)
    }
    #[tool(
        description = "Resolve one explicit formulation/condition/assay context from the pinned embedded documentary catalog. Keeps Known, Unknown, Conflict and ContextRequired distinct, with every original qualifier, citation, source URL and context preserved. No evidence or conflicting evidence never becomes compatibility or activity. Buffer activity is a contextual vendor assay observation, not digestion efficiency; methylation categories are not site-specific permission. Optional edition/hash pin rejects stale catalog claims."
    )]
    pub(crate) fn resolve_enzyme_evidence(
        &self,
        Parameters(args): Parameters<catalog_tools::EvidenceQuery>,
    ) -> Result<CallToolResult, ErrorData> {
        output(catalog_tools::evidence(args)?)
    }
}
