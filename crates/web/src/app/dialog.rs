//! Shared application dialog frame; domain panels keep their own state and actions.
use leptos::prelude::*;

fn title(dialog: &str, is_protein: bool) -> &'static str {
    match dialog {
        "plan_edit" | "plan_new" => "Edit cloning plan",
        "variants" => "Variant source",
        "read_alignments" => "Read alignments",
        "material_product" => "Open reusable PCR product",
        "digest_product" => "Open virtual digest fragment",
        "crispr_product" => "Open checked sequence design",
        "contig_archive" => "Record read assembly",
        "saved_contig" => "Saved read assembly",
        "read_review" => "Review sequencing differences",
        "read_review_commit" => "Save read-review decisions",
        "read_check_capture" => "Save sequencing check",
        "combinatorial_release" => "Create selected construct outputs",
        "assembly_finalize" => "Create assembly outputs",
        "record_run" => "Keep reconstructed products",
        "run_details" => "Recorded reconstruction",
        "run_event" => "Recorded sequence version",
        "comparison_source" => "Comparison source version",
        "translation_source" => "Original translation source",
        "pcr_source" => "PCR template placements",
        "reference_paste" => "Paste annotated reference",
        "alignments" => "Alignments",
        "image_evidence" => "Documentary images",
        "workspace" => "Workspace",
        "oligos" => "Oligo table",
        "fastq" => "Import FASTQ reads",
        "import" => "Open a sequence",
        "migration" => "Import files or folder",
        "url" => "Import from a sequence source",
        "feature" => "Edit annotation",
        "compat_import" => "Review sequence import",
        "compat_snapgene" => "Export SnapGene sequence",
        "compat_xdna" => "Export XDNA sequence",
        "compat_gcg" => "Export GCG sequence",
        "protein_genpept" => "Export GenPept protein",
        "protein_uniprot" => "Export UniProt protein",
        "sbol" => "SBOL design exchange",
        "document" => "Document settings",
        _ if is_protein => "Edit selected residues",
        _ => "Edit selected bases",
    }
}

fn wide(dialog: &str) -> bool {
    matches!(
        dialog,
        "plan_edit"
            | "plan_new"
            | "combinatorial_release"
            | "read_review"
            | "run_event"
            | "comparison_source"
            | "translation_source"
            | "pcr_source"
    )
}

#[component]
pub(super) fn DialogFrame(
    modal: RwSignal<&'static str>,
    modal_error: RwSignal<String>,
    workspace_restoring: RwSignal<bool>,
    is_protein: Memo<bool>,
    on_close: Callback<()>,
    children: ChildrenFn,
) -> impl IntoView {
    view! {
        <Show when=move || !modal.get().is_empty()>
            <div class="modal-backdrop">
                <section
                    class="modal"
                    class:alignment-modal=move || modal.get() == "alignments"
                    class:migration-modal=move || modal.get() == "migration"
                    class:read-review-modal=move || wide(modal.get())
                    role="dialog"
                    aria-modal="true"
                    aria-labelledby="dialog-title"
                >
                    <div class="modal-heading">
                        <h2 id="dialog-title">{move || title(modal.get(), is_protein.get())}</h2>
                        <button
                            class="icon-button"
                            aria-label="Close dialog"
                            disabled=move || workspace_restoring.get()
                            on:click=move |_| {
                                if !workspace_restoring.get_untracked() {
                                    modal.set("");
                                    on_close.run(());
                                }
                            }
                        >
                            "×"
                        </button>
                    </div>
                    <Show when=move || !modal_error.get().is_empty()>
                        <p class="dialog-error" role="alert">
                            {move || modal_error.get()}
                        </p>
                    </Show>
                    {children()}
                </section>
            </div>
        </Show>
    }
}
