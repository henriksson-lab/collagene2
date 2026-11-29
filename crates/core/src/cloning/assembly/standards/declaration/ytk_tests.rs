//! Actual six-cassette YTK preparation/assembly. Synthetic bodies are not stocks.
use super::*;
use crate::{
    chemistry::{methylation::MethylationState, tracked_duplex::GenerationAssumptions},
    cloning::{
        golden_gate::{GoldenGateEnzyme, GoldenGateOptions},
        restriction::catalog,
    },
    planning::plan::{Operation, OrientedSource, PlanInput},
    verification::engine,
};
use collagene_model::Molecule;

const LABELS: [&str; 7] = ["CTGA", "CCAA", "GATG", "GTTC", "GGTA", "AAGT", "AGCA"];
const LEFT: [&str; 6] = ["S", "1", "2", "3", "4", "5"];
const RIGHT: [&str; 6] = ["1", "2", "3", "4", "5", "E"];

#[derive(Clone)]
struct Stock {
    id: String,
    key: String,
    module: String,
}
impl Stock {
    fn released(&self) -> String {
        if self.key == "234r" {
            self.module[..60].into()
        } else {
            self.module[7..self.module.len() - 11].into()
        }
    }
    fn profile_id(&self) -> String {
        let key = self.key.as_str();
        let owner = if key.starts_with("left-") {
            "left-connectors"
        } else if key.starts_with("right-") {
            "right-connectors"
        } else if matches!(key, "6" | "7" | "8" | "8a" | "8b" | "678") {
            "maintenance"
        } else {
            "tu-modules"
        };
        format!("ytk-2015-sources-{owner}")
    }
}
fn write(bytes: &mut [u8], at: usize, dna: &str) {
    bytes[at..at + dna.len()].copy_from_slice(dna.as_bytes());
}
fn donor(left: &str, right: &str, noti: bool) -> String {
    let mut dna = format!("GGTCTCA{left}{}{right}AGAGACC", "C".repeat(40)).into_bytes();
    if noti {
        let n = dna.len();
        write(&mut dna, 11, "GCGGCCGC");
        write(&mut dna, n - 19, "GCGGCCGC");
    }
    String::from_utf8(dna).unwrap()
}
fn connector(left: bool, label: &str, prime: bool) -> String {
    // Selected primary-record structure, with independently authored C barcode
    // filler. No barcode identity, function or source stock is claimed.
    let n = if left == prime { 191 } else { 212 };
    let mut dna = vec![b'C'; n];
    write(&mut dna, 0, "GGTCTC");
    write(&mut dna, 7, if left { "CCCT" } else { "GCTG" });
    write(&mut dna, n - 11, if left { "AACG" } else { "TACA" });
    write(&mut dna, n - 6, "GAGACC");
    if left {
        write(&mut dna, 11, "GAATTCGCATCTAGA");
    } else {
        write(&mut dna, n - 26, "ACTAGTGCACTGCAG");
    }
    let (at, reverse) = match (left, prime) {
        (true, false) => (n - 43, false),
        (true, true) => (31, true),
        (false, false) => (16, true),
        (false, true) => (154, false),
    };
    write(&mut dna, at, if reverse { "GAGACG" } else { "CGTCTC" });
    write(&mut dna, if reverse { at - 5 } else { at + 7 }, label);
    String::from_utf8(dna).unwrap()
}
fn dropout() -> String {
    let mut dna = vec![b'C'; 64];
    write(&mut dna, 0, "AACG");
    write(&mut dna, 5, "GAGACC");
    write(&mut dna, 53, "GGTCTC");
    write(&mut dna, 60, "GCTG");
    String::from_utf8(dna).unwrap()
}
fn stock(map: &mut BTreeMap<String, Stock>, id: &str, key: &str, module: String) -> String {
    // Sharing follows this explicitly selected original role, never DNA equality.
    map.entry(id.into()).or_insert_with(|| Stock {
        id: id.into(),
        key: key.into(),
        module,
    });
    id.into()
}
fn sources() -> (BTreeMap<String, Stock>, Vec<Vec<String>>, Vec<String>) {
    let mut all = BTreeMap::new();
    let mut rows = Vec::new();
    for i in 0..6 {
        let mut row = vec![
            stock(
                &mut all,
                &format!("left-{}", LEFT[i]),
                &format!("left-{}", LEFT[i]),
                connector(true, LABELS[i], false),
            ),
            stock(
                &mut all,
                &format!("promoter-{i}"),
                "2",
                donor("AACG", "TATG", false),
            ),
            stock(
                &mut all,
                &format!("tag-{i}"),
                "3a",
                donor("TATG", "TTCT", false),
            ),
            stock(
                &mut all,
                &format!("coding-{}", i % 3),
                "3b",
                donor("TTCT", "ATCC", false),
            ),
            stock(
                &mut all,
                &format!("carboxy-{}", i % 4),
                "4a",
                donor("ATCC", "TGGC", false),
            ),
            stock(
                &mut all,
                &format!("terminator-{i}"),
                "4b",
                donor("TGGC", "GCTG", false),
            ),
            stock(
                &mut all,
                &format!("right-{}", RIGHT[i]),
                &format!("right-{}", RIGHT[i]),
                connector(false, LABELS[i + 1], false),
            ),
            stock(
                &mut all,
                &format!("selection-{i}"),
                "6",
                donor("TACA", "GAGT", false),
            ),
            stock(
                &mut all,
                &format!("maintenance-{}", [0, 1, 2, 3, 4, 0][i]),
                "7",
                donor("GAGT", "CCGA", false),
            ),
            stock(
                &mut all,
                &format!("bacterial-{}", i % 3),
                "8a",
                donor("CCGA", "CAAT", true),
            ),
            stock(
                &mut all,
                &format!("homology-{}", i % 3),
                "8b",
                donor("CAAT", "CCCT", false),
            ),
        ];
        assert_eq!(row.len(), 11);
        rows.push(std::mem::take(&mut row));
    }
    let prime = vec![
        stock(
            &mut all,
            "left-S-prime",
            "left-S-prime",
            connector(true, "CTGA", true),
        ),
        stock(&mut all, "dropout", "234r", dropout()),
        stock(
            &mut all,
            "right-E-prime",
            "right-E-prime",
            connector(false, "AGCA", true),
        ),
        stock(
            &mut all,
            "selection-extra",
            "6",
            donor("TACA", "GAGT", false),
        ),
        "maintenance-2".into(),
        "bacterial-1".into(),
        "homology-0".into(),
    ];
    assert_eq!(all.len(), 58);
    (all, rows, prime)
}
fn profile(id: &str) -> ProfileRef {
    let catalog = catalog::builtin_catalog().unwrap();
    let profile = Profile::builtin(id, &catalog).unwrap();
    ProfileRef {
        profile_id: id.into(),
        profile_identity: profile.identity().into(),
    }
}
fn item(id: &str, slot: &str, start: usize, length: usize) -> DeclaredItem {
    DeclaredItem {
        id: id.into(),
        slot: slot.into(),
        view_id: "axis".into(),
        interval: PartInterval::Range { start, length },
        reverse: false,
        body_start: 0,
        body_end: length,
    }
}
fn context(id: &str, start: usize, length: usize, members: &[String]) -> DeclaredContext {
    DeclaredContext {
        class_id: id.into(),
        view_id: "axis".into(),
        interval: PartInterval::Range { start, length },
        reverse: false,
        members: members.to_vec(),
    }
}
fn prior(id: &str, consumer: &str, producer: &str, index: usize) -> PriorBinding {
    PriorBinding {
        requirement_id: id.into(),
        consumer_item_id: consumer.into(),
        producer_index: index,
        producer: ProducerBinding::Review {
            review_id: producer.into(),
        },
    }
}
fn review(
    plan: &DesignPlan,
    id: &str,
    pid: &str,
    phase: &str,
    roots: &[String],
    step: Option<usize>,
    items: Vec<DeclaredItem>,
    contexts: Vec<DeclaredContext>,
    priors: Vec<PriorBinding>,
) -> ReviewDeclaration {
    ReviewDeclaration {
        id: id.into(),
        profile: profile(pid),
        phase_id: phase.into(),
        views: vec![ViewDeclaration {
            id: "axis".into(),
            role: if id == "multigene" {
                ViewRole::FinalProduct
            } else {
                ViewRole::Part(id.into())
            },
            roots: roots
                .iter()
                .map(|id| {
                    let input = plan.inputs.iter().find(|input| input.id == *id).unwrap();
                    InputAnchor {
                        input_id: id.clone(),
                        source_revision: input.revision.clone(),
                    }
                })
                .collect(),
            axis: if step.is_some() {
                PartAxis::PreparedTop
            } else {
                PartAxis::OriginalReference
            },
            prepared_source: step.map(Source::Step),
        }],
        items,
        contexts,
        prior_bindings: priors,
    }
}
fn options(enzyme: GoldenGateEnzyme, sources: usize) -> GoldenGateOptions {
    GoldenGateOptions {
        enzyme,
        circular: true,
        both_orientations: false,
        min_fragments: 1,
        max_fragments: sources * 2,
        max_products: 256,
        max_states: 250_000,
    }
}
fn selected(
    plan: &mut DesignPlan,
    target: &Molecule,
    templates: Vec<Source>,
    options: GoldenGateOptions,
    path: &[(usize, usize, bool)],
) -> usize {
    // The SAME existing native kernel supplies selection keys for the predeclared
    // physical source/cut/orientation path. Neither target nor DNA chooses it.
    let mut probe = plan.clone();
    probe.steps.push(Operation::GoldenGate {
        templates: templates.clone(),
        options: options.clone(),
        candidate_index: usize::MAX,
    });
    let preview = engine::verify_with_tracked(&probe, target);
    let pool = preview
        .golden_gate
        .as_ref()
        .expect("native fresh finite pool");
    assert!(pool.enumeration_complete, "{:?}", pool.truncation_reasons);
    let matched = pool
        .candidates
        .iter()
        .enumerate()
        .filter(|(_, candidate)| {
            candidate
                .path
                .iter()
                .map(|p| {
                    let f = &pool.fragments[p.fragment];
                    (f.source_index, f.fragment_index, p.reverse)
                })
                .eq(path.iter().copied())
        })
        .collect::<Vec<_>>();
    assert_eq!(
        matched.len(),
        1,
        "the independent physical path must be unique in the pool"
    );
    let (candidate_index, candidate) = matched[0];
    let at = plan.steps.len();
    plan.steps.push(Operation::SelectedGoldenGate {
        templates,
        options,
        candidate_index,
        directed_sequence_key: candidate.directed_sequence_key.clone(),
        physical_sequence_key: candidate.physical_sequence_key.clone(),
    });
    at
}
fn ligate(plan: &mut DesignPlan, fragments: Vec<usize>) -> usize {
    let at = plan.steps.len();
    plan.steps.push(Operation::Ligate {
        fragments: fragments
            .into_iter()
            .map(|step| OrientedSource {
                source: Source::Step(step),
                reverse: false,
            })
            .collect(),
        circular: true,
        allow_nicked: false,
        options: Default::default(),
    });
    at
}

struct Receiver {
    id: String,
    profile: String,
    phase: String,
    roots: Vec<String>,
    step: usize,
    parts: Vec<(String, String, usize, usize)>,
    dna: String,
    backbone_start: usize,
    backbone_length: usize,
}
impl Receiver {
    fn prepare(
        plan: &mut DesignPlan,
        all: &BTreeMap<String, Stock>,
        roots: Vec<String>,
        generated: &BTreeMap<String, usize>,
        pieces: &mut BTreeMap<String, usize>,
        pair: Option<usize>,
    ) -> Receiver {
        let catalogue = catalog::builtin_catalog().unwrap();
        let selection = catalog::select(&catalogue, &["bsai".into()]).unwrap();
        let mut fragments = Vec::new();
        let mut dna = String::new();
        let mut parts = Vec::new();
        for id in &roots {
            let stock = &all[id];
            let piece = if let Some(step) = pieces.get(id) {
                *step
            } else {
                let at = plan.steps.len();
                plan.steps.push(Operation::CatalogDigest {
                    template: Source::Step(generated[id]),
                    selection: selection.clone(),
                    conditions: None,
                    fragment_index: 0,
                });
                pieces.insert(id.clone(), at);
                at
            };
            fragments.push(piece);
            let sequence = stock.released();
            let slot = if stock.key.starts_with("left-") || stock.key.starts_with("right-") {
                stock.key.clone()
            } else {
                format!("type-{}", stock.key)
            };
            parts.push((slot, id.clone(), dna.len(), sequence.len()));
            dna.push_str(&sequence);
        }
        let step = ligate(plan, fragments);
        let (id, profile, phase) = if let Some(i) = pair {
            (
                format!("receiver-{i}"),
                format!(
                    "ytk-2015-cassette-{}-{}",
                    LEFT[i].to_lowercase(),
                    RIGHT[i].to_lowercase()
                ),
                format!("cassette-receiver-{}-{}", LEFT[i], RIGHT[i]),
            )
        } else {
            (
                "prime-receiver".into(),
                "ytk-2015-prime-multigene-receiver".into(),
                "prime-receiver".into(),
            )
        };
        // Primary cut offsets, independently of actual product/pool: ordinary BsaI
        // ordinary receiver retains the complementary 234r arc; prime BsmBI
        // retains the arc after the right cut back to the left cut.
        let (backbone_start, backbone_length) = if pair.is_some() {
            let start = parts[1].2 + parts[1].3;
            (start, dna.len() - parts[1].3)
        } else {
            let start = parts[2].2 + parts[2].3 - 40;
            (start, dna.len() - start + 19)
        };
        Receiver {
            id,
            profile,
            phase,
            roots,
            step,
            parts,
            dna,
            backbone_start,
            backbone_length,
        }
    }
    fn review(&self, plan: &DesignPlan, prime: bool) -> ReviewDeclaration {
        let items = self
            .parts
            .iter()
            .enumerate()
            .map(|(i, (slot, _, start, n))| item(&format!("i{i}"), slot, *start, *n))
            .collect::<Vec<_>>();
        let members = items.iter().map(|item| item.id.clone()).collect::<Vec<_>>();
        let mut contexts = vec![context("vector", 0, self.dna.len(), &members)];
        if prime {
            contexts.push(context(
                "hierarchy-backbone-output",
                self.backbone_start,
                self.backbone_length,
                &[],
            ));
        } else {
            contexts.push(context(
                "replacement-output",
                self.parts[1].2,
                self.parts[1].3,
                &[],
            ));
            contexts.push(context(
                "backbone-output",
                self.backbone_start,
                self.backbone_length,
                &[],
            ));
        }
        let priors = self
            .parts
            .iter()
            .enumerate()
            .map(|(i, (slot, id, _, _))| {
                prior(
                    &format!("source-{slot}"),
                    &format!("i{i}"),
                    &format!("source-{id}"),
                    0,
                )
            })
            .collect();
        review(
            plan,
            &self.id,
            &self.profile,
            &self.phase,
            &self.roots,
            Some(self.step),
            items,
            contexts,
            priors,
        )
    }
}
struct Fixture {
    plan: DesignPlan,
    target: Molecule,
    receiver_steps: Vec<usize>,
    cassette_steps: Vec<usize>,
    expected_cassettes: Vec<String>,
    expected_paths: Vec<Vec<(usize, usize, bool)>>,
}
impl Fixture {
    fn new() -> Self {
        let (all, rows, prime_roots) = sources();
        // Independent final-DNA blueprint, not concatenated actual/native results.
        let coding = ["AACG", "TATG", "TTCT", "ATCC", "TGGC"]
            .iter()
            .map(|label| format!("{label}{}", "C".repeat(40)))
            .collect::<String>();
        let emitted = LABELS[..6]
            .iter()
            .map(|label| format!("{label}{}{coding}GCTG", "C".repeat(21)))
            .collect::<Vec<_>>();
        assert!(emitted.iter().all(|dna| dna.len() == 249));
        let prime_backbone = format!(
            "AGCA{}ACTAGTGCACTGCAGTACA{}GAGT{}CCGAGCGGCCGC{}GCGGCCGCCAAT{}CCCTGAATTCGCATCTAGA",
            "C".repeat(21),
            "C".repeat(40),
            "C".repeat(40),
            "C".repeat(24),
            "C".repeat(40)
        );
        assert_eq!(prime_backbone.len(), 235);
        let target = Molecule::dna(
            "Independent six-cassette intended DNA",
            &(emitted.concat() + &prime_backbone),
            Topology::Circular,
        )
        .unwrap();
        assert_eq!(target.sequence.len(), 1729);
        let inputs = all
            .values()
            .map(|stock| {
                let molecule = Molecule::dna(
                    format!("Synthetic structural source {}", stock.id),
                    &format!("{}{}", stock.module, "C".repeat(32)),
                    Topology::Circular,
                )
                .unwrap();
                PlanInput {
                    id: stock.id.clone(),
                    revision: molecule.revision(),
                    molecule,
                }
            })
            .collect();
        let mut plan = DesignPlan {
            name: "Actual six-cassette YTK with prepared receivers".into(),
            target_revision: target.revision(),
            inputs,
            steps: Vec::new(),
            standard: None,
        };
        // Explicit closed generation assumptions; no host/DNA/metadata inference.
        let assumptions = GenerationAssumptions {
            host: None,
            dam: MethylationState::Unmodified,
            dcm: MethylationState::Unmodified,
            cpg: MethylationState::Unmodified,
        };
        let mut generated = BTreeMap::new();
        for input in &plan.inputs {
            generated.insert(input.id.clone(), plan.steps.len());
            plan.steps.push(Operation::DeclareSourceModifications {
                template: Source::Input(input.id.clone()),
                assumptions: assumptions.clone(),
            });
        }
        let mut pieces = BTreeMap::new();
        let mut receivers = Vec::new();
        for (i, row) in rows.iter().enumerate() {
            receivers.push(Receiver::prepare(
                &mut plan,
                &all,
                vec![
                    row[0].clone(),
                    "dropout".into(),
                    row[6].clone(),
                    row[7].clone(),
                    row[8].clone(),
                    row[9].clone(),
                    row[10].clone(),
                ],
                &generated,
                &mut pieces,
                Some(i),
            ));
        }
        let prime = Receiver::prepare(&mut plan, &all, prime_roots, &generated, &mut pieces, None);
        let mut cassette_steps = Vec::new();
        let mut expected_cassettes = Vec::new();
        let mut expected_paths = Vec::new();
        for (i, row) in rows.iter().enumerate() {
            let receiver = &receivers[i];
            // Stored receiver Top cuts are 194 and 254; fragment 1 contains
            // right connector, maintenance and left connector.
            // The five actual coding sources each contribute fragment 0.
            assert_eq!(receiver.backbone_start, 254);
            assert_eq!(receiver.backbone_length, 543);
            let templates = std::iter::once(Source::Step(receiver.step))
                .chain(row[1..6].iter().map(|id| Source::Step(generated[id])))
                .collect();
            let path = std::iter::once((0, 1, false))
                .chain((1..6).map(|j| (j, 0, false)))
                .collect::<Vec<_>>();
            let at = selected(
                &mut plan,
                &target,
                templates,
                options(GoldenGateEnzyme::BsaI, 6),
                &path,
            );
            cassette_steps.push(at);
            expected_paths.push(path);
            let right = all[&row[6]].released();
            let maintenance = row[7..]
                .iter()
                .map(|id| all[id].released())
                .collect::<String>();
            let left = all[&row[0]].released();
            let expected = right + &maintenance + &left + &coding;
            assert_eq!(expected.len(), 763);
            expected_cassettes.push(expected);
        }
        // Every stored cassette begins at its right/maintenance/left backbone arc;
        // BsmBI Top cuts 4 and 518 put the full emitted cassette in fragment 1.
        // Prime receiver cuts 19 and 387 likewise retain backbone fragment 1.
        let final_path = (0..7).map(|i| (i, 1, false)).collect::<Vec<_>>();
        let templates = cassette_steps
            .iter()
            .copied()
            .chain(std::iter::once(prime.step))
            .map(Source::Step)
            .collect();
        selected(
            &mut plan,
            &target,
            templates,
            options(GoldenGateEnzyme::BsmBI, 7),
            &final_path,
        );
        expected_paths.push(final_path);
        let mut reviews = Vec::new();
        for stock in all.values() {
            let n = stock.module.len();
            reviews.push(review(
                &plan,
                &format!("source-{}", stock.id),
                &stock.profile_id(),
                &format!("part-{}-source", stock.key),
                &[stock.id.clone()],
                None,
                vec![
                    item("module", "module", 0, n),
                    item("carrier", "backbone", n, 32),
                ],
                vec![
                    context("vector", 0, n + 32, &["module".into(), "carrier".into()]),
                    context(
                        "part-output",
                        if stock.key == "234r" { 0 } else { 7 },
                        n - if stock.key == "234r" { 4 } else { 18 },
                        &[],
                    ),
                ],
                vec![],
            ));
        }
        for receiver in &receivers {
            reviews.push(receiver.review(&plan, false));
        }
        reviews.push(prime.review(&plan, true));
        for (i, row) in rows.iter().enumerate() {
            let mut roots = receivers[i]
                .roots
                .iter()
                .chain(&row[1..6])
                .cloned()
                .collect::<Vec<_>>();
            roots.sort();
            roots.dedup();
            assert_eq!(roots.len(), 12);
            let mut items = Vec::new();
            let mut priors = Vec::new();
            for (j, id) in row[1..6].iter().enumerate() {
                let slot = format!("type-{}", all[id].key);
                let iid = format!("coding-{j}");
                items.push(item(&iid, &slot, 543 + j * 44, 44));
                priors.push(prior(
                    &format!("source-{slot}"),
                    &iid,
                    &format!("source-{id}"),
                    0,
                ));
            }
            items.push(item("backbone", "backbone", 0, 543));
            priors.push(prior("receiver-backbone", "backbone", &receivers[i].id, 0));
            let members = items.iter().map(|item| item.id.clone()).collect::<Vec<_>>();
            reviews.push(review(
                &plan,
                &format!("cassette-{i}"),
                &receivers[i].profile,
                &format!("cassette-from-receiver-{}-{}", LEFT[i], RIGHT[i]),
                &roots,
                Some(cassette_steps[i]),
                items,
                vec![
                    context("vector", 543, 763, &members),
                    context("cassette-output", 518, 249, &[]),
                ],
                priors,
            ));
        }
        let mut items = Vec::new();
        let mut priors = Vec::new();
        for i in 0..6 {
            let id = format!("cassette-{i}");
            let slot = format!("cassette-{}-{}", LEFT[i], RIGHT[i]);
            items.push(item(&id, &slot, i * 249, 249));
            priors.push(prior(&format!("source-{slot}"), &id, &id, 1));
        }
        items.push(item("backbone", "backbone", 1494, 235));
        priors.push(prior("source-backbone", "backbone", "prime-receiver", 0));
        let members = items.iter().map(|item| item.id.clone()).collect::<Vec<_>>();
        reviews.push(review(
            &plan,
            "multigene",
            "ytk-2015-multigene-product",
            "multigene-product",
            &all.keys().cloned().collect::<Vec<_>>(),
            Some(plan.steps.len() - 1),
            items,
            vec![context("vector", 0, 1729, &members)],
            priors,
        ));
        plan.standard = Some(Declaration {
            reviews,
            limits: DeclarationLimits {
                max_items: 256,
                max_bases: 2_000_000,
                max_comparisons: 64_000_000,
                max_findings: 4096,
                max_phase_report_bytes: 1024 * 1024,
            },
        });
        Fixture {
            plan,
            target,
            receiver_steps: receivers
                .iter()
                .map(|r| r.step)
                .chain(std::iter::once(prime.step))
                .collect(),
            cassette_steps,
            expected_cassettes,
            expected_paths,
        }
    }
}

#[test]
fn six_actual_prepared_ytk_cassettes_keep_receiver_and_final_native_proofs() {
    let f = Fixture::new();
    let declaration = f.plan.standard.as_ref().unwrap();
    declaration.validate().unwrap();
    assert_eq!(f.plan.inputs.len(), 58);
    assert_eq!(f.plan.steps.len(), 105);
    assert_eq!(declaration.reviews.len(), 72);
    assert_eq!(
        declaration
            .reviews
            .iter()
            .map(|r| r.items.len())
            .sum::<usize>(),
        208
    );
    assert_eq!(
        declaration
            .reviews
            .iter()
            .map(|r| r.contexts.len())
            .sum::<usize>(),
        149
    );
    assert_eq!(
        declaration
            .reviews
            .iter()
            .map(|r| r.prior_bindings.len())
            .sum::<usize>(),
        92
    );
    assert!(serde_json::to_vec(declaration).unwrap().len() <= MAX_DECLARATION_BYTES);
    let evaluation = engine::verify_with_ancestry(&f.plan, &f.target);
    assert_eq!(
        evaluation.report.final_product().unwrap().sequence,
        f.target.sequence
    );
    for (step, expected) in f.cassette_steps.iter().zip(&f.expected_cassettes) {
        assert_eq!(
            evaluation.report.steps[*step]
                .product
                .as_ref()
                .unwrap()
                .sequence
                .as_str(),
            expected
        );
    }
    for step in &f.receiver_steps {
        let actual = evaluation.tracked[*step]
            .as_ref()
            .expect("actual receiver material");
        assert_eq!(actual.duplex.top.len(), 603);
        assert_eq!(actual.duplex.topology, Topology::Circular);
        assert!(matches!(&f.plan.steps[*step], Operation::Ligate { .. }));
    }
    let report = evaluation.report.standard_review.as_ref().unwrap();
    assert_eq!(
        report.reviews.len(),
        72,
        "no last cassette or prior is omitted"
    );
    assert!(report.profiles.len() <= MAX_REVIEW_PROFILES);
    for row in &report.reviews {
        assert_eq!(
            row.outcome,
            ReviewOutcome::Conforms,
            "{}: {:?}",
            row.id,
            row
        );
        for proof in &row.priors {
            assert_eq!(
                proof.verdict,
                PriorVerdict::Satisfied,
                "{}: {:?}",
                row.id,
                proof
            );
            assert!(proof.producer_index.is_some());
        }
    }
    let final_row = report.reviews.iter().find(|r| r.id == "multigene").unwrap();
    assert_eq!(final_row.priors.len(), 7);
    for proof in &final_row.priors[..6] {
        assert_eq!(proof.producer_index, Some(1));
        assert!(
            report
                .producer_for(final_row, proof)
                .unwrap()
                .unwrap()
                .phase_id
                .starts_with("cassette-from-receiver-")
        );
    }
    report
        .validate_binding(&f.plan.revision(), declaration)
        .unwrap();
    assert!(serde_json::to_vec(report).unwrap().len() <= MAX_DECLARED_REVIEW_BYTES);
    let trace = evaluation.trace.as_ref().unwrap().as_ref().unwrap();
    assert_eq!(trace.phase_witnesses().len(), 149);
    let descriptors = trace
        .phase_witnesses()
        .iter()
        .map(|w| w.descriptor_bytes().unwrap())
        .sum::<usize>();
    assert!(descriptors <= 1024 * 1024);
    assert!(report.charged_comparisons() <= 64_000_000);
    eprintln!(
        "YTK_NATIVE_METRICS {}",
        serde_json::json!({
            "original_roles": f.plan.inputs.len(),
            "native_steps": f.plan.steps.len(),
            "reviews": report.reviews.len(),
            "distinct_profiles": report.profiles.len(),
            "declaration_bytes": serde_json::to_vec(declaration).unwrap().len(),
            "native_review_bytes": serde_json::to_vec(report).unwrap().len(),
            "issued_phase_witnesses": trace.phase_witnesses().len(),
            "retained_descriptor_bytes": descriptors,
            "declaration_work_charged": report.charged_comparisons(),
            "declaration_comparisons_observed": report.observed_comparisons()
        })
    );
    let pool = evaluation.golden_gate.as_ref().unwrap();
    assert!(pool.enumeration_complete, "{:?}", pool.truncation_reasons);
    assert!(!pool.exhaustive_mixture_search);
    assert!(pool.options.max_fragments >= pool.fragments.len());
    let Operation::SelectedGoldenGate {
        candidate_index, ..
    } = f.plan.steps.last().unwrap()
    else {
        panic!("explicit native final selector")
    };
    let actual = pool.candidates[*candidate_index]
        .path
        .iter()
        .map(|p| {
            let source = &pool.fragments[p.fragment];
            (source.source_index, source.fragment_index, p.reverse)
        })
        .collect::<Vec<_>>();
    assert_eq!(actual, *f.expected_paths.last().unwrap());
    assert!(
        pool.candidates.iter().any(|c| !c.restriction_site_free),
        "reciprocal recuttable alternatives remain visible"
    );
}

#[test]
fn ytk_equal_dna_unrelated_occurrence_and_short_output_do_not_discharge_final_proof() {
    let f = Fixture::new();
    let baseline = engine::verify_with_ancestry(&f.plan, &f.target);
    for decoy in [false, true] {
        let mut plan = f.plan.clone();
        if decoy {
            let mut unrelated = plan
                .inputs
                .iter()
                .find(|input| input.id == "left-S")
                .unwrap()
                .clone();
            unrelated.id = "equal-dna-unrelated".into();
            plan.inputs.push(unrelated.clone());
            let d = plan.standard.as_mut().unwrap();
            let mut source = d
                .reviews
                .iter()
                .find(|r| r.id == "source-left-S")
                .unwrap()
                .clone();
            source.id = "source-decoy".into();
            source.views[0].roots[0].input_id = unrelated.id.clone();
            source.views[0].role = ViewRole::Part(unrelated.id);
            d.reviews.push(source);
            // Only this explicitly different original occurrence is claimed for
            // the first actual receiver's left part; equal full revision is not
            // an identity join. Subsequent material and target remain unchanged.
            let receiver = d.reviews.iter_mut().find(|r| r.id == "receiver-0").unwrap();
            receiver.prior_bindings[0].producer = ProducerBinding::Review {
                review_id: "source-decoy".into(),
            };
        } else {
            let cassette = plan
                .standard
                .as_mut()
                .unwrap()
                .reviews
                .iter_mut()
                .find(|r| r.id == "cassette-0")
                .unwrap();
            cassette
                .contexts
                .iter_mut()
                .find(|c| c.class_id == "cassette-output")
                .unwrap()
                .interval = PartInterval::Range {
                start: 519,
                length: 248,
            };
        }
        plan.standard.as_ref().unwrap().validate().unwrap();
        let evaluation = engine::verify_with_ancestry(&plan, &f.target);
        assert_eq!(
            evaluation.report.final_product().unwrap().sequence,
            f.target.sequence
        );
        assert_eq!(evaluation.report.status, baseline.report.status);
        let standard = evaluation.report.standard_review.as_ref().unwrap();
        let final_row = standard
            .reviews
            .iter()
            .find(|r| r.id == "multigene")
            .unwrap();
        assert_ne!(final_row.priors[0].verdict, PriorVerdict::Satisfied);
        assert_ne!(final_row.outcome, ReviewOutcome::Conforms);
        for proof in &final_row.priors[1..6] {
            assert_eq!(proof.verdict, PriorVerdict::Satisfied);
        }
    }
}
