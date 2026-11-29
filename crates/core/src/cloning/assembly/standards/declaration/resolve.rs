//! Exact root/native-axis resolution, independently bounded before sequence copies.
use super::*;

pub(super) fn dependency_roots(
    plan: &DesignPlan,
    source: &Source,
    work: &mut usize,
) -> Result<Vec<InputAnchor>, Error> {
    let mut pending = vec![source.clone()];
    let mut visited = BTreeSet::new();
    let mut roots = BTreeMap::new();
    while let Some(source) = pending.pop() {
        *work = work
            .checked_add(1)
            .filter(|n| *n <= 100_000)
            .ok_or(Error::TooLarge)?;
        match source {
            Source::Input(id) => {
                let mut matches = plan.inputs.iter().filter(|input| input.id == id);
                let input = matches.next().ok_or_else(|| bad("missing exact root"))?;
                if matches.next().is_some() {
                    return Err(bad("duplicate exact root"));
                }
                roots.insert(id, input.revision.clone());
            }
            Source::Step(index) => {
                if !visited.insert(index) {
                    continue;
                }
                let operation = plan
                    .steps
                    .get(index)
                    .ok_or_else(|| bad("missing producer step"))?;
                for dependency in operation.sources() {
                    if matches!(dependency, Source::Step(prior) if *prior >= index) {
                        return Err(bad("nonprior native dependency"));
                    }
                    pending.push((*dependency).clone());
                }
            }
        }
    }
    Ok(roots
        .into_iter()
        .map(|(input_id, source_revision)| InputAnchor {
            input_id,
            source_revision,
        })
        .collect())
}
struct Stamp {
    product: String,
    state: String,
    geometry: DuplexGeometry,
}
pub(super) struct Resolver {
    roots: BTreeMap<String, Result<(), ()>>,
    stamps: BTreeMap<usize, Result<Stamp, ()>>,
    view_stamps: BTreeMap<(usize, bool), String>,
    dependencies: BTreeMap<usize, Result<Vec<InputAnchor>, ()>>,
    dependency_work: usize,
    copied_bases: usize,
    admitted_axes: BTreeSet<String>,
}
impl Resolver {
    pub(super) fn new() -> Self {
        Self {
            roots: BTreeMap::new(),
            stamps: BTreeMap::new(),
            view_stamps: BTreeMap::new(),
            dependencies: BTreeMap::new(),
            dependency_work: 0,
            copied_bases: 0,
            admitted_axes: BTreeSet::new(),
        }
    }
    pub(super) fn resolve(
        &mut self,
        plan: &DesignPlan,
        declaration: &ReviewDeclaration,
        limits: &Limits,
        native: &NativeContext<'_>,
    ) -> Result<(Input, Vec<CoordinateBinding>, Vec<SourceBinding>), ReviewUnavailable> {
        let mut views = Vec::with_capacity(declaration.views.len());
        let mut view_axes = BTreeMap::new();
        let mut local_axes = BTreeSet::new();
        let mut coordinates = Vec::with_capacity(declaration.views.len());
        // Borrow all exact axes first. No clone can precede aggregate admission.
        for (index, view) in declaration.views.iter().enumerate() {
            let fail = |kind, message: &str| ReviewUnavailable {
                kind,
                view_index: Some(index),
                message: message.into(),
            };
            for root in &view.roots {
                let mut inputs = plan.inputs.iter().filter(|input| input.id == root.input_id);
                let input = inputs.next().ok_or_else(|| {
                    fail(
                        UnavailableKind::MissingInput,
                        "Exact root input is unavailable.",
                    )
                })?;
                if inputs.next().is_some() {
                    return Err(fail(
                        UnavailableKind::DuplicateInput,
                        "Exact root is duplicated.",
                    ));
                }
                if input.revision != root.source_revision {
                    return Err(fail(
                        UnavailableKind::SourceRevisionMismatch,
                        "Declared root pin changed.",
                    ));
                }
                let status = self.roots.entry(root.input_id.clone()).or_insert_with(|| {
                    if input.molecule.sequence.alphabet() == Alphabet::Dna
                        && input.molecule.validate().is_ok()
                        && input.revision == input.molecule.revision()
                    {
                        Ok(())
                    } else {
                        Err(())
                    }
                });
                if status.is_err() {
                    return Err(fail(
                        UnavailableKind::InvalidSource,
                        "Root model/revision is invalid.",
                    ));
                }
            }
            let (sequence, topology, coordinate) = match view.axis {
                PartAxis::OriginalReference => {
                    let root = &view.roots[0];
                    let input = plan
                        .inputs
                        .iter()
                        .find(|input| input.id == root.input_id)
                        .unwrap();
                    if crate::chemistry::has_unmapped_physical_evidence(&input.molecule) {
                        return Err(fail(
                            UnavailableKind::UnsupportedCoordinateScope,
                            "Saved/prepared material needs an actual native stored-strand view.",
                        ));
                    }
                    (
                        &input.molecule.sequence,
                        input.molecule.topology,
                        CoordinateBinding::OriginalReference {
                            view_id: view.id.clone(),
                            axis_id: model::axis_id(
                                &Source::Input(root.input_id.clone()),
                                view.axis,
                            )
                            .map_err(|_| {
                                fail(UnavailableKind::ResourceLimit, "Axis identity failed.")
                            })?,
                            roots: view.roots.clone(),
                            source_revision: input.revision.clone(),
                            source_length: input.molecule.sequence.len(),
                            topology: input.molecule.topology,
                        },
                    )
                }
                PartAxis::PreparedTop | PartAxis::PreparedBottom => {
                    let Some(Source::Step(index)) = &view.prepared_source else {
                        return Err(fail(
                            UnavailableKind::UnresolvedPreparation,
                            "Prepared intent has no actual compiler-bound native producer.",
                        ));
                    };
                    if matches!(view.role, ViewRole::FinalProduct)
                        && index.checked_add(1) != Some(plan.steps.len())
                    {
                        return Err(fail(
                            UnavailableKind::UnrelatedPreparedSource,
                            "Reserved assembled-product role does not name the actual final native producer.",
                        ));
                    }
                    if matches!(view.role, ViewRole::RetainedOrigin { .. })
                        && !view.retained_source_matches(plan, *index)
                    {
                        return Err(fail(
                            UnavailableKind::UnrelatedPreparedSource,
                            "Selected saved-origin view does not match this actual reconstruction prefix, input or event.",
                        ));
                    }
                    let roots = self.dependencies.entry(*index).or_insert_with(|| {
                        dependency_roots(plan, &Source::Step(*index), &mut self.dependency_work)
                            .map_err(|_| ())
                    });
                    if match roots {
                        Ok(roots) => !model::same_roots(roots, &view.roots),
                        Err(_) => true,
                    } {
                        return Err(fail(
                            UnavailableKind::UnrelatedPreparedSource,
                            "Actual complete native root roster differs from the declaration.",
                        ));
                    }
                    let outcome = native
                        .outcomes
                        .get(*index)
                        .filter(|outcome| {
                            outcome.step_index == *index
                                && outcome.state == StepState::Reconstructed
                        })
                        .ok_or_else(|| {
                            fail(
                                UnavailableKind::PreparedStepUnavailable,
                                "Producer was not freshly reconstructed.",
                            )
                        })?;
                    let product = outcome.product.as_ref().ok_or_else(|| {
                        fail(
                            UnavailableKind::PreparedStepUnavailable,
                            "Producer has no fresh product.",
                        )
                    })?;
                    let tracked = native
                        .tracked
                        .get(*index)
                        .and_then(Option::as_ref)
                        .ok_or_else(|| {
                            fail(
                                UnavailableKind::PreparedStateUnavailable,
                                "No same-execution native stored strands accompany the producer.",
                            )
                        })?;
                    let stamp = self.stamps.entry(*index).or_insert_with(|| {
                        tracked
                            .state_revision()
                            .map(|state| Stamp {
                                product: product.revision(),
                                state,
                                geometry: DuplexGeometry {
                                    top_length: tracked.duplex.top.len(),
                                    bottom_length: tracked.duplex.bottom.len(),
                                    bottom_start: tracked.duplex.bottom_start,
                                    nick_count: tracked.duplex.nicks.len(),
                                },
                            })
                            .map_err(|_| ())
                    });
                    let stamp = stamp.as_ref().map_err(|_| {
                        fail(
                            UnavailableKind::PreparedStateUnavailable,
                            "Native state failed bounded admission.",
                        )
                    })?;
                    let strand = if view.axis == PartAxis::PreparedTop {
                        Strand::Top
                    } else {
                        Strand::Bottom
                    };
                    let sequence = if strand == Strand::Top {
                        &tracked.duplex.top
                    } else {
                        &tracked.duplex.bottom
                    };
                    let view_revision = if let Some(revision) =
                        self.view_stamps.get(&(*index, strand == Strand::Bottom))
                    {
                        revision.clone()
                    } else {
                        let revision = bounded_json::hash(&(
                            DECLARED_ENGINE,
                            &stamp.product,
                            &stamp.state,
                            strand,
                            sequence,
                            tracked.duplex.topology,
                        ))
                        .map_err(|_| {
                            fail(
                                UnavailableKind::ResourceLimit,
                                "Native view pin could not be retained.",
                            )
                        })?;
                        self.view_stamps
                            .insert((*index, strand == Strand::Bottom), revision.clone());
                        revision
                    };
                    (
                        sequence,
                        tracked.duplex.topology,
                        CoordinateBinding::PreparedStrand {
                            view_id: view.id.clone(),
                            axis_id: model::axis_id(&Source::Step(*index), view.axis).map_err(
                                |_| fail(UnavailableKind::ResourceLimit, "Axis identity failed."),
                            )?,
                            roots: view.roots.clone(),
                            step_index: *index,
                            product_revision: stamp.product.clone(),
                            state_revision: stamp.state.clone(),
                            view_revision,
                            strand,
                            source_length: sequence.len(),
                            topology: tracked.duplex.topology,
                            geometry: stamp.geometry.clone(),
                        },
                    )
                }
            };
            let axis_id = coordinate.axis_id().to_owned();
            if !self.admitted_axes.contains(&axis_id) {
                self.copied_bases = self
                    .copied_bases
                    .checked_add(sequence.len())
                    .filter(|n| *n <= limits.max_bases)
                    .ok_or_else(|| {
                        fail(
                            UnavailableKind::ResourceLimit,
                            "Aggregate distinct actual axes exceed the declared base cap.",
                        )
                    })?;
                self.admitted_axes.insert(axis_id.clone());
            }
            view_axes.insert(view.id.as_str(), (axis_id.clone(), sequence.len()));
            if local_axes.insert(axis_id.clone()) {
                views.push((axis_id, sequence, topology));
            }
            coordinates.push(coordinate);
        }
        let axis_length = |id: &str| view_axes[id].1;
        let items: Vec<Item> = declaration
            .items
            .iter()
            .map(|item| Item {
                id: item.id.clone(),
                slot: item.slot.clone(),
                axis_id: view_axes[item.view_id.as_str()].0.clone(),
                interval: item.interval.resolve(axis_length(&item.view_id)),
                reverse: item.reverse,
                body_start: item.body_start,
                body_end: item.body_end,
            })
            .collect();
        let contexts: Vec<Context> = declaration
            .contexts
            .iter()
            .map(|context| Context {
                class_id: context.class_id.clone(),
                axis_id: view_axes[context.view_id.as_str()].0.clone(),
                interval: context.interval.resolve(axis_length(&context.view_id)),
                reverse: context.reverse,
                members: context.members.clone(),
            })
            .collect();
        let sources: Vec<SourceBinding> = views
            .iter()
            .map(|(id, _, _)| {
                let coordinate = coordinates
                    .iter()
                    .find(|coordinate| coordinate.axis_id() == id)
                    .unwrap();
                SourceBinding {
                    id: id.clone(),
                    revision: coordinate.view_revision().into(),
                    source_length: coordinate.source_length(),
                    topology: coordinate.topology(),
                }
            })
            .collect();
        for item in &items {
            let source = sources
                .iter()
                .find(|source| source.id == item.axis_id)
                .unwrap();
            if source.validate_span(item.interval).is_err() {
                return Err(ReviewUnavailable {
                    kind: UnavailableKind::InvalidInterval,
                    view_index: None,
                    message: "Item interval lies outside its actual selected axis.".into(),
                });
            }
            if item.body_start >= item.body_end || item.body_end > item.interval.length {
                return Err(ReviewUnavailable {
                    kind: UnavailableKind::InvalidBody,
                    view_index: None,
                    message: "Body boundaries lie outside the oriented selected interval.".into(),
                });
            }
        }
        let input = Input {
            phase_id: declaration.phase_id.clone(),
            axes: views
                .into_iter()
                .map(|(id, sequence, topology)| Axis {
                    id,
                    sequence: sequence.clone(),
                    topology,
                })
                .collect(),
            items,
            contexts,
        };
        input.validate(limits).map_err(|error| match error {
            collagene_assembly_standards::Error::Limit(_) => ReviewUnavailable {
                kind: UnavailableKind::ResourceLimit,
                view_index: None,
                message: "Aggregate selected item geometry exceeds the admitted phase allowance."
                    .into(),
            },
            _ => ReviewUnavailable {
                kind: UnavailableKind::InvalidInterval,
                view_index: None,
                message:
                    "Declared intervals, bodies or contexts are outside the admitted actual axes."
                        .into(),
            },
        })?;
        Ok((input, coordinates, sources))
    }
}
