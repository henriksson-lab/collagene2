use crate::primers::pcr::pcr_overlay::Overlay;
use crate::primers::pcr::pcr_overlay_draw;
use crate::restriction::restriction_map;
use crate::viewer::map::camera::View;
use crate::viewer::map::map_labels;
use crate::viewer::map::map_labels::LabelStats;
use crate::viewer::sequence::annotation_geometry;
use crate::viewer::sequence::annotation_geometry::PreparedGeometry;
use collagene_model::{Feature, Molecule, Topology};
use js_sys::Float32Array;
use std::{
    cell::RefCell,
    collections::BTreeSet,
    f64::consts::{PI, TAU},
    rc::Rc,
    sync::Arc,
};
use wasm_bindgen::{JsCast, closure::Closure};
use web_sys::{
    CanvasRenderingContext2d as Ctx, HtmlCanvasElement, WebGl2RenderingContext as Gl, WebGlProgram,
    WebGlShader,
};

pub fn color(feature: &Feature) -> [f32; 4] {
    if let Some([r, g, b]) = collagene_core::sequence::annotations::batch::feature_rgb(feature) {
        return [r as f32 / 255., g as f32 / 255., b as f32 / 255., 1.];
    }
    match feature.kind.as_str() {
        "CDS" => [0.17, 0.53, 0.46, 1.0],
        "promoter" => [0.84, 0.57, 0.23, 1.0],
        "rep_origin" => [0.40, 0.42, 0.70, 1.0],
        "primer_bind" => [0.31, 0.55, 0.75, 1.0],
        "terminator" => [0.76, 0.39, 0.43, 1.0],
        _ => [0.48, 0.64, 0.59, 1.0],
    }
}
pub(crate) fn color_for_strand(feature: &Feature, reverse: bool) -> [f32; 4] {
    collagene_core::sequence::annotations::batch::feature_rgb_for_strand(feature, reverse)
        .map(|[r, g, b]| [r as f32 / 255., g as f32 / 255., b as f32 / 255., 1.])
        .unwrap_or_else(|| color(feature))
}
pub fn css_color_for_strand(feature: &Feature, reverse: bool) -> String {
    rgba_css(color_for_strand(feature, reverse))
}
pub fn css_color(feature: &Feature) -> String {
    rgba_css(color(feature))
}
fn rgba_css(c: [f32; 4]) -> String {
    format!(
        "rgb({},{},{})",
        (c[0] * 255.).round() as u8,
        (c[1] * 255.).round() as u8,
        (c[2] * 255.).round() as u8
    )
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MapHit {
    pub feature_index: Option<usize>,
    pub restriction_index: Option<usize>,
    pub span: (usize, usize),
    /// All selected reference parts; span remains the first/nearest part.
    pub spans: Vec<(usize, usize)>,
}

#[derive(Clone)]
pub struct MapRenderer(Rc<RefCell<State>>);
/// Read-only export pin. It does not change camera, cached geometry or selection.
pub struct ExportView {
    pub source_revision: String,
    pub interaction_context: String,
    pub rotation_radians: f64,
    pub zoom: f64,
    pub selected_feature: Option<usize>,
    pub hidden_features: Vec<usize>,
    pub highlighted_spans: Vec<(usize, usize)>,
    pub restriction_sites:
        Arc<Vec<collagene_core::cloning::restriction::inspection::InspectionSite>>,
    pub selected_site: Option<usize>,
    pub overlay_context: Option<String>,
}

pub struct ResizeListener {
    observer: web_sys::ResizeObserver,
    _callback: Closure<dyn FnMut(js_sys::Array, web_sys::ResizeObserver)>,
    active: Rc<std::cell::Cell<bool>>,
}
impl ResizeListener {
    pub fn new(element: &web_sys::Element, callback: impl Fn() + 'static) -> Result<Self, String> {
        let active = Rc::new(std::cell::Cell::new(true));
        let active_for_callback = active.clone();
        let observed = element.clone();
        let previous = std::cell::Cell::new(None::<(i32, i32, u64, u64)>);
        let action = Rc::new(callback);
        let callback =
            Closure::<dyn FnMut(js_sys::Array, web_sys::ResizeObserver)>::new(move |_, _| {
                if !active_for_callback.get() {
                    return;
                }
                // Scrollbars can change the usable viewport while its border
                // rectangle stays fixed. Match the dimensions the canvas uses.
                let rect = observed.get_bounding_client_rect();
                let size = (
                    observed.client_width(),
                    observed.client_height(),
                    rect.width().to_bits(),
                    rect.height().to_bits(),
                );
                if previous.get() == Some(size) {
                    return;
                }
                previous.set(Some(size));
                // Never resize a canvas during the ResizeObserver delivery itself.
                let action = action.clone();
                let active = active_for_callback.clone();
                let frame = Closure::once_into_js(move || {
                    if active.get() {
                        action();
                    }
                });
                if let Some(window) = web_sys::window() {
                    let _ = window.request_animation_frame(frame.unchecked_ref());
                }
            });
        let observer = web_sys::ResizeObserver::new(callback.as_ref().unchecked_ref())
            .map_err(|_| "Cannot observe canvas size")?;
        observer.observe(element);
        Ok(Self {
            observer,
            _callback: callback,
            active,
        })
    }
}
impl Drop for ResizeListener {
    fn drop(&mut self) {
        self.active.set(false);
        self.observer.disconnect();
    }
}
#[derive(Clone, Copy)]
struct MapDrag {
    last_angle: f64,
    initial_x: f64,
    initial_y: f64,
    moved: bool,
    start_base: usize,
    end_base: usize,
    start_position: f64,
    sweep: f64,
}

/// A drag selects inclusive base cells, not just the final shortest arc. Keeping
/// a fractional source start distinguishes a near-full turn from a tiny move
/// within the same base, including one-base and origin-crossing references.
fn circular_selection(n: usize, start_position: f64, sweep: f64) -> Vec<(usize, usize)> {
    if n == 0 || !start_position.is_finite() || !sweep.is_finite() {
        return vec![];
    }
    let start = start_position.floor() as i64;
    let end = (start_position + sweep / TAU * n as f64).floor() as i64;
    if sweep.abs() >= TAU || start.abs_diff(end).saturating_add(1) >= n as u64 {
        return vec![(0, n)];
    }
    let first = start.rem_euclid(n as i64) as usize;
    let last = end.rem_euclid(n as i64) as usize;
    if sweep >= 0. {
        if first <= last {
            vec![(first, last + 1)]
        } else {
            vec![(first, n), (0, last + 1)]
        }
    } else if last <= first {
        vec![(last, first + 1)]
    } else {
        vec![(0, first + 1), (last, n)]
    }
}
fn shortest_angle(from: f64, to: f64) -> f64 {
    let raw = to - from;
    let delta = (raw + PI).rem_euclid(TAU) - PI;
    if delta == -PI && raw > 0. { PI } else { delta }
}
struct State {
    canvas: HtmlCanvasElement,
    overlay: HtmlCanvasElement,
    gl: Gl,
    program: WebGlProgram,
    buffer: web_sys::WebGlBuffer,
    vertices: i32,
    molecule: Molecule,
    revision: String,
    interaction_context: String,
    geometry: PreparedGeometry,
    primer_annotations: crate::viewer::primer_annotations::Cache,
    feature_lanes: Vec<usize>,
    lane_overflow: usize,
    hidden_features: BTreeSet<usize>,
    selection_spans: Vec<(usize, usize)>,
    geometry_valid: bool,
    terminals: Vec<Option<(usize, usize, bool)>>,
    annotation_total: usize,
    annotation_source_total: usize,
    labels: Option<map_labels::Cache>,
    label_hits: Vec<map_labels::Hit>,
    restriction_sites: Arc<Vec<collagene_core::cloning::restriction::inspection::InspectionSite>>,
    restriction_cache: Option<restriction_map::Cache>,
    restriction_hits: Vec<restriction_map::Hit>,
    selected_restriction: Option<usize>,
    hovered_restriction: Option<usize>,
    on_restriction_hover: Option<Rc<dyn Fn(Option<usize>)>>,
    pcr_overlay: Option<Arc<Overlay>>,
    pcr_hits: Vec<pcr_overlay_draw::Hit>,
    label_stats: Option<LabelStats>,
    on_labels: Rc<dyn Fn(LabelStats)>,
    overlay_ctx: Ctx,
    selected_feature: Option<usize>,
    rendered_geometry_count: usize,
    geometry_limited: bool,
    display_title: String,
    display_subtitle: String,
    hit_dataset: String,
    rotation: f64,
    zoom: f64,
    drag: Option<MapDrag>,
    selection_mode: bool,
    range_preview: Vec<(usize, usize)>,
    queued: bool,
    _resize: Option<ResizeListener>,
}

impl State {
    fn reference_position(
        &self,
        x: f64,
        y: f64,
        width: f64,
        height: f64,
        clamp_linear: bool,
    ) -> Option<usize> {
        let n = self.molecule.sequence.len();
        if n == 0 || width <= 0. || height <= 0. {
            return None;
        }
        let view = View {
            width,
            height,
            rotation: self.rotation,
            zoom: self.zoom,
            topology: self.molecule.topology,
        };
        let (cx, cy) = view.center();
        let normalized = if self.molecule.topology == Topology::Circular {
            ((y - cy).atan2(x - cx) - self.rotation + PI / 2.).rem_euclid(TAU) / TAU
        } else {
            let radius = (View {
                width,
                height,
                rotation: self.rotation,
                zoom: self.zoom,
                topology: self.molecule.topology,
            })
            .radius();
            if radius <= 0. {
                return None;
            }
            let p = ((x - width / 2.) / radius + 0.8) / 1.6;
            if !clamp_linear && !(0.0..=1.0).contains(&p) {
                return None;
            }
            p.clamp(0., 1.)
        };
        Some(((normalized * n as f64).floor() as usize).min(n - 1))
    }

    fn advance_gesture(&mut self, x: f64, y: f64) {
        let Some(mut drag) = self.drag.take() else {
            return;
        };
        let rect = self.canvas.get_bounding_client_rect();
        if !x.is_finite()
            || !y.is_finite()
            || rect.width() <= 0.
            || rect.height() <= 0.
            || self.molecule.sequence.is_empty()
        {
            self.range_preview.clear();
            return;
        }
        let local_x = x - rect.left();
        let local_y = y - rect.top();
        let (cx, cy) = View {
            width: rect.width(),
            height: rect.height(),
            rotation: self.rotation,
            zoom: self.zoom,
            topology: self.molecule.topology,
        }
        .center();
        let angle = (local_y - cy).atan2(local_x - cx);
        let delta = shortest_angle(drag.last_angle, angle);
        drag.last_angle = angle;
        drag.moved |= (x - drag.initial_x).hypot(y - drag.initial_y) > 4.;
        if self.selection_mode {
            drag.sweep = (drag.sweep + delta).clamp(-4. * TAU, 4. * TAU);
            if let Some(base) =
                self.reference_position(local_x, local_y, rect.width(), rect.height(), true)
            {
                drag.end_base = base;
            }
            if drag.moved {
                self.range_preview = if self.molecule.topology == Topology::Circular {
                    circular_selection(
                        self.molecule.sequence.len(),
                        drag.start_position,
                        drag.sweep,
                    )
                } else {
                    vec![(
                        drag.start_base.min(drag.end_base),
                        drag.start_base.max(drag.end_base) + 1,
                    )]
                };
            }
        } else if drag.moved && self.molecule.topology == Topology::Circular {
            self.rotation = (self.rotation + delta).rem_euclid(TAU);
        }
        self.drag = Some(drag);
    }

    fn feature_spans(&self, index: usize, nearest: (usize, usize)) -> Vec<(usize, usize)> {
        let Some(located) = self
            .geometry
            .located
            .iter()
            .find(|located| located.index == index)
        else {
            return vec![nearest];
        };
        let mut spans = located
            .spans
            .iter()
            .map(|&(a, b, _)| (a, b))
            .collect::<Vec<_>>();
        if let Some(first) = spans.iter().position(|span| *span == nearest) {
            spans.rotate_left(first);
        }
        if spans.is_empty() {
            spans.push(nearest);
        }
        spans
    }

    fn nearest_span(&self, index: usize, pos: usize) -> Option<(usize, usize)> {
        let located = self.geometry.located.get(
            self.geometry
                .located
                .binary_search_by_key(&index, |f| f.index)
                .ok()?,
        )?;
        let n = self.molecule.sequence.len();
        located
            .spans
            .iter()
            .min_by_key(|&&(a, b, _)| {
                if pos >= a && pos < b {
                    return 0;
                }
                let direct = if pos < a { a - pos } else { pos - (b - 1) };
                if self.molecule.topology == Topology::Circular {
                    direct.min((pos + n - a) % n).min((b - 1 + n - pos) % n)
                } else {
                    direct
                }
            })
            .map(|&(a, b, _)| (a, b))
    }

    fn draw(&mut self) -> Option<LabelStats> {
        let rect = self.canvas.get_bounding_client_rect();
        let w = rect.width().max(0.);
        let h = rect.height().max(0.);
        if w <= 0. || h <= 0. || self.molecule.sequence.is_empty() {
            self.drag = None;
            self.range_preview.clear();
        }
        let view = View {
            width: w,
            height: h,
            rotation: self.rotation,
            zoom: self.zoom,
            topology: self.molecule.topology,
        };
        let radius = view.radius();
        let (cx, cy) = view.center();
        let dpr = web_sys::window()
            .map(|w| w.device_pixel_ratio())
            .filter(|v| v.is_finite() && *v > 0.)
            .unwrap_or(1.)
            .min(2.);
        let pw = (w * dpr).ceil().max(1.) as u32;
        let ph = (h * dpr).ceil().max(1.) as u32;
        if self.canvas.width() != pw || self.canvas.height() != ph {
            self.canvas.set_width(pw);
            self.canvas.set_height(ph);
        }
        if self.overlay.width() != pw || self.overlay.height() != ph {
            self.overlay.set_width(pw);
            self.overlay.set_height(ph);
        }
        let gl = &self.gl;
        gl.viewport(0, 0, pw as i32, ph as i32);
        gl.clear_color(0.985, 0.990, 0.987, 1.);
        gl.clear(Gl::COLOR_BUFFER_BIT);
        gl.use_program(Some(&self.program));
        gl.bind_buffer(Gl::ARRAY_BUFFER, Some(&self.buffer));
        let pos = gl.get_attrib_location(&self.program, "a_pos") as u32;
        let color = gl.get_attrib_location(&self.program, "a_color") as u32;
        gl.enable_vertex_attrib_array(pos);
        gl.vertex_attrib_pointer_with_i32(pos, 2, Gl::FLOAT, false, 24, 0);
        gl.enable_vertex_attrib_array(color);
        gl.vertex_attrib_pointer_with_i32(color, 4, Gl::FLOAT, false, 24, 8);
        gl.uniform2f(
            gl.get_uniform_location(&self.program, "u_aspect").as_ref(),
            if w > 0. { (radius * 2. / w) as f32 } else { 0. },
            if h > 0. { (radius * 2. / h) as f32 } else { 0. },
        );
        gl.uniform1f(
            gl.get_uniform_location(&self.program, "u_rotation")
                .as_ref(),
            if self.molecule.topology == Topology::Circular {
                self.rotation as f32
            } else {
                0.
            },
        );
        gl.uniform1f(
            gl.get_uniform_location(&self.program, "u_zoom").as_ref(),
            1.,
        );
        gl.uniform2f(
            gl.get_uniform_location(&self.program, "u_offset").as_ref(),
            0.,
            if h > 0. {
                (1. - 2. * cy / h) as f32
            } else {
                0.
            },
        );
        gl.draw_arrays(Gl::TRIANGLES, 0, self.vertices);
        let ctx = &self.overlay_ctx;
        let _ = ctx.set_transform(
            if w > 0. { pw as f64 / w } else { 1. },
            0.,
            0.,
            if h > 0. { ph as f64 / h } else { 1. },
            0.,
            0.,
        );
        ctx.clear_rect(0., 0., w, h);
        let _ = self.canvas.set_attribute(
            "data-map-selection-mode",
            if self.selection_mode {
                "select"
            } else {
                "rotate"
            },
        );
        let _ = self.canvas.set_attribute(
            "data-range-preview",
            &serde_json::to_string(&self.range_preview).unwrap_or_else(|_| "[]".into()),
        );
        if w > 0. && h > 0. {
            if self.molecule.topology == Topology::Circular {
                draw_selection_sectors(
                    ctx,
                    &self.selection_spans,
                    self.molecule.sequence.len(),
                    view,
                    radius,
                    "rgba(25,128,104,0.14)",
                );
                draw_selection_sectors(
                    ctx,
                    &self.range_preview,
                    self.molecule.sequence.len(),
                    view,
                    radius,
                    "rgba(25,128,104,0.20)",
                );
            } else if !self.range_preview.is_empty() {
                ctx.save();
                ctx.set_fill_style_str("rgba(25,128,104,0.25)");
                let n = self.molecule.sequence.len();
                if n > 0 {
                    for &(a, b) in &self.range_preview {
                        if a < b && b <= n {
                            let x = cx + (a as f64 / n as f64 * 1.6 - 0.8) * radius;
                            ctx.fill_rect(
                                x,
                                cy - 9.,
                                (b - a) as f64 / n as f64 * 1.6 * radius,
                                18.,
                            );
                        }
                    }
                }
                ctx.restore();
            }
            draw_selected_feature_outline(self, view, radius);
        }
        if w > 0. && h > 0. {
            ctx.set_text_align("center");
            ctx.set_font("600 19px system-ui");
            ctx.set_fill_style_str("#254b44");
            let linear = self.molecule.topology == Topology::Linear;
            let _ = ctx.fill_text(
                &self.display_title,
                cx,
                if linear { h - 42. } else { cy - 6. },
            );
            ctx.set_font("14px system-ui");
            ctx.set_fill_style_str("#72817c");
            let _ = ctx.fill_text(
                &self.display_subtitle,
                cx,
                if linear { h - 18. } else { cy + 20. },
            );
            ctx.set_font("12px system-ui");
            ctx.set_fill_style_str("#87938e");
            let n = self.molecule.sequence.len();
            if n > 0 {
                if linear {
                    for i in 0..=4 {
                        let x = cx + (i as f64 / 4. * 1.6 - 0.8) * radius;
                        let _ = ctx.fill_text(&(i * n / 4).max(1).to_string(), x, cy - 8.);
                    }
                } else {
                    for i in 0..8 {
                        let a = i as f64 / 8. * TAU - PI / 2. + self.rotation;
                        let _ = ctx.fill_text(
                            &(i * n / 8 + 1).to_string(),
                            cx + a.cos() * radius * 0.56,
                            cy + a.sin() * radius * 0.56 + 4.,
                        );
                    }
                }
            }
        }
        for (ordinal, feature) in self.geometry.located.iter().enumerate() {
            self.primer_annotations.draw_map(
                ctx,
                feature.index,
                self.feature_lanes[ordinal],
                view,
                self.molecule.sequence.len(),
                feature
                    .spans
                    .first()
                    .map(|(start, _, _)| *start)
                    .unwrap_or(0),
            );
        }
        self.pcr_hits = self
            .pcr_overlay
            .as_ref()
            .map(|overlay| pcr_overlay_draw::map(ctx, overlay, view, self.molecule.sequence.len()))
            .unwrap_or_default();
        let restrictions = self
            .restriction_cache
            .as_mut()
            .map(|cache| cache.draw(ctx, view, self.selected_restriction));
        let (total, markers, labels, limited) = if let Some(frame) = restrictions {
            self.restriction_hits = frame.hits;
            (frame.total, frame.markers, frame.labels, frame.limited)
        } else {
            self.restriction_hits.clear();
            (0, 0, 0, false)
        };
        for (key, value) in [
            ("total", total),
            ("displayed", markers),
            ("omitted", total.saturating_sub(markers)),
            ("labels-displayed", labels),
            ("labels-omitted", total.saturating_sub(labels)),
        ] {
            let value = value.to_string();
            let name = format!("data-restriction-{key}");
            if self.canvas.get_attribute(&name).as_deref() != Some(value.as_str()) {
                let _ = self.canvas.set_attribute(&name, &value);
            }
        }
        let value = if limited { "true" } else { "false" };
        if self
            .canvas
            .get_attribute("data-restriction-limited")
            .as_deref()
            != Some(value)
        {
            let _ = self.canvas.set_attribute("data-restriction-limited", value);
        }
        let dataset=serde_json::to_string(&self.restriction_hits.iter().filter(|hit|hit.label).map(|hit|serde_json::json!({
            "index":hit.index,"x":hit.rect.x,"y":hit.rect.y,"width":hit.rect.width,"height":hit.rect.height,
        })).collect::<Vec<_>>()).unwrap_or_else(|_|"[]".into());
        if self
            .canvas
            .get_attribute("data-restriction-hits")
            .as_deref()
            != Some(dataset.as_str())
        {
            let _ = self.canvas.set_attribute("data-restriction-hits", &dataset);
        }
        let _ = self
            .canvas
            .set_attribute("data-restriction-source", &self.revision);
        let frame = self.labels.as_mut().map(|cache| {
            cache.draw(
                ctx,
                &view,
                self.selected_feature,
                self.rendered_geometry_count,
            )
        });
        let (hits, mut stats) = if let Some(frame) = frame {
            (frame.hits, frame.stats)
        } else {
            (
                Vec::new(),
                LabelStats {
                    total: self.annotation_total,
                    omitted: self.annotation_total,
                    limited: true,
                    ..LabelStats::default()
                },
            )
        };
        stats.limited |= self.geometry_limited;
        let hits_changed = self.label_hits.len() != hits.len()
            || self
                .label_hits
                .iter()
                .zip(&hits)
                .any(|(a, b)| a.feature_index != b.feature_index || a.rect != b.rect);
        self.label_hits = hits;
        // Numeric QA hit rectangles are bounded by the 128-label display budget.
        // Serialize only when displayed rectangles/identities actually changed.
        if hits_changed || self.hit_dataset.is_empty() {
            let dataset = serde_json::to_string(&self.label_hits.iter().map(|hit|serde_json::json!({
                "index":hit.feature_index,"x":hit.rect.x,"y":hit.rect.y,"width":hit.rect.width,"height":hit.rect.height,
            })).collect::<Vec<_>>()).unwrap_or_else(|_|"[]".into());
            let _ = self.canvas.set_attribute("data-label-hits", &dataset);
            self.hit_dataset = dataset;
        }
        // Publish the source binding only after the matching frame/hits are ready.
        // A new source with zero labels must replace the previous source'self hit data.
        if self.canvas.get_attribute("data-label-source").as_deref() != Some(self.revision.as_str())
        {
            let _ = self
                .canvas
                .set_attribute("data-label-source", &self.revision);
        }
        if self.label_stats.as_ref() != Some(&stats) {
            for (key, value) in [
                ("total", stats.total),
                ("displayed", stats.displayed),
                ("omitted", stats.omitted),
                ("abbreviated", stats.abbreviated),
                ("unplaced", stats.unplaced),
            ] {
                let _ = self
                    .canvas
                    .set_attribute(&format!("data-label-{key}"), &value.to_string());
            }
            let _ = self.canvas.set_attribute(
                "data-label-limited",
                if stats.limited { "true" } else { "false" },
            );
            self.label_stats = Some(stats.clone());
            Some(stats)
        } else {
            None
        }
    }
}

pub(crate) fn shader(gl: &Gl, kind: u32, source: &str) -> Result<WebGlShader, String> {
    let shader = gl.create_shader(kind).ok_or("Cannot create shader")?;
    gl.shader_source(&shader, source);
    gl.compile_shader(&shader);
    if gl
        .get_shader_parameter(&shader, Gl::COMPILE_STATUS)
        .as_bool()
        == Some(true)
    {
        Ok(shader)
    } else {
        let error = gl.get_shader_info_log(&shader).unwrap_or_default();
        gl.delete_shader(Some(&shader));
        Err(error)
    }
}
fn arc_segments(start: f64, end: f64) -> usize {
    (((end - start).abs() * 32.).ceil() as usize).clamp(1, 128)
}
fn arc(out: &mut Vec<f32>, start: f64, end: f64, inner: f64, outer: f64, color: [f32; 4]) {
    let segments = arc_segments(start, end);
    let mut vertex = |angle: f64, radius: f64| {
        out.extend_from_slice(&[
            (angle.cos() * radius) as f32,
            (-angle.sin() * radius) as f32,
            color[0],
            color[1],
            color[2],
            color[3],
        ]);
    };
    for i in 0..segments {
        let a = start + (end - start) * i as f64 / segments as f64;
        let b = start + (end - start) * (i + 1) as f64 / segments as f64;
        vertex(a, inner);
        vertex(a, outer);
        vertex(b, outer);
        vertex(a, inner);
        vertex(b, outer);
        vertex(b, inner);
    }
}

fn quad(out: &mut Vec<f32>, a: f64, b: f64, c: f64, d: f64, color: [f32; 4]) {
    for (x, y) in [(a, c), (a, d), (b, d), (a, c), (b, d), (b, c)] {
        out.extend_from_slice(&[x as f32, y as f32, color[0], color[1], color[2], color[3]]);
    }
}

impl MapRenderer {
    pub fn export_view(&self) -> Result<ExportView, String> {
        let state = self.0.borrow();
        if state.drag.is_some() {
            return Err("Finish the map gesture before preparing an export.".into());
        }
        Ok(ExportView {
            source_revision: state.revision.clone(),
            interaction_context: state.interaction_context.clone(),
            rotation_radians: state.rotation,
            zoom: state.zoom,
            selected_feature: state.selected_feature,
            hidden_features: state.hidden_features.iter().copied().collect(),
            highlighted_spans: state.selection_spans.clone(),
            restriction_sites: state.restriction_sites.clone(),
            selected_site: state.hovered_restriction.or(state.selected_restriction),
            // Overlay is immutable and bounded by its installation preflight.
            // This runtime-only presentation pin is not scientific evidence.
            overlay_context: state.pcr_overlay.as_ref().map(|overlay| {
                blake3::hash(format!("{overlay:?}").as_bytes())
                    .to_hex()
                    .to_string()
            }),
        })
    }
    pub fn new(
        canvas: HtmlCanvasElement,
        overlay: HtmlCanvasElement,
        molecule: Molecule,
        on_labels: Rc<dyn Fn(LabelStats)>,
    ) -> Result<Self, String> {
        let overlay_ctx = overlay
            .get_context("2d")
            .map_err(|_| "Cannot access map label canvas")?
            .ok_or("Map label canvas is unavailable")?
            .dyn_into::<Ctx>()
            .map_err(|_| "Invalid map label context")?;
        let prepared = visible_geometry(&molecule, &BTreeSet::new());
        let geometry_valid = prepared.is_ok();
        let (geometry, feature_lanes, lane_overflow) = prepared.unwrap_or_default();
        let terminals = prepare_terminals(&molecule, &geometry);
        let annotation_total = molecule.features.len();
        let primer_annotations = crate::viewer::primer_annotations::Cache::prepare(&molecule);
        // A failed borrowed geometry guard must not be followed by a rich-model hash.
        let revision = if geometry_valid {
            molecule.revision()
        } else {
            String::new()
        };
        let labels = geometry_valid.then(|| {
            map_labels::Cache::prepare(
                &molecule,
                &geometry,
                &feature_lanes,
                lane_overflow,
                &overlay_ctx,
            )
        });
        let display_title = molecule.name.chars().take(28).collect();
        let display_subtitle = subtitle(&molecule);
        let gl: Gl = canvas
            .get_context("webgl2")
            .map_err(|_| "Cannot access WebGL2")?
            .ok_or("WebGL2 is unavailable; sequence editing remains available")?
            .dyn_into()
            .map_err(|_| "Invalid WebGL2 context")?;
        let vertex = shader(
            &gl,
            Gl::VERTEX_SHADER,
            "#version 300 es\nin vec2 a_pos;in vec4 a_color;uniform vec2 u_aspect;uniform float u_rotation;uniform float u_zoom;uniform vec2 u_offset;out vec4 v_color;void main(){float c=cos(u_rotation),s=sin(u_rotation);vec2 p=vec2(a_pos.x*c+a_pos.y*s,a_pos.y*c-a_pos.x*s);gl_Position=vec4(p*u_aspect*u_zoom+u_offset,0.,1.);v_color=a_color;}",
        )?;
        let fragment = shader(
            &gl,
            Gl::FRAGMENT_SHADER,
            "#version 300 es\nprecision mediump float;in vec4 v_color;out vec4 out_color;void main(){out_color=v_color;}",
        )?;
        let program = gl.create_program().ok_or("Cannot create WebGL program")?;
        gl.attach_shader(&program, &vertex);
        gl.attach_shader(&program, &fragment);
        gl.link_program(&program);
        gl.delete_shader(Some(&vertex));
        gl.delete_shader(Some(&fragment));
        if gl
            .get_program_parameter(&program, Gl::LINK_STATUS)
            .as_bool()
            != Some(true)
        {
            return Err(gl.get_program_info_log(&program).unwrap_or_default());
        }
        let buffer = gl.create_buffer().ok_or("Cannot create GPU buffer")?;
        let renderer = Self(Rc::new(RefCell::new(State {
            canvas,
            overlay,
            gl,
            program,
            buffer,
            vertices: 0,
            revision,
            interaction_context: String::new(),
            molecule,
            geometry,
            primer_annotations,
            feature_lanes,
            lane_overflow,
            hidden_features: BTreeSet::new(),
            selection_spans: Vec::new(),
            geometry_valid,
            terminals,
            annotation_total,
            annotation_source_total: annotation_total,
            labels,
            label_hits: Vec::new(),
            restriction_sites: Arc::new(Vec::new()),
            restriction_cache: None,
            restriction_hits: Vec::new(),
            selected_restriction: None,
            hovered_restriction: None,
            on_restriction_hover: None,
            pcr_overlay: None,
            pcr_hits: Vec::new(),
            label_stats: None,
            on_labels,
            overlay_ctx,
            selected_feature: None,
            rendered_geometry_count: 0,
            geometry_limited: !geometry_valid,
            display_title,
            display_subtitle,
            hit_dataset: String::new(),
            rotation: 0.,
            zoom: 1.,
            drag: None,
            selection_mode: false,
            range_preview: Vec::new(),
            queued: false,
            _resize: None,
        })));
        let weak = Rc::downgrade(&renderer.0);
        let resize = ResizeListener::new(renderer.0.borrow().canvas.unchecked_ref(), move || {
            if let Some(state) = weak.upgrade() {
                MapRenderer(state).queue_draw();
            }
        })?;
        renderer.0.borrow_mut()._resize = Some(resize);
        renderer.update(&[]);
        Ok(renderer)
    }
    pub fn set_document_spans(
        &self,
        molecule: &Molecule,
        revision: &str,
        selection: &[(usize, usize)],
        selected_feature: Option<usize>,
    ) {
        {
            let mut state = self.0.borrow_mut();
            if state.revision != revision {
                // A gesture started on another source cannot select this document.
                state.drag = None;
                state.range_preview.clear();
                state.pcr_overlay = None;
                state.pcr_hits.clear();
                let prepared = visible_geometry(molecule, &state.hidden_features);
                state.geometry_valid = prepared.is_ok();
                let (geometry, lanes, overflow) = prepared.unwrap_or_default();
                state.geometry = geometry;
                state.feature_lanes = lanes;
                state.lane_overflow = overflow;
                state.terminals = prepare_terminals(molecule, &state.geometry);
                state.primer_annotations =
                    crate::viewer::primer_annotations::Cache::prepare(molecule);
                state.annotation_source_total = molecule.features.len();
                state.annotation_total = molecule
                    .features
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| !state.hidden_features.contains(i))
                    .count();
                // Reject the annotation cache without recursively cloning an invalid tree.
                // This private fallback retains only reference symbols for baseline display.
                state.molecule = if state.geometry_valid {
                    molecule.clone()
                } else {
                    Molecule {
                        name: molecule.name.chars().take(28).collect(),
                        sequence: molecule.sequence.clone(),
                        topology: molecule.topology,
                        features: vec![],
                        metadata: Default::default(),
                        original_genbank: None,
                    }
                };
                state.revision = revision.into();
                state.labels = state.geometry_valid.then(|| {
                    map_labels::Cache::prepare(
                        molecule,
                        &state.geometry,
                        &state.feature_lanes,
                        state.lane_overflow,
                        &state.overlay_ctx,
                    )
                });
                state.label_hits.clear();
                state.restriction_sites = Arc::new(Vec::new());
                state.restriction_cache = None;
                state.restriction_hits.clear();
                state.selected_restriction = None;
                let _ = state.canvas.remove_attribute("data-restriction-source");
                let _ = state.canvas.set_attribute("data-restriction-hits", "[]");
                state.hit_dataset.clear();
                let _ = state.canvas.remove_attribute("data-label-source");
                let _ = state.canvas.remove_attribute("title");
                state.display_title = molecule.name.chars().take(28).collect();
                state.display_subtitle = subtitle(molecule);
            }
            state.selected_feature = selected_feature;
        }
        self.update(selection);
    }

    /// Change display preferences without changing source identity, camera,
    /// selection or an active gesture. Original feature IDs remain intact.
    pub fn set_hidden_features(&self, hidden: &BTreeSet<usize>) {
        let selection = {
            let mut state = self.0.borrow_mut();
            if state.hidden_features == *hidden {
                return;
            }
            state.hidden_features = hidden.clone();
            state.annotation_total = state
                .annotation_source_total
                .saturating_sub(hidden.range(..state.annotation_source_total).count());
            let prepared = visible_geometry(&state.molecule, hidden);
            // A source previously rejected by the borrowed geometry guard is
            // represented only by a baseline fallback, never recover its status
            // by validating that stripped fallback as if it were the source.
            if state.geometry_valid {
                state.geometry_valid = prepared.is_ok();
                let (geometry, lanes, overflow) = prepared.unwrap_or_default();
                state.geometry = geometry;
                state.feature_lanes = lanes;
                state.lane_overflow = overflow;
                state.terminals = prepare_terminals(&state.molecule, &state.geometry);
                state.labels = state.geometry_valid.then(|| {
                    map_labels::Cache::prepare(
                        &state.molecule,
                        &state.geometry,
                        &state.feature_lanes,
                        state.lane_overflow,
                        &state.overlay_ctx,
                    )
                });
            }
            state.label_hits.clear();
            state.hit_dataset.clear();
            let _ = state.canvas.set_attribute("data-label-hits", "[]");
            let _ = state.canvas.remove_attribute("title");
            state.selection_spans.clone()
        };
        self.update(&selection);
    }

    /// Gestures belong to a document event, including equal-content documents.
    pub fn set_interaction_context(&self, context: &str) {
        let mut state = self.0.borrow_mut();
        if state.interaction_context != context {
            state.drag = None;
            state.range_preview.clear();
            state.interaction_context = context.into();
            state.pcr_overlay = None;
            state.pcr_hits.clear();
            drop(state);
            self.queue_draw();
        }
    }

    /// False preserves circular rotation; true turns a drag into a reference range.
    pub fn set_selection_mode(&self, selected: bool) {
        let mut state = self.0.borrow_mut();
        if state.selection_mode == selected {
            return;
        }
        state.selection_mode = selected;
        state.drag = None;
        state.range_preview.clear();
        drop(state);
        self.queue_draw();
    }

    pub fn pointer_cancel(&self) {
        let mut state = self.0.borrow_mut();
        let changed = state.drag.take().is_some() || !state.range_preview.is_empty();
        state.range_preview.clear();
        drop(state);
        self.emit_restriction_hover(None);
        if changed {
            self.queue_draw();
        }
    }

    /// Bind only a freshly inspected report for this source revision. The host
    /// also clears on document/event identity changes, including equal DNA.
    pub fn set_restriction_hover_callback(&self, callback: Rc<dyn Fn(Option<usize>)>) {
        self.0.borrow_mut().on_restriction_hover = Some(callback);
    }
    fn emit_restriction_hover(&self, index: Option<usize>) {
        let callback = {
            let mut state = self.0.borrow_mut();
            if state.hovered_restriction == index {
                return;
            }
            state.hovered_restriction = index;
            state.on_restriction_hover.clone()
        };
        if let Some(callback) = callback {
            callback(index);
        }
    }
    pub fn set_restriction_sites(
        &self,
        revision: &str,
        sites: Arc<Vec<collagene_core::cloning::restriction::inspection::InspectionSite>>,
        selected: Option<usize>,
    ) -> bool {
        let mut state = self.0.borrow_mut();
        if revision != state.revision {
            return false;
        }
        let changed = !Arc::ptr_eq(&state.restriction_sites, &sites);
        if !changed && state.selected_restriction == selected {
            return true;
        }
        if changed {
            let cache = restriction_map::Cache::prepare(
                &sites,
                state.molecule.sequence.len(),
                state.molecule.topology == Topology::Circular,
                &state.overlay_ctx,
            );
            state.restriction_sites = sites;
            state.restriction_cache = Some(cache);
            state.restriction_hits.clear();
            let _ = state.canvas.remove_attribute("data-restriction-source");
            let _ = state.canvas.set_attribute("data-restriction-hits", "[]");
            let _ = state.canvas.remove_attribute("title");
        }
        state.selected_restriction = selected;
        drop(state);
        self.queue_draw();
        true
    }
    /// Install transient PCR evidence only for the exact displayed source event.
    /// Overlay changes never rebuild DNA/annotation geometry or reset gestures.
    pub fn set_pcr_overlay(&self, overlay: Option<Arc<Overlay>>) -> bool {
        let mut state = self.0.borrow_mut();
        let valid = overlay.as_ref().is_none_or(|overlay| {
            overlay.source.revision == state.revision
                && pcr_overlay_draw::context(overlay) == state.interaction_context
                && overlay.validate_for_length(state.molecule.sequence.len())
        });
        let overlay = if valid { overlay } else { None };
        if match (&state.pcr_overlay, &overlay) {
            (None, None) => true,
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            _ => false,
        } {
            return valid;
        }
        state.pcr_overlay = overlay;
        state.pcr_hits.clear();
        let _ = state.canvas.remove_attribute("title");
        drop(state);
        self.queue_draw();
        valid
    }

    pub fn zoom(&self, factor: f64) {
        if !factor.is_finite() || factor <= 0. {
            return;
        }
        let mut s = self.0.borrow_mut();
        s.drag = None;
        s.range_preview.clear();
        s.zoom = (s.zoom * factor).clamp(0.6, 2.5);
        drop(s);
        self.queue_draw();
    }
    pub fn reset(&self) {
        let mut s = self.0.borrow_mut();
        s.drag = None;
        s.range_preview.clear();
        s.rotation = 0.;
        s.zoom = 1.;
        drop(s);
        self.queue_draw();
    }
    /// Map the clicked point through the current camera to a reference boundary.
    pub fn reference_boundary(&self, x: f64, y: f64) -> Option<usize> {
        if !x.is_finite() || !y.is_finite() {
            return None;
        }
        let state = self.0.borrow();
        let rect = state.canvas.get_bounding_client_rect();
        state.reference_position(
            x - rect.left(),
            y - rect.top(),
            rect.width(),
            rect.height(),
            false,
        )
    }
    pub fn pointer_down(&self, x: f64, y: f64) {
        self.pointer_cancel();
        if !x.is_finite() || !y.is_finite() {
            return;
        }
        let mut s = self.0.borrow_mut();
        let rect = s.canvas.get_bounding_client_rect();
        if rect.width() <= 0. || rect.height() <= 0. || s.molecule.sequence.is_empty() {
            return;
        }
        let local_x = x - rect.left();
        let local_y = y - rect.top();
        let Some(base) = s.reference_position(local_x, local_y, rect.width(), rect.height(), true)
        else {
            return;
        };
        let (cx, cy) = View {
            width: rect.width(),
            height: rect.height(),
            rotation: s.rotation,
            zoom: s.zoom,
            topology: s.molecule.topology,
        }
        .center();
        let angle = (local_y - cy).atan2(local_x - cx);
        let start_position =
            (angle - s.rotation + PI / 2.).rem_euclid(TAU) / TAU * s.molecule.sequence.len() as f64;
        s.drag = Some(MapDrag {
            last_angle: angle,
            initial_x: x,
            initial_y: y,
            moved: false,
            start_base: base,
            end_base: base,
            start_position,
            sweep: 0.,
        });
    }
    pub fn pointer_move(&self, x: f64, y: f64) {
        if !x.is_finite() || !y.is_finite() {
            self.pointer_cancel();
            return;
        }
        let mut s = self.0.borrow_mut();
        let rect = s.canvas.get_bounding_client_rect();
        let hovered = if s.drag.is_none() {
            s.restriction_hits
                .iter()
                .rev()
                .find(|hit| hit.contains(x - rect.left(), y - rect.top()))
                .map(|hit| hit.index)
        } else {
            None
        };
        let hit = s.label_hits.iter().rev().find(|hit| {
            x - rect.left() >= hit.rect.x
                && x - rect.left() < hit.rect.right()
                && y - rect.top() >= hit.rect.y
                && y - rect.top() < hit.rect.bottom()
        });
        let title = hit
            .and_then(|hit| s.molecule.features.get(hit.feature_index))
            .map(Feature::label)
            .or_else(|| {
                s.restriction_hits
                    .iter()
                    .rev()
                    .find(|hit| hit.contains(x - rect.left(), y - rect.top()))
                    .and_then(|hit| s.restriction_cache.as_ref()?.tooltip(hit.index))
            })
            .or_else(|| {
                s.pcr_hits
                    .iter()
                    .rev()
                    .find(|hit| hit.contains(x - rect.left(), y - rect.top()))
                    .map(|hit| hit.label.as_str())
            });
        if let Some(title) = title {
            if s.canvas.get_attribute("title").as_deref() != Some(title) {
                let _ = s.canvas.set_attribute("title", title);
            }
        } else {
            let _ = s.canvas.remove_attribute("title");
        }
        let dragging = s.drag.is_some();
        if dragging {
            s.advance_gesture(x, y);
        }
        drop(s);
        self.emit_restriction_hover(hovered);
        if dragging {
            self.queue_draw();
        }
    }
    pub fn pointer_up(&self, x: f64, y: f64) -> Option<MapHit> {
        if !x.is_finite() || !y.is_finite() {
            self.pointer_cancel();
            return None;
        }
        let mut s = self.0.borrow_mut();
        // Include the release position even when no final move was dispatched.
        s.advance_gesture(x, y);
        let drag = s.drag.take()?;
        let spans = std::mem::take(&mut s.range_preview);
        if drag.moved {
            let selected = s.selection_mode;
            drop(s);
            self.queue_draw();
            return if selected {
                spans.first().copied().map(|span| MapHit {
                    feature_index: None,
                    restriction_index: None,
                    span,
                    spans,
                })
            } else {
                None
            };
        }
        if s.molecule.sequence.is_empty() {
            return None;
        }
        let rect = s.canvas.get_bounding_client_rect();
        if rect.width() <= 0. || rect.height() <= 0. {
            return None;
        }
        let local_x = x - rect.left();
        let local_y = y - rect.top();
        // Measured text boxes take precedence over the source-coordinate fallback.
        if let Some(hit) = s.label_hits.iter().rev().find(|hit| {
            local_x >= hit.rect.x
                && local_x < hit.rect.right()
                && local_y >= hit.rect.y
                && local_y < hit.rect.bottom()
        }) {
            let pos = s.reference_position(local_x, local_y, rect.width(), rect.height(), true)?;
            return s.nearest_span(hit.feature_index, pos).map(|span| MapHit {
                feature_index: Some(hit.feature_index),
                restriction_index: None,
                span,
                spans: s.feature_spans(hit.feature_index, span),
            });
        }
        if let Some(hit) = s
            .restriction_hits
            .iter()
            .rev()
            .find(|hit| hit.contains(local_x, local_y))
        {
            return Some(MapHit {
                feature_index: None,
                restriction_index: Some(hit.index),
                span: hit.span,
                spans: vec![hit.span],
            });
        }
        if let Some(hit) = s
            .pcr_hits
            .iter()
            .rev()
            .find(|hit| hit.contains(local_x, local_y))
        {
            return Some(MapHit {
                feature_index: None,
                restriction_index: None,
                span: (hit.start, hit.end),
                spans: vec![(hit.start, hit.end)],
            });
        }
        let pos = s.reference_position(local_x, local_y, rect.width(), rect.height(), false)?;
        let hit_view = View {
            width: rect.width(),
            height: rect.height(),
            rotation: s.rotation,
            zoom: s.zoom,
            topology: s.molecule.topology,
        };
        let view_radius = hit_view.radius();
        let (cx, cy) = hit_view.center();
        for (ordinal, located) in s
            .geometry
            .located
            .iter()
            .take(s.rendered_geometry_count)
            .enumerate()
        {
            if view_radius <= 0. {
                continue;
            }
            let within = if s.molecule.topology == Topology::Circular {
                let distance = (local_x - cx).hypot(local_y - cy) / view_radius;
                let (inner, outer) =
                    collagene_map_label_layout::radial::feature_band(s.feature_lanes[ordinal]);
                distance >= inner - 0.012 && distance <= outer + 0.012
            } else {
                let y = (rect.height() / 2. - local_y) / view_radius;
                let low = -0.10 - s.feature_lanes[ordinal] as f64 * 0.07;
                y >= low - 0.012 && y <= low + 0.067
            };
            if !within {
                continue;
            }
            if let Some(&(a, b, _)) = located.spans.iter().find(|&&(a, b, _)| pos >= a && pos < b) {
                return Some(MapHit {
                    feature_index: Some(located.index),
                    restriction_index: None,
                    span: (a, b),
                    spans: s.feature_spans(located.index, (a, b)),
                });
            }
        }
        if let Some(span) = s.pcr_overlay.as_ref().and_then(|overlay| {
            pcr_overlay_draw::map_span_hit(
                overlay,
                View {
                    width: rect.width(),
                    height: rect.height(),
                    rotation: s.rotation,
                    zoom: s.zoom,
                    topology: s.molecule.topology,
                },
                s.molecule.sequence.len(),
                local_x,
                local_y,
            )
        }) {
            return Some(MapHit {
                feature_index: None,
                restriction_index: None,
                span,
                spans: vec![span],
            });
        }
        // Empty map space is a navigation/rotation surface. It must not invent
        // an apparently precise single-base selection from a screen coordinate.
        s.selection_mode.then_some(MapHit {
            feature_index: None,
            restriction_index: None,
            span: (pos, pos + 1),
            spans: vec![(pos, pos + 1)],
        })
    }
    fn update(&self, selection: &[(usize, usize)]) {
        let mut s = self.0.borrow_mut();
        s.selection_spans = selection.to_vec();
        const MAX_FLOATS: usize = 3_000_000;
        // Reserve only the bounded numeric payload estimate, so an ordinary
        // plasmid does not allocate the full 12 MB geometry ceiling on selection.
        let mut vertices = Vec::with_capacity(geometry_capacity(&s, selection, MAX_FLOATS));
        let mut limited = !s.geometry_valid || s.lane_overflow > 0;
        let mut rendered = 0usize;
        let n = s.molecule.sequence.len();
        if n != 0 {
            let nf = n as f64;
            if s.molecule.topology == Topology::Linear {
                quad(
                    &mut vertices,
                    -0.8,
                    0.8,
                    -0.005,
                    0.005,
                    [0.53, 0.53, 0.53, 1.],
                );
            } else {
                arc(&mut vertices, 0., TAU, 0.65, 0.66, [0.53, 0.53, 0.53, 1.]);
            }
            for (ordinal, located) in s.geometry.located.iter().enumerate() {
                let feature = &s.molecule.features[located.index];
                let terminal = s.terminals[ordinal];
                // Admit the complete feature, preserving the prepared prefix used
                // by the label cache. No half-rendered joined item claims a label.
                let needed = located
                    .spans
                    .iter()
                    .try_fold(0usize, |sum, &(a, b, reverse)| {
                        let floats = if s.molecule.topology == Topology::Linear {
                            36 + usize::from(terminal == Some((a, b, reverse))) * 18
                        } else {
                            let start = a as f64 / nf * TAU - PI / 2.;
                            let end = b as f64 / nf * TAU - PI / 2.;
                            let width = end - start;
                            let segments = arc_segments(start, end);
                            segments * 36
                                + usize::from(terminal == Some((a, b, reverse)) && width > 0.) * 18
                        };
                        sum.checked_add(floats)
                    });
                if needed.is_none_or(|needed| needed > MAX_FLOATS - vertices.len()) {
                    limited = true;
                    break;
                }
                for &(a, b, reverse) in &located.spans {
                    let rgba = color_for_strand(feature, reverse);
                    if s.molecule.topology == Topology::Linear {
                        let y = -0.10 - s.feature_lanes[ordinal] as f64 * 0.07;
                        let start = a as f64 / nf * 1.6 - 0.8;
                        let end = b as f64 / nf * 1.6 - 0.8;
                        if terminal == Some((a, b, reverse)) {
                            let (tip, base) = collagene_map_label_layout::radial::arrow_head(
                                start, end, reverse, 0.035,
                            )
                            .expect("positive feature span");
                            quad(
                                &mut vertices,
                                if reverse { base } else { start },
                                if reverse { end } else { base },
                                y,
                                y + 0.055,
                                rgba,
                            );
                            for (x, y) in [(tip, y + 0.0275), (base, y), (base, y + 0.055)] {
                                vertices.extend_from_slice(&[
                                    x as f32, y as f32, rgba[0], rgba[1], rgba[2], rgba[3],
                                ]);
                            }
                        } else {
                            quad(&mut vertices, start, end, y, y + 0.055, rgba);
                        }
                    } else {
                        let (inner, outer) = collagene_map_label_layout::radial::feature_band(
                            s.feature_lanes[ordinal],
                        );
                        let start = a as f64 / nf * TAU - PI / 2.;
                        let end = b as f64 / nf * TAU - PI / 2.;
                        if terminal == Some((a, b, reverse)) {
                            let (tip, base) = collagene_map_label_layout::radial::arrow_head(
                                start, end, reverse, 0.055,
                            )
                            .expect("positive feature span");
                            arc(
                                &mut vertices,
                                if reverse { base } else { start },
                                if reverse { end } else { base },
                                inner,
                                outer,
                                rgba,
                            );
                            for (angle, r) in
                                [(tip, (inner + outer) / 2.), (base, inner), (base, outer)]
                            {
                                vertices.extend_from_slice(&[
                                    (angle.cos() * r) as f32,
                                    (-angle.sin() * r) as f32,
                                    rgba[0],
                                    rgba[1],
                                    rgba[2],
                                    rgba[3],
                                ]);
                            }
                        } else {
                            arc(&mut vertices, start, end, inner, outer, rgba);
                        }
                    }
                }
                rendered += 1;
            }
            // Circular ranges are translucent pie sectors in the camera overlay.
            for &(a, b) in selection
                .iter()
                .filter(|_| s.molecule.topology == Topology::Linear)
            {
                if a >= b || b > n {
                    continue;
                }
                let needed = 36;
                if needed > MAX_FLOATS - vertices.len() {
                    limited = true;
                    break;
                }
                quad(
                    &mut vertices,
                    a as f64 / nf * 1.6 - 0.8,
                    b as f64 / nf * 1.6 - 0.8,
                    -0.08,
                    -0.04,
                    [0.09, 0.30, 0.27, 1.],
                );
            }
        }
        s.rendered_geometry_count = rendered;
        s.geometry_limited = limited;
        let _ = s
            .canvas
            .set_attribute("data-rendered-feature-count", &rendered.to_string());
        let _ = s.canvas.set_attribute(
            "data-map-feature-lane-overflow",
            &s.lane_overflow.to_string(),
        );
        let _ = s.canvas.set_attribute(
            "data-geometry-limited",
            if limited { "true" } else { "false" },
        );
        s.gl.bind_buffer(Gl::ARRAY_BUFFER, Some(&s.buffer));
        let array = Float32Array::from(vertices.as_slice());
        s.gl.buffer_data_with_array_buffer_view(Gl::ARRAY_BUFFER, &array, Gl::STATIC_DRAW);
        s.vertices = (vertices.len() / 6) as i32;
        drop(s);
        self.queue_draw();
    }
    pub fn queue_draw(&self) {
        {
            let mut s = self.0.borrow_mut();
            if s.queued {
                return;
            }
            s.queued = true;
        }
        let weak = Rc::downgrade(&self.0);
        let callback = Closure::once_into_js(move || {
            if let Some(s) = weak.upgrade() {
                let mut s = s.borrow_mut();
                s.queued = false;
                let changed = s.draw();
                let on_labels = s.on_labels.clone();
                drop(s);
                if let Some(stats) = changed {
                    on_labels(stats);
                }
            }
        });
        if let Some(window) = web_sys::window() {
            let _ = window.request_animation_frame(callback.unchecked_ref());
        }
    }
}

impl Drop for State {
    fn drop(&mut self) {
        self.gl.delete_buffer(Some(&self.buffer));
        self.gl.delete_program(Some(&self.program));
    }
}

fn visible_geometry(
    molecule: &Molecule,
    hidden: &BTreeSet<usize>,
) -> Result<(PreparedGeometry, Vec<usize>, usize), String> {
    let mut geometry = annotation_geometry::prepare(molecule)?;
    geometry.located.retain(|f| !hidden.contains(&f.index));
    geometry.unplaced.retain(|i| !hidden.contains(i));
    // Source guards above bound all counts before this numeric-only copy.
    let items = geometry
        .located
        .iter()
        .map(|f| collagene_view_layout::Item {
            id: f.index as u64,
            spans: f
                .spans
                .iter()
                .map(|&(a, b, _)| collagene_view_layout::Interval {
                    start: a as u64,
                    end: b as u64,
                })
                .collect(),
        })
        .collect::<Vec<_>>();
    let layout = collagene_view_layout::pack(
        &items,
        molecule.sequence.len() as u64,
        &collagene_view_layout::Limits {
            max_items: annotation_geometry::MAX_FEATURES,
            max_intervals: annotation_geometry::MAX_SPANS,
            max_lanes: 3,
            max_work: 128_000_000,
        },
    )
    .map_err(|e| e.to_string())?;
    let mut placed = Vec::with_capacity(geometry.located.len());
    let mut lanes = Vec::with_capacity(geometry.located.len());
    let mut overflow = 0;
    for (feature, assignment) in geometry.located.into_iter().zip(layout.assignments) {
        match assignment.placement {
            collagene_view_layout::Placement::Lane(lane) => {
                placed.push(feature);
                lanes.push(lane);
            }
            collagene_view_layout::Placement::Overflow => overflow += 1,
        }
    }
    geometry.located = placed;
    Ok((geometry, lanes, overflow))
}

fn prepare_terminals(
    molecule: &Molecule,
    geometry: &PreparedGeometry,
) -> Vec<Option<(usize, usize, bool)>> {
    geometry
        .located
        .iter()
        .map(|feature| {
            if molecule.sequence.alphabet() == collagene_model::Alphabet::Protein {
                None
            } else {
                collagene_core::tracks::terminal_span(&molecule.features[feature.index].location)
            }
        })
        .collect()
}

fn geometry_capacity(s: &State, selection: &[(usize, usize)], cap: usize) -> usize {
    let n = s.molecule.sequence.len();
    if n == 0 {
        return 0;
    }
    let nf = n as f64;
    let circular = s.molecule.topology == Topology::Circular;
    let mut total = if circular {
        arc_segments(0., TAU) * 36
    } else {
        36
    };
    for (ordinal, feature) in s.geometry.located.iter().enumerate() {
        for &(a, b, reverse) in &feature.spans {
            let amount = if circular {
                let start = a as f64 / nf * TAU - PI / 2.;
                let end = b as f64 / nf * TAU - PI / 2.;
                arc_segments(start, end) * 36
                    + usize::from(s.terminals[ordinal] == Some((a, b, reverse)) && end - start > 0.)
                        * 18
            } else {
                36 + usize::from(s.terminals[ordinal] == Some((a, b, reverse))) * 18
            };
            total = total.saturating_add(amount);
            if total >= cap {
                return cap;
            }
        }
    }
    for &(a, b) in selection.iter().filter(|_| !circular) {
        if a >= b || b > n {
            continue;
        }
        total = total.saturating_add(36);
        if total >= cap {
            return cap;
        }
    }
    total
}

fn subtitle(m: &Molecule) -> String {
    match m.topology {
        Topology::Linear => format!(
            "{} {} · linear",
            m.sequence.len(),
            m.sequence.alphabet().map_unit()
        ),
        Topology::Circular => format!(
            "{} {}",
            m.sequence.len(),
            m.sequence.alphabet().short_unit()
        ),
    }
}

/// Exact reference boundaries share the same camera angle as the GPU geometry.
/// Each part is independent: disjoint/wrapped selections never shade their gap.
fn draw_selection_sectors(
    ctx: &Ctx,
    spans: &[(usize, usize)],
    n: usize,
    view: View,
    radius: f64,
    color: &str,
) {
    if n == 0 || radius <= 0. {
        return;
    }
    let (cx, cy) = view.center();
    ctx.save();
    ctx.set_fill_style_str(color);
    for &(a, b) in spans {
        if a >= n || a >= b || b.saturating_sub(a) > n {
            continue;
        }
        if b - a == n {
            ctx.begin_path();
            let _ = ctx.arc(cx, cy, radius * 0.655, 0., TAU);
            ctx.close_path();
            ctx.fill();
            continue;
        }
        // Sequence ranges may represent an origin crossing with an unrolled end.
        // Split it explicitly, preserving every multipart gap and exact boundary.
        for (start, end) in [(a, b.min(n)), (0, b.saturating_sub(n))] {
            if start >= end {
                continue;
            }
            let start = start as f64 / n as f64 * TAU - PI / 2. + view.rotation;
            let end = end as f64 / n as f64 * TAU - PI / 2. + view.rotation;
            ctx.begin_path();
            ctx.move_to(cx, cy);
            let _ = ctx.arc(cx, cy, radius * 0.655, start, end);
            ctx.close_path();
            ctx.fill();
        }
    }
    ctx.restore();
}

/// Stroke the actual arrow/ring contour, never its screen bounding rectangle.
fn draw_selected_feature_outline(s: &State, view: View, radius: f64) {
    let Some(index) = s.selected_feature else {
        return;
    };
    let Some((ordinal, located)) = s
        .geometry
        .located
        .iter()
        .enumerate()
        .take(s.rendered_geometry_count)
        .find(|(_, located)| located.index == index)
    else {
        return;
    };
    let n = s.molecule.sequence.len();
    if n == 0 {
        return;
    }
    let nf = n as f64;
    let ctx = &s.overlay_ctx;
    let (cx, cy) = view.center();
    let terminal = s.terminals[ordinal];
    ctx.save();
    ctx.set_line_join("round");
    for &(a, b, reverse) in &located.spans {
        if a >= b || b > n {
            continue;
        }
        ctx.begin_path();
        if view.topology == Topology::Linear {
            let y = -0.10 - s.feature_lanes[ordinal] as f64 * 0.07;
            let top = cy - (y + 0.055) * radius;
            let bottom = cy - y * radius;
            let start = a as f64 / nf * 1.6 - 0.8;
            let end = b as f64 / nf * 1.6 - 0.8;
            let px = |x: f64| cx + x * radius;
            if terminal == Some((a, b, reverse)) {
                let (tip, base) =
                    collagene_map_label_layout::radial::arrow_head(start, end, reverse, 0.035)
                        .expect("positive selected feature span");
                let tail = if reverse { end } else { start };
                ctx.move_to(px(tail), top);
                ctx.line_to(px(base), top);
                ctx.line_to(px(tip), (top + bottom) / 2.);
                ctx.line_to(px(base), bottom);
                ctx.line_to(px(tail), bottom);
            } else {
                ctx.rect(px(start), top, (end - start) * radius, bottom - top);
            }
        } else {
            let (inner, outer) =
                collagene_map_label_layout::radial::feature_band(s.feature_lanes[ordinal]);
            let start = a as f64 / nf * TAU - PI / 2.;
            let end = b as f64 / nf * TAU - PI / 2.;
            let point = |angle: f64, r: f64| {
                (
                    cx + (angle + view.rotation).cos() * r * radius,
                    cy + (angle + view.rotation).sin() * r * radius,
                )
            };
            let trace = |from: f64, to: f64, r: f64, back: bool| {
                let _ = ctx.arc_with_anticlockwise(
                    cx,
                    cy,
                    r * radius,
                    from + view.rotation,
                    to + view.rotation,
                    back,
                );
            };
            if terminal == Some((a, b, reverse)) {
                let (tip, base) =
                    collagene_map_label_layout::radial::arrow_head(start, end, reverse, 0.055)
                        .expect("positive selected feature span");
                let tail = if reverse { end } else { start };
                let (x, y) = point(tail, inner);
                ctx.move_to(x, y);
                let (x, y) = point(tail, outer);
                ctx.line_to(x, y);
                trace(tail, base, outer, reverse);
                let (x, y) = point(tip, (inner + outer) / 2.);
                ctx.line_to(x, y);
                let (x, y) = point(base, inner);
                ctx.line_to(x, y);
                trace(base, tail, inner, !reverse);
            } else {
                let (x, y) = point(start, inner);
                ctx.move_to(x, y);
                let (x, y) = point(start, outer);
                ctx.line_to(x, y);
                trace(start, end, outer, false);
                let (x, y) = point(end, inner);
                ctx.line_to(x, y);
                trace(end, start, inner, true);
            }
        }
        ctx.close_path();
        ctx.set_line_width(3.5);
        ctx.set_stroke_style_str("rgba(255,255,255,0.90)");
        ctx.stroke();
        ctx.set_line_width(1.8);
        ctx.set_stroke_style_str("#174f43");
        ctx.stroke();
    }
    ctx.restore();
}
