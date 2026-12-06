//! Shared map camera for GPU geometry, overlays and pointer projection.
use collagene_model::Topology;

#[derive(Clone, Copy, Debug)]
pub struct View {
    pub width: f64,
    pub height: f64,
    pub rotation: f64,
    pub zoom: f64,
    pub topology: Topology,
}
impl View {
    pub fn valid(self) -> bool {
        self.width.is_finite()
            && self.height.is_finite()
            && self.rotation.is_finite()
            && self.zoom.is_finite()
            && self.width > 0.
            && self.height > 0.
            && self.width <= collagene_map_label_layout::MAX_VIEWPORT
            && self.height <= collagene_map_label_layout::MAX_VIEWPORT
            && (0.1..=10.).contains(&self.zoom)
    }
    /// Normalized feature arcs fit within .66r, including their outer tracks.
    pub fn radius(self) -> f64 {
        if !self.valid() {
            return 0.;
        }
        let available = match self.topology {
            Topology::Circular => ((self.width - 220.) / 1.32).min((self.height - 76.) / 1.32),
            Topology::Linear => ((self.width - 32.) / 1.6).min(self.height * 0.9),
        };
        available.max(1.) * self.zoom
    }
    pub fn center(self) -> (f64, f64) {
        let y = if self.topology == Topology::Circular && self.zoom > 1. {
            (self.height / 2.).max(38. + self.radius() * 0.66)
        } else {
            self.height / 2.
        };
        (self.width / 2., y)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn overflow_keeps_top_tracks_visible_and_reset_restores_center() {
        let mut view = View {
            width: 700.,
            height: 500.,
            rotation: 0.,
            zoom: 1.,
            topology: Topology::Circular,
        };
        assert_eq!(view.center(), (350., 250.));
        view.zoom = 2.5;
        assert!((view.center().1 - view.radius() * 0.66 - 38.).abs() < 1e-8);
        assert!(view.center().1 + view.radius() * 0.66 > view.height);
        view.topology = Topology::Linear;
        assert_eq!(view.center(), (350., 250.));
        view.topology = Topology::Circular;
        view.zoom = 1.;
        assert_eq!(view.center(), (350., 250.));
    }
}
