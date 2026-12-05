//! Supplier marker fragment sizes, without empirical run or fluorescence calibration.
use super::{Calibration, CalibrationPoint};

#[derive(Debug)]
pub struct Ladder {
    pub id: &'static str,
    pub name: &'static str,
    pub catalog_number: &'static str,
    pub source: &'static str,
    /// All supplier-listed fragments, ascending, including unresolved doublets.
    pub fragments_bp: &'static [u32],
    /// Supplier-designated reference bands; emphasis is not a mass/intensity prediction.
    pub reference_bp: &'static [u32],
}

pub const LADDERS: &[Ladder] = &[
    Ladder {
        id: "neb-n3231",
        name: "NEB 100 bp DNA Ladder",
        catalog_number: "N3231",
        source: "https://www.neb.com/en-us/products/n3231-100-bp-dna-ladder",
        fragments_bp: &[
            100, 200, 300, 400, 500, 517, 600, 700, 800, 900, 1000, 1200, 1517,
        ],
        reference_bp: &[500, 517, 1000],
    },
    Ladder {
        id: "neb-n3232",
        name: "NEB 1 kb DNA Ladder",
        catalog_number: "N3232",
        source: "https://www.neb.com/products/n3232-1-kb-dna-ladder",
        fragments_bp: &[
            500, 517, 1000, 1500, 2000, 3001, 4001, 5001, 6001, 8001, 10002,
        ],
        reference_bp: &[3001],
    },
    Ladder {
        id: "thermo-sm0241",
        name: "Thermo Scientific GeneRuler 100 bp",
        catalog_number: "SM0241 / SM0242",
        source: "https://www.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012995_GeneRuler_100bp_DNALadder_50ug_UG.pdf",
        fragments_bp: &[100, 200, 300, 400, 500, 600, 700, 800, 900, 1000],
        reference_bp: &[500],
    },
    Ladder {
        id: "thermo-sm0311",
        name: "Thermo Scientific GeneRuler 1 kb",
        catalog_number: "SM0311 / SM0312",
        source: "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0013004_GeneRuler_1kb_DNALadder_250ug_UG.pdf",
        fragments_bp: &[
            250, 500, 750, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 5000, 6000, 8000, 10000,
        ],
        reference_bp: &[1000, 3000, 6000],
    },
];

pub fn find(id: &str) -> Option<&'static Ladder> {
    LADDERS.iter().find(|ladder| ladder.id == id)
}

impl Ladder {
    /// Relative separation is linear in log(size), normalized to the marker span.
    /// These are schematic coordinates, not a measured agarose-gel calibration.
    pub fn calibration(&self, resolution: f64) -> Calibration {
        let smallest = f64::from(self.fragments_bp[0]);
        let largest = f64::from(self.fragments_bp[self.fragments_bp.len() - 1]);
        let span = (largest / smallest).ln();
        Calibration {
            label: format!(
                "{} ({}) · relative log-size migration",
                self.name, self.catalog_number
            ),
            points: self
                .fragments_bp
                .iter()
                .map(|size| {
                    let size_bp = f64::from(*size);
                    CalibrationPoint {
                        size_bp,
                        migration: 0.9 - 0.8 * (size_bp / smallest).ln() / span,
                    }
                })
                .collect(),
            resolution,
        }
    }
}

/// Recognition requires the actual preset coordinates, not only a supplier name.
/// Reports remain self-contained even if a future catalogue changes.
pub fn for_calibration(calibration: &Calibration) -> Option<&'static Ladder> {
    LADDERS.iter().find(|ladder| {
        let expected = ladder.calibration(calibration.resolution);
        expected.label == calibration.label
            && expected.points.len() == calibration.points.len()
            && expected
                .points
                .iter()
                .zip(&calibration.points)
                .all(|(expected, actual)| {
                    // Native/WASM logarithms may differ in their final rounding bit.
                    expected.size_bp == actual.size_bp
                        && (expected.migration - actual.migration).abs() <= 1e-12
                })
    })
}
