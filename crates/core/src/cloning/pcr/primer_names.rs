//! Compact generated tube labels. User-authored oligo names never enter this owner.

const MAX_VISIBLE: usize = 25;

/// Coordinates use a zero-based start and the displayed one-based inclusive end.
/// Callers with a circular capture normalize the end into the source coordinate
/// frame, so a wrapped interval is displayed as e.g. 950–120 rather than 950–1120.
pub fn generated_name(source_name: &str, start: usize, end: usize, reverse: bool) -> String {
    let suffix = format!(
        "_{}–{}{}",
        start.saturating_add(1),
        end,
        if reverse { 'r' } else { 'f' }
    );
    let mut compact = String::new();
    let mut separator = false;
    for symbol in source_name.trim().chars() {
        if symbol.is_alphanumeric() || symbol == '-' {
            if separator && !compact.is_empty() {
                compact.push('_');
            }
            compact.push(symbol);
            separator = false;
        } else {
            separator = true;
        }
    }
    if compact.is_empty() {
        compact.push_str("DNA");
    }
    let budget = MAX_VISIBLE.saturating_sub(suffix.chars().count());
    let loses_identity = compact.chars().count() > budget;
    let marker = if loses_identity {
        let digest = blake3::hash(source_name.as_bytes());
        let mut number =
            u32::from_le_bytes(digest.as_bytes()[..4].try_into().unwrap()) % 36u32.pow(4);
        let mut tag = [b'0'; 4];
        for symbol in tag.iter_mut().rev() {
            *symbol = b"0123456789abcdefghijklmnopqrstuvwxyz"[(number % 36) as usize];
            number /= 36;
        }
        format!("~{}", std::str::from_utf8(&tag).unwrap())
    } else {
        String::new()
    };
    let prefix: String = compact
        .chars()
        .take(budget.saturating_sub(marker.len()))
        .collect();
    format!("{prefix}{marker}{suffix}")
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn normal_names_keep_capture_coordinates_and_direction() {
        assert_eq!(
            generated_name("pCG_demo", 12, 255, false),
            "pCG_demo_13–255f"
        );
        assert_eq!(
            generated_name("pCG_demo", 12, 255, true),
            "pCG_demo_13–255r"
        );
        assert_eq!(generated_name("", 0, 100, false), "DNA_1–100f");
        assert_eq!(
            generated_name("pCG demo", 12, 255, false),
            "pCG_demo_13–255f"
        );
        assert_eq!(generated_name("pCG", 949, 120, true), "pCG_950–120r");
    }
    #[test]
    fn long_unicode_names_keep_the_suffix_and_do_not_cut_utf8() {
        let name = generated_name("πλασμίδιο研究用長名稱-vector", 12, 255, false);
        assert!(name.chars().count() <= MAX_VISIBLE);
        assert!(name.ends_with("_13–255f"));
        assert!(name.starts_with('π'));
    }
    #[test]
    fn lost_source_name_information_gets_a_short_stable_disambiguator() {
        let a = generated_name("long_identical_plasmid_prefix_alpha", 12, 255, false);
        let b = generated_name("long_identical_plasmid_prefix_beta", 12, 255, false);
        assert_ne!(a, b);
        assert_eq!(
            a,
            generated_name("long_identical_plasmid_prefix_alpha", 12, 255, false)
        );
        assert_ne!(
            a,
            generated_name("long_identical_plasmid_prefix_alpha", 13, 255, false)
        );
        assert!(a.chars().count() <= MAX_VISIBLE && b.chars().count() <= MAX_VISIBLE);
    }
}
