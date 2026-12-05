//! Lazy folder-tree presentation. Saved identity and history remain in the store.
use collagene_library_protocol as wire;
use std::collections::{BTreeMap, BTreeSet};

const MAX_CACHED_ENTRIES: usize = 20_000;
const MAX_DEPTH: usize = 64;

#[derive(Clone)]
struct Listing {
    entries: Vec<wire::Entry>,
    next: Option<u32>,
    generation: u64,
}

#[derive(Clone, PartialEq, Eq)]
pub(crate) struct TreeRow {
    pub entry: Option<wire::Entry>,
    /// A folder row includes itself; other rows name their containing folder.
    pub path: Vec<wire::Folder>,
    pub depth: usize,
    pub expanded: bool,
    pub next_offset: Option<u32>,
    pub generation: Option<u64>,
}

#[derive(Clone, Default)]
pub(crate) struct FolderTree {
    pages: BTreeMap<Option<wire::FolderId>, Listing>,
    expanded: BTreeSet<wire::FolderId>,
}
impl FolderTree {
    pub fn record(
        &mut self,
        parent: Option<wire::FolderId>,
        offset: u32,
        page: &wire::Page,
    ) -> Result<(), String> {
        let previous = self.pages.get(&parent);
        if offset != 0
            && !previous.is_some_and(|listing| {
                listing.generation == page.catalog_generation
                    && listing.next == Some(offset)
                    && listing.entries.len() == offset as usize
            })
        {
            return Err("The folder changed. Refresh it before loading more.".into());
        }
        let mut entries = if offset == 0 {
            Vec::new()
        } else {
            previous.expect("validated page").entries.clone()
        };
        let mut identities = BTreeSet::new();
        for entry in entries.iter().chain(page.entries.iter()) {
            let (kind, id, actual_parent) = match entry {
                wire::Entry::Folder(folder) => (0, folder.id.as_str(), &folder.parent),
                wire::Entry::Document(document) => (1, document.id.as_str(), &document.folder),
            };
            if actual_parent != &parent || !identities.insert((kind, id)) {
                return Err("The folder listing is inconsistent. Refresh the library.".into());
            }
        }
        entries.extend(page.entries.iter().cloned());
        let retained = self
            .pages
            .iter()
            .filter(|(key, _)| **key != parent)
            .map(|(_, listing)| listing.entries.len())
            .sum::<usize>();
        if retained.saturating_add(entries.len()) > MAX_CACHED_ENTRIES {
            return Err("Refresh the library before opening more folders.".into());
        }
        self.pages.insert(
            parent,
            Listing {
                entries,
                next: page.next_offset,
                generation: page.catalog_generation,
            },
        );
        Ok(())
    }
    pub fn apply_mutation(&mut self, success: &wire::Success) {
        let entry = match success {
            wire::Success::CreatedFolder(folder)
            | wire::Success::RenamedFolder(folder)
            | wire::Success::MovedFolder(folder) => Some(wire::Entry::Folder(folder.clone())),
            wire::Success::Imported(document)
            | wire::Success::RenamedDocument(document)
            | wire::Success::MovedDocument(document)
            | wire::Success::Saved { document, .. } => {
                Some(wire::Entry::Document(document.clone()))
            }
            wire::Success::DeletedEmptyFolder(id) => {
                for listing in self.pages.values_mut() {
                    let before = listing.entries.len();
                    listing.entries.retain(
                        |entry| !matches!(entry, wire::Entry::Folder(folder) if &folder.id == id),
                    );
                    if listing.entries.len() != before && listing.next.is_some() {
                        listing.next = Some(0);
                    }
                }
                self.pages.remove(&Some(id.clone()));
                self.expanded.remove(id);
                None
            }
            _ => None,
        };
        let Some(entry) = entry else {
            return;
        };
        let matches = |candidate: &wire::Entry| match (candidate, &entry) {
            (wire::Entry::Folder(a), wire::Entry::Folder(b)) => a.id == b.id,
            (wire::Entry::Document(a), wire::Entry::Document(b)) => a.id == b.id,
            _ => false,
        };
        let can_add = self
            .pages
            .values()
            .map(|listing| listing.entries.len())
            .sum::<usize>()
            < MAX_CACHED_ENTRIES
            || self
                .pages
                .values()
                .flat_map(|listing| &listing.entries)
                .any(matches);
        let destination = match &entry {
            wire::Entry::Folder(folder) => &folder.parent,
            wire::Entry::Document(document) => &document.folder,
        };
        for (parent, listing) in &mut self.pages {
            let index = listing
                .entries
                .iter()
                .position(|candidate| match (candidate, &entry) {
                    (wire::Entry::Folder(a), wire::Entry::Folder(b)) => a.id == b.id,
                    (wire::Entry::Document(a), wire::Entry::Document(b)) => a.id == b.id,
                    _ => false,
                });
            if parent == destination {
                if let Some(index) = index {
                    listing.entries[index] = entry.clone();
                } else if can_add {
                    listing.entries.push(entry.clone());
                }
                if listing.next.is_some() {
                    listing.next = Some(0);
                }
            } else if let Some(index) = index {
                listing.entries.remove(index);
                if listing.next.is_some() {
                    listing.next = Some(0);
                }
            }
        }
    }
    pub fn toggle(&mut self, folder: &wire::FolderId) -> bool {
        if self.expanded.remove(folder) {
            false
        } else {
            self.expanded.insert(folder.clone());
            true
        }
    }
    pub fn expand_path(&mut self, path: &[wire::Folder]) {
        self.expanded
            .extend(path.iter().map(|folder| folder.id.clone()));
    }
    pub fn loaded(&self, parent: &wire::FolderId) -> bool {
        self.pages.contains_key(&Some(parent.clone()))
    }
    pub fn reveal_document(&mut self, document: &wire::DocumentId) {
        let parent = self
            .pages
            .values()
            .flat_map(|listing| &listing.entries)
            .find_map(|entry| match entry {
                wire::Entry::Document(item) if &item.id == document => Some(item.folder.clone()),
                _ => None,
            });
        let Some(mut parent) = parent else {
            return;
        };
        let mut path = Vec::new();
        let mut seen = BTreeSet::new();
        while let Some(id) = parent {
            if path.len() >= MAX_DEPTH || !seen.insert(id.clone()) {
                return;
            }
            let folder = self
                .pages
                .values()
                .flat_map(|listing| &listing.entries)
                .find_map(|entry| match entry {
                    wire::Entry::Folder(folder) if folder.id == id => Some(folder.clone()),
                    _ => None,
                });
            let Some(folder) = folder else {
                return;
            };
            parent = folder.parent.clone();
            path.push(folder);
        }
        self.expand_path(&path);
    }
    pub fn rows(&self) -> Vec<TreeRow> {
        let mut rows = Vec::new();
        self.append_rows(&[], &mut BTreeSet::new(), &mut rows);
        rows
    }
    fn append_rows(
        &self,
        path: &[wire::Folder],
        seen: &mut BTreeSet<wire::FolderId>,
        rows: &mut Vec<TreeRow>,
    ) {
        if path.len() > MAX_DEPTH {
            return;
        }
        let parent = path.last().map(|folder| folder.id.clone());
        let Some(listing) = self.pages.get(&parent) else {
            return;
        };
        for entry in &listing.entries {
            let mut item_path = path.to_vec();
            let expanded = if let wire::Entry::Folder(folder) = entry {
                if !seen.insert(folder.id.clone()) {
                    continue;
                }
                item_path.push(folder.clone());
                self.expanded.contains(&folder.id)
            } else {
                false
            };
            rows.push(TreeRow {
                entry: Some(entry.clone()),
                path: item_path.clone(),
                depth: path.len(),
                expanded,
                next_offset: None,
                generation: Some(listing.generation),
            });
            if expanded {
                self.append_rows(&item_path, seen, rows);
            }
        }
        if listing.next.is_some() || listing.entries.is_empty() {
            rows.push(TreeRow {
                entry: None,
                path: path.to_vec(),
                depth: path.len(),
                expanded: false,
                next_offset: listing.next,
                generation: (listing.next != Some(0)).then_some(listing.generation),
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn folder(id: &str, parent: Option<&str>) -> wire::Folder {
        wire::Folder {
            id: wire::FolderId::new(format!("fld-{:032x}", id.as_bytes().last().unwrap())).unwrap(),
            parent: parent.map(|id| {
                wire::FolderId::new(format!("fld-{:032x}", id.as_bytes().last().unwrap())).unwrap()
            }),
            name: wire::Text::new(id).unwrap(),
            generation: 1,
        }
    }
    fn page(entries: Vec<wire::Entry>, next: Option<u32>, generation: u64) -> wire::Page {
        wire::Page {
            entries: wire::Rows::new(entries).unwrap(),
            next_offset: next,
            catalog_generation: generation,
        }
    }
    #[test]
    fn expansion_preserves_siblings_and_collapsing_keeps_cached_children() {
        let mut tree = FolderTree::default();
        let a = folder("folder-a", None);
        let b = folder("folder-b", None);
        let child = folder("folder-c", Some("folder-a"));
        tree.record(
            None,
            0,
            &page(
                vec![wire::Entry::Folder(a.clone()), wire::Entry::Folder(b)],
                None,
                1,
            ),
        )
        .unwrap();
        tree.record(
            Some(a.id.clone()),
            0,
            &page(vec![wire::Entry::Folder(child)], None, 1),
        )
        .unwrap();
        assert_eq!(tree.rows().len(), 2);
        assert!(tree.toggle(&a.id));
        assert_eq!(
            tree.rows().iter().map(|row| row.depth).collect::<Vec<_>>(),
            vec![0, 1, 0]
        );
        assert!(!tree.toggle(&a.id));
        assert!(tree.loaded(&a.id));
        assert_eq!(tree.rows().len(), 2);
    }
    #[test]
    fn paging_never_mixes_catalog_generations_or_duplicate_entries() {
        let mut tree = FolderTree::default();
        let a = folder("folder-a", None);
        tree.record(
            None,
            0,
            &page(vec![wire::Entry::Folder(a.clone())], Some(1), 7),
        )
        .unwrap();
        let next = page(vec![wire::Entry::Folder(folder("folder-b", None))], None, 8);
        assert!(tree.record(None, 1, &next).is_err());
        let duplicate = page(vec![wire::Entry::Folder(a)], None, 7);
        assert!(tree.record(None, 1, &duplicate).is_err());
        let wrong_parent = page(
            vec![wire::Entry::Folder(folder("folder-c", Some("folder-b")))],
            None,
            7,
        );
        assert!(tree.record(None, 1, &wrong_parent).is_err());
        let valid = page(vec![wire::Entry::Folder(folder("folder-b", None))], None, 7);
        tree.record(None, 1, &valid).unwrap();
        assert_eq!(tree.rows().len(), 2);
    }
    #[test]
    fn moves_update_both_expanded_parents_and_invalidate_old_page_offsets() {
        let mut tree = FolderTree::default();
        let a = folder("folder-a", None);
        let b = folder("folder-b", None);
        let child = folder("folder-c", Some("folder-a"));
        tree.record(
            None,
            0,
            &page(
                vec![
                    wire::Entry::Folder(a.clone()),
                    wire::Entry::Folder(b.clone()),
                ],
                None,
                1,
            ),
        )
        .unwrap();
        tree.record(
            Some(a.id.clone()),
            0,
            &page(vec![wire::Entry::Folder(child.clone())], Some(1), 1),
        )
        .unwrap();
        tree.record(Some(b.id.clone()), 0, &page(Vec::new(), None, 1))
            .unwrap();
        tree.expand_path(&[a.clone(), b]);
        let mut moved = child.clone();
        moved.parent = Some(folder("folder-b", None).id);
        tree.apply_mutation(&wire::Success::MovedFolder(moved));
        let rows = tree.rows();
        assert_eq!(rows.iter().filter(|row|matches!(&row.entry,Some(wire::Entry::Folder(folder)) if folder.id==child.id)).count(),1);
        assert!(rows.iter().any(|row| row.entry.is_none()
            && row.path.last().is_some_and(|folder| folder.id == a.id)
            && row.next_offset == Some(0)
            && row.generation.is_none()));
    }
}
