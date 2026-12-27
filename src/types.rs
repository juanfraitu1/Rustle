/// Fast deterministic hasher: FxHash is ~3-5x faster than SipHash for integer keys.
/// Deterministic because FxHash has no randomization seed.
pub type FixedBuild = rustc_hash::FxBuildHasher;
pub type DetHashMap<K, V> = std::collections::HashMap<K, V, FixedBuild>;
pub type DetHashSet<T> = std::collections::HashSet<T, FixedBuild>;

/// The maps of the commands of src/utilities.rs: the standard ones and indexmap's with FxHash.
/// The standard hasher took up to a quarter of a table step (audit 2026-12-27). Made with `default()` or `collect()`.
pub type HashMap<K, V> = DetHashMap<K, V>;
pub type HashSet<T> = DetHashSet<T>;
pub type IndexMap<K, V> = indexmap::IndexMap<K, V, FixedBuild>;
pub type IndexSet<T> = indexmap::IndexSet<T, FixedBuild>;
