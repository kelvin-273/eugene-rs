use eugene_core::plants::dist_array::{canonical_dist_array, DistArray, DistArrayGeneratorBounded};
use eugene_core::solvers::base_min_crossings_distribute_astar::{
    breeding_program_distribute_general, Config,
};
use eugene_core::solvers::base_min_crossings_distribute_astar_anytime::breeding_program_distribute_anytime;
use num_bigint::BigUint;
use rangemap::RangeMap;
use serde::{Deserialize, Serialize};
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

/// Cached completion counts and cumulative counts of nonempty arrays.
struct OrdinalCounts {
    // H(0, x) = 1; H(i, x) = H(i - 1, x + 1) + x * H(i - 1, x).
    completions: Vec<Vec<BigUint>>,
    // totals[n] counts all instances with 1 through n loci.
    totals: Vec<BigUint>,
}

impl OrdinalCounts {
    fn new() -> Self {
        Self {
            completions: Vec::new(),
            totals: vec![BigUint::from(0u32)],
        }
    }

    fn ensure_loci(&mut self, n: usize) {
        while self.completions.len() < n {
            let size = self.completions.len() + 1;
            self.completions.push(Vec::new());
            self.completions[0].push(BigUint::from(1u32));
            // Extend one diagonal, reusing every previously computed entry.
            for remaining in 1..size {
                let x = size - remaining - 1;
                let previous = &self.completions[remaining - 1];
                let count = &previous[x + 1] + &previous[x] * x;
                self.completions[remaining].push(count);
            }
            let total = &self.totals[size - 1] + &self.completions[size - 1][0];
            self.totals.push(total);
        }
    }
}

/// One-based rank of a canonical, nonempty array, ordered first by number of
/// loci and then lexicographically. Includes all instances with fewer loci.
fn to_ordinal(xs: &DistArray) -> BigUint {
    static COUNTS: OnceLock<Mutex<OrdinalCounts>> = OnceLock::new();

    let n = xs.n_loci();
    assert!(n > 0, "a distribute array must be nonempty");
    debug_assert_eq!(xs[0], 0);

    let mut counts = COUNTS
        .get_or_init(|| Mutex::new(OrdinalCounts::new()))
        .lock()
        .expect("ordinal count cache poisoned");
    counts.ensure_loci(n);

    let mut total = &counts.totals[n - 1] + 1u32;
    let mut x_max = 0;
    for i in 1..n {
        let m = xs[i] - usize::from(xs[i - 1] < xs[i]);
        total += &counts.completions[n - i - 1][x_max] * m;
        x_max = x_max.max(xs[i]);
    }
    total
}

/// Inverts the one-based global ordinal without enumerating earlier arrays.
fn from_ordinal(ordinal: &BigUint) -> DistArray {
    assert!(*ordinal > BigUint::from(0u32), "ordinals are one-based");
    static COUNTS: OnceLock<Mutex<OrdinalCounts>> = OnceLock::new();
    let mut counts = COUNTS
        .get_or_init(|| Mutex::new(OrdinalCounts::new()))
        .lock()
        .expect("ordinal count cache poisoned");
    let mut n = 1;
    loop {
        counts.ensure_loci(n);
        if ordinal <= &counts.totals[n] {
            break;
        }
        n += 1;
    }
    let mut rank = ordinal - &counts.totals[n - 1] - 1u32;
    let mut xs = vec![0];
    let mut x_max = 0;
    for i in 1..n {
        for label in 0..=x_max + 1 {
            if label == xs[i - 1] {
                continue;
            }
            let next_max = x_max.max(label);
            let block = &counts.completions[n - i - 1][next_max];
            if rank < *block {
                xs.push(label);
                x_max = next_max;
                break;
            }
            rank -= block;
        }
    }
    xs.into()
}

/// Represents the result of a completed instance comparison between HEU and OPT.
///
/// # Variants
/// - `HeuEqualsOpt`: Indicates that the heuristic solution equals the optimal solution.
/// - `HeuNotEqualsOpt`: Indicates that the heuristic solution does not equal the optimal
///   solution.
/// - `Timeout`: Indicates that the comparison resulted in a timeout.
///
/// # Examples
/// ```
/// let result = CompletedInstanceResult::HeuEqualsOpt;
/// assert_eq!(Option::<bool>::from(result), Some(true));
///
/// let result = CompletedInstanceResult::HeuNotEqualsOpt;
/// assert_eq!(Option::<bool>::from(result), Some(false));
///
/// let result = CompletedInstanceResult::Timeout;
/// assert_eq!(Option::<bool>::from(result), None);
///
/// let result = CompletedInstanceResult::from(Some(true));
/// assert_eq!(result, CompletedInstanceResult::HeuEqualsOpt);
///
/// let result = CompletedInstanceResult::from(Some(false));
/// assert_eq!(result, CompletedInstanceResult::HeuNotEqualsOpt);
///
/// let result = CompletedInstanceResult::from(None);
/// assert_eq!(result, CompletedInstanceResult::Timeout);
/// ```
#[derive(Debug, PartialEq, Eq, Clone, Copy, Hash, Serialize, Deserialize)]
enum CompletedInstanceResult {
    HeuEqualsOpt,
    HeuNotEqualsOpt,
    Timeout,
}

impl From<Option<bool>> for CompletedInstanceResult {
    /// Creates a CompletedInstanceResult from an `Option<bool>`.
    ///
    /// # Arguments
    /// - `ob`: Whether HEU equals OPT, or `None` for a timeout.
    ///
    /// # Returns
    /// - `CompletedInstanceResult`: The corresponding CompletedInstanceResult.
    ///
    /// # Examples
    /// ```
    /// let result = CompletedInstanceResult::from(Some(true));
    /// assert_eq!(result, CompletedInstanceResult::HeuEqualsOpt);
    ///
    /// let result = CompletedInstanceResult::from(Some(false));
    /// assert_eq!(result, CompletedInstanceResult::HeuNotEqualsOpt);
    ///
    /// let result = CompletedInstanceResult::from(None);
    /// assert_eq!(result, CompletedInstanceResult::Timeout);
    /// ```
    fn from(ob: Option<bool>) -> Self {
        match ob {
            Some(true) => CompletedInstanceResult::HeuEqualsOpt,
            Some(false) => CompletedInstanceResult::HeuNotEqualsOpt,
            None => CompletedInstanceResult::Timeout,
        }
    }
}

impl From<CompletedInstanceResult> for Option<bool> {
    /// Converts the result to an `Option<bool>`.
    ///
    /// # Returns
    /// - `Some(true)`: if HEU equals OPT.
    /// - `Some(false)`: if HEU not equals OPT.
    /// - `None`: if the result is a timeout.
    ///
    /// # Examples
    /// ```
    /// let result = CompletedInstanceResult::HeuEqualsOpt;
    /// assert_eq!(Option::<bool>::from(result), Some(true));
    ///
    /// let result = CompletedInstanceResult::HeuNotEqualsOpt;
    /// assert_eq!(Option::<bool>::from(result), Some(false));
    ///
    /// let result = CompletedInstanceResult::Timeout;
    /// assert_eq!(Option::<bool>::from(result), None);
    /// ```
    fn from(result: CompletedInstanceResult) -> Self {
        match result {
            CompletedInstanceResult::HeuEqualsOpt => Some(true),
            CompletedInstanceResult::HeuNotEqualsOpt => Some(false),
            CompletedInstanceResult::Timeout => None,
        }
    }
}

/// Results stored as coalesced half-open ranges of global canonical ordinals.
/// Missing keys are unprocessed; a stored `Timeout` is a completed attempt.
#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct CompletedInstances {
    ranges: RangeMap<BigUint, CompletedInstanceResult>,
}

impl CompletedInstances {
    pub fn new() -> Self {
        Self::default()
    }

    /// Loads a previous run, or starts empty if the file does not exist.
    fn load(path: &Path) -> Result<Self, Box<dyn std::error::Error>> {
        match std::fs::File::open(path) {
            Ok(file) => Ok(serde_json::from_reader(BufReader::new(file))?),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(Self::new()),
            Err(error) => Err(error.into()),
        }
    }

    /// Replaces the destination only after the complete JSON has been written.
    fn save(&self, path: &Path) -> Result<(), Box<dyn std::error::Error>> {
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let mut temporary = tempfile::NamedTempFile::new_in(parent)?;
        {
            let mut writer = BufWriter::new(temporary.as_file_mut());
            serde_json::to_writer(&mut writer, self)?;
            writer.write_all(b"\n")?;
            writer.flush()?;
        }
        temporary.as_file().sync_all()?;
        temporary.persist(path)?;
        Ok(())
    }

    fn canonical_ordinal(xs: &DistArray) -> BigUint {
        assert!(!xs.is_empty(), "a distribute array must be nonempty");
        assert!(
            xs.iter().zip(xs.iter().skip(1)).all(|(a, b)| a != b),
            "adjacent loci must have different labels"
        );
        to_ordinal(&canonical_dist_array(xs))
    }

    /// Enumerates only gaps in the stored ordinals for the requested size.
    /// The owned snapshot allows results to be inserted while it is consumed.
    fn missing_instances(&self, n_loci: usize) -> impl Iterator<Item = DistArray> {
        let first = to_ordinal(&DistArray::from(
            (0..n_loci).map(|i| i % 2).collect::<Vec<_>>(),
        ));
        let end = to_ordinal(&DistArray::from((0..n_loci).collect::<Vec<_>>())) + 1u32;
        let gaps: Vec<_> = self.ranges.gaps(&(first..end)).collect();
        gaps.into_iter().flat_map(|gap| {
            DistArrayGeneratorBounded::new(from_ordinal(&gap.start), from_ordinal(&gap.end))
        })
    }

    /// Looks up an array after canonicalizing its labels.
    pub fn get(&self, xs: &DistArray) -> Option<CompletedInstanceResult> {
        self.ranges.get(&Self::canonical_ordinal(xs)).copied()
    }

    /// Stores or replaces a result, merging adjacent ranges with equal results.
    /// `CompletedInstanceResult::Timeout` records an unsuccessful attempt.
    pub fn insert(&mut self, xs: DistArray, result: CompletedInstanceResult) {
        let start = Self::canonical_ordinal(&xs);
        let end = &start + 1u32;
        self.ranges.insert(start..end, result);
    }
}

/// Processes one instance, reusing a stored result for either orientation.
/// Returns `None` if either solver produces no solution. Database locks are
/// released during solving so the Ctrl-C handler can save completed results.
fn process_instance(
    xs: DistArray,
    db: &Mutex<CompletedInstances>,
) -> Option<CompletedInstanceResult> {
    let conf_heu = Config::new(true, false, false, None);
    println!("Solving instance: {:?}", xs);

    // Check the stored orientation first.
    let existing_result = db
        .lock()
        .expect("completed instance database poisoned")
        .get(&xs);
    if let Some(result) = existing_result {
        println!(
            " Already completed with result: {}. Skipping.",
            match result {
                CompletedInstanceResult::HeuEqualsOpt => "HEU=OPT",
                CompletedInstanceResult::HeuNotEqualsOpt => "HEU!=OPT",
                CompletedInstanceResult::Timeout => "TIMEOUT",
            }
        );
        return Some(result);
    }

    // A stored reverse implicitly covers this instance; do not duplicate it.
    let rev_xs = canonical_dist_array(&xs.iter().rev().collect());
    let reverse_result = db
        .lock()
        .expect("completed instance database poisoned")
        .get(&rev_xs);
    if let Some(result) = reverse_result {
        println!(" Already completed in reverse. Skipping.");
        db.lock()
            .expect("completed instance database poisoned")
            .insert(xs, result);
        return Some(result);
    }

    let Some(res_heu) = breeding_program_distribute_general(&xs, &conf_heu) else {
        println!(" HEU returned None");
        return None;
    };
    // Exhaust the iterator to prove the final incumbent optimal.
    let Some(res_opt) = breeding_program_distribute_anytime(&xs, 1.5).last() else {
        println!(" OPT returned None");
        return None;
    };

    if !(res_heu.objective() == Some(res_opt.crossings())) {
        println!(" HEU!=OPT");
    } else {
        println!(" HEU=OPT");
    }
    let result = match res_heu.objective() == Some(res_opt.crossings()) {
        true => CompletedInstanceResult::HeuEqualsOpt,
        false => CompletedInstanceResult::HeuNotEqualsOpt,
    };
    db.lock()
        .expect("completed instance database poisoned")
        .insert(xs, result);
    Some(result)
}

pub fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os()
        .nth(1)
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| "completed_instances.json".into());
    let db = Arc::new(Mutex::new(CompletedInstances::load(&path)?));
    let interrupt_db = Arc::clone(&db);
    let interrupt_path = path.clone();
    // ctrlc runs this callback on a dedicated thread, not in a raw signal handler.
    // The solver never holds this lock, so an interrupt can save immediately.
    ctrlc::set_handler(move || {
        let db = interrupt_db
            .lock()
            .expect("completed instance database poisoned");
        match db.save(&interrupt_path) {
            Ok(()) => {
                eprintln!("\nSaved database to {}", interrupt_path.display());
                std::process::exit(130);
            }
            Err(error) => {
                eprintln!(
                    "\nCould not save database to {}: {error}. Continuing; press Ctrl-C to retry.",
                    interrupt_path.display()
                );
            }
        }
    })?;
    eprintln!("Database: {} (Ctrl-C to save and exit)", path.display());
    for n_loci in 2..usize::MAX {
        // Release the database lock before processing the missing instances.
        let instances = db
            .lock()
            .expect("completed instance database poisoned")
            .missing_instances(n_loci);
        for xs in instances {
            if process_instance(xs, &db).is_none() {
                break;
            }
        }
    }
    db.lock()
        .expect("completed instance database poisoned")
        .save(&path)?;
    Ok(())
}

#[cfg(test)]
mod ordinal_tests {
    use super::*;
    use eugene_core::plants::dist_array::{
        count_distribute_instances, ordinal_index, DistArrayGenerator,
    };

    #[test]
    fn matches_library_and_generator_order() {
        let mut offset = BigUint::from(0u32);
        for n_loci in 1..=8 {
            for (index, xs) in DistArrayGenerator::new(n_loci).enumerate() {
                let rank = to_ordinal(&xs);
                assert_eq!(rank, &offset + BigUint::from(index + 1), "xs = {xs:?}");
                assert_eq!(rank, &offset + BigUint::from(ordinal_index(&xs)));
            }
            offset += count_distribute_instances(n_loci);
        }
    }

    #[test]
    fn cache_extends_without_changing_previous_counts() {
        let mut counts = OrdinalCounts::new();
        for n in 1..=12 {
            let previous = counts.completions.clone();
            counts.ensure_loci(n);
            for (row, old) in counts.completions.iter().zip(&previous) {
                assert_eq!(&row[..old.len()], old);
            }
            assert_eq!(
                counts.completions[n - 1][0],
                BigUint::from(count_distribute_instances(n))
            );
        }
        let previous = counts.completions.clone();
        counts.ensure_loci(5);
        assert_eq!(counts.completions, previous);
    }

    #[test]
    fn ranks_large_arrays_beyond_usize() {
        let first = DistArray::from((0..30).map(|i| i % 2).collect::<Vec<_>>());
        let last = DistArray::from((0..30).collect::<Vec<_>>());
        let previous_last = DistArray::from((0..29).collect::<Vec<_>>());
        assert_eq!(to_ordinal(&first), to_ordinal(&previous_last) + 1u32);
        let last_rank = to_ordinal(&last);
        assert!(last_rank > to_ordinal(&first));
        assert!(last_rank > BigUint::from(usize::MAX));
    }

    #[test]
    #[should_panic(expected = "a distribute array must be nonempty")]
    fn rejects_empty_arrays() {
        to_ordinal(&DistArray::from(Vec::<usize>::new()));
    }
}

#[cfg(test)]
mod completed_instances_tests {
    use super::*;
    use eugene_core::plants::dist_array::DistArrayGenerator;
    use CompletedInstanceResult::{HeuEqualsOpt, HeuNotEqualsOpt, Timeout};

    #[test]
    fn from_ordinal_after_to_ordinal_is_identity() {
        for xs in (1..=8).flat_map(DistArrayGenerator::new) {
            assert_eq!(from_ordinal(&to_ordinal(&xs)), xs, "xs = {xs:?}");
        }
    }

    #[test]
    fn to_ordinal_after_from_ordinal_is_identity() {
        let small_ordinals = (1u32..=10_000).map(BigUint::from);
        let large_ordinals = [
            BigUint::from(usize::MAX) + 1u32,
            BigUint::from(1u32) << 128usize,
        ];
        for ordinal in small_ordinals.chain(large_ordinals) {
            assert_eq!(
                to_ordinal(&from_ordinal(&ordinal)),
                ordinal,
                "ordinal = {ordinal}"
            );
        }
    }

    #[test]
    fn missing_ranges_match_filtering_for_empty_partial_and_full_databases() {
        let all: Vec<_> = (1..=7).flat_map(DistArrayGenerator::new).collect();
        let mut db = CompletedInstances::new();
        for phase in 0..3 {
            if phase > 0 {
                for (i, xs) in all.iter().enumerate() {
                    if phase == 2 || i % 5 < 3 {
                        db.insert(xs.clone(), [HeuEqualsOpt, Timeout, HeuNotEqualsOpt][i % 3]);
                    }
                }
            }
            for n in 1..=7 {
                let expected: Vec<_> = DistArrayGenerator::new(n)
                    .filter(|xs| db.get(xs).is_none())
                    .collect();
                assert_eq!(db.missing_instances(n).collect::<Vec<_>>(), expected);
            }
        }
    }

    #[test]
    fn two_through_five_loci_keep_a_single_range_after_each_instance() {
        let db = Mutex::new(CompletedInstances::new());
        for xs in (2..=5).flat_map(DistArrayGenerator::new) {
            assert_eq!(process_instance(xs.clone(), &db), Some(HeuEqualsOpt));
            let db = db.lock().unwrap();
            let ranges: Vec<_> = db.ranges.iter().collect();
            assert_eq!(
                ranges.len(),
                1,
                "expected a single range after {xs:?} (ordinal {}), got {ranges:?}",
                to_ordinal(&xs)
            );
        }
    }

    #[test]
    fn saves_and_reloads_json_and_replaces_previous_save() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("results.json");
        let mut db = CompletedInstances::load(&path).unwrap();
        let xs: Vec<_> = DistArrayGenerator::new(4).collect();
        for (x, result) in xs
            .iter()
            .zip([HeuEqualsOpt, HeuEqualsOpt, Timeout, HeuNotEqualsOpt])
        {
            db.insert(x.clone(), result);
        }
        db.save(&path).unwrap();
        assert_eq!(CompletedInstances::load(&path).unwrap(), db);
        db.insert(xs[0].clone(), Timeout);
        db.save(&path).unwrap();
        assert_eq!(CompletedInstances::load(&path).unwrap(), db);
    }

    #[test]
    fn refuses_to_load_invalid_json() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("results.json");
        std::fs::write(&path, "not JSON").unwrap();
        assert!(CompletedInstances::load(&path).is_err());
        assert_eq!(std::fs::read_to_string(path).unwrap(), "not JSON");
    }

    #[test]
    fn canonical_labels_share_a_key_and_timeout_is_not_absence() {
        let mut db = CompletedInstances::new();
        let canonical = DistArray::from(vec![0, 1, 0]);
        assert_eq!(db.get(&canonical), None);
        db.insert(DistArray::from(vec![7, 3, 7]), Timeout);
        assert_eq!(db.get(&canonical), Some(CompletedInstanceResult::Timeout));
        db.insert(canonical, HeuNotEqualsOpt);
        assert_eq!(
            db.get(&DistArray::from(vec![2, 9, 2])),
            Some(CompletedInstanceResult::HeuNotEqualsOpt)
        );
        assert_eq!(db.ranges.len(), 1);
    }

    #[test]
    fn merges_both_neighbors_but_preserves_gaps() {
        let xs: Vec<_> = DistArrayGenerator::new(4).collect();
        let mut db = CompletedInstances::new();
        db.insert(xs[0].clone(), HeuEqualsOpt);
        db.insert(xs[2].clone(), HeuEqualsOpt);
        assert_eq!(db.ranges.len(), 2);
        assert_eq!(db.get(&xs[1]), None);
        db.insert(xs[1].clone(), HeuEqualsOpt);
        assert_eq!(db.ranges.len(), 1);
        let (range, _) = db.ranges.iter().next().unwrap();
        assert_eq!(range.start, to_ordinal(&xs[0]));
        assert_eq!(range.end, to_ordinal(&xs[2]) + 1u32);
    }

    #[test]
    fn overwrites_split_and_then_remerge_ranges() {
        let xs: Vec<_> = DistArrayGenerator::new(4).collect();
        let mut db = CompletedInstances::new();
        for x in &xs {
            db.insert(x.clone(), HeuEqualsOpt);
        }
        db.insert(xs[2].clone(), HeuNotEqualsOpt);
        assert_eq!(db.ranges.len(), 3);
        for (i, x) in xs.iter().enumerate() {
            assert_eq!(
                db.get(x),
                Some(if i == 2 {
                    HeuNotEqualsOpt
                } else {
                    HeuEqualsOpt
                })
            );
        }
        db.insert(xs[2].clone(), HeuEqualsOpt);
        assert_eq!(db.ranges.len(), 1);
    }

    #[test]
    fn merges_across_locus_counts() {
        let mut db = CompletedInstances::new();
        let last = DistArray::from(vec![0, 1, 2]);
        let first = DistArray::from(vec![0, 1, 0, 1]);
        db.insert(last.clone(), HeuEqualsOpt);
        db.insert(first.clone(), HeuEqualsOpt);
        assert_eq!(db.ranges.len(), 1);
        assert_eq!(db.get(&last), db.get(&first));
    }

    #[test]
    fn arbitrary_updates_match_an_uncompressed_map() {
        let xs: Vec<_> = (1..=6).flat_map(DistArrayGenerator::new).collect();
        let mut db = CompletedInstances::new();
        let mut expected = std::collections::BTreeMap::new();
        for step in 0..xs.len() * 3 {
            let x = &xs[(step * 37) % xs.len()];
            let result = [HeuEqualsOpt, HeuNotEqualsOpt, Timeout][step % 3];
            db.insert(x.clone(), result);
            expected.insert(x.clone(), result);
            for key in &xs {
                assert_eq!(db.get(key), expected.get(key).copied());
            }
            let ranges: Vec<_> = db.ranges.iter().collect();
            for pair in ranges.windows(2) {
                assert!(pair[0].0.end <= pair[1].0.start);
                assert!(pair[0].0.end != pair[1].0.start || pair[0].1 != pair[1].1);
            }
        }
    }

    #[test]
    #[should_panic(expected = "a distribute array must be nonempty")]
    fn rejects_empty_keys() {
        CompletedInstances::new().get(&DistArray::from(Vec::<usize>::new()));
    }

    #[test]
    #[should_panic(expected = "adjacent loci must have different labels")]
    fn rejects_keys_outside_the_ordinal_domain() {
        CompletedInstances::new().insert(DistArray::from(vec![0, 0]), HeuEqualsOpt);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use eugene_core::plants::dist_array::DistArrayGenerator;
    use CompletedInstanceResult::HeuEqualsOpt;

    #[test]
    fn first_1000_instances_yield_a_single_range() {
        let db = Arc::new(Mutex::new(CompletedInstances::new()));
        for (i, xs) in (2..)
            .flat_map(DistArrayGenerator::new)
            .enumerate()
            .take(1000)
        {
            process_instance(xs, &db);
            let db = db.lock().expect("completed instance database poisoned");
            let v: Vec<_> = db.ranges.iter().collect();
            let s = 2u8.into();
            let e = (3 + i).into();
            assert_eq!(v, vec![(&(s..e), &HeuEqualsOpt)]);
        }
    }
}
