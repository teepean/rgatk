//! Idle workers helping with a heavy region ([`rgatk_hc::help`]): `run_chunks` gives what running
//! its units in order on one thread gives, with no helper, one or many, through errors and panics;
//! the owner of a region never waits for a helper to start; a run whose regions are all split
//! still ends; a cancelled run ends promptly; and read likelihoods split into one read per unit
//! equal the unsplit ones bit for bit.
//!
//! The pools are real runs: [`run_ordered`] with `workers` worker threads and a few synthetic
//! regions, whose region stage calls `run_chunks` with the helpers it is given. A region that runs
//! alone has `workers - 1` helpers. Every pool runs under a watchdog, so a deadlock fails the test
//! instead of hanging it. A panic of a shared unit is printed once, by the calling thread when its
//! region's turn comes, and not at all when an earlier error ends the run.

mod common;

use std::any::Any;
use std::collections::HashSet;
use std::ops::Range;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{mpsc, Arc, Condvar, Mutex};
use std::thread::ThreadId;
use std::time::{Duration, Instant};

use common::XorShift64;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::threads::Threads;
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::help::{run_chunks, HelpCounts, Helpers};
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::par::{run_ordered, PoolStats, ResultBytes, RngMode, Window};
use rgatk_hc::read_likelihood_engine::{
    compute_read_likelihoods, compute_read_likelihoods_with, LikelihoodSplit,
};
use rgatk_hc::{AssemblyRegion, CigarOp, HcError, HcRead, RegionRunStats, RegionSpan};
use rgatk_java::random::JavaRandom;

/// How long a pool may run before the test calls it a deadlock.
const WATCHDOG: Duration = Duration::from_secs(60);

/// Region `i` of a pool (its index is its start).
fn region(i: usize) -> AssemblyRegion {
    let at = i as i32 + 1;
    AssemblyRegion::new(
        RegionSpan {
            contig: 0,
            start: at,
            end: at,
            active: true,
        },
        0,
        1 << 20,
    )
}

/// A pool's result as [`run_ordered`] holds it, weighing nothing: the window's byte budget never
/// holds a pool back.
struct Weightless<R>(R);

impl<R> ResultBytes for Weightless<R> {
    fn result_bytes(&self) -> usize {
        0
    }
}

/// `work` on regions `0..regions` through [`run_ordered`] with `workers` worker threads: the
/// results in region order and the run's helper statistics.
fn pool<R: Send>(
    workers: usize,
    regions: usize,
    cancel: &CancelFlag,
    work: impl Fn(usize, &Helpers<'_>) -> Result<R, HcError> + Sync,
) -> Result<(Vec<R>, PoolStats), HcError> {
    let mut out = Vec::new();
    let (_, _, stats) = run_ordered(
        Threads::new(workers).unwrap(),
        cancel,
        JavaRandom::new(1),
        RngMode::ReaderOnly,
        Window::default(),
        |_, sink| {
            for i in 0..regions {
                sink(region(i), i as u64)?;
            }
            Ok(RegionRunStats::default())
        },
        |_| None,
        |r: &AssemblyRegion, helpers: &Helpers<'_>| {
            work(r.span.start as usize - 1, helpers).map(Weightless)
        },
        |Weightless(result), turn| {
            drop(turn);
            out.push(result);
            Ok(())
        },
    )?;
    Ok((out, stats))
}

/// `f()` on a thread of its own; a panic in `f` is raised again here, and no result within
/// [`WATCHDOG`] is a deadlock (the thread is left behind).
fn watched<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(catch_unwind(AssertUnwindSafe(f)));
    });
    match rx.recv_timeout(WATCHDOG) {
        Ok(Ok(value)) => value,
        Ok(Err(panic)) => std::panic::resume_unwind(panic),
        Err(_) => panic!("no result within {WATCHDOG:?}: a deadlock"),
    }
}

/// The message of a panic payload (`panic!` with a literal or with arguments).
fn panic_message(payload: &(dyn Any + Send)) -> Option<String> {
    payload
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()))
}

/// A count that threads raise and wait on.
#[derive(Default)]
struct Gate {
    count: Mutex<usize>,
    cv: Condvar,
}

impl Gate {
    /// One more.
    fn open(&self) {
        *self.count.lock().unwrap() += 1;
        self.cv.notify_all();
    }

    /// Waits until the count is at least `until`: an error naming `what` after `timeout`.
    fn wait(&self, until: usize, timeout: Duration, what: &str) -> Result<(), HcError> {
        let (n, wait) = self
            .cv
            .wait_timeout_while(self.count.lock().unwrap(), timeout, |n| *n < until)
            .unwrap();
        if wait.timed_out() {
            return Err(HcError::Internal(format!("{what}: {} of {until}", *n)));
        }
        Ok(())
    }
}

/// A short pause, so that units overlap and helpers take some of them.
fn pause(unit: usize) {
    std::thread::sleep(Duration::from_micros(150 + 40 * (unit % 5) as u64));
}

/// A long pause for the first failing unit of a case, so that with helpers a later unit fails
/// first in time.
fn slow() {
    std::thread::sleep(Duration::from_millis(30));
}

/// What [`chunk_cases`] saw: the result of `run_chunks`, or the message of the panic it raised.
type Seen = Result<Result<Vec<usize>, String>, Option<String>>;

/// `run_chunks(helpers, units, f)`, as [`Seen`].
fn seen(
    helpers: &Helpers<'_>,
    units: usize,
    f: impl Fn(usize) -> Result<usize, HcError> + Send + Sync + 'static,
) -> Seen {
    match catch_unwind(AssertUnwindSafe(|| run_chunks(helpers, units, f))) {
        Ok(result) => Ok(result.map_err(|e| e.to_string())),
        Err(panic) => Err(panic_message(&*panic)),
    }
}

/// The four cases of [`run_chunks_equals_sequential`] with `helpers`.
fn chunk_cases(helpers: &Helpers<'_>) -> Vec<Seen> {
    let fail = |u: usize| HcError::Variant(format!("unit {u} failed"));
    vec![
        // 100 units returning u * 3
        seen(helpers, 100, |u| {
            pause(u);
            Ok(u * 3)
        }),
        // units 7 and 40 fail: unit 7's error
        seen(helpers, 100, move |u| {
            pause(u);
            if u == 7 {
                slow();
            }
            if u == 7 || u == 40 {
                return Err(fail(u));
            }
            Ok(u)
        }),
        // unit 9 panics, unit 12 fails: unit 9's panic
        seen(helpers, 100, move |u| {
            pause(u);
            if u == 9 {
                slow();
                panic!("boom in unit {u}");
            }
            if u == 12 {
                return Err(fail(u));
            }
            Ok(u)
        }),
        // unit 9 fails, unit 12 panics: unit 9's error
        seen(helpers, 100, move |u| {
            pause(u);
            if u == 9 {
                slow();
                return Err(fail(u));
            }
            if u == 12 {
                panic!("boom in unit {u}");
            }
            Ok(u)
        }),
    ]
}

/// What `(0..units).map(f).collect()` gives for the cases of [`chunk_cases`].
fn sequential_cases() -> Vec<Seen> {
    vec![
        Ok(Ok((0..100).map(|u| u * 3).collect())),
        Ok(Err("unit 7 failed".to_string())),
        Err(Some("boom in unit 9".to_string())),
        Ok(Err("unit 9 failed".to_string())),
    ]
}

/// `run_chunks` with no helpers at all, and in a pool with 0, 1 and 7 helper threads, gives what
/// running the units in order on one thread gives: every value in unit order, the first error in
/// unit order, or the panic of the first failing unit with its message.
#[test]
fn run_chunks_equals_sequential() {
    let expected = sequential_cases();
    assert_eq!(chunk_cases(&Helpers::none()), expected, "no helpers");
    assert!(Helpers::none().is_none());
    for helpers in [0, 1, 7] {
        let (seen, _) = watched(move || {
            pool(helpers + 1, 1, &CancelFlag::new(), |_, h| {
                assert!(!h.is_none(), "a pool's region gets its helpers");
                Ok(chunk_cases(h))
            })
            .unwrap()
        });
        assert_eq!(seen, vec![expected.clone()], "{helpers} helpers");
    }
}

/// Every other worker is busy in a region of its own until the test releases it, which it does
/// only once `run_chunks` has returned: the owner runs all 50 units itself and never waits for a
/// helper.
#[test]
fn the_owner_finishes_with_no_helper() {
    const WORKERS: usize = 4;
    let started = Arc::new(Gate::default());
    let released = Arc::new(Gate::default());
    let (values, ran, owner) = watched(move || {
        let (out, _) = pool(WORKERS, WORKERS, &CancelFlag::new(), |i, h| {
            if i > 0 {
                started.open();
                released.wait(1, WATCHDOG, "the barrier was never released")?;
                return Ok(None);
            }
            started.wait(WORKERS - 1, WATCHDOG, "the other regions did not start")?;
            let ran = Arc::new(Mutex::new(Vec::new()));
            let record = Arc::clone(&ran);
            let values = run_chunks(h, 50, move |u| {
                std::thread::sleep(Duration::from_millis(1));
                record.lock().unwrap().push(std::thread::current().id());
                Ok(u * 2)
            });
            released.open();
            let ran = ran.lock().unwrap().clone();
            Ok(Some((values, ran, std::thread::current().id())))
        })
        .unwrap();
        out.into_iter().next().unwrap().unwrap()
    });
    assert_eq!(values.unwrap(), (0..50).map(|u| u * 2).collect::<Vec<_>>());
    assert_eq!(ran.len(), 50);
    assert!(ran.iter().all(|&t| t == owner), "a busy worker ran a unit");
}

/// One region of 32 units of 20 ms on 4 workers: the 3 idle workers run some of them, and the
/// statistics count them.
#[test]
fn idle_workers_run_units() {
    let ((ran, owner), stats) = watched(|| {
        let (mut out, stats) = pool(4, 1, &CancelFlag::new(), |_, h| {
            let ran = Arc::new(Mutex::new(Vec::new()));
            let record = Arc::clone(&ran);
            let values = run_chunks(h, 32, move |u| {
                std::thread::sleep(Duration::from_millis(20));
                record.lock().unwrap().push(std::thread::current().id());
                Ok(u)
            })?;
            assert_eq!(values, (0..32).collect::<Vec<_>>());
            let ran: Vec<ThreadId> = ran.lock().unwrap().clone();
            Ok((ran, std::thread::current().id()))
        })
        .unwrap();
        (out.remove(0), stats)
    });
    let threads: HashSet<ThreadId> = ran.iter().copied().collect();
    assert!(
        threads.len() >= 2,
        "only {} thread ran units",
        threads.len()
    );
    let by_helpers = ran.iter().filter(|&&t| t != owner).count() as u64;
    assert_eq!(
        stats.helpers,
        HelpCounts {
            regions_shared: 1,
            units: 32,
            units_by_helpers: by_helpers
        }
    );
    assert_eq!(
        stats.reader_wait,
        Duration::ZERO,
        "reader-only mode never waits"
    );
}

/// Two workers each own a split region at the same time: both have taken their region before
/// either publishes its units, and neither returns to the queue before both are done, so no
/// worker is ever idle to help. Both regions finish, with every value, every unit run by its
/// region's owner.
#[test]
fn all_workers_own_split_regions() {
    let started = Arc::new(Gate::default());
    let finished = Arc::new(Gate::default());
    let (out, stats) = watched(move || {
        pool(2, 2, &CancelFlag::new(), |i, h| {
            started.open();
            started.wait(2, WATCHDOG, "the other region did not start")?;
            let owner = std::thread::current().id();
            let values = run_chunks(h, 16, move |u| {
                std::thread::sleep(Duration::from_millis(10));
                Ok((i, u, std::thread::current().id() == owner))
            });
            finished.open();
            finished.wait(2, WATCHDOG, "the other region did not finish")?;
            values
        })
        .unwrap()
    });
    let expected: Vec<Vec<(usize, usize, bool)>> = (0..2)
        .map(|i| (0..16).map(|u| (i, u, true)).collect())
        .collect();
    assert_eq!(out, expected);
    assert_eq!(
        stats.helpers,
        HelpCounts {
            regions_shared: 2,
            units: 32,
            units_by_helpers: 0
        }
    );
}

// ---------------------------------------------------------------- split read likelihoods

const BASES: &[u8; 4] = b"ACGT";

/// A number in `lo..=hi`.
fn between(rng: &mut XorShift64, lo: usize, hi: usize) -> usize {
    lo + (rng.next_u64() % (hi - lo + 1) as u64) as usize
}

fn random_base(rng: &mut XorShift64) -> u8 {
    BASES[between(rng, 0, 3)]
}

/// A read named `name` of `bases` and `quals`, mapping quality `mapq`, without tags.
fn read(name: String, bases: Vec<u8>, quals: Vec<u8>, mapq: u8) -> HcRead {
    HcRead {
        name: name.into_bytes(),
        flags: 0,
        contig: 0,
        start: 1,
        end: bases.len() as i32,
        cigar: vec![(CigarOp::Match, bases.len() as u32)],
        bases,
        quals,
        mapq,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: Default::default(),
    }
}

/// A generated region: 1 to 24 haplotypes (one reference, the others with a few substitutions,
/// insertions or deletions), and 2 to 300 reads, each a piece of a haplotype with perhaps one
/// error, or (one in ten) random bases, which are poorly modelled.
fn generated_region(rng: &mut XorShift64, index: usize) -> (Vec<Haplotype>, Vec<Arc<HcRead>>) {
    let ref_len = between(rng, 30, 120);
    let reference: Vec<u8> = (0..ref_len).map(|_| random_base(rng)).collect();
    let n_haps = between(rng, 1, 24);
    let ref_at = between(rng, 0, n_haps - 1);
    let mut haplotypes = Vec::with_capacity(n_haps);
    for h in 0..n_haps {
        let mut bases = reference.clone();
        if h != ref_at {
            for _ in 0..between(rng, 1, 4) {
                let at = between(rng, 0, bases.len() - 1);
                match between(rng, 0, 2) {
                    0 => bases[at] = random_base(rng),
                    1 => bases.insert(at, random_base(rng)),
                    _ => {
                        bases.remove(at);
                    }
                }
            }
        }
        haplotypes.push(Haplotype::new(&bases, h == ref_at));
    }
    let n_reads = between(rng, 2, 300);
    let mut reads = Vec::with_capacity(n_reads);
    for r in 0..n_reads {
        let hap = &haplotypes[between(rng, 0, n_haps - 1)].bases;
        let len = between(rng, 10, hap.len().min(100));
        let bases = if between(rng, 0, 9) == 0 {
            (0..len).map(|_| random_base(rng)).collect()
        } else {
            let start = between(rng, 0, hap.len() - len);
            let mut bases = hap[start..start + len].to_vec();
            if between(rng, 0, 2) == 0 {
                let at = between(rng, 0, len - 1);
                bases[at] = random_base(rng);
            }
            bases
        };
        let quals = (0..len).map(|_| between(rng, 2, 41) as u8).collect();
        let mapq = [255, 60, 30, 10][between(rng, 0, 3)];
        reads.push(Arc::new(read(format!("g{index}r{r}"), bases, quals, mapq)));
    }
    (haplotypes, reads)
}

/// The collections hold the same reads in the same order (the same objects), the same filtered
/// reads, and the same likelihoods bit for bit.
fn assert_same(split: &AlleleLikelihoods<usize>, whole: &AlleleLikelihoods<usize>, what: &str) {
    assert_eq!(split.alleles, whole.alleles, "{what}: alleles");
    assert_eq!(split.reference_index, whole.reference_index, "{what}");
    let same_reads = |a: &[Arc<HcRead>], b: &[Arc<HcRead>]| {
        a.len() == b.len() && a.iter().zip(b).all(|(x, y)| Arc::ptr_eq(x, y))
    };
    assert!(
        same_reads(&split.evidence, &whole.evidence),
        "{what}: evidence"
    );
    assert!(
        same_reads(&split.filtered_evidence(), &whole.filtered_evidence()),
        "{what}: filtered evidence"
    );
    let bits = |l: &AlleleLikelihoods<usize>| -> Vec<Vec<u64>> {
        l.values
            .iter()
            .map(|row| row.iter().map(|v| v.to_bits()).collect())
            .collect()
    };
    assert_eq!(bits(split), bits(whole), "{what}: likelihoods");
}

/// 40 generated regions through `compute_read_likelihoods_with`, split into one read per unit,
/// with 0, 1 and 7 helpers: each equals the never-split computation (values, evidence order and
/// filtered evidence), which `compute_read_likelihoods` equals too.
#[test]
fn split_likelihoods_equal_unsplit() {
    let mut rng = XorShift64::new(common::SEED);
    let regions: Arc<Vec<_>> = Arc::new((0..40).map(|i| generated_region(&mut rng, i)).collect());
    // The oracle is never split, whatever the region's size.
    let never = LikelihoodSplit {
        min_work: u64::MAX,
        unit_work: u64::MAX,
    };
    let whole: Vec<AlleleLikelihoods<usize>> = regions
        .iter()
        .map(|(haps, reads)| {
            compute_read_likelihoods_with(haps, reads, &Helpers::none(), never).unwrap()
        })
        .collect();
    for (i, ((haps, reads), w)) in regions.iter().zip(&whole).enumerate() {
        let plain = compute_read_likelihoods(haps, reads).unwrap();
        assert_same(&plain, w, &format!("region {i}, compute_read_likelihoods"));
    }
    let kept: usize = whole.iter().map(|l| l.evidence_count()).sum();
    let filtered: usize = whole.iter().map(|l| l.filtered_evidence_count()).sum();
    assert!(kept > 0 && filtered > 0, "kept {kept}, filtered {filtered}");
    let every_read = LikelihoodSplit {
        min_work: 0,
        unit_work: 1,
    };
    for helpers in [0, 1, 7] {
        let regions = Arc::clone(&regions);
        let (mut split, stats) = watched(move || {
            pool(helpers + 1, 1, &CancelFlag::new(), |_, h| {
                regions
                    .iter()
                    .map(|(haps, reads)| compute_read_likelihoods_with(haps, reads, h, every_read))
                    .collect::<Result<Vec<_>, _>>()
            })
            .unwrap()
        });
        let split = split.remove(0);
        assert_eq!(stats.helpers.regions_shared, 40, "{helpers} helpers");
        for (i, (s, w)) in split.iter().zip(&whole).enumerate() {
            assert_same(s, w, &format!("region {i}, {helpers} helpers"));
        }
    }
}

/// The units of a region that is not split: one, of `reads`.
fn one_unit(reads: Range<usize>) -> Vec<Range<usize>> {
    vec![reads]
}

/// How [`LikelihoodSplit`] cuts a region's reads into units of consecutive whole reads.
#[test]
fn likelihood_split_units() {
    let default = LikelihoodSplit::default();
    assert_eq!(
        default,
        LikelihoodSplit {
            min_work: 8_000_000,
            unit_work: 1_000_000
        }
    );
    // 100 reads of 100 bases against 500 haplotype bases: 5M cells, below the threshold
    assert_eq!(default.units(vec![100; 100], 500), one_unit(0..100));
    // below the threshold, reads that would each fill a unit still make one unit
    let small = LikelihoodSplit {
        min_work: 1_000,
        unit_work: 10,
    };
    assert_eq!(small.units(vec![5; 4], 10), one_unit(0..4));
    // 200 such reads: 10M cells, in units of 20 reads (1M cells)
    let twenty: Vec<Range<usize>> = (0..10).map(|u| u * 20..u * 20 + 20).collect();
    assert_eq!(default.units(vec![100; 200], 500), twenty);
    // the last unit may be smaller
    let units = default.units(vec![100; 210], 500);
    assert_eq!((units.len(), units.last()), (11, Some(&(200..210))));
    // a unit closes at the read that brings it to the unit's work
    let units = default.units(vec![150; 200], 500);
    assert!(units[..units.len() - 1].iter().all(|u| u.len() == 14));
    // one read per unit
    let every = LikelihoodSplit {
        min_work: 0,
        unit_work: 1,
    };
    assert_eq!(every.units(vec![5; 3], 10), vec![0..1, 1..2, 2..3]);
    // a read without bases has no work: it joins the unit of the read after it
    assert_eq!(every.units(vec![0, 5, 0, 5, 0], 10), vec![0..2, 2..4, 4..5]);
    // one read, one unit; no reads, no units
    assert_eq!(every.units(vec![5], 10), one_unit(0..1));
    assert_eq!(every.units(Vec::new(), 10), Vec::<Range<usize>>::new());
}

// ---------------------------------------------------------------- failures

/// The threads that ran a failing unit, each with its region's owner.
type FailedOn = Arc<Mutex<Vec<(ThreadId, ThreadId)>>>;

/// How long an owner's unit waits for a helper's unit to have failed ([`panics_on_helpers`]).
const HELPER_WAIT: Duration = Duration::from_secs(10);

/// Region `region` as 24 units that panic ("boom in region <region>") when a helper runs them;
/// the owner's own units first wait (at most [`HELPER_WAIT`]) until a helper's unit has failed,
/// then succeed. So the region's first failing unit is always a helper's, and its panic crosses
/// threads twice: from the helper to the owner, and from the owner to the calling thread. Every
/// failing unit's thread is kept in `failed_on`, with the owner's.
fn panics_on_helpers(h: &Helpers<'_>, region: usize, failed_on: &FailedOn) -> Result<(), HcError> {
    let owner = std::thread::current().id();
    let helped = Arc::new(Gate::default());
    let failed_on = Arc::clone(failed_on);
    run_chunks(h, 24, move |u| {
        let here = std::thread::current().id();
        if here == owner {
            helped.wait(1, HELPER_WAIT, "no helper ran a unit")?;
            return Ok(u);
        }
        std::thread::sleep(Duration::from_millis(2));
        failed_on.lock().unwrap().push((here, owner));
        helped.open();
        panic!("boom in region {region}")
    })
    .map(|_| ())
}

/// Through a run with 4 workers: region 3's units panic on helpers ([`panics_on_helpers`]) and
/// region 5 fails at once. The run raises region 3's panic, thrown on a helper thread, with its
/// message; a second run of the same size afterwards still completes.
#[test]
fn a_helper_panic_is_raised_in_region_order() {
    let failed_on = FailedOn::default();
    let record = Arc::clone(&failed_on);
    let ran = watched(move || {
        catch_unwind(AssertUnwindSafe(|| {
            pool(4, 8, &CancelFlag::new(), |i, h| match i {
                3 => panics_on_helpers(h, i, &record),
                5 => Err(HcError::Variant(format!("injected in region {i}"))),
                _ => run_chunks(h, 8, Ok).map(|_| ()),
            })
        }))
        .map(|r| r.map(|_| ()).map_err(|e| e.to_string()))
        .map_err(|panic| panic_message(&*panic))
    });
    assert_eq!(ran, Err(Some("boom in region 3".to_string())));
    let failed_on = failed_on.lock().unwrap();
    assert!(!failed_on.is_empty(), "no unit failed");
    assert!(
        failed_on.iter().all(|(thread, owner)| thread != owner),
        "the owner ran a failing unit"
    );
    let (out, _) = watched(|| pool(4, 8, &CancelFlag::new(), |_, h| run_chunks(h, 8, Ok)).unwrap());
    assert_eq!(out, vec![(0..8).collect::<Vec<usize>>(); 8]);
}

/// Set in the child process of [`a_shared_panic_prints_only_when_its_turn_comes`].
const CHILD: &str = "RGATK_HC_HELP_TEST_CHILD";

/// The runs of [`a_shared_panic_prints_only_when_its_turn_comes`], in its child process, with a
/// marker on stderr after each.
fn shared_panic_runs_in_child() {
    // Region 1 fails slowly while region 3's units all panic: region 1's error ends the run and
    // region 3's panic is dropped.
    let dropped = pool(4, 6, &CancelFlag::new(), |i, h| match i {
        1 => {
            std::thread::sleep(Duration::from_millis(300));
            Err(HcError::Variant(format!("injected in region {i}")))
        }
        3 => run_chunks(h, 24, move |_| -> Result<(), HcError> {
            std::thread::sleep(Duration::from_millis(2));
            panic!("boom in region {i}")
        })
        .map(|_| ()),
        _ => Ok(()),
    });
    let error = dropped.err().map(|e| e.to_string());
    assert_eq!(error.as_deref(), Some("injected in region 1"));
    eprintln!("MARK dropped");
    // Region 2 is slow and says when it is done while region 3's units panic on helpers: region
    // 3's panic is raised when its turn comes, after region 2.
    let failed_on = FailedOn::default();
    let reached = catch_unwind(AssertUnwindSafe(|| {
        pool(4, 6, &CancelFlag::new(), |i, h| match i {
            2 => {
                std::thread::sleep(Duration::from_millis(300));
                eprintln!("MARK region 2 done");
                Ok(())
            }
            3 => panics_on_helpers(h, i, &failed_on),
            _ => Ok(()),
        })
    }));
    let message = reached.err().and_then(|panic| panic_message(&*panic));
    assert_eq!(message.as_deref(), Some("boom in region 3"));
    eprintln!("MARK reached");
}

/// The panic of a shared region's unit is printed once, by the calling thread when the region's
/// turn comes, and not at all when an earlier region's error ends the run first. The stderr is
/// seen by running this test again in a child process, with [`CHILD`] set.
#[test]
fn a_shared_panic_prints_only_when_its_turn_comes() {
    if std::env::var_os(CHILD).is_some() {
        shared_panic_runs_in_child();
        return;
    }
    let out = watched(|| {
        Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "a_shared_panic_prints_only_when_its_turn_comes",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(CHILD, "1")
            .env("RUST_BACKTRACE", "0")
            .output()
            .unwrap()
    });
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "child failed: {stderr}");
    let at = |mark: &str| {
        stderr
            .find(mark)
            .unwrap_or_else(|| panic!("no {mark:?} in {stderr}"))
    };
    let (dropped, region_2, reached) = (
        at("MARK dropped"),
        at("MARK region 2 done"),
        at("MARK reached"),
    );
    assert!(dropped < region_2 && region_2 < reached, "{stderr}");
    assert!(
        !stderr[..region_2].contains("boom in region 3"),
        "printed for a dropped panic, or before its turn: {stderr}"
    );
    assert_eq!(
        stderr[region_2..reached]
            .matches("boom in region 3")
            .count(),
        1,
        "{stderr}"
    );
    assert!(!stderr[reached..].contains("boom in region 3"), "{stderr}");
}

/// A region of 200 units of 50 ms on 2 workers (10 s of work alone, 5 s with the helper),
/// cancelled after 100 ms: the run returns `Interrupted` well within 5 s, and no unit runs once
/// it has returned (every thread has joined).
#[test]
fn cancel_while_split_ends_the_run() {
    let started = Arc::new(AtomicUsize::new(0));
    let running = Arc::new(AtomicUsize::new(0));
    let (started_in, running_in) = (Arc::clone(&started), Arc::clone(&running));
    let (result, elapsed) = watched(move || {
        let cancel = CancelFlag::new();
        let canceller = {
            let cancel = cancel.clone();
            std::thread::spawn(move || {
                std::thread::sleep(Duration::from_millis(100));
                cancel.cancel();
            })
        };
        let start = Instant::now();
        let result = pool(2, 1, &cancel, |_, h| {
            let (started, running) = (Arc::clone(&started_in), Arc::clone(&running_in));
            run_chunks(h, 200, move |u| {
                started.fetch_add(1, Ordering::SeqCst);
                running.fetch_add(1, Ordering::SeqCst);
                std::thread::sleep(Duration::from_millis(50));
                running.fetch_sub(1, Ordering::SeqCst);
                Ok(u)
            })
        });
        let elapsed = start.elapsed();
        canceller.join().unwrap();
        (result.map(|_| ()), elapsed)
    });
    assert!(
        matches!(result, Err(HcError::Interrupted)),
        "{:?}",
        result.err()
    );
    assert!(elapsed < Duration::from_secs(5), "took {elapsed:?}");
    assert_eq!(running.load(Ordering::SeqCst), 0, "a unit still runs");
    let before = started.load(Ordering::SeqCst);
    assert!(before < 200, "every unit ran");
    std::thread::sleep(Duration::from_millis(150));
    assert_eq!(
        started.load(Ordering::SeqCst),
        before,
        "a unit started after the run returned"
    );
}
