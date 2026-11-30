// Parallel maps over units on a persistent rayon pool (work stealing, so a few large
// schools don't leave the other threads idle), with per-task scratch buffers made
// once by `init` and reused across the units a task processes. The pool is built the
// first time a given number of threads is asked for and kept for later calls; v1
// spawned fresh OS threads on every likelihood evaluation. Results come back in unit
// order, so sums over them don't depend on the number of threads.

use rayon::prelude::*;
use std::sync::{Arc, Mutex, OnceLock};

/// the pool currently in use and its thread count
type SharedPool = Mutex<Option<(usize, Arc<rayon::ThreadPool>)>>;

static POOL: OnceLock<SharedPool> = OnceLock::new();

pub fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    let cell = POOL.get_or_init(|| Mutex::new(None));
    let mut g = cell.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((n, p)) = g.as_ref() {
        if *n == threads {
            return p.clone();
        }
    }
    let p = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("thread pool"));
    *g = Some((threads, p.clone()));
    p
}

/// f(scratch, k) for k in 0..n, on `threads` threads (in order on one)
pub fn map_units<S, I, F>(n: usize, threads: usize, init: I, f: F) -> Vec<f64>
where
    I: Fn() -> S + Sync + Send,
    F: Fn(&mut S, usize) -> f64 + Sync + Send,
{
    if threads <= 1 || n <= 1 {
        let mut s = init();
        return (0..n).map(|k| f(&mut s, k)).collect();
    }
    pool(threads).install(|| (0..n).into_par_iter().map_init(&init, |s, k| f(s, k)).collect())
}
