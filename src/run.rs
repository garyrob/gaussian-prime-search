use crate::hunt::{self, Counts, Plan};
use crate::prime::{candidate_component, PrimeTester};
use rusqlite::{params, Connection, TransactionBehavior};
use serde_json::json;
use std::path::Path;
use std::time::{Duration, Instant};

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
pub struct Settings<'a> {
    pub mode: &'a str,
    pub target: u32,
    pub sieve: u32,
    pub wheel: u32,
    pub block: u64,
    pub workers: usize,
    pub seconds: u64,
    pub blocks: Option<u64>,
    pub start_block: Option<u64>,
    pub database: &'a Path,
}

pub fn search(cfg: &Settings<'_>) -> Result<()> {
    if cfg.workers == 0 || cfg.workers > 256 || cfg.block == 0 || cfg.block > 16_777_216 {
        return Err("workers must be 1..256 and block size 1..16777216".into());
    }
    if cfg.target == 0 || cfg.sieve > 1_000_000 || cfg.wheel > cfg.sieve {
        return Err("invalid target or sieve limits".into());
    }
    let plan = Plan::new(cfg.mode, cfg.target, cfg.sieve, cfg.wheel)?;
    // A failed certifier must be noticed before a long run with no hits.
    if !std::process::Command::new("gp")
        .arg("--version")
        .output()?
        .status
        .success()
    {
        return Err("PARI/GP (gp) is required to certify hits".into());
    }
    let mut db = Connection::open(cfg.database)?;
    db.busy_timeout(Duration::from_secs(0))?;
    let key = format!(
        "v1/{}/{}/{}/{}/{}",
        cfg.mode, cfg.target, cfg.sieve, cfg.wheel, cfg.block
    );
    {
        let tx = db.transaction_with_behavior(TransactionBehavior::Immediate)?;
        tx.execute_batch("CREATE TABLE IF NOT EXISTS run (id INTEGER PRIMARY KEY CHECK(id=1), config TEXT NOT NULL, next_block INTEGER NOT NULL, placements INTEGER NOT NULL, survivors INTEGER NOT NULL, prime_tests INTEGER NOT NULL);
            CREATE TABLE IF NOT EXISTS results (x TEXT NOT NULL, y TEXT NOT NULL, size INTEGER NOT NULL, bird_sites INTEGER NOT NULL, record TEXT NOT NULL, PRIMARY KEY(x,y));")?;
        if cfg.start_block.is_some()
            && tx.query_row("SELECT count(*) FROM run", [], |r| r.get::<_, i64>(0))? != 0
        {
            return Err("--start-block is only for a fresh checkpoint".into());
        }
        tx.execute(
            "INSERT OR IGNORE INTO run VALUES(1,?1,?2,0,0,0)",
            params![key, cfg.start_block.unwrap_or(0)],
        )?;
        let existing: String =
            tx.query_row("SELECT config FROM run WHERE id=1", [], |r| r.get(0))?;
        if existing != key {
            return Err(format!("checkpoint config {existing} differs from {key}; use a different --db or the original search options").into());
        }
        tx.commit()?;
    }
    let began = Instant::now();
    let mut done = 0u64;
    let mut total = Counts::default();
    let mut report = began;
    let first: u64 = db.query_row("SELECT next_block FROM run WHERE id=1", [], |r| r.get(0))?;
    eprintln!(
        "mode={} target={} workers={} wheel={} classes={} resume_block={first}",
        cfg.mode,
        cfg.target,
        cfg.workers,
        plan.wheel_modulus(),
        plan.class_count()
    );
    let stop = cfg.blocks.unwrap_or(u64::MAX);
    let mut round_blocks = 32 * cfg.workers as u64;
    while done < stop && began.elapsed() < Duration::from_secs(cfg.seconds) {
        // Each round is a single transaction. On interruption, the whole uncommitted
        // round is retried, including any hits it found. The write lock also
        // prevents simultaneous invocations from advancing the same checkpoint.
        let round_started = Instant::now();
        let tx = db.transaction_with_behavior(TransactionBehavior::Immediate)?;
        let start: u64 = tx.query_row("SELECT next_block FROM run WHERE id=1", [], |r| r.get(0))?;
        // Batch several classes in each worker to amortize thread creation/commits.
        let width = (stop - done).min(round_blocks);
        let end = start
            .checked_add(width)
            .ok_or("checkpoint index overflow")?;
        let found = std::thread::scope(|scope| -> std::result::Result<Vec<_>, String> {
            let mut joins = Vec::new();
            for worker in 0..cfg.workers.min(width as usize) {
                let plan = &plan;
                joins.push(scope.spawn(move || -> std::result::Result<_, String> {
                    let mut tester = PrimeTester::new();
                    let mut totals = Counts::default();
                    let mut seeds = std::collections::BTreeSet::new();
                    for job in ((start + worker as u64)..end).step_by(cfg.workers) {
                        let (stats, hits) = plan.block(job, cfg.block, &mut tester)?;
                        totals.add(stats);
                        seeds.extend(hits);
                    }
                    Ok((totals, seeds))
                }));
            }
            joins
                .into_iter()
                .map(|h| h.join().map_err(|_| "search worker panicked".to_string())?)
                .collect()
        })?;
        let mut counts = Counts::default();
        let mut announced = Vec::new();
        for (stats, seeds) in found {
            counts.add(stats);
            for seed in seeds {
                let Some(comp) = candidate_component(seed)? else {
                    continue;
                };
                if comp.members.binary_search(&(2, 1)).is_ok() {
                    continue;
                }
                let bird_sites = plan.bird_count(seed, &comp)?;
                if bird_sites.unwrap_or(comp.members.len()) < cfg.target as usize {
                    continue;
                }
                let p = comp.members[0];
                let value = hunt::record(&comp, seed, bird_sites);
                let changed=tx.execute("INSERT INTO results VALUES(?1,?2,?3,?4,?5) ON CONFLICT(x,y) DO UPDATE SET bird_sites=excluded.bird_sites, record=excluded.record WHERE excluded.bird_sites>results.bird_sites",
                    params![p.0.to_string(),p.1.to_string(),comp.members.len() as u64,bird_sites.unwrap_or(0) as u64,value.to_string()])?;
                if changed > 0 {
                    announced.push((seed, comp.members.len(), bird_sites));
                }
            }
        }
        tx.execute("UPDATE run SET next_block=?1, placements=placements+?2, survivors=survivors+?3, prime_tests=prime_tests+?4 WHERE id=1",params![end,counts.placements,counts.survivors,counts.prime_tests])?;
        tx.commit()?;
        for (seed, size, bird) in announced {
            let mut notice =
                json!({"certified_size":size,"seed":[seed.0.to_string(),seed.1.to_string()]});
            if let Some(count) = bird {
                notice["connected_bird_sites"] = json!(count);
            }
            println!("{notice}");
        }
        total.add(counts);
        done += width;
        // Keep durable commits about a second apart during sustained runs.
        // Limit each adjustment so a short timing sample cannot create a huge round.
        let elapsed = round_started.elapsed().as_secs_f64().max(0.000_001);
        let estimated = (width as f64 / elapsed) as u64;
        round_blocks = estimated.clamp((width / 4).max(1), width.saturating_mul(4));
        if report.elapsed() >= Duration::from_secs(30) {
            eprintln!(
                "checkpoint block {end}; {} placements this run",
                total.placements
            );
            report = Instant::now();
        }
    }
    eprintln!(
        "completed {done} blocks, {} placements, {} sieve survivors, {} GMP calls, {:.3} seconds",
        total.placements,
        total.survivors,
        total.prime_tests,
        began.elapsed().as_secs_f64()
    );
    Ok(())
}

pub fn results(path: &Path, size: Option<u32>) -> Result<()> {
    let db = Connection::open_with_flags(path, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let mut stmt =
        db.prepare("SELECT record FROM results WHERE (?1 IS NULL OR size=?1) ORDER BY size DESC, bird_sites DESC, x, y")?;
    for s in stmt.query_map([size], |r| r.get::<_, String>(0))? {
        println!("{}", s?);
    }
    Ok(())
}
