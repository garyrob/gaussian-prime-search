mod bird;
mod box_search;
mod hunt;
mod prime;
mod run;
mod search;
use prime::PrimeTester;
use run::Result;
use std::{collections::BTreeMap, env, path::Path, str::FromStr};

const HELP: &str = r#"gauss-hunt searches for fixed checker-connected Gaussian primes.
  gauss-hunt search [--mode general|diagonal-wide|axis|axis-mirror|axis-wide|axis-wide-mirror|bird|bird-mirror] [--target N] [--hours H | --seconds S]
                    [--threads N] [--db file] [--blocks N] [--start-block N] [--block-size N] [--sieve N] [--wheel N]
  gauss-hunt results [--db file] [--size N]
  gauss-hunt verify X Y
  gauss-hunt box XMIN XMAX YMIN YMAX [--target N] [--include-central]
  gauss-hunt self-check

Diagonal modes default to target 24; axis and bird modes default to 23. A run lasts 60 seconds unless
--hours, --seconds or --blocks is given. With --blocks and no time limit, it runs until those blocks are done.
The same database resumes the same configuration. Use a separate DB when changing the shape,
target, block size or sieve cutoffs. A fixed block count is additional work for this invocation.
Box bounds are inclusive. Results --size N filters by exact certified component size.
Results and verify emit JSON with exact decimal-string coordinates."#;

struct Options(BTreeMap<String, String>);
impl Options {
    fn parse(args: &[String]) -> Result<Self> {
        let mut args = args.iter();
        let mut result = BTreeMap::new();
        while let Some(key) = args.next() {
            let key = key.strip_prefix("--").ok_or("expected --option")?;
            let value = if key == "include-central" {
                "true"
            } else {
                args.next()
                    .ok_or_else(|| format!("missing value for --{key}"))?
            };
            if result.insert(key.to_owned(), value.to_owned()).is_some() {
                return Err(format!("duplicate --{key}").into());
            }
        }
        Ok(Self(result))
    }
    fn get(&mut self, k: &str, default: &str) -> String {
        self.0.remove(k).unwrap_or_else(|| default.to_string())
    }
    fn num<T: FromStr>(&mut self, k: &str, default: T) -> Result<T> {
        match self.0.remove(k) {
            None => Ok(default),
            Some(s) => s.parse().map_err(|_| format!("invalid --{k}: {s}").into()),
        }
    }
    fn finish(&self) -> Result<()> {
        if let Some(k) = self.0.keys().next() {
            return Err(format!("unknown option --{k}").into());
        }
        Ok(())
    }
}

fn self_check() -> Result<()> {
    // Exercise both discovery kernels over a window; verify the full lattice closures.
    let known = 518_747_045_409_932u128;
    let general = search::SearchPlan::new(search::Template::witness(), 22, 997, 41)?;
    let mut tester = PrimeTester::new();
    let mut test = |x, y| tester.is_probable_prime(x, y);
    let mut diagonal_hits = Vec::new();
    general.scan_linear(known - 2, 5, &mut test, &mut |x, y| {
        diagonal_hits.push((x, y))
    })?;
    let mut wheel_hits = Vec::new();
    general.scan(
        general
            .class_index(known)
            .ok_or("missing diagonal wheel class")?,
        (known / general.wheel_modulus()) as u64,
        1,
        &mut test,
        &mut |x, y| wheel_hits.push((x, y)),
    )?;
    if wheel_hits.is_empty() || !wheel_hits.iter().all(|s| diagonal_hits.contains(s)) {
        return Err("diagonal wheel replay failed".into());
    }
    let seed = (known as i128 + 1, known as i128);
    let mut matched = false;
    for p in diagonal_hits {
        let comp = prime::certify_component(p)?;
        if comp.members.binary_search(&seed).is_ok()
            && (comp.members.len(), comp.boundary.len()) == (22, 34)
        {
            matched = true;
        }
    }
    if !matched {
        return Err("diagonal witness did not pass".into());
    }
    for (anchor, target, exterior, reflected) in [
        (bird::WITNESS, 21, 31, false),
        (5_746_961_384_300_723, 23, 35, true),
    ] {
        let bird = bird::BirdPlan::new(target, 997, 41, reflected)?;
        let seed = (anchor as i128, 0);
        let mut linear_found = false;
        bird.scan_linear(anchor - 2, 5, &mut test, &mut |x, y| {
            linear_found |= (x, y) == seed
        })?;
        let mut wheel_found = false;
        bird.scan(
            bird.class_of(anchor)
                .ok_or_else(|| format!("missing bird wheel class for {anchor}"))?,
            u64::try_from(anchor / bird.wheel_modulus())?,
            1,
            &mut test,
            &mut |x, y| wheel_found |= (x, y) == seed,
        )?;
        if !linear_found || !wheel_found {
            return Err(format!("bird witness at {anchor} was not recovered").into());
        }
        let comp = prime::certify_component(seed)?;
        let sites = bird.prime_sites(anchor, &mut |x, y| {
            comp.members.binary_search(&(x, y)).is_ok()
        })?;
        if sites.len() != target as usize
            || comp.members.len() != target as usize
            || comp.boundary.len() != exterior
        {
            return Err(
                format!("incorrect bird component, boundary or orientation at {anchor}").into(),
            );
        }
    }
    println!("Verified the 22-site diagonal component (34 exterior sites), 21-site bird component (31 exterior sites), and reflected 23-site bird component (35 exterior sites).");
    Ok(())
}

fn cli() -> Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.iter().any(|arg| arg == "--help" || arg == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    match args.first().map(String::as_str) {
        None | Some("help" | "--help" | "-h") => {
            println!("{HELP}");
            Ok(())
        }
        Some("self-check") if args.len() == 1 => self_check(),
        Some("verify") if args.len() == 3 => {
            let seed = (args[1].parse()?, args[2].parse()?);
            let comp = prime::certify_component(seed)?;
            println!("{}", hunt::record(&comp, seed, None));
            Ok(())
        }
        Some("box") if args.len() >= 5 => {
            let mut opts = Options::parse(&args[5..])?;
            let target = opts.num("target", 12)?;
            let central = opts.0.remove("include-central").is_some();
            opts.finish()?;
            if target == 0 {
                return Err("target must be positive".into());
            }
            let stats = box_search::search_box(
                args[1].parse()?,
                args[2].parse()?,
                args[3].parse()?,
                args[4].parse()?,
                target,
                central,
                |comp| println!("{}", hunt::record(comp, comp.members[0], None)),
            )?;
            eprintln!(
                "examined {} periodic templates, {} norm tests, {} hits",
                stats.tiles, stats.norm_tests, stats.hits
            );
            Ok(())
        }
        Some("results") => {
            let mut opts = Options::parse(&args[1..])?;
            let db = opts.get("db", "gauss-hunt.sqlite");
            let size: Option<u32> = opts.0.remove("size").map(|s| s.parse()).transpose()?;
            if size == Some(0) {
                return Err("--size must be positive".into());
            }
            opts.finish()?;
            run::results(Path::new(&db), size)
        }
        Some("search") => {
            let mut opts = Options::parse(&args[1..])?;
            let mode = opts.get("mode", "general");
            let target = opts.num(
                "target",
                if matches!(mode.as_str(), "general" | "diagonal-wide") {
                    24
                } else {
                    23
                },
            )?;
            let (default_wheel, default_sieve) = match mode.as_str() {
                "general" | "diagonal-wide" => (73, 20_000),
                "axis" | "axis-mirror" | "axis-wide" | "axis-wide-mirror" => {
                    if target <= 9 {
                        (29, 257)
                    } else {
                        (53, 5_003)
                    }
                }
                "bird" | "bird-mirror" => (if target == 45 { 61 } else { 41 }, 1_997),
                _ => return Err(format!("unknown search mode {mode}").into()),
            };
            let wheel = opts.num("wheel", default_wheel)?;
            let sieve = opts.num("sieve", default_sieve)?;
            let workers = opts.num(
                "threads",
                std::thread::available_parallelism()
                    .map_or(1, |n| n.get())
                    .min(6),
            )?;
            if opts.0.contains_key("hours") && opts.0.contains_key("seconds") {
                return Err("choose either --hours or --seconds".into());
            }
            let has_hours = opts.0.contains_key("hours");
            let h: u64 = opts.num("hours", 0)?;
            let seconds = opts.num(
                "seconds",
                if has_hours {
                    h.checked_mul(3600).ok_or("invalid --hours")?
                } else if opts.0.contains_key("blocks") {
                    u64::MAX
                } else {
                    60
                },
            )?;
            let start_block = opts
                .0
                .remove("start-block")
                .map(|s| s.parse())
                .transpose()?;
            let blocks = opts.0.remove("blocks").map(|s| s.parse()).transpose()?;
            let block = opts.num("block-size", 32768)?;
            let db = opts.get("db", "gauss-hunt.sqlite");
            opts.finish()?;
            run::search(&run::Settings {
                mode: &mode,
                target,
                wheel,
                sieve,
                workers,
                seconds,
                blocks,
                start_block,
                block,
                database: Path::new(&db),
            })
        }
        _ => Err(format!("invalid command or arguments\n{HELP}").into()),
    }
}
fn main() {
    if let Err(e) = cli() {
        eprintln!("gauss-hunt: {e}");
        std::process::exit(1);
    }
}
