use std::collections::{BTreeSet, HashSet};
use std::ffi::{c_int, c_void};
use std::io::Write;
use std::process::{Command, Stdio};
use std::ptr::NonNull;

pub type Point = (i128, i128);

unsafe extern "C" {
    fn gauss_workspace_new() -> *mut c_void;
    fn gauss_workspace_free(w: *mut c_void);
    fn gauss_probable(w: *mut c_void, xh: u64, xl: u64, yh: u64, yl: u64) -> c_int;
}

/// Reuse one instance per worker. All norms are evaluated in GMP.
pub struct PrimeTester(NonNull<c_void>);

impl PrimeTester {
    pub fn new() -> Self {
        Self(NonNull::new(unsafe { gauss_workspace_new() }).expect("cannot allocate GMP workspace"))
    }

    pub fn is_probable_prime(&mut self, x: i128, y: i128) -> bool {
        let (mut a, mut b) = (x.unsigned_abs(), y.unsigned_abs());
        if a == 0 {
            std::mem::swap(&mut a, &mut b);
        }
        if b == 0 {
            if a % 4 != 3 {
                return false;
            }
        } else if a % 2 == b % 2 {
            return a == 1 && b == 1;
        }
        unsafe {
            gauss_probable(
                self.0.as_ptr(),
                (a >> 64) as u64,
                a as u64,
                (b >> 64) as u64,
                b as u64,
            ) != 0
        }
    }
}

impl Default for PrimeTester {
    fn default() -> Self {
        Self::new()
    }
}

impl Drop for PrimeTester {
    fn drop(&mut self) {
        unsafe { gauss_workspace_free(self.0.as_ptr()) };
    }
}

#[derive(Debug)]
pub struct CertifiedComponent {
    pub members: Vec<Point>,
    pub boundary: Vec<Point>,
}

fn neighbors((x, y): Point) -> Result<[Point; 4], String> {
    let overflow = || "checker neighbor exceeds supported signed 128-bit coordinates".to_string();
    let xm = x.checked_sub(1).ok_or_else(overflow)?;
    let xp = x.checked_add(1).ok_or_else(overflow)?;
    let ym = y.checked_sub(1).ok_or_else(overflow)?;
    let yp = y.checked_add(1).ok_or_else(overflow)?;
    Ok([(xm, ym), (xm, yp), (xp, ym), (xp, yp)])
}

fn flood_from_prime(
    seed: Point,
    mut prime: impl FnMut(Point) -> bool,
) -> Result<CertifiedComponent, String> {
    let mut visited = HashSet::from([seed]);
    let mut queue = vec![seed];
    let mut boundary = Vec::new();
    let mut i = 0;
    while i < queue.len() {
        for p in neighbors(queue[i])? {
            if visited.insert(p) {
                if prime(p) {
                    queue.push(p);
                } else {
                    boundary.push(p);
                }
            }
        }
        i += 1;
    }
    queue.sort_unstable();
    boundary.sort_unstable();
    Ok(CertifiedComponent {
        members: queue,
        boundary,
    })
}

fn gp_prime_expression((x, y): Point) -> String {
    let (a, b) = (x.unsigned_abs(), y.unsigned_abs());
    if a == 0 || b == 0 {
        let n = a.max(b);
        if n % 4 == 3 {
            format!("isprime({n})")
        } else {
            String::from("0")
        }
    } else {
        format!("isprime({a}^2+{b}^2)")
    }
}

pub(crate) fn gp_prime_sites(sites: &[Point]) -> Result<BTreeSet<Point>, String> {
    let mut script = String::new();
    for &site in sites {
        script.push_str(&format!("print({})\n", gp_prime_expression(site)));
    }
    let mut child = Command::new("gp")
        .args(["-f", "-q"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("cannot start PARI/GP (gp): {e}"))?;
    let mut stdin = child.stdin.take().unwrap();
    let (sent, output) = std::thread::scope(|scope| {
        let writer = scope.spawn(move || stdin.write_all(script.as_bytes()));
        let output = child.wait_with_output();
        (writer.join().expect("PARI input writer panicked"), output)
    });
    let output = output.map_err(|e| format!("PARI process failed: {e}"))?;
    if !output.status.success() || !output.stderr.is_empty() {
        return Err(format!(
            "PARI verification failed ({}): {}",
            output.status,
            String::from_utf8_lossy(&output.stderr)
        ));
    }
    sent.map_err(|e| format!("cannot write PARI input: {e}"))?;
    let text = std::str::from_utf8(&output.stdout).map_err(|e| e.to_string())?;
    let flags: Vec<_> = text.lines().collect();
    if flags.len() != sites.len() {
        return Err(format!(
            "PARI reported {} results for {} sites",
            flags.len(),
            sites.len()
        ));
    }
    let mut primes = BTreeSet::new();
    for (&site, flag) in sites.iter().zip(flags) {
        match flag.trim() {
            "1" => {
                primes.insert(site);
            }
            "0" => {}
            unexpected => return Err(format!("unexpected PARI answer: {unexpected}")),
        }
    }
    Ok(primes)
}

/// Prove prime sites and check the complete exterior boundary with PARI/GP.
/// GMP's probable primes include every prime and may include some composites.
/// The initial flood therefore contains the true component, and its boundary
/// covers every neighbor needed by the second, certified flood.
pub fn candidate_component(seed: Point) -> Result<Option<CertifiedComponent>, String> {
    let mut tester = PrimeTester::new();
    if !tester.is_probable_prime(seed.0, seed.1) {
        return Ok(None);
    }
    let provisional = flood_from_prime(seed, |(x, y)| tester.is_probable_prime(x, y))?;
    let mut sites = provisional.members;
    sites.extend(provisional.boundary);
    let proven = gp_prime_sites(&sites)?;
    if !proven.contains(&seed) {
        return Ok(None);
    }
    flood_from_prime(seed, |point| proven.contains(&point)).map(Some)
}

pub fn certify_component(seed: Point) -> Result<CertifiedComponent, String> {
    candidate_component(seed)?
        .ok_or_else(|| format!("seed ({},{}) is not Gaussian prime", seed.0, seed.1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_primality_cases_and_wide_values() {
        let mut tester = PrimeTester::new();
        for p in [(1, 1), (-1, 1), (3, 0), (0, -7), (2, 1)] {
            assert!(tester.is_probable_prime(p.0, p.1));
        }
        for p in [(0, 0), (0, 1), (5, 0), (3, 3), (9, 0), (1i128 << 80, 3)] {
            assert!(!tester.is_probable_prime(p.0, p.1));
        }
        // 2^127-1 is a Mersenne prime congruent to 3 modulo 4.
        assert!(tester.is_probable_prime(i128::MAX, 0));
        // 3 divides the norm and the norm exceeds u128::MAX.
        assert!(!tester.is_probable_prime(3 * (1i128 << 110), 3));
        assert!(neighbors((i128::MAX, 0)).is_err());
    }

    #[test]
    fn certify_known_remote_cluster_and_its_boundary() {
        assert!(candidate_component((5, 0)).unwrap().is_none());
        assert!(certify_component((5, 0)).is_err());
        let hit = certify_component((518747045409933, 518747045409932)).unwrap();
        assert_eq!((hit.members.len(), hit.boundary.len()), (22, 34));
    }
}
