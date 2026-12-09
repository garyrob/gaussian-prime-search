//! Axis-reflection search for the Great Bird and a compact general cluster template.
//!
//! A positive axis anchor and its upper half determine the full pattern. The
//! two orientations reflect the real offsets, covering both signed axes up
//! to Gaussian units and conjugation. Each connected result contains the
//! axial site. The raw linear scan accounts for small-prime exceptions.

/// (real offset, imaginary height) for the center and the 22 conjugate pairs.
pub const OFFSETS: [(i8, i8); 23] = [
    (0, 0),
    (-1, 1),
    (-2, 2),
    (0, 2),
    (1, 3),
    (3, 3),
    (2, 4),
    (4, 4),
    (5, 5),
    (4, 6),
    (3, 7),
    (5, 7),
    (6, 8),
    (7, 9),
    (6, 10),
    (7, 11),
    (0, 12),
    (6, 12),
    (1, 13),
    (3, 13),
    (5, 13),
    (2, 14),
    (4, 14),
];
pub const WITNESS: u128 = 253_794_441_726_187;
// Upper half of an admissible checker-connected 25-site template selected from
// the components surviving the 2,3,5,7,13,17,29,37 sieve. Its three different
// connected 23-site core patterns share the same sparse CRT wheel.
const COMPACT_AXIS: [(i8, i8); 13] = [
    (0, 0),
    (1, 1),
    (0, 2),
    (2, 2),
    (3, 1),
    (-1, 3),
    (-2, 4),
    (-3, 3),
    (-1, 5),
    (4, 2),
    (5, 3),
    (6, 4),
    (5, 5),
];
// A second, 29-site axial window. Its first ten sites form a connected
// 19-site core after reflection. There are four connected ways to extend that
// core to 23 using two of the final five upper sites. This window lies within
// the Bird, but its hits undergo unrestricted full-lattice verification.
const WIDE_AXIS: [(i8, i8); 15] = [
    (0, 0),
    (-1, 1),
    (0, 2),
    (1, 3),
    (2, 4),
    (3, 3),
    (4, 4),
    (5, 5),
    (4, 6),
    (5, 7),
    (-2, 2),
    (3, 7),
    (6, 8),
    (6, 10),
    (7, 9),
];
const SEGMENT: usize = 32_768;
const MAX_ANCHOR: u128 = i128::MAX as u128 - 15;

#[derive(Debug, Default, Clone, Copy)]
pub struct Stats {
    pub placements: u64,
    pub survivors: u64,
    pub prime_tests: u64,
    pub hits: u64,
}

struct Rule {
    prime: u32,
    blocked: Vec<u32>,
    inv_four: u32,
    inv_wheel: Option<u32>,
}
struct WheelDigit {
    prime: u32,
    preceding_modulus: u128,
    inverse: u32,
    allowed: Vec<u32>,
}
pub struct BirdPlan {
    offsets: Vec<(i32, i32)>,
    neighbors: Vec<u32>,
    all: u32,
    required_half: u32,
    rules: Vec<Rule>,
    digits: Vec<WheelDigit>,
    modulus: u128,
    classes: u128,
    direct_through: u128,
}

fn mod_pow(x: u32, mut e: u32, p: u32) -> u32 {
    let mut a = u64::from(x);
    let mut r = 1u64;
    while e != 0 {
        if e & 1 != 0 {
            r = r * a % u64::from(p);
        }
        a = a * a % u64::from(p);
        e >>= 1;
    }
    r as u32
}
fn primes(limit: usize) -> Vec<u32> {
    let mut sieve = vec![true; limit + 1];
    for p in 2..=limit {
        if p * p > limit {
            break;
        }
        if sieve[p] {
            for k in (p * p..=limit).step_by(p) {
                sieve[k] = false;
            }
        }
    }
    (3..=limit)
        .step_by(2)
        .filter(|&p| sieve[p])
        .map(|p| p as u32)
        .collect()
}
fn reachable(neighbors: &[u32], allowed: u32) -> u32 {
    let mut seen = allowed & 1;
    let mut frontier = seen;
    while frontier != 0 {
        let i = frontier.trailing_zeros() as usize;
        frontier &= frontier - 1;
        let added = neighbors[i] & allowed & !seen;
        frontier |= added;
        seen |= added;
    }
    seen
}
fn root_events(p: u32, offsets: &[(i32, i32)]) -> Vec<(u32, u32)> {
    // The center uses the ordinary rational prime x, not the squared norm x².
    let mut events = vec![(0u32, 1u32)];
    let split_root = if p % 4 == 1 {
        let mut nonresidue = 2;
        while mod_pow(nonresidue, (p - 1) / 2, p) == 1 {
            nonresidue += 1;
        }
        Some(i64::from(mod_pow(nonresidue, (p - 1) / 4, p)))
    } else {
        None
    };
    for (i, &(a, b)) in offsets.iter().enumerate().skip(1) {
        let bit = 1u32 << i;
        if let Some(root) = split_root {
            // (x+a)^2+b^2 = 0 modulo p precisely at -a ± sqrt(-1)*b.
            for t in [root, -root] {
                events.push((
                    (-i64::from(a) + t * i64::from(b)).rem_euclid(i64::from(p)) as u32,
                    bit,
                ));
            }
        } else if b % p as i32 == 0 {
            events.push(((-i64::from(a)).rem_euclid(i64::from(p)) as u32, bit));
        }
    }
    events.sort_unstable_by_key(|e| e.0);
    let mut merged: Vec<(u32, u32)> = Vec::new();
    for (r, bit) in events {
        if let Some(last) = merged.last_mut() {
            if last.0 == r {
                last.1 |= bit;
                continue;
            }
        }
        merged.push((r, bit));
    }
    merged
}

impl BirdPlan {
    pub fn new(
        target: u32,
        sieve_limit: u32,
        wheel_limit: u32,
        reflected: bool,
    ) -> Result<Self, String> {
        if !(1..=45).contains(&target) {
            return Err("bird target must be in 1..=45".into());
        }
        Self::build(&OFFSETS, target, sieve_limit, wheel_limit, reflected, false)
    }

    /// Search for large unrestricted components containing an axial seed.
    /// At large targets, the wheel conditions every compact template site
    /// against its selected small primes. The final exact flood fill can
    /// follow extensions outside this template.
    pub fn axis(
        target: u32,
        sieve_limit: u32,
        wheel_limit: u32,
        reflected: bool,
    ) -> Result<Self, String> {
        Self::axis_window(&COMPACT_AXIS, target, sieve_limit, wheel_limit, reflected)
    }
    pub fn axis_wide(
        target: u32,
        sieve_limit: u32,
        wheel_limit: u32,
        reflected: bool,
    ) -> Result<Self, String> {
        Self::axis_window(&WIDE_AXIS, target, sieve_limit, wheel_limit, reflected)
    }
    fn axis_window(
        shape: &[(i8, i8)],
        target: u32,
        sieve_limit: u32,
        wheel_limit: u32,
        reflected: bool,
    ) -> Result<Self, String> {
        let max = 2 * shape.len() as u32 - 1;
        if !(1..=max).contains(&target) {
            return Err(format!(
                "axis search target must be in 1..={max} for this window"
            ));
        }
        // At high targets, allow one conjugate pair to be supplied outside
        // the window. False positives cost a full flood fill, which is cheap
        // because these near-hits are rare. An odd seed can also belong to a
        // larger even component. The caller applies the actual size threshold.
        let seed_target = if target >= 19 { target - 2 } else { target };
        Self::build(
            shape,
            seed_target,
            sieve_limit,
            wheel_limit,
            reflected,
            target >= 15,
        )
    }

    fn build(
        shape: &[(i8, i8)],
        target: u32,
        sieve_limit: u32,
        wheel_limit: u32,
        reflected: bool,
        condition_entire_template: bool,
    ) -> Result<Self, String> {
        if !(2..=1_000_000).contains(&sieve_limit) || wheel_limit > sieve_limit {
            return Err("bird sieve bound must be 2..=1000000 and at least the wheel bound".into());
        }
        let offsets: Vec<_> = shape
            .iter()
            .map(|&(a, b)| {
                (
                    if reflected {
                        -i32::from(a)
                    } else {
                        i32::from(a)
                    },
                    i32::from(b),
                )
            })
            .collect();
        let all = (1u32 << offsets.len()) - 1;
        let mut neighbors = vec![0u32; offsets.len()];
        for (i, &(a, b)) in offsets.iter().enumerate() {
            for (j, &(c, d)) in offsets.iter().enumerate() {
                if (a - c).abs() == 1 && (b - d).abs() == 1 {
                    neighbors[i] |= 1u32 << j;
                }
            }
        }
        // A rooted half with h sites expands to exactly 2*h - 1.
        let required_half = target / 2 + 1;
        let mut modulus = 4u128;
        let mut classes = 1u128;
        let mut digits = Vec::new();
        let mut rules = Vec::new();
        for p in primes(sieve_limit as usize) {
            let events = root_events(p, &offsets);
            let blocked: Vec<u32> = events
                .iter()
                .filter(|&&(_, dead)| {
                    reachable(&neighbors, all & !dead).count_ones() < required_half
                })
                .map(|&(r, _)| r)
                .collect();
            let wheel_blocked: Vec<u32> = if condition_entire_template && p <= wheel_limit {
                events.iter().map(|&(r, _)| r).collect()
            } else {
                blocked.clone()
            };
            // Skip weak wheel factors: they enlarge anchors and CRT setup yet
            // reject few residues. The segmented sieve still applies them.
            if p <= wheel_limit && (wheel_blocked.len() as u32) * 4 >= p {
                let allowed: Vec<u32> = (0..p)
                    .filter(|r| wheel_blocked.binary_search(r).is_err())
                    .collect();
                if allowed.is_empty() {
                    return Err(format!("bird has no eligible class modulo {p}"));
                }
                let inv = mod_pow((modulus % u128::from(p)) as u32, p - 2, p);
                let next = modulus
                    .checked_mul(u128::from(p))
                    .ok_or("bird wheel exceeds u128; reduce wheel bound")?;
                classes = classes
                    .checked_mul(allowed.len() as u128)
                    .ok_or("too many bird classes")?;
                digits.push(WheelDigit {
                    prime: p,
                    preceding_modulus: modulus,
                    inverse: inv,
                    allowed,
                });
                modulus = next;
            }
            rules.push(Rule {
                prime: p,
                blocked,
                inv_four: mod_pow(4 % p, p - 2, p),
                inv_wheel: None,
            });
        }
        for rule in &mut rules {
            let rem = (modulus % u128::from(rule.prime)) as u32;
            if rem != 0 {
                rule.inv_wheel = Some(mod_pow(rem, rule.prime - 2, rule.prime));
            }
        }
        Ok(Self {
            offsets,
            neighbors,
            all,
            required_half,
            rules,
            digits,
            modulus,
            classes,
            direct_through: u128::from(sieve_limit) + 16,
        })
    }
    pub fn class_count(&self) -> u128 {
        self.classes
    }
    pub fn wheel_modulus(&self) -> u128 {
        self.modulus
    }
    /// Directly cover 0..=this value when using the wheel for an exhaustive range.
    pub fn direct_through(&self) -> u128 {
        self.direct_through
    }
    pub fn class_of(&self, n: u128) -> Option<u128> {
        if n % 4 != 3 {
            return None;
        }
        let mut index = 0;
        let mut place = 1;
        for digit in &self.digits {
            let rem = (n % u128::from(digit.prime)) as u32;
            index += place * digit.allowed.binary_search(&rem).ok()? as u128;
            place *= digit.allowed.len() as u128;
        }
        Some(index)
    }
    fn residue(&self, mut class: u128) -> Result<u128, String> {
        if class >= self.classes {
            return Err("bird class out of range".into());
        }
        let mut x = 3u128;
        for digit in &self.digits {
            let radix = digit.allowed.len() as u128;
            let p = u128::from(digit.prime);
            let r = u128::from(digit.allowed[(class % radix) as usize]);
            class /= radix;
            let delta = (r + p - x % p) % p * u128::from(digit.inverse) % p;
            x += delta * digit.preceding_modulus;
        }
        Ok(x)
    }

    fn prime_half(
        &self,
        n: i128,
        stop_at: u32,
        test: &mut impl FnMut(i128, i128) -> bool,
        stats: &mut Stats,
    ) -> u32 {
        let mut visited = 0u32;
        let mut found = 0u32;
        let mut queue = 1u32;
        let mut possible = self.all;
        while queue != 0 {
            let i = queue.trailing_zeros() as usize;
            let bit = 1u32 << i;
            queue &= !bit;
            visited |= bit;
            let (a, b) = self.offsets[i];
            stats.prime_tests += 1;
            if test(n + i128::from(a), i128::from(b)) {
                found |= bit;
                if found.count_ones() >= stop_at {
                    return found;
                }
                queue |= self.neighbors[i] & !visited;
            } else {
                possible &= !bit;
                if reachable(&self.neighbors, possible).count_ones() < self.required_half
                    && stop_at <= self.offsets.len() as u32
                {
                    break;
                }
            }
        }
        found
    }
    /// All template primes connected to the anchor by paths inside the template.
    pub fn prime_sites(
        &self,
        n: u128,
        test: &mut impl FnMut(i128, i128) -> bool,
    ) -> Result<Vec<(i128, i128)>, String> {
        if n > MAX_ANCHOR {
            return Err("bird anchor exceeds supported signed coordinate range".into());
        }
        let mut mask = self.prime_half(n as i128, u32::MAX, test, &mut Stats::default());
        let mut out = Vec::new();
        while mask != 0 {
            let i = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let (a, b) = self.offsets[i];
            let x = n as i128 + i128::from(a);
            out.push((x, i128::from(b)));
            if b != 0 {
                out.push((x, -i128::from(b)));
            }
        }
        Ok(out)
    }
    fn candidate(
        &self,
        n: u128,
        test: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
        stats: &mut Stats,
    ) {
        stats.survivors += 1;
        if self
            .prime_half(n as i128, self.required_half, test, stats)
            .count_ones()
            >= self.required_half
        {
            hit(n as i128, 0);
            stats.hits += 1;
        }
    }
    pub fn scan(
        &self,
        class: u128,
        start: u64,
        count: u64,
        test: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) -> Result<Stats, String> {
        let base = self.residue(class)?;
        let first = self
            .modulus
            .checked_mul(u128::from(start))
            .and_then(|v| v.checked_add(base))
            .ok_or("bird anchor overflows u128")?;
        self.progression(first, self.modulus, count, true, test, hit)
    }
    pub fn scan_linear(
        &self,
        start: u128,
        count: u64,
        test: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) -> Result<Stats, String> {
        if count == 0 {
            return Ok(Stats::default());
        }
        let last = start
            .checked_add(u128::from(count - 1))
            .ok_or("bird linear interval overflow")?;
        if last > MAX_ANCHOR {
            return Err("bird linear interval exceeds supported signed coordinate range".into());
        }
        let first = start + (3 + 4 - start % 4) % 4;
        if first > last {
            return Ok(Stats {
                placements: count,
                ..Stats::default()
            });
        }
        let num = 1 + ((last - first) / 4) as u64;
        let mut stats = self.progression(first, 4, num, false, test, hit)?;
        stats.placements = count;
        Ok(stats)
    }

    fn progression(
        &self,
        mut first: u128,
        step: u128,
        mut count: u64,
        wheel: bool,
        test: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) -> Result<Stats, String> {
        let mut stats = Stats {
            placements: count,
            ..Stats::default()
        };
        if count == 0 {
            return Ok(stats);
        }
        let last = u128::from(count - 1)
            .checked_mul(step)
            .and_then(|v| v.checked_add(first))
            .ok_or("bird progression overflow; reduce wheel, start or count")?;
        if last > MAX_ANCHOR {
            return Err("bird progression exceeds supported signed coordinate range".into());
        }
        // If an actual prime equals a sieving prime, divisibility cannot mark
        // it composite. Above this cutoff all norms and the center exceed p.
        while count != 0 && first <= self.direct_through {
            self.candidate(first, test, hit, &mut stats);
            count -= 1;
            if count != 0 {
                first += step;
            }
        }
        if count == 0 {
            return Ok(stats);
        }
        let mut flags = vec![1u8; (count.min(SEGMENT as u64)) as usize];
        while count != 0 {
            let n = count.min(SEGMENT as u64) as usize;
            flags[..n].fill(1);
            for rule in &self.rules {
                let inv = if wheel {
                    match rule.inv_wheel {
                        None => continue,
                        Some(v) => v,
                    }
                } else {
                    rule.inv_four
                };
                let p = u64::from(rule.prime);
                let base = (first % u128::from(p)) as u64;
                for &r in &rule.blocked {
                    let at = ((u64::from(r) + p - base) * u64::from(inv) % p) as usize;
                    for j in (at..n).step_by(p as usize) {
                        flags[j] = 0;
                    }
                }
            }
            for (j, &flag) in flags[..n].iter().enumerate() {
                if flag != 0 {
                    self.candidate(first + j as u128 * step, test, hit, &mut stats);
                }
            }
            count -= n as u64;
            if count != 0 {
                first += n as u128 * step;
            }
        }
        Ok(stats)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    fn is_small_gaussian_prime(x: i128, y: i128) -> bool {
        let trial = |v: i128| v >= 2 && (2..).take_while(|p| p * p <= v).all(|p| v % p != 0);
        if x == 0 || y == 0 {
            let n = x.abs().max(y.abs());
            return n % 4 == 3 && trial(n);
        }
        trial(x * x + y * y)
    }
    // Independent reference: expand both wings, then flood the full graph.
    fn reference(x: i128, reflected: bool) -> usize {
        let mut remaining = HashSet::new();
        for (dx, dy) in OFFSETS {
            let a = x + if reflected {
                -i128::from(dx)
            } else {
                i128::from(dx)
            };
            for b in [i128::from(dy), -i128::from(dy)] {
                if is_small_gaussian_prime(a, b) {
                    remaining.insert((a, b));
                }
            }
        }
        if !remaining.remove(&(x, 0)) {
            return 0;
        }
        let mut queue = vec![(x, 0)];
        let mut size = 1;
        while let Some((a, b)) = queue.pop() {
            for da in [-1, 1] {
                for db in [-1, 1] {
                    let other = (a + da, b + db);
                    if remaining.remove(&other) {
                        queue.push(other);
                        size += 1;
                    }
                }
            }
        }
        size
    }

    #[test]
    fn linear_matches_full_graph_and_keeps_small_sieve_primes() {
        for reflected in [false, true] {
            let truth: Vec<usize> = (0..900).map(|n| reference(n, reflected)).collect();
            for target in [1, 4, 7, 11, 23, 45] {
                let plan = BirdPlan::new(target, 113, 29, reflected).unwrap();
                let mut found = Vec::new();
                let stats = plan
                    .scan_linear(0, 900, &mut is_small_gaussian_prime, &mut |x, y| {
                        assert_eq!(y, 0);
                        found.push(x)
                    })
                    .unwrap();
                let expected: Vec<i128> = (0..900)
                    .filter(|&n| truth[n] >= target as usize)
                    .map(|n| n as i128)
                    .collect();
                assert_eq!(found, expected);
                assert_eq!(stats.hits as usize, found.len());
                assert_eq!(stats.placements, 900);
            }
        }
    }

    #[test]
    fn wheel_classes_do_not_drop_valid_large_results() {
        let plan = BirdPlan::new(5, 31, 17, false).unwrap();
        assert_eq!(plan.direct_through(), 47);
        let limit = 1_500;
        let mut found = Vec::new();
        for c in 0..plan.class_count() {
            let r = plan.residue(c).unwrap();
            assert_eq!(plan.class_of(r), Some(c));
            if r >= limit {
                continue;
            }
            let count = 1 + (limit - 1 - r) / plan.wheel_modulus();
            plan.scan(
                c,
                0,
                count as u64,
                &mut is_small_gaussian_prime,
                &mut |x, _| {
                    if x > 47 {
                        found.push(x)
                    }
                },
            )
            .unwrap();
        }
        found.sort_unstable();
        let expected: Vec<i128> = (48..1_500).filter(|&x| reference(x, false) >= 5).collect();
        assert_eq!(found, expected);
    }

    #[test]
    fn axial_templates_have_multiple_23_point_cores() {
        let compact = BirdPlan::axis(23, 53, 29, false).unwrap();
        let ways = (1..=compact.all)
            .filter(|&m| m.count_ones() == 12 && reachable(&compact.neighbors, m) == m)
            .count();
        assert_eq!(ways, 3);
        let wide = BirdPlan::axis_wide(23, 53, 29, false).unwrap();
        let core = (1 << 10) - 1;
        let ways = (1..=wide.all)
            .filter(|&m| {
                m & core == core && m.count_ones() == 12 && reachable(&wide.neighbors, m) == m
            })
            .count();
        assert_eq!(ways, 4);
    }

    #[test]
    fn axis_discovers_known_odd_components_including_small_prime_exceptions() {
        for (x, target) in [(19, 3), (83, 5), (383, 7), (1523, 9)] {
            let p = BirdPlan::axis(target, 113, 29, false).unwrap();
            let mut hits = vec![];
            p.scan_linear(x, 1, &mut is_small_gaussian_prime, &mut |a, b| {
                hits.push((a, b))
            })
            .unwrap();
            assert_eq!(hits, vec![(x as i128, 0)]);
            assert_eq!(
                p.prime_sites(x, &mut is_small_gaussian_prime)
                    .unwrap()
                    .len(),
                target as usize
            );
        }
    }

    #[test]
    fn wide_search_uses_lower_internal_seed_for_external_extensions() {
        let p = BirdPlan::axis_wide(23, 113, 29, false).unwrap();
        let known = [
            (0, 0),
            (-1, 1),
            (-2, 2),
            (0, 2),
            (1, 3),
            (3, 3),
            (2, 4),
            (4, 4),
            (5, 5),
            (4, 6),
            (5, 7),
        ];
        let mut test = |x: i128, y: i128| known.contains(&(x - WITNESS as i128, y.abs()));
        let mut out = vec![];
        p.scan_linear(WITNESS, 1, &mut test, &mut |x, y| out.push((x, y)))
            .unwrap();
        // Only a seed. The caller must reject size 21 for a 23-site search.
        assert_eq!(out, vec![(WITNESS as i128, 0)]);
        assert_eq!(p.prime_sites(WITNESS, &mut test).unwrap().len(), 21);
    }

    #[test]
    fn recovered_21_witness_in_a_normal_wheel_class() {
        let plan = BirdPlan::new(21, 1009, 41, false).unwrap();
        // The anchor and these independent upper/lower conjugate pairs have
        // separately been certified by PARI. A CLI check uses live arithmetic.
        let known = [
            (0, 0),
            (-1, 1),
            (-2, 2),
            (0, 2),
            (1, 3),
            (3, 3),
            (2, 4),
            (4, 4),
            (5, 5),
            (4, 6),
            (5, 7),
        ];
        let mut oracle = |x: i128, y: i128| known.contains(&(x - WITNESS as i128, y.abs()));
        assert_eq!(plan.prime_sites(WITNESS, &mut oracle).unwrap().len(), 21);
        let class = plan
            .class_of(WITNESS)
            .expect("the valid witness must pass the selective wheel");
        let k = ((WITNESS - plan.residue(class).unwrap()) / plan.wheel_modulus()) as u64;
        let mut out = Vec::new();
        let stats = plan
            .scan(class, k, 1, &mut oracle, &mut |x, y| out.push((x, y)))
            .unwrap();
        assert_eq!(stats.hits, 1);
        assert_eq!(out, vec![(WITNESS as i128, 0)]);
    }
}
