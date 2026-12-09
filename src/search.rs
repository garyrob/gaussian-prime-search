//! Search a symmetric patch of the Gaussian-integer lattice above and below y=x.
//! The integer pair (a,k) denotes the site (n+a+k+1,n+a-k) and its reflection.
//! Checker moves within a half-plane are square-grid neighbors in (a,k). Only a
//! site with k=0 has a checker edge to its own reflection in the other half.

use std::collections::BTreeMap;

const BLOCK: usize = 32768;
const COMPACT: &[(i16, i16)] = &[
    (-1, 3),
    (-1, 6),
    (0, 0),
    (0, 1),
    (0, 3),
    (0, 4),
    (0, 5),
    (0, 6),
    (1, 1),
    (1, 2),
    (1, 3),
    (1, 6),
    (2, 2),
    (3, 2),
    (4, 1),
    (4, 2),
];
// A 44-site diagonal window with crossings at offsets (0, 0) and (10, 0).
const WIDE: &[(i16, i16)] = &[
    (0, 0),
    (0, 1),
    (1, 1),
    (1, 2),
    (1, 3),
    (2, 2),
    (3, 2),
    (4, 2),
    (4, 3),
    (5, 3),
    (6, 2),
    (6, 3),
    (7, 2),
    (8, 2),
    (9, 1),
    (9, 2),
    (9, 3),
    (10, 0),
    (10, 1),
    (10, 3),
    (10, 4),
    (11, 3),
];
const WITNESS: &[(i16, i16)] = &[
    (0, 0),
    (0, 1),
    (1, 1),
    (1, 2),
    (2, 2),
    (3, 2),
    (4, 2),
    (4, 3),
    (5, 3),
    (6, 2),
    (6, 3),
];

#[derive(Clone, Copy)]
pub struct Template {
    pub offsets: &'static [(i16, i16)],
}

impl Template {
    pub fn compact() -> Self {
        Self { offsets: COMPACT }
    }
    pub fn wide() -> Self {
        Self { offsets: WIDE }
    }
    pub fn witness() -> Self {
        Self { offsets: WITNESS }
    }

    fn coordinates(&self, n: u128, index: u32) -> (i128, i128) {
        let (a, k) = self.offsets[index as usize];
        let center = n as i128 + i128::from(a);
        (center + i128::from(k) + 1, center - i128::from(k))
    }
}

#[derive(Default, Debug, Clone, Copy)]
pub struct Stats {
    pub placements: u64,
    pub survivors: u64,
    pub prime_tests: u64,
    pub hits: u64,
}

struct PrimeRule {
    prime: u32,
    // Each entry gives a forbidden residue of n and the sites it eliminates.
    forbidden: Vec<(u32, u32)>,
}
struct WheelFactor {
    prime: u32,
    allowed: Vec<u32>,
    inverse: u32,
}
struct StepRule {
    prime: u32,
    inverse: u32,
    // Roots scaled by the inverse of the progression's step modulo prime.
    roots: Vec<(u32, u32)>,
}

pub struct SearchPlan {
    template: Template,
    full: u32,
    // For each site mask, all sites in qualifying components that cross y=x.
    usable: Vec<u32>,
    mandatory: u32,
    wheel: Vec<WheelFactor>,
    classes: u128,
    modulus: u128,
    linear_rules: Vec<StepRule>,
    wheel_rules: Vec<StepRule>,
    direct_end: u128,
    largest_n: u128,
    seam: u32,
    adjacent: Vec<u32>,
}

fn primes(limit: u32) -> Vec<u32> {
    let mut composite = vec![false; limit as usize + 1];
    let mut result = Vec::new();
    for p in 2..=limit as usize {
        if composite[p] {
            continue;
        }
        result.push(p as u32);
        if p <= limit as usize / p {
            for j in (p * p..=limit as usize).step_by(p) {
                composite[j] = true;
            }
        }
    }
    result
}

fn pow_mod(mut base: u32, mut exp: u32, p: u32) -> u32 {
    let mut result = 1u64;
    while exp != 0 {
        if exp & 1 != 0 {
            result = result * u64::from(base) % u64::from(p);
        }
        base = (u64::from(base) * u64::from(base) % u64::from(p)) as u32;
        exp >>= 1;
    }
    result as u32
}

fn split_root(p: u32) -> u32 {
    let a = (2..p)
        .find(|&a| pow_mod(a, (p - 1) / 2, p) == p - 1)
        .unwrap();
    pow_mod(a, (p - 1) / 4, p)
}

fn prime_rule(shape: Template, p: u32) -> PrimeRule {
    let mut roots = BTreeMap::new();
    let root = (p % 4 == 1).then(|| i64::from(split_root(p)));
    let half = i64::from(p.div_ceil(2));
    let modulus = i64::from(p);
    for (i, &(a, k)) in shape.offsets.iter().enumerate() {
        let b = 2 * i64::from(k) + 1;
        let center = -2 * i64::from(a) - 1;
        let mut mark = |numerator: i64| {
            let r = (numerator.rem_euclid(modulus) * half % modulus) as u32;
            *roots.entry(r).or_insert(0u32) |= 1u32 << i;
        };
        if let Some(t) = root {
            mark(center + t * b);
            mark(center - t * b);
        } else if b % modulus == 0 {
            mark(center);
        }
    }
    PrimeRule {
        prime: p,
        forbidden: roots.into_iter().collect(),
    }
}

fn component(start: u32, mask: u32, neighbors: &[u32]) -> u32 {
    let mut seen = start;
    let mut pending = start;
    while pending != 0 {
        let i = pending.trailing_zeros() as usize;
        pending &= pending - 1;
        let next = mask & neighbors[i] & !seen;
        pending |= next;
        seen |= next;
    }
    seen
}

fn step_rules(rules: &[PrimeRule], step: u128) -> Vec<StepRule> {
    rules
        .iter()
        .filter_map(|rule| {
            let p = rule.prime;
            let step_mod = (step % u128::from(p)) as u32;
            if step_mod == 0 {
                return None;
            } // all wheel residues passed this prime
            let inverse = pow_mod(step_mod, p - 2, p);
            let roots = rule
                .forbidden
                .iter()
                .map(|&(r, sites)| {
                    (
                        (u64::from(r) * u64::from(inverse) % u64::from(p)) as u32,
                        sites,
                    )
                })
                .collect();
            Some(StepRule {
                prime: p,
                inverse,
                roots,
            })
        })
        .collect()
}

impl SearchPlan {
    pub fn new(
        template: Template,
        target: u32,
        sieve_limit: u32,
        wheel_limit: u32,
    ) -> Result<Self, String> {
        if template.offsets.is_empty() || template.offsets.len() > 22 {
            return Err("diagonal templates require 1–22 half-plane sites".into());
        }
        for (i, &(a, k)) in template.offsets.iter().enumerate() {
            if k < 0 || template.offsets[..i].contains(&(a, k)) {
                return Err("template sites must be distinct and in the upper half".into());
            }
        }
        if target < 2 || target > 2 * template.offsets.len() as u32 {
            return Err(format!(
                "target must be between 2 and {}",
                2 * template.offsets.len()
            ));
        }
        if !(2..=1_000_000).contains(&sieve_limit) || wheel_limit > sieve_limit {
            return Err("sieve limit must be 2–1000000 and at least the wheel limit".into());
        }
        let mut adjacent = vec![0u32; template.offsets.len()];
        let mut seam = 0u32;
        for (i, &(a, k)) in template.offsets.iter().enumerate() {
            if k == 0 {
                seam |= 1 << i;
            }
            for (j, &(b, l)) in template.offsets.iter().enumerate() {
                if i32::from(a).abs_diff(i32::from(b)) + i32::from(k).abs_diff(i32::from(l)) == 1 {
                    adjacent[i] |= 1 << j;
                }
            }
        }
        let size = 1usize << template.offsets.len();
        let full = (size - 1) as u32;
        if seam == 0 || component(1, full, &adjacent) != full {
            return Err("template must be connected and touch the diagonal seam".into());
        }
        let mut usable = vec![0u32; size];
        for (index, result) in usable.iter_mut().enumerate() {
            let mask = index as u32;
            if 2 * mask.count_ones() < target {
                continue;
            }
            let mut anchors = seam & mask;
            while anchors != 0 {
                let members = component(anchors & anchors.wrapping_neg(), mask, &adjacent);
                if 2 * members.count_ones() >= target {
                    *result |= members;
                }
                anchors &= !members;
            }
        }
        // Every viable mask contains these sites. A composite here immediately
        // eliminates the placement regardless of which branches survive.
        let mandatory = usable
            .iter()
            .copied()
            .filter(|&m| m != 0)
            .fold(full, |a, m| a & m);
        let mut wheel = Vec::new();
        let mut classes = 1u128;
        let mut modulus = 1u128;
        let mut rules = Vec::new();
        for p in primes(sieve_limit).into_iter().filter(|&p| p != 2) {
            let rule = prime_rule(template, p);
            if rule.forbidden.is_empty() {
                continue;
            }
            if p <= wheel_limit && rule.forbidden.len() < p as usize {
                let allowed: Vec<_> = (0..p)
                    .filter(|r| rule.forbidden.binary_search_by_key(r, |e| e.0).is_err())
                    .collect();
                let inverse = pow_mod((modulus % u128::from(p)) as u32, p - 2, p);
                modulus = modulus
                    .checked_mul(u128::from(p))
                    .ok_or("wheel modulus exceeds 128 bits; reduce wheel limit")?;
                classes = classes
                    .checked_mul(allowed.len() as u128)
                    .ok_or("wheel class count exceeds 128 bits")?;
                wheel.push(WheelFactor {
                    prime: p,
                    allowed,
                    inverse,
                });
            }
            rules.push(rule);
        }
        let max_offset = template
            .offsets
            .iter()
            .map(|&(a, k)| u128::from(a.unsigned_abs()) + u128::from(k.unsigned_abs()) + 1)
            .max()
            .unwrap();
        Ok(Self {
            template,
            full,
            usable,
            mandatory,
            classes,
            modulus,
            linear_rules: step_rules(&rules, 1),
            wheel_rules: step_rules(&rules, modulus),
            wheel,
            adjacent,
            seam,
            // Below this threshold a sieving prime could equal the norm itself,
            // or a site could lie on a coordinate axis. Direct tests handle both.
            direct_end: u128::from(sieve_limit.isqrt()) + max_offset + 1,
            largest_n: i128::MAX as u128 - max_offset,
        })
    }
    pub fn class_count(&self) -> u128 {
        self.classes
    }
    pub fn wheel_modulus(&self) -> u128 {
        self.modulus
    }

    pub fn class_residue(&self, mut index: u128) -> Result<u128, String> {
        if index >= self.classes {
            return Err("CRT class index is outside the wheel".into());
        }
        let mut residue = 0u128;
        let mut period = 1u128;
        for f in &self.wheel {
            let p = u128::from(f.prime);
            let radix = f.allowed.len() as u128;
            let desired = u128::from(f.allowed[(index % radix) as usize]);
            index /= radix;
            let digit = (desired + p - residue % p) * u128::from(f.inverse) % p;
            residue += digit * period;
            period *= p;
        }
        Ok(residue)
    }

    /// Inverse CRT enumeration for replaying a known placement.
    pub fn class_index(&self, n: u128) -> Option<u128> {
        let mut index = 0;
        let mut stride = 1;
        for f in &self.wheel {
            let r = (n % u128::from(f.prime)) as u32;
            let digit = f.allowed.binary_search(&r).ok()?;
            index += stride * digit as u128;
            stride *= f.allowed.len() as u128;
        }
        Some(index)
    }

    pub fn scan(
        &self,
        class: u128,
        start: u64,
        count: u64,
        prime: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) -> Result<Stats, String> {
        let residue = self.class_residue(class)?;
        let first = self
            .modulus
            .checked_mul(u128::from(start))
            .and_then(|v| v.checked_add(residue))
            .ok_or("starting coordinate overflow")?;
        self.progression(first, self.modulus, count, &self.wheel_rules, prime, hit)
    }
    pub fn scan_linear(
        &self,
        n_start: u128,
        count: u64,
        prime: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) -> Result<Stats, String> {
        self.progression(n_start, 1, count, &self.linear_rules, prime, hit)
    }

    fn progression(
        &self,
        first: u128,
        step: u128,
        count: u64,
        rules: &[StepRule],
        prime: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) -> Result<Stats, String> {
        let mut stats = Stats {
            placements: count,
            ..Stats::default()
        };
        if count == 0 {
            return Ok(stats);
        }
        let last = step
            .checked_mul(u128::from(count - 1))
            .and_then(|v| first.checked_add(v))
            .ok_or("last coordinate overflow")?;
        if last > self.largest_n {
            return Err("coordinate exceeds signed 128-bit range".into());
        }
        let mut done = 0u64;
        while done < count {
            let n = first + step * u128::from(done);
            if n >= self.direct_end {
                break;
            }
            self.test_mask(n, self.full, &mut stats, prime, hit);
            done += 1;
        }
        let first_index = done;
        if first_index == count {
            return Ok(stats);
        }
        let begin = first + step * u128::from(first_index);
        // Convert each root into a position in this arithmetic progression. The
        // constant shift is reused in every block for this CRT class.
        let shifts: Vec<u32> = rules
            .iter()
            .map(|r| {
                ((begin % u128::from(r.prime)) * u128::from(r.inverse) % u128::from(r.prime)) as u32
            })
            .collect();
        let mut masks = vec![self.full; (count - first_index).min(BLOCK as u64) as usize];
        while done < count {
            let length = (count - done).min(BLOCK as u64) as usize;
            let block = &mut masks[..length];
            block.fill(self.full);
            for (rule, &shift) in rules.iter().zip(&shifts) {
                let p = rule.prime;
                let offset = (shift + ((done - first_index) % u64::from(p)) as u32) % p;
                for &(root, sites) in &rule.roots {
                    let mut j = if root >= offset {
                        root - offset
                    } else {
                        root + p - offset
                    } as usize;
                    while j < length {
                        block[j] &= !sites;
                        j += p as usize;
                    }
                }
            }
            for (j, &mask) in block.iter().enumerate() {
                if mask & self.mandatory == self.mandatory && self.usable[mask as usize] != 0 {
                    self.test_mask(
                        first + step * (u128::from(done) + j as u128),
                        mask,
                        &mut stats,
                        prime,
                        hit,
                    );
                }
            }
            done += length as u64;
        }
        Ok(stats)
    }

    fn test_mask(
        &self,
        n: u128,
        mut mask: u32,
        stats: &mut Stats,
        prime: &mut impl FnMut(i128, i128) -> bool,
        hit: &mut impl FnMut(i128, i128),
    ) {
        let mut todo = self.usable[mask as usize];
        if todo == 0 {
            return;
        }
        stats.survivors += 1;
        while todo != 0 {
            let preferred = todo & self.mandatory;
            let i = if preferred != 0 { preferred } else { todo }.trailing_zeros();
            todo &= !(1 << i);
            let (x, y) = self.template.coordinates(n, i);
            stats.prime_tests += 1;
            if !prime(x, y) {
                mask &= !(1 << i);
                todo &= self.usable[mask as usize];
            }
        }
        let mut anchors = self.usable[mask as usize] & self.seam;
        while anchors != 0 {
            let i = anchors.trailing_zeros();
            let (x, y) = self.template.coordinates(n, i);
            hit(x, y);
            stats.hits += 1;
            anchors &= !component(1 << i, mask, &self.adjacent);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    // Exact Gaussian primality for the small reference coordinates below.
    fn small_prime(x: i128, y: i128) -> bool {
        let (x, y) = (x.unsigned_abs(), y.unsigned_abs());
        let z = if x == 0 || y == 0 {
            let a = x + y;
            if a % 4 != 3 {
                return false;
            }
            a
        } else {
            x * x + y * y
        };
        z > 1 && !(2..=z.isqrt()).any(|d| z % d == 0)
    }

    fn oracle(shape: Template, n: u128, target: u32) -> bool {
        let mut v = HashSet::new();
        for i in 0..shape.offsets.len() as u32 {
            let (x, y) = shape.coordinates(n, i);
            if small_prime(x, y) {
                v.insert((x, y));
                v.insert((y, x));
            }
        }
        let seam = (n as i128 + 1, n as i128); // the compact and witness shapes have one seam pair
        if !v.remove(&seam) {
            return false;
        }
        let mut comp = vec![seam];
        let mut i = 0;
        while i < comp.len() {
            let (x, y) = comp[i];
            for dx in [-1, 1] {
                for dy in [-1, 1] {
                    let q = (x + dx, y + dy);
                    if v.remove(&q) {
                        comp.push(q);
                    }
                }
            }
            i += 1;
        }
        comp.len() >= target as usize
    }

    #[test]
    fn compare_linear_search_with_full_checker_graph() {
        for shape in [Template::compact(), Template::witness()] {
            for threshold in [2, 6, 9] {
                let plan = SearchPlan::new(shape, threshold, 97, 17).unwrap();
                let expected: Vec<_> = (0..700).filter(|&n| oracle(shape, n, threshold)).collect();
                let mut result = Vec::new();
                plan.scan_linear(0, 700, &mut small_prime, &mut |_, y| result.push(y as u128))
                    .unwrap();
                assert_eq!(expected, result);
            }
        }
    }

    #[test]
    fn wide_window_recovers_components_from_either_crossing() {
        let plan = SearchPlan::new(Template::wide(), 6, 97, 5).unwrap();
        // Full checker-graph enumeration of this finite window gives 20 and 14
        // sites at n=2. At n=32 and n=722 only the second crossing qualifies
        // (12 and 8 sites respectively). Those sites use bits above index 15.
        for (n, expected) in [
            (2u128, vec![(3, 2), (13, 12)]),
            (32, vec![(43, 42)]),
            (722, vec![(733, 732)]),
        ] {
            let mut from_wheel = Vec::new();
            plan.scan(
                plan.class_index(n).unwrap(),
                (n / plan.wheel_modulus()) as u64,
                1,
                &mut small_prime,
                &mut |x, y| from_wheel.push((x, y)),
            )
            .unwrap();
            assert_eq!(from_wheel, expected);
        }
    }

    #[test]
    fn compare_crt_classes_with_direct_modular_tests() {
        let shape = Template::compact();
        let plan = SearchPlan::new(shape, 6, 53, 17).unwrap();
        let mut seen = HashSet::new();
        for i in 0..plan.class_count() {
            let r = plan.class_residue(i).unwrap();
            assert_eq!(plan.class_index(r), Some(i));
            assert!(seen.insert(r));
        }
        let primes = primes(17);
        for n in 0..plan.wheel_modulus() {
            let survives = (0..shape.offsets.len() as u32).all(|i| {
                let (x, y) = shape.coordinates(n, i);
                primes.iter().all(|&p| (x * x + y * y) % i128::from(p) != 0)
            });
            assert_eq!(seen.contains(&n), survives);
        }
    }

    #[test]
    fn replay_known_22_at_a_block_edge_in_both_search_modes() {
        let n = 518_747_045_409_932u128;
        let plan = SearchPlan::new(Template::witness(), 22, 1801, 29).unwrap();
        // This fixture checks both sieves against verified prime coordinates. Its
        // explicit finite primality oracle intentionally rejects every other site.
        let points: HashSet<_> = (0..11)
            .map(|i| Template::witness().coordinates(n, i))
            .collect();
        let mut prime = |x, y| points.contains(&(x, y));
        let mut hits = Vec::new();
        plan.scan_linear(
            n - BLOCK as u128,
            BLOCK as u64 + 2,
            &mut prime,
            &mut |x, y| hits.push((x, y)),
        )
        .unwrap();
        let class = plan.class_index(n).unwrap();
        plan.scan(
            class,
            (n / plan.wheel_modulus()) as u64,
            2,
            &mut prime,
            &mut |x, y| hits.push((x, y)),
        )
        .unwrap();
        assert_eq!(hits, vec![(n as i128 + 1, n as i128); 2]);
    }
}
