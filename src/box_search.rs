//! Exhaustive checker components meeting a closed rectangle.
//! Outside the Gaussian prime divisors of 390, every prime is a vertex of
//! the periodic graph of points coprime to 390. Its lifted components have
//! at most 71 vertices. We construct them, including across period seams.
use crate::prime::{certify_component, gp_prime_sites, CertifiedComponent, Point, PrimeTester};
use std::collections::{HashMap, HashSet};

const PERIOD: i32 = 390;
const STEPS: [(i32, i32); 4] = [(-1, -1), (-1, 1), (1, -1), (1, 1)];
const FILTERS: [i32; 13] = [7, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101, 109, 113];

#[derive(Debug, Default)]
pub struct BoxStats {
    /// Translated supercomponents whose bounding box meets the requested box.
    pub tiles: u64,
    pub norm_tests: u64,
    pub hits: u64,
}

struct Shape {
    sites: Vec<(i32, i32)>,
    edges: Vec<u128>,
    bounds: [i32; 4],
}

fn residue_index(x: i32, y: i32) -> usize {
    (x.rem_euclid(PERIOD) * PERIOD + y.rem_euclid(PERIOD)) as usize
}

fn coprime_shapes() -> Result<Vec<Shape>, String> {
    let count = (PERIOD * PERIOD) as usize;
    let mut allowed = vec![false; count];
    for x in 0..PERIOD {
        for y in 0..PERIOD {
            let norm = x * x + y * y;
            allowed[residue_index(x, y)] = [2, 3, 5, 13].iter().all(|p| norm % p != 0);
        }
    }
    let mut lifts = vec![None; count];
    let mut shapes = Vec::new();
    for i in 0..count {
        if !allowed[i] || lifts[i].is_some() {
            continue;
        }
        let root = (i as i32 / PERIOD, i as i32 % PERIOD);
        lifts[i] = Some(root);
        let mut sites = vec![root];
        let mut head = 0;
        while head < sites.len() {
            let (x, y) = sites[head];
            head += 1;
            for (dx, dy) in STEPS {
                let next = (x + dx, y + dy);
                let j = residue_index(next.0, next.1);
                if !allowed[j] {
                    continue;
                }
                match lifts[j] {
                    None => {
                        lifts[j] = Some(next);
                        sites.push(next);
                    }
                    Some(v) if v == next => {}
                    _ => return Err("nonzero winding in the coprime-to-390 graph".into()),
                }
            }
        }
        if sites.len() > 71 {
            return Err("unexpected coprime-to-390 component larger than 71".into());
        }
        let ids: HashMap<_, _> = sites.iter().enumerate().map(|(j, &p)| (p, j)).collect();
        let mut bounds = [root.0, root.0, root.1, root.1];
        let mut edges = Vec::with_capacity(sites.len());
        for &(x, y) in &sites {
            bounds[0] = bounds[0].min(x);
            bounds[1] = bounds[1].max(x);
            bounds[2] = bounds[2].min(y);
            bounds[3] = bounds[3].max(y);
            let mut adjacent = 0u128;
            for (dx, dy) in STEPS {
                if let Some(j) = ids.get(&(x + dx, y + dy)) {
                    adjacent |= 1u128 << j;
                }
            }
            edges.push(adjacent);
        }
        shapes.push(Shape {
            sites,
            edges,
            bounds,
        });
    }
    Ok(shapes)
}

// Lookup the orbit of Gaussian divisors of a rational prime. For a split p,
// norm divisibility means x +/- r*y == 0 (mod p), r^2 == -1. For an inert
// prime, both coordinates have to vanish. Masks cover all sites in a copy.
enum Layer {
    Split {
        p: i32,
        r: i32,
        plus: Vec<u128>,
        minus: Vec<u128>,
    },
    Inert {
        p: i32,
        both: Vec<u128>,
    },
}
impl Layer {
    fn new(p: i32, sites: &[(i32, i32)]) -> Self {
        if let Some(r) = (1..p).find(|r| r * r % p == p - 1) {
            let mut plus = vec![0; p as usize];
            let mut minus = vec![0; p as usize];
            for (i, &(x, y)) in sites.iter().enumerate() {
                plus[(-x - r * y).rem_euclid(p) as usize] |= 1u128 << i;
                minus[(-x + r * y).rem_euclid(p) as usize] |= 1u128 << i;
            }
            Self::Split { p, r, plus, minus }
        } else {
            let mut both = vec![0; (p * p) as usize];
            for (i, &(x, y)) in sites.iter().enumerate() {
                both[((-x).rem_euclid(p) * p + (-y).rem_euclid(p)) as usize] |= 1u128 << i;
            }
            Self::Inert { p, both }
        }
    }
    fn removed(&self, sx: i128, sy: i128) -> u128 {
        match self {
            Self::Split { p, r, plus, minus } => {
                let x = sx.rem_euclid(*p as i128) as i32;
                let y = sy.rem_euclid(*p as i128) as i32;
                plus[(x + r * y).rem_euclid(*p) as usize]
                    | minus[(x - r * y).rem_euclid(*p) as usize]
            }
            Self::Inert { p, both } => {
                let x = sx.rem_euclid(*p as i128) as i32;
                let y = sy.rem_euclid(*p as i128) as i32;
                both[(x * p + y) as usize]
            }
        }
    }
}

fn pop(mask: &mut u128) -> usize {
    let i = mask.trailing_zeros() as usize;
    *mask &= *mask - 1;
    i
}

fn keep_large(edges: &[u128], available: u128, inside: u128, target: u32) -> u128 {
    let mut left = available;
    let mut keep = 0;
    while left.count_ones() >= target {
        let mut frontier = left & left.wrapping_neg();
        let mut component = frontier;
        while frontier != 0 {
            let i = pop(&mut frontier);
            let new = edges[i] & left & !component;
            component |= new;
            frontier |= new;
        }
        left &= !component;
        if component.count_ones() >= target && component & inside != 0 {
            keep |= component;
        }
    }
    keep
}

fn inside((x, y): Point, b: &[i128; 4]) -> bool {
    b[0] <= x && x <= b[1] && b[2] <= y && y <= b[3]
}

fn exceptional_components() -> Result<Vec<CertifiedComponent>, String> {
    let mut found = Vec::<CertifiedComponent>::new();
    // Representatives modulo sign changes and interchanging coordinates.
    for (a, b) in [(1, 1), (3, 0), (2, 1), (3, 2)] {
        for (x, y) in [(a, b), (b, a)] {
            for seed in [(x, y), (-x, y), (x, -y), (-x, -y)] {
                if !found.iter().any(|c| c.members.contains(&seed)) {
                    found.push(certify_component(seed)?);
                }
            }
        }
    }
    Ok(found)
}

pub fn search_box(
    x_min: i128,
    x_max: i128,
    y_min: i128,
    y_max: i128,
    target: u32,
    include_central: bool,
    mut on_hit: impl FnMut(&CertifiedComponent),
) -> Result<BoxStats, String> {
    if x_min > x_max || y_min > y_max || target == 0 {
        return Err("box endpoints must be ordered and the target must be positive".into());
    }
    let bounds = [x_min, x_max, y_min, y_max];
    // Headroom for unwrapping the templates and translating points past edges.
    let margin = 4 * i128::from(PERIOD);
    if bounds
        .iter()
        .any(|&n| n < i128::MIN + margin || n > i128::MAX - margin)
    {
        return Err("box too near the signed 128-bit coordinate limit".into());
    }
    let mut stats = BoxStats::default();
    let mut exceptions: HashSet<Point> = HashSet::new();
    for c in exceptional_components()? {
        exceptions.extend(c.members.iter().copied());
        if c.members.len() >= target as usize
            && c.members.iter().any(|&p| inside(p, &bounds))
            && (include_central || !c.members.contains(&(2, 1)))
        {
            on_hit(&c);
            stats.hits += 1;
        }
    }
    if target > 71 {
        return Ok(stats);
    }
    let shapes = coprime_shapes()?;
    let mut tester = PrimeTester::new();
    let period = i128::from(PERIOD);
    let ceil = |v: i128| v.div_euclid(period) + i128::from(v.rem_euclid(period) != 0);
    for shape in shapes.iter().filter(|s| s.sites.len() >= target as usize) {
        let [xa, xb, ya, yb] = shape.bounds.map(i128::from);
        // Bound whole lifted copies, including those straddling a box edge.
        let (ix0, ix1) = (ceil(x_min - xb), (x_max - xa).div_euclid(period));
        let (iy0, iy1) = (ceil(y_min - yb), (y_max - ya).div_euclid(period));
        if ix0 > ix1 || iy0 > iy1 {
            continue;
        }
        let layers: Vec<_> = FILTERS
            .into_iter()
            .map(|p| Layer::new(p, &shape.sites))
            .collect();
        for ix in ix0..=ix1 {
            let sx = ix * period;
            for iy in iy0..=iy1 {
                let sy = iy * period;
                stats.tiles = stats.tiles.checked_add(1).ok_or("box counter overflow")?;
                let point = |j: usize| {
                    (
                        sx + i128::from(shape.sites[j].0),
                        sy + i128::from(shape.sites[j].1),
                    )
                };
                let all = (1u128 << shape.sites.len()) - 1;
                let mut possible = all;
                // Near the origin a site divisible by a sieve prime may be that
                // prime itself. Omitting these layers here preserves all cases.
                let q = i128::from(*FILTERS.last().unwrap());
                let near = !(sx + xa > q || sx + xb < -q || sy + ya > q || sy + yb < -q);
                if !near {
                    for layer in &layers {
                        possible &= !layer.removed(sx, sy);
                        if possible.count_ones() < target {
                            break;
                        }
                    }
                }
                if possible.count_ones() < target {
                    continue;
                }
                let mut in_box = 0u128;
                for j in 0..shape.sites.len() {
                    let site = point(j);
                    if inside(site, &bounds) {
                        in_box |= 1u128 << j;
                    }
                    if near && exceptions.contains(&site) {
                        possible &= !(1u128 << j);
                    }
                }
                possible = keep_large(&shape.edges, possible, in_box, target);
                let mut todo = possible;
                while todo != 0 && possible.count_ones() >= target {
                    let j = pop(&mut todo);
                    let (x, y) = point(j);
                    stats.norm_tests = stats
                        .norm_tests
                        .checked_add(1)
                        .ok_or("box counter overflow")?;
                    if !tester.is_probable_prime(x, y) {
                        possible &= !(1u128 << j);
                    }
                }
                possible = keep_large(&shape.edges, possible, in_box, target);
                if possible == 0 {
                    continue;
                }
                // Disentangle any false positive connecting two true components.
                let sites: Vec<_> = (0..shape.sites.len())
                    .filter(|&j| possible & (1u128 << j) != 0)
                    .map(&point)
                    .collect();
                let primes = gp_prime_sites(&sites)?;
                let mut proven = 0u128;
                for j in 0..shape.sites.len() {
                    if primes.contains(&point(j)) {
                        proven |= 1u128 << j;
                    }
                }
                let mut qualified = keep_large(&shape.edges, proven, in_box, target);
                while qualified != 0 {
                    let j = qualified.trailing_zeros() as usize;
                    let c = certify_component(point(j))?;
                    for k in 0..shape.sites.len() {
                        if c.members.binary_search(&point(k)).is_ok() {
                            qualified &= !(1u128 << k);
                        }
                    }
                    on_hit(&c);
                    stats.hits = stats.hits.checked_add(1).ok_or("box counter overflow")?;
                }
            }
        }
    }
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn finite_lifts_have_the_published_bound() {
        let shapes = coprime_shapes().unwrap();
        assert_eq!(shapes.iter().map(|s| s.sites.len()).max(), Some(71));
        assert_eq!(shapes.iter().map(|s| s.sites.len()).sum::<usize>(), 36864);
    }
    #[test]
    fn all_shapes_match_trial_division_at_period_boundaries() {
        fn prime((x, y): Point) -> bool {
            let (a, b) = (x.abs(), y.abs());
            let n = if a == 0 || b == 0 {
                let v = a + b;
                if v % 4 != 3 {
                    return false;
                }
                v
            } else {
                a * a + b * b
            };
            n >= 2 && (2..).take_while(|&k| k * k <= n).all(|k| n % k != 0)
        }
        for (x0, y0) in [(384, -4), (-395, 384), (-10, -12)] {
            let mut expected = std::collections::BTreeSet::new();
            let mut checked = HashSet::new();
            for x in x0..=x0 + 10 {
                for y in y0..=y0 + 10 {
                    if !checked.insert((x, y)) || !prime((x, y)) {
                        continue;
                    }
                    let mut group = vec![(x, y)];
                    let mut i = 0;
                    while i < group.len() {
                        let (a, b) = group[i];
                        i += 1;
                        for (dx, dy) in STEPS {
                            let site = (a + i128::from(dx), b + i128::from(dy));
                            if checked.insert(site) && prime(site) {
                                group.push(site);
                            }
                        }
                    }
                    if group.len() >= 2 && !group.contains(&(2, 1)) {
                        group.sort_unstable();
                        expected.insert(group);
                    }
                }
            }
            let mut actual = std::collections::BTreeSet::new();
            search_box(x0, x0 + 10, y0, y0 + 10, 2, false, |c| {
                assert!(actual.insert(c.members.clone()));
            })
            .unwrap();
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn one_site_boxes_report_the_whole_component_and_origin_exception() {
        let (x, y) = (518747045409933, 518747045409932);
        let mut hits = Vec::new();
        search_box(x, x, y, y, 22, false, |c| hits.push(c.members.len())).unwrap();
        assert_eq!(hits, [22]);
        let x = 2;
        assert_eq!(search_box(-x, x, -x, x, 90, false, |_| {}).unwrap().hits, 0);
        assert_eq!(search_box(-x, x, -x, x, 90, true, |_| {}).unwrap().hits, 1);
        let mut edge = Vec::new();
        search_box(-13, -9, -10, 10, 16, false, |c| edge.push(c.members.len())).unwrap();
        assert!(edge.contains(&16));
    }
}
