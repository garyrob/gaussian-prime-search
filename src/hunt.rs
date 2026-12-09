use crate::{bird, prime, search};
use prime::{CertifiedComponent, Point, PrimeTester};
use serde_json::{json, Value};
use std::collections::BTreeSet;

pub enum Plan {
    General(search::SearchPlan),
    Bird(bird::BirdPlan),
    Axis(bird::BirdPlan),
}

#[derive(Default, Clone, Copy, Debug)]
pub struct Counts {
    pub placements: u64,
    pub survivors: u64,
    pub prime_tests: u64,
}
impl Counts {
    pub fn add(&mut self, b: Self) {
        self.placements += b.placements;
        self.survivors += b.survivors;
        self.prime_tests += b.prime_tests;
    }
}

impl Plan {
    pub fn new(mode: &str, target: u32, sieve: u32, wheel: u32) -> Result<Self, String> {
        match mode {
            "general" => search::SearchPlan::new(search::Template::compact(), target, sieve, wheel)
                .map(Self::General),
            "diagonal-wide" => {
                search::SearchPlan::new(search::Template::wide(), target, sieve, wheel)
                    .map(Self::General)
            }
            "bird" | "bird-mirror" => {
                bird::BirdPlan::new(target, sieve, wheel, mode == "bird-mirror").map(Self::Bird)
            }
            "axis" | "axis-mirror" => {
                bird::BirdPlan::axis(target, sieve, wheel, mode == "axis-mirror").map(Self::Axis)
            }
            "axis-wide" | "axis-wide-mirror" => {
                bird::BirdPlan::axis_wide(target, sieve, wheel, mode == "axis-wide-mirror")
                    .map(Self::Axis)
            }
            _ => Err(format!("unknown search mode {mode}")),
        }
    }
    pub fn class_count(&self) -> u128 {
        match self {
            Self::General(p) => p.class_count(),
            Self::Bird(p) | Self::Axis(p) => p.class_count(),
        }
    }
    pub fn wheel_modulus(&self) -> u128 {
        match self {
            Self::General(p) => p.wheel_modulus(),
            Self::Bird(p) | Self::Axis(p) => p.wheel_modulus(),
        }
    }
    pub fn block(
        &self,
        job: u64,
        block_size: u64,
        tester: &mut PrimeTester,
    ) -> Result<(Counts, BTreeSet<Point>), String> {
        let classes = self.class_count();
        if classes == 0 {
            return Err("empty wheel".into());
        }
        let class = u128::from(job) % classes;
        let band = u64::try_from(u128::from(job) / classes).map_err(|e| e.to_string())?;
        let start = band
            .checked_mul(block_size)
            .ok_or("search index exceeds u64")?;
        let mut seeds = BTreeSet::new();
        let mut hit = |x, y| {
            seeds.insert((x, y));
        };
        let mut is_prime = |x, y| tester.is_probable_prime(x, y);
        let counts = match self {
            Self::General(plan) => {
                let s = plan.scan(class, start, block_size, &mut is_prime, &mut hit)?;
                Counts {
                    placements: s.placements,
                    survivors: s.survivors,
                    prime_tests: s.prime_tests,
                }
            }
            Self::Bird(plan) | Self::Axis(plan) => {
                let mut s = plan.scan(class, start, block_size, &mut is_prime, &mut hit)?;
                if job == 0 {
                    // A sieve divisor can itself be a prime site near the origin.
                    // Include that short interval once, even for missing wheel classes.
                    let small = plan.scan_linear(
                        0,
                        (plan.direct_through() + 1) as u64,
                        &mut is_prime,
                        &mut hit,
                    )?;
                    s.placements += small.placements;
                    s.survivors += small.survivors;
                    s.prime_tests += small.prime_tests;
                }
                Counts {
                    placements: s.placements,
                    survivors: s.survivors,
                    prime_tests: s.prime_tests,
                }
            }
        };
        Ok((counts, seeds))
    }
    pub fn bird_count(
        &self,
        seed: Point,
        comp: &CertifiedComponent,
    ) -> Result<Option<usize>, String> {
        if let Self::Bird(p) = self {
            let anchor = u128::try_from(seed.0).map_err(|_| "invalid bird anchor")?;
            let sites = p.prime_sites(anchor, &mut |x, y| {
                comp.members.binary_search(&(x, y)).is_ok()
            })?;
            Ok(Some(sites.len()))
        } else {
            Ok(None)
        }
    }
}
pub fn record(component: &CertifiedComponent, seed: Point, bird_count: Option<usize>) -> Value {
    let coords = |v: &[Point]| {
        v.iter()
            .map(|(x, y)| [x.to_string(), y.to_string()])
            .collect::<Vec<_>>()
    };
    let mut rec = json!({"size":component.members.len(), "seed":[seed.0.to_string(),seed.1.to_string()],
        "members":coords(&component.members), "boundary":coords(&component.boundary)});
    if let Some(n) = bird_count {
        rec["connected_bird_sites"] = json!(n);
    }
    rec
}
