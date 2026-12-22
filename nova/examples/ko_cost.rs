use zkarc_nova::fp;
use zkarc_nova::session::{build_steps, synthetic_session, q};
use nova_snark::frontend::{gadgets::num::AllocatedNum, test_cs::TestConstraintSystem, ConstraintSystem};
use nova_snark::provider::PallasEngine;
use nova_snark::traits::{circuit::StepCircuit, Engine};
type F = <PallasEngine as Engine>::Scalar;

fn ngon(n: usize, dy: f64) -> Vec<(i64, i64)> {
    if n == 2 {
        return vec![(q(1050.0), q(dy - 50.0)), (q(1050.0), q(dy + 50.0))];
    }
    (0..n).map(|i| {
        let a = std::f64::consts::TAU * i as f64 / n as f64;
        (q(1100.0 + 50.0 * a.cos()), q(dy + 50.0 * a.sin()))
    }).collect()
}

fn count(k: usize, zones: Vec<Vec<(i64, i64)>>) -> (usize, bool) {
    let (mut prm, s0, rest, arcs, _) = synthetic_session(k, k, &[0.05]);
    let m = zones.len();
    prm.zones = zones;
    let hyps = vec![vec![(-1, 0, -q(1000.0)); m]; arcs.len()];
    let steps = build_steps(&prm, 1, s0, &rest, &arcs, &hyps);
    let mut cs = TestConstraintSystem::<F>::new();
    let z = [fp::<F>(s0.1), fp::<F>(s0.2), fp::<F>(s0.0), F::from(1u64), fp::<F>(0)];
    let zv: Vec<AllocatedNum<F>> = z.iter().enumerate()
        .map(|(i, &v)| AllocatedNum::alloc(cs.namespace(|| format!("z{i}")), || Ok(v)).unwrap()).collect();
    steps[0].synthesize(&mut cs, &zv).unwrap();
    (cs.num_constraints(), cs.is_satisfied())
}

fn main() {
    let k: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(8);
    let (base, ok0) = count(k, vec![]);
    println!("k {k} | step without zones: {base} constraints (sat {ok0})");
    println!("-- one zone, N vertices --");
    let mut prev = None;
    for n in [2usize, 3, 4, 5, 6, 8, 12, 16] {
        let (c, ok) = count(k, vec![ngon(n, 0.0)]);
        let d = prev.map(|p: (usize, usize)| (c - p.1) as f64 / (n - p.0) as f64);
        println!("N {n:2} | step {c} | zone cost {} | per extra vertex {} | sat {ok}", c - base,
            d.map_or("-".into(), |x| format!("{x:.0}")));
        prev = Some((n, c));
    }
    println!("-- M zones, 4 vertices each --");
    for mz in [1usize, 2, 4, 8, 16] {
        let zs = (0..mz).map(|j| ngon(4, 200.0 * j as f64)).collect();
        let (c, ok) = count(k, zs);
        println!("M {mz:2} | step {c} | zones cost {} | per zone {:.0} | sat {ok}", c - base, (c - base) as f64 / mz as f64);
    }
}
