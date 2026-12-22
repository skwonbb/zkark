#[global_allocator]
static PEAK: peak_alloc::PeakAlloc = peak_alloc::PeakAlloc;

use zkarc_nova::fp;
use zkarc_nova::session::{load_real_session_geo, SessionStep};
use nova_snark::{
    frontend::{num::AllocatedNum, test_cs::TestConstraintSystem, ConstraintSystem},
    nova::{CompressedSNARK, PublicParams, RecursiveSNARK},
    provider::{hyperkzg, ipa_pc, Bn256EngineKZG, GrumpkinEngine, PallasEngine, VestaEngine},
    spartan::snark::RelaxedR1CSSNARK,
    traits::{circuit::StepCircuit, snark::default_ck_hint, Engine},
};
use std::time::Instant;

fn unsat(st: &SessionStep) -> Option<String> {
    type F = <PallasEngine as Engine>::Scalar;
    let mut cs = TestConstraintSystem::<F>::new();
    let zv = [fp::<F>(st.p.0), fp::<F>(st.p.1), fp::<F>(st.t), F::from(9u64), fp::<F>(st.n)];
    let z: Vec<_> = zv.iter().enumerate()
        .map(|(i, &v)| AllocatedNum::alloc(cs.namespace(|| format!("z{i}")), || Ok(v)).unwrap()).collect();
    StepCircuit::<F>::synthesize(st, &mut cs, &z).unwrap();
    if cs.is_satisfied() { None } else { Some(cs.which_is_unsatisfied().unwrap_or("?").to_string()) }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(3).map(|s| s.as_str()).unwrap_or("check");
    let be = a.get(4).map(|s| s.as_str()).unwrap_or("ipa");
    let margin_m: f64 = a.get(5).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let n_max: usize = a.get(6).and_then(|s| s.parse().ok()).unwrap_or(0);
    let reps: usize = a.get(7).and_then(|s| s.parse().ok()).unwrap_or(5);
    let (rs, rep) = load_real_session_geo(&a[1], -1, n_max, margin_m, Some(&a[2]));
    let n = rs.rest.len();
    if mode == "dump" {
        let hyps: Vec<_> = rs.steps.iter().map(|s| s.w.hyp.clone()).collect();
        println!("{}", serde_json::json!({"flight": rs.flight, "n": n, "k": rs.prm.k, "rho": rs.prm.rho, "l_max": rs.prm.l_max, "margin": rs.prm.margin,
            "zones": rs.prm.zones, "hyps": hyps}));
        assert!(rep.iter().all(|r| r.fails.is_empty()), "some blocks have no admissible hyperplane");
        return;
    }
    println!("{} sess{} N={n} k={} blocks={} rho={:.2} cm m={margin_m} m zones={}",
        rs.flight, rs.idx, rs.prm.k, rs.steps.len(), rs.prm.rho as f64 / 655.36, rs.prm.zones.len());
    let mut all_found = true;
    for (zi, r) in rep.iter().enumerate() {
        all_found &= r.fails.is_empty();
        let worst = r.fails.iter().map(|f| f.1).fold(0.0, f64::max);
        println!("  zone{zi} {} ({} verts): hyperplane found for {}/{} blocks | min slack {:.3} m @blk{} | fails {} (worst shortfall {:.3} m) {:?}",
            r.kind, rs.prm.zones[zi].len(), rs.steps.len() - r.fails.len(), rs.steps.len(), r.min_slack_m, r.min_slack_blk,
            r.fails.len(), worst, &r.fails[..r.fails.len().min(5)]);
    }
    if mode == "check" {
        let bad: Vec<(usize, String)> = rs.steps.iter().enumerate().filter_map(|(j, s)| unsat(s).map(|w| (j, w))).collect();
        println!("  circuit check: {} / {} steps satisfied {:?} | {}", rs.steps.len() - bad.len(), rs.steps.len(),
            &bad[..bad.len().min(3)], if bad.is_empty() && all_found { "PASS" } else { "FAIL" });
        return;
    }
    assert!(all_found, "some blocks have no admissible hyperplane");
    macro_rules! run {
        ($E1:ty, $E2:ty, $S1:ty, $S2:ty) => {{
            type Sc = <$E1 as Engine>::Scalar;
            let (z0, zf) = rs.io::<Sc>();
            let t = Instant::now();
            let pp = PublicParams::<$E1, $E2, SessionStep>::setup(&rs.steps[0], &*default_ck_hint::<$E1>(), &*default_ck_hint::<$E2>()).unwrap();
            let setup_ms = t.elapsed().as_millis();
            let (c1, c2) = pp.num_constraints();
            let mut r = RecursiveSNARK::<$E1, $E2, SessionStep>::new(&pp, &rs.steps[0], &z0).unwrap();
            let t = Instant::now();
            for (i, st) in rs.steps.iter().enumerate() { r.prove_step(&pp, st).unwrap_or_else(|e| panic!("step {i}: {e:?}")); }
            let fold_ms = t.elapsed().as_millis();
            assert_eq!(r.verify(&pp, rs.steps.len(), &z0).unwrap(), zf, "final state != (end, commitment, N)");
            let (dpk, dvk) = CompressedSNARK::<$E1, $E2, SessionStep, $S1, $S2>::setup(&pp).unwrap();
            let t = Instant::now();
            let comp = CompressedSNARK::<$E1, $E2, SessionStep, $S1, $S2>::prove(&pp, &dpk, &r).unwrap();
            let dec_ms = t.elapsed().as_millis();
            let mut vts = Vec::new();
            let mut ok = true;
            for _ in 0..reps.max(1) {
                let t = Instant::now();
                ok &= comp.verify(&dvk, rs.steps.len(), &z0).is_ok();
                vts.push(t.elapsed().as_secs_f64() * 1e3);
            }
            vts.sort_by(|x, y| x.partial_cmp(y).unwrap());
            let ver_ms = vts[vts.len() / 2];
            let psz = bincode::serialize(&comp).unwrap().len();
            let (pp_b, pk_b, vk_b) = (bincode::serialize(&pp).unwrap().len(), bincode::serialize(&dpk).unwrap().len(), bincode::serialize(&dvk).unwrap().len());
            println!("  [{be}] cons/step {c1}+{c2} | setup {setup_ms} ms | fold {:.1} s ({:.2} ms/sample) | decider {dec_ms} ms | verify {ver_ms:.1} ms (median of {}) | proof {psz} B | pp {:.1} MB, dpk {:.1} MB, dvk {:.1} KB | peak {:.1} MB | VERIFY {}",
                fold_ms as f64 / 1e3, fold_ms as f64 / n as f64, vts.len(), pp_b as f64 / 1e6, pk_b as f64 / 1e6, vk_b as f64 / 1e3, PEAK.peak_usage_as_mb(), if ok { "OK" } else { "FAIL" });
            println!("CSV,fold_{be},{},{n},{},{},{c1},{c2},{setup_ms},{fold_ms},{dec_ms},{ver_ms:.2},{psz},{pp_b},{pk_b},{vk_b},{:.1},{}",
                rs.flight, rs.prm.k, rs.prm.zones.len(), PEAK.peak_usage_as_mb(), ok as u8);
        }};
    }
    match be {
        "ipa" => run!(PallasEngine, VestaEngine, RelaxedR1CSSNARK<PallasEngine, ipa_pc::EvaluationEngine<PallasEngine>>, RelaxedR1CSSNARK<VestaEngine, ipa_pc::EvaluationEngine<VestaEngine>>),
        "kzg" => run!(Bn256EngineKZG, GrumpkinEngine, RelaxedR1CSSNARK<Bn256EngineKZG, hyperkzg::EvaluationEngine<Bn256EngineKZG>>, RelaxedR1CSSNARK<GrumpkinEngine, ipa_pc::EvaluationEngine<GrumpkinEngine>>),
        _ => panic!("backend"),
    }
}
