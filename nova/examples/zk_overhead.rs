#[global_allocator]
static PEAK: peak_alloc::PeakAlloc = peak_alloc::PeakAlloc;

use zkarc_nova::session::{load_real_session_geo, SessionChain, SessionStep};
use zkarc_nova::zkdirect::ZkDirectSNARK;
use nova_snark::{
    nova::{nifs::NIFSRelaxed, CompressedSNARK, PublicParams, RecursiveSNARK},
    provider::{hyperkzg, ipa_pc, Bn256EngineKZG, GrumpkinEngine, PallasEngine, VestaEngine},
    r1cs::R1CSShape,
    spartan::{direct::DirectSNARK, snark::RelaxedR1CSSNARK},
    traits::{commitment::CommitmentEngineTrait, snark::default_ck_hint, Engine, ROConstants, ROConstantsCircuit},
};
use serde::Deserialize;
use std::time::Instant;

type Ck<E> = <<E as Engine>::CE as CommitmentEngineTrait<E>>::CommitmentKey;

#[derive(Deserialize)]
#[serde(bound = "")]
#[allow(dead_code)]
struct PPMirror<E1: Engine<Base = <E2 as Engine>::Scalar>, E2: Engine<Base = <E1 as Engine>::Scalar>> {
    f_arity: usize,
    ro1: ROConstants<E1>,
    roc1: ROConstantsCircuit<E2>,
    ro2: ROConstants<E2>,
    roc2: ROConstantsCircuit<E1>,
    ck1: Ck<E1>,
    s1: R1CSShape<E1>,
    ck2: Ck<E2>,
    s2: R1CSShape<E2>,
}

fn ms(t: Instant) -> f64 { t.elapsed().as_secs_f64() * 1e3 }
fn med(mut v: Vec<f64>) -> f64 { v.sort_by(|a, b| a.partial_cmp(b).unwrap()); v[v.len() / 2] }

fn zk_step<E: Engine>(ck: &Ck<E>, s: &R1CSShape<E>, reps: usize) -> (f64, f64, usize) {
    let ro = ROConstants::<E>::default();
    let dg = E::Scalar::from(7u64);
    let (ua, wa) = s.sample_random_instance_witness(ck).unwrap();
    let (mut ts, mut tf) = (Vec::new(), Vec::new());
    let mut bytes = 0;
    for _ in 0..reps {
        let t = Instant::now();
        let (ur, wr) = s.sample_random_instance_witness(ck).unwrap();
        ts.push(ms(t));
        let t = Instant::now();
        let (nifs, _) = NIFSRelaxed::prove(ck, &ro, &dg, s, &ua, &wa, &ur, &wr).unwrap();
        tf.push(ms(t));
        bytes = bincode::serialize(&ur).unwrap().len() + bincode::serialize(&nifs).unwrap().len() + 2 * 32;
    }
    (med(ts), med(tf), bytes)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a[2].as_str();
    let n: usize = a[3].parse().unwrap();
    let reps: usize = a.get(4).and_then(|s| s.parse().ok()).unwrap_or(5);
    let zones = a.get(5).map(|s| s.as_str());
    let (rs_, rep) = load_real_session_geo(&a[1], -1, n, 1.0, zones);
    assert!(rep.iter().all(|r| r.fails.is_empty()), "some blocks have no admissible hyperplane");
    let k = rs_.prm.k;
    let n = rs_.rest.len();
    let tag = format!("{} k={k} N={n} zones={}", rs_.flight, rs_.prm.zones.len());

    macro_rules! fold_zk {
        ($E1:ty, $E2:ty, $S1:ty, $S2:ty) => {{
            type Sc = <$E1 as Engine>::Scalar;
            let pp = PublicParams::<$E1, $E2, SessionStep>::setup(&rs_.steps[0], &*default_ck_hint::<$E1>(), &*default_ck_hint::<$E2>()).unwrap();
            let (c1, c2) = pp.num_constraints();
            let m: PPMirror<$E1, $E2> = bincode::deserialize(&bincode::serialize(&pp).unwrap()).unwrap();
            assert_eq!(m.s1.num_cons(), c1, "mirror layout mismatch (primary)");
            assert_eq!(m.s2.num_cons(), c2, "mirror layout mismatch (secondary)");
            let (s1, f1, b1) = zk_step::<$E1>(&m.ck1, &m.s1, reps);
            let (s2, f2, b2) = zk_step::<$E2>(&m.ck2, &m.s2, reps);
            drop(m);
            let (z0, zf) = rs_.io::<Sc>();
            let mut r = RecursiveSNARK::<$E1, $E2, SessionStep>::new(&pp, &rs_.steps[0], &z0).unwrap();
            for st in &rs_.steps { r.prove_step(&pp, st).unwrap(); }
            let out = r.verify(&pp, rs_.steps.len(), &z0).unwrap();
            assert_eq!(out, zf);
            let (dpk, dvk) = CompressedSNARK::<$E1, $E2, SessionStep, $S1, $S2>::setup(&pp).unwrap();
            let mut td = Vec::new();
            let mut psz = 0;
            for _ in 0..reps.min(3) {
                let t = Instant::now();
                let comp = CompressedSNARK::<$E1, $E2, SessionStep, $S1, $S2>::prove(&pp, &dpk, &r).unwrap();
                td.push(ms(t));
                assert!(comp.verify(&dvk, rs_.steps.len(), &z0).is_ok());
                psz = bincode::serialize(&comp).unwrap().len();
            }
            let zk = s1 + f1 + s2 + f2;
            let dec = med(td);
            println!("{mode} | {tag} | cons primary={c1} secondary={c2}");
            println!("  ZK work: rand1 {s1:.1} + nifs1 {f1:.1} + rand2 {s2:.1} + nifs2 {f2:.1} = {zk:.1} ms (median of {reps})");
            println!("  decider (ZK, incl. above) {dec:.0} ms → ZK share {:.1}% | proof {psz} B, ZK part {} B ({:.1}%) | peak {:.1} MB",
                100.0 * zk / dec, b1 + b2, 100.0 * (b1 + b2) as f64 / psz as f64, PEAK.peak_usage_as_mb());
            println!("CSV,{mode},{},{k},{n},{c1},{c2},{s1:.2},{f1:.2},{s2:.2},{f2:.2},{zk:.2},{dec:.1},{psz},{}", rs_.flight, b1 + b2);
        }};
    }
    macro_rules! mono {
        ($E:ty, $S:ty, $zk:expr) => {{
            type Sc = <$E as Engine>::Scalar;
            let ch = SessionChain { steps: rs_.steps.clone() };
            let (z0, zf) = rs_.io::<Sc>();
            let io = [z0.clone(), zf].concat();
            PEAK.reset_peak_usage();
            if $zk {
                type Z = ZkDirectSNARK<$E, $S, SessionChain>;
                let t = Instant::now();
                let (pk, vk) = Z::setup(&ch).unwrap();
                let kg = ms(t);
                let cons = pk.shape.num_cons();
                if std::env::var("ZK_KEYS_ONLY").is_ok() {
                    let pkb = bincode::serialize(&pk).map(|v| v.len()).unwrap_or(0);
                    let vkb = bincode::serialize(&vk).map(|v| v.len()).unwrap_or(0);
                    println!("KEYS,{mode},{},{k},{n},{cons},{kg:.0},{pkb},{vkb}", rs_.flight);
                    return;
                }
                let t = Instant::now();
                let (pf, tm) = Z::prove(&pk, &ch, &z0).unwrap();
                let pr = ms(t);
                let mut vts = Vec::new();
                let mut ok = true;
                for _ in 0..reps.max(1) {
                    let t = Instant::now();
                    ok &= pf.verify(&vk, &io).is_ok();
                    vts.push(ms(t));
                }
                let vf = med(vts);
                let pkb = bincode::serialize(&pk).map(|v| v.len()).unwrap_or(0);
                let psz = bincode::serialize(&pf).unwrap().len();
                println!("{mode} | {tag} | cons {cons} | keygen {kg:.0} ms | prove {pr:.0} ms (witness {:.0} + ZK {:.0} + spartan {:.0}) | verify {vf:.1} ms (median of {reps}) | proof {psz} B | pk {:.1} MB | peak {:.1} MB | VERIFY {}",
                    tm.witness_ms, tm.zk_ms, tm.spartan_ms, pkb as f64 / 1e6, PEAK.peak_usage_as_mb(), if ok { "OK" } else { "FAIL" });
                println!("CSV,{mode},{},{k},{n},{cons},{kg:.0},{pr:.0},{:.0},{vf:.2},{psz},{:.1},{}", rs_.flight, tm.zk_ms, PEAK.peak_usage_as_mb(), ok as u8);
            } else {
                type D = DirectSNARK<$E, $S, SessionChain>;
                let t = Instant::now();
                let (pk, vk) = D::setup(ch.clone()).unwrap();
                let kg = ms(t);
                let t = Instant::now();
                let pf = D::prove(&pk, ch, &z0).unwrap();
                let pr = ms(t);
                let mut vts = Vec::new();
                let mut ok = true;
                for _ in 0..reps.max(1) {
                    let t = Instant::now();
                    ok &= pf.verify(&vk, &io).is_ok();
                    vts.push(ms(t));
                }
                let vf = med(vts);
                let pkb = bincode::serialize(&pk).map(|v| v.len()).unwrap_or(0);
                let psz = bincode::serialize(&pf).unwrap().len();
                println!("{mode} | {tag} | keygen {kg:.0} ms | prove {pr:.0} ms | verify {vf:.1} ms (median of {reps}) | proof {psz} B | pk {:.1} MB | peak {:.1} MB | VERIFY {}",
                    pkb as f64 / 1e6, PEAK.peak_usage_as_mb(), if ok { "OK" } else { "FAIL" });
                println!("CSV,{mode},{},{k},{n},,{kg:.0},{pr:.0},,{vf:.2},{psz},{:.1},{}", rs_.flight, PEAK.peak_usage_as_mb(), ok as u8);
            }
        }};
    }
    type SI1 = RelaxedR1CSSNARK<PallasEngine, ipa_pc::EvaluationEngine<PallasEngine>>;
    type SI2 = RelaxedR1CSSNARK<VestaEngine, ipa_pc::EvaluationEngine<VestaEngine>>;
    type SK1 = RelaxedR1CSSNARK<Bn256EngineKZG, hyperkzg::EvaluationEngine<Bn256EngineKZG>>;
    type SK2 = RelaxedR1CSSNARK<GrumpkinEngine, ipa_pc::EvaluationEngine<GrumpkinEngine>>;
    match mode {
        "fold_ipa" => fold_zk!(PallasEngine, VestaEngine, SI1, SI2),
        "fold_kzg" => fold_zk!(Bn256EngineKZG, GrumpkinEngine, SK1, SK2),
        "mono_ipa" => mono!(PallasEngine, SI1, false),
        "mono_kzg" => mono!(Bn256EngineKZG, SK1, false),
        "mono_ipa_zk" => mono!(PallasEngine, SI1, true),
        "mono_kzg_zk" => mono!(Bn256EngineKZG, SK1, true),
        _ => panic!("mode"),
    }
}
