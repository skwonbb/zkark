#[global_allocator]
static PEAK: peak_alloc::PeakAlloc = peak_alloc::PeakAlloc;

use ark_bn254::{Bn254, Fr};
use ark_groth16::Groth16;
use ark_serialize::{CanonicalSerialize, Compress};
use ark_snark::SNARK;
use ark_std::rand::SeedableRng;
use zkarc_groth16::fp_from_i64;
use zkarc_groth16::session::{arc_point_native, phis_native, recorder_commit, Block, SessionCircuit, SessionParams};
use serde::Deserialize;
use std::time::Instant;

#[derive(Deserialize)]
struct Sess { s0: (i64, i64, i64), rest: Vec<(i64, i64, i64)>, arcs: Vec<(i64, i64, i64, Vec<i64>)> }
#[derive(Deserialize)]
struct Doc { flight: String, k: usize, g_max_us: i64, sessions: Vec<Sess>, bbox: [i64; 4] }
#[derive(Deserialize)]
struct Geo { n: usize, k: usize, rho: i64, #[serde(default)] l_max: Option<i64>, margin: i64, zones: Vec<Vec<(i64, i64)>>, hyps: Vec<Vec<(i64, i64, i64)>> }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let doc: Doc = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let n_req: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(1024);
    let margin = (a.get(3).and_then(|s| s.parse::<f64>().ok()).unwrap_or(1.0) * 65536.0) as i64;
    let k = doc.k;
    let s = doc.sessions.iter().max_by_key(|s| s.rest.len()).unwrap();
    let nb = n_req.div_ceil(k).min(s.arcs.len());
    let n = (nb * k).min(s.rest.len());
    let rest = s.rest[..n].to_vec();

    let (mut p, mut rmax) = ((s.s0.1, s.s0.2), 0i64);
    let l_max = s.arcs[..nb].iter().map(|a| a.2).max().unwrap();
    for (j, blk) in rest.chunks(k).enumerate() {
        let (th, ph, ll, ref sig) = s.arcs[j];
        for (i, smp) in blk.iter().enumerate() {
            let q = arc_point_native(p, th, sig[i], phis_native(ph, sig[i], ll));
            rmax = rmax.max((smp.1 - q.0).abs()).max((smp.2 - q.1).abs());
        }
        p = (blk[blk.len() - 1].1, blk[blk.len() - 1].2);
    }
    let x0 = doc.bbox[1] + 100 * 65536;
    let zone = vec![(x0, doc.bbox[2] - 100 * 65536), (x0 + 100 * 65536, doc.bbox[2] - 100 * 65536),
                    (x0 + 100 * 65536, doc.bbox[3] + 100 * 65536), (x0, doc.bbox[3] + 100 * 65536)];
    let geo: Option<Geo> = a.get(4).map(|g| serde_json::from_str(&std::fs::read_to_string(g).unwrap()).unwrap());
    let reps: usize = a.get(5).and_then(|s| s.parse().ok()).unwrap_or(5);
    let (zones, hyps): (Vec<Vec<(i64, i64)>>, Vec<Vec<(i64, i64, i64)>>) = match &geo {
        None => (vec![zone], vec![vec![(-1, 0, -x0)]; nb]),
        Some(g) => {
            assert!(g.n == n && g.k == k && g.rho == rmax && g.l_max.map_or(true, |l| l == l_max) && g.margin == margin && g.hyps.len() == nb,
                "geo json is for another (flight, n, k, rho, margin)");
            (g.zones.clone(), g.hyps.clone())
        }
    };
    let prm = SessionParams { k, g_max: doc.g_max_us, rho: rmax, l_max, margin, zones };
    let blocks: Vec<Block> = s.arcs[..nb].iter().zip(rest.chunks(k)).zip(hyps)
        .map(|((&(theta, phi, ll, ref sig), blk), hyp)| Block { theta, phi, ll, sig: sig[..blk.len()].to_vec(), hyp })
        .collect();
    let r = Fr::from(5555u64);
    let commit = recorder_commit::<Fr>(r, s.s0, &rest);
    let circ_zones = prm.zones.len();
    let circ = SessionCircuit { prm, r, s0: s.s0, rest: rest.clone(), blocks, commit };

    let ncons = {
        use ark_relations::r1cs::{ConstraintSynthesizer, ConstraintSystem};
        let cs = ConstraintSystem::<Fr>::new_ref();
        circ.clone().generate_constraints(cs.clone()).unwrap();
        assert!(cs.is_satisfied().unwrap(), "witness does not satisfy the circuit");
        cs.num_constraints()
    };
    if std::env::var("STEP_BREAKDOWN").is_ok() {
        use std::sync::atomic::Ordering::Relaxed;
        let (b, g) = (zkarc_groth16::session::CNT_BIND.load(Relaxed), zkarc_groth16::session::CNT_GEO.load(Relaxed));
        println!("BREAKDOWN,groth16,{n},{ncons},{b},{g},{}", ncons - b - g);
        return;
    }
    let mut rng = ark_std::rand::rngs::StdRng::seed_from_u64(7);
    let t = Instant::now();
    let (pk, vk) = Groth16::<Bn254>::circuit_specific_setup(circ.clone(), &mut rng).unwrap();
    let setup_ms = t.elapsed().as_millis();
    let t = Instant::now();
    let proof = Groth16::<Bn254>::prove(&pk, circ, &mut rng).unwrap();
    let prove_ms = t.elapsed().as_millis();
    let public = vec![commit, fp_from_i64::<Fr>(s.s0.1), fp_from_i64::<Fr>(s.s0.2), fp_from_i64::<Fr>(s.s0.0), fp_from_i64::<Fr>(rest.last().unwrap().0)];
    let mut vts = Vec::new();
    let mut ok = true;
    for _ in 0..reps.max(1) {
        let t = Instant::now();
        ok &= Groth16::<Bn254>::verify(&vk, &public, &proof).unwrap();
        vts.push(t.elapsed().as_micros() as f64 / 1000.0);
    }
    vts.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let verify_ms = vts[vts.len() / 2];
    let sz = |x: &dyn Fn(&mut Vec<u8>)| { let mut v = Vec::new(); x(&mut v); v.len() };
    let pk_b = sz(&|v| pk.serialize_with_mode(v, Compress::Yes).unwrap());
    let vk_b = sz(&|v| vk.serialize_with_mode(v, Compress::Yes).unwrap());
    let pr_b = sz(&|v| proof.serialize_with_mode(v, Compress::Yes).unwrap());
    println!("{} groth16 N={n} k={k} zones={} rho={:.2}cm | constraints={} ({:.0}/sample) | setup {setup_ms} ms, prove {prove_ms} ms ({:.2} ms/sample), verify {verify_ms:.2} ms | pk {:.1} MB, vk {} B, proof {} B | peak {:.0} MB | VERIFY {}",
        doc.flight, circ_zones, rmax as f64 / 655.36, ncons, ncons as f64 / n as f64, prove_ms as f64 / n as f64,
        pk_b as f64 / 1e6, vk_b, pr_b, PEAK.peak_usage_as_mb(), if ok { "OK" } else { "FAIL" });
}
