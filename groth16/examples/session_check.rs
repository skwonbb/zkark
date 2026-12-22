use ark_bn254::Fr;
use ark_relations::r1cs::{ConstraintSynthesizer, ConstraintSystem};
use zkarc_groth16::session::{arc_point_native, phis_native, recorder_commit, Block, SessionCircuit, SessionParams};
use serde::Deserialize;

#[derive(Deserialize)]
struct Sess { s0: (i64, i64, i64), rest: Vec<(i64, i64, i64)>, arcs: Vec<(i64, i64, i64, Vec<i64>)> }
#[derive(Deserialize)]
struct Doc { flight: String, k: usize, sessions: Vec<Sess>, bbox: [i64; 4] }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let doc: Doc = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let k = doc.k;
    let si = (0..doc.sessions.len()).max_by_key(|&i| doc.sessions[i].rest.len()).unwrap();
    let s = &doc.sessions[si];
    let x0 = doc.bbox[1] + 100 * 65536;
    let zone = vec![(x0, doc.bbox[2] - 100 * 65536), (x0 + 100 * 65536, doc.bbox[2] - 100 * 65536),
                    (x0 + 100 * 65536, doc.bbox[3] + 100 * 65536), (x0, doc.bbox[3] + 100 * 65536)];
    let mut subs = Vec::new();
    let mut st = s.s0;
    let (mut rmax, mut jr, mut gmax, mut jg) = (0i64, 0usize, 0i64, 0usize);
    for (j, blk) in s.rest.chunks(k).enumerate() {
        let (theta, phi, ll, ref sig) = s.arcs[j];
        let mut pt = st.0;
        for (i, smp) in blk.iter().enumerate() {
            let q = arc_point_native((st.1, st.2), theta, sig[i], phis_native(phi, sig[i], ll));
            let r = (smp.1 - q.0).abs().max((smp.2 - q.1).abs());
            if r > rmax { rmax = r; jr = j; }
            if smp.0 - pt > gmax { gmax = smp.0 - pt; jg = j; }
            pt = smp.0;
        }
        subs.push((st, blk.to_vec(), Block { theta, phi, ll, sig: sig[..blk.len()].to_vec(), hyp: vec![(-1, 0, -x0)] }));
        st = blk[blk.len() - 1];
    }
    let sat = |j: usize, rho: i64, g: i64| -> bool {
        let (s0, ref rest, ref b) = subs[j];
        let prm = SessionParams { k, g_max: g, rho, l_max: b.ll, margin: 65536, zones: vec![zone.clone()] };
        let r = Fr::from(5555u64);
        let commit = recorder_commit::<Fr>(r, s0, rest);
        let c = SessionCircuit { prm, r, s0, rest: rest.clone(), blocks: vec![b.clone()], commit };
        let cs = ConstraintSystem::<Fr>::new_ref();
        c.generate_constraints(cs.clone()).unwrap();
        cs.is_satisfied().unwrap()
    };
    let bad: Vec<usize> = (0..subs.len()).filter(|&j| !sat(j, rmax, gmax)).collect();
    let r_lo = sat(jr, rmax - 1, gmax);
    let g_lo = sat(jg, rmax, gmax - 1);
    let ok = bad.is_empty() && !r_lo && !g_lo;
    println!("{} sess{si} N={} k={k} | r_max={rmax} fp ({:.3} cm) @blk{jr}, g_max={gmax} us @blk{jg} | all {} blocks sat at (r_max, g_max): {} | rho=r_max-1 {} | G=g_max-1 {} | A7 {}",
        doc.flight, s.rest.len(), rmax as f64 / 655.36, subs.len(),
        if bad.is_empty() { "yes".to_string() } else { format!("NO {:?}", &bad[..bad.len().min(5)]) },
        if r_lo { "sat" } else { "unsat" }, if g_lo { "sat" } else { "unsat" }, if ok { "PASS" } else { "FAIL" });
}
