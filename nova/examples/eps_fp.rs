use zkarc_nova::session::{arc_end_cush_native, arc_point_native, phis_native};

#[derive(serde::Deserialize)]
struct Sess { s0: (i64, i64, i64), rest: Vec<(i64, i64, i64)>, arcs: Vec<(i64, i64, i64, Vec<i64>)> }
#[derive(serde::Deserialize)]
struct Doc { k: usize, sessions: Vec<Sess> }

const SC: f64 = 65536.0;

fn exact(p: (i64, i64), th: i64, ph: i64, ll: i64, sig: f64) -> (f64, f64) {
    let (th, ph, ll) = (th as f64 / SC, ph as f64 / SC, ll as f64 / SC);
    let x = if ll > 0.0 { ph * sig / ll } else { 0.0 };
    let (a, b) = if x.abs() < 1e-12 { (1.0, x / 2.0) } else { (x.sin() / x, (1.0 - x.cos()) / x) };
    let (c, s) = (th.cos(), th.sin());
    (p.0 as f64 / SC + sig * (c * a - s * b), p.1 as f64 / SC + sig * (s * a + c * b))
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let doc: Doc = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let dense: i64 = a.get(2).map(|s| s.parse().unwrap()).unwrap_or(64);
    let s = doc.sessions.iter().max_by_key(|s| s.rest.len()).unwrap();
    let (mut pt_samp, mut pt_dense, mut end, mut s_def) = (0f64, 0f64, 0f64, 0f64);
    let mut rho_fp = 0i64;
    let mut worst = (0usize, 0i64, 0i64, 0i64);
    let mut p = (s.s0.1, s.s0.2);
    let d = |q: (i64, i64), r: (f64, f64)| ((q.0 as f64 / SC - r.0).powi(2) + (q.1 as f64 / SC - r.1).powi(2)).sqrt();
    for (j, blk) in s.rest.chunks(doc.k).enumerate() {
        let (th, ph, ll, ref sig) = s.arcs[j];
        for (i, &sg) in sig[..blk.len()].iter().enumerate() {
            let q = arc_point_native(p, th, sg, phis_native(ph, sg, ll));
            rho_fp = rho_fp.max((blk[i].1 - q.0).abs()).max((blk[i].2 - q.1).abs());
            pt_samp = pt_samp.max(d(q, exact(p, th, ph, ll, sg as f64 / SC)));
        }
        for t in 0..=dense {
            let sg = ll * t / dense;
            let e = d(arc_point_native(p, th, sg, phis_native(ph, sg, ll)), exact(p, th, ph, ll, sg as f64 / SC));
            if e > pt_dense { pt_dense = e; worst = (j, th, ph, ll); }
        }
        let (e, cush) = arc_end_cush_native(p, th, ph, ll, 0);
        end = end.max(d(e, exact(p, th, ph, ll, ll as f64 / SC)));
        let s_exact = (ll as f64 / SC) * (ph as f64 / SC).abs() / 8.0;
        s_def = s_def.max(s_exact - cush as f64 / SC);
        let l = blk[blk.len() - 1];
        p = (l.1, l.2);
    }
    println!("rho_fp {} ({:.4} m, reported rho = +1 fp)", rho_fp, (rho_fp + 1) as f64 / SC);
    println!("blocks {} | pt_samp {:.3e} m | pt_dense {:.3e} m | end {:.3e} m | s_def {:.3e} m | ulp {:.3e} m | worst dense blk {} (|phi| {:.1} deg, L {:.1} m)",
        s.arcs.len(), pt_samp, pt_dense, end, s_def.max(0.0), 1.0 / SC, worst.0, (worst.2 as f64 / SC).abs().to_degrees(), worst.3 as f64 / SC);
}
