use zkarc_nova::session::arc_point_native;

#[derive(serde::Deserialize)]
struct Sess { rest: Vec<(i64, i64, i64)>, arcs: Vec<(i64, i64, i64, Vec<i64>)> }
#[derive(serde::Deserialize)]
struct Doc { sessions: Vec<Sess> }

const SC: f64 = 65536.0;
const ONE: i64 = 65536;
const PI_F: i64 = 205887;
const HALFPI_F: i64 = 102944;

fn ab_exact(x: f64) -> (f64, f64) {
    if x.abs() < 1e-9 { (1.0 - x * x / 6.0, x / 2.0 - x * x * x / 24.0) } else { (x.sin() / x, (1.0 - x.cos()) / x) }
}

fn main() {
    let (a0, b0) = { let v = arc_point_native((0, 0), 0, ONE, 0); (v.0, v.1) };
    assert_eq!((a0, b0), (ONE, 0), "A(0)=1, B(0)=0 and cos(0)=1, sin(0)=0 exactly");
    let mut e_cs = 0f64;
    for r in -HALFPI_F..(PI_F - HALFPI_F) {
        let (c, s) = arc_point_native((0, 0), r, ONE, 0);
        let t = r as f64 / SC;
        e_cs = e_cs.max(((c as f64 / SC - t.cos()).powi(2) + (s as f64 / SC - t.sin()).powi(2)).sqrt());
    }
    let (mut e_ab, mut n_ab) = (0f64, 0f64);
    let mut e_piece = [0f64; 2];
    for ph in -PI_F..=PI_F {
        let (a, b) = arc_point_native((0, 0), 0, ONE, ph);
        let (ea, eb) = ab_exact(ph as f64 / SC);
        let e = ((a as f64 / SC - ea).powi(2) + (b as f64 / SC - eb).powi(2)).sqrt();
        let pc = (ph.abs() > ONE / 2) as usize;
        e_piece[pc] = e_piece[pc].max(e);
        e_ab = e_ab.max(e);
        n_ab = n_ab.max(((a as f64).powi(2) + (b as f64).powi(2)).sqrt() / SC);
    }
    let ulp = 1.0 / SC;
    let e_v = 2f64.sqrt() * ulp + e_cs * n_ab + e_ab;
    let c0 = 2f64.sqrt() * 0.5 * ulp;
    let pt = |l: f64| c0 + l * (e_v + 0.25 * ulp);
    let end = |l: f64| c0 + l * e_v;
    let s_def = 0.5 * ulp / 8.0;
    println!("E_cs {:.3e} | E_ab {:.3e} | N_ab {:.6} | E_v {:.3e} per m of arc ({:.2} ulp/m) | s_def {:.2e} m",
        e_cs, e_ab, n_ab, e_v, e_v / ulp, s_def);
    println!("E_ab per piece: inner (|phi| <= 1/2) {:.3e} ({:.2} ulp) | outer {:.3e} ({:.2} ulp)",
        e_piece[0], e_piece[0] * SC, e_piece[1], e_piece[1] * SC);
    println!("eps_bound(L) = {:.3e} + L * {:.3e}  (m)", 2.0 * c0 + s_def, 2.0 * e_v + 0.25 * ulp);
    for path in std::env::args().skip(1) {
        let doc: Doc = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let s = doc.sessions.iter().max_by_key(|s| s.rest.len()).unwrap();
        let lmax = s.arcs.iter().map(|a| a.2).max().unwrap() as f64 / SC;
        println!("{path} | L_max {:.2} m | pt {:.3e} | end {:.3e} | s_def {:.3e} | eps_bound {:.3e} m",
            lmax, pt(lmax), end(lmax), s_def, pt(lmax) + end(lmax) + s_def);
    }
}
