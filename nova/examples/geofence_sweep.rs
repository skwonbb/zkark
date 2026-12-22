use zkarc_nova::session::{arc_end_cush_native, find_hyp_nbits, ko_nbits, q};

#[derive(serde::Deserialize)]
struct Sess { s0: (i64, i64, i64), rest: Vec<(i64, i64, i64)>, arcs: Vec<(i64, i64, i64, Vec<i64>)> }
#[derive(serde::Deserialize)]
struct Doc { k: usize, sessions: Vec<Sess> }
#[derive(serde::Deserialize)]
struct Z { kind: String, verts: Vec<(i64, i64)> }
#[derive(serde::Deserialize)]
struct G { session: usize, zones: Vec<Z> }

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let doc: Doc = serde_json::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let g: G = serde_json::from_str(&std::fs::read_to_string(&a[2]).unwrap()).unwrap();
    let margin = q(a.get(3).map(|s| s.parse().unwrap()).unwrap_or(1.0));
    let nth: usize = a.get(4).map(|s| s.parse().unwrap()).unwrap_or(8);
    let nbits: usize = a.get(5).map(|s| s.parse().unwrap()).unwrap_or(ko_nbits());
    let s = &doc.sessions[g.session];
    let mut blocks = Vec::new();
    let mut p = (s.s0.1, s.s0.2);
    for (j, blk) in s.rest.chunks(doc.k).enumerate() {
        let (th, ph, ll, _) = s.arcs[j];
        let (e, cush) = arc_end_cush_native(p, th, ph, ll, margin);
        blocks.push((p, e, cush));
        let l = blk[blk.len() - 1];
        p = (l.1, l.2);
    }
    eprintln!("session {} : {} blocks, {} zones, margin {} fp", g.session, blocks.len(), g.zones.len(), margin);
    let t0 = std::time::Instant::now();
    let chunk = g.zones.len().div_ceil(nth);
    let rows: Vec<String> = std::thread::scope(|sc| {
        let hs: Vec<_> = g.zones.chunks(chunk).map(|zs| {
            let blocks = &blocks;
            sc.spawn(move || {
                zs.iter().map(|z| {
                    let (mut nf, mut first, mut short, mut slack) = (0usize, -1i64, f64::NEG_INFINITY, f64::INFINITY);
                    for (j, &(p, e, cush)) in blocks.iter().enumerate() {
                        match find_hyp_nbits(p, e, cush, &z.verts, nbits) {
                            Ok((_, sl)) => slack = slack.min(sl),
                            Err(sh) => { nf += 1; if first < 0 { first = j as i64; } short = short.max(sh); }
                        }
                    }
                    format!("{},{},{},{:.6},{:.4}", z.kind, nf, first, if nf > 0 { short } else { 0.0 }, if slack.is_finite() { slack } else { f64::NAN })
                }).collect::<Vec<_>>()
            })
        }).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    println!("kind,n_fail,first_fail_blk,max_short_m,min_slack_m");
    for r in rows { println!("{r}"); }
    eprintln!("done in {:.1} s", t0.elapsed().as_secs_f64());
}
