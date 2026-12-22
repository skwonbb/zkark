use zkarc_nova::fp;
use zkarc_nova::session::{arc_point_native, load_real_session, phis_native, SessionStep};
use nova_snark::{
    frontend::{num::AllocatedNum, test_cs::TestConstraintSystem, ConstraintSystem},
    provider::PallasEngine,
    traits::{circuit::StepCircuit, Engine},
};
type F = <PallasEngine as Engine>::Scalar;

fn check(st: &SessionStep) -> Option<String> {
    let mut cs = TestConstraintSystem::<F>::new();
    let zv = [fp::<F>(st.p.0), fp::<F>(st.p.1), fp::<F>(st.t), F::from(9u64), fp::<F>(st.n)];
    let z: Vec<_> = zv.iter().enumerate()
        .map(|(i, &v)| AllocatedNum::alloc(cs.namespace(|| format!("z{i}")), || Ok(v)).unwrap()).collect();
    StepCircuit::<F>::synthesize(st, &mut cs, &z).unwrap();
    if cs.is_satisfied() { None } else { Some(cs.which_is_unsatisfied().unwrap_or("?").to_string()) }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let all = a.get(2).map(|s| s == "all").unwrap_or(false);
    let rs = load_real_session(&a[1], -1, 0, 1.0);
    let k = rs.prm.k;
    let (mut rmax, mut jr, mut gmax, mut jg) = (0i64, 0usize, 0i64, 0usize);
    let (mut ir, mut ax, mut ig) = (0usize, 'x', 0usize);
    let mut prev_t = rs.s0.0;
    for (j, st) in rs.steps.iter().enumerate() {
        let w = &st.w;
        for i in 0..w.n_active {
            let s = w.samples[i];
            let q = arc_point_native(st.p, w.theta, w.sig[i], phis_native(w.phi, w.sig[i], w.ll));
            let r = (s.1 - q.0).abs().max((s.2 - q.1).abs());
            if r > rmax { rmax = r; jr = j; ir = i; ax = if (s.1 - q.0).abs() >= (s.2 - q.1).abs() { 'x' } else { 'y' }; }
            let g = s.0 - prev_t;
            if g > gmax { gmax = g; jg = j; ig = i; }
            prev_t = s.0;
        }
    }
    assert_eq!(rmax, rs.prm.rho);
    let (jl, lmax) = rs.steps.iter().enumerate().map(|(j, st)| (j, st.w.ll)).max_by_key(|&(_, l)| l).unwrap();
    assert_eq!(lmax, rs.prm.l_max);
    let with_l = |l: i64| { let mut s = rs.steps[jl].clone(); s.prm.l_max = l; s };
    let l_eq = check(&with_l(lmax));
    let l_lo = check(&with_l(lmax - 1));
    let with = |j: usize, rho: i64, g: i64| { let mut s = rs.steps[j].clone(); s.prm.rho = rho; s.prm.g_max = g; s };
    let r_eq = check(&with(jr, rmax, gmax));
    let r_lo = check(&with(jr, rmax - 1, gmax));
    let g_eq = check(&with(jg, rmax, gmax));
    let g_lo = check(&with(jg, rmax, gmax - 1));
    let ok = r_eq.is_none() && g_eq.is_none()
        && r_lo.as_deref().is_some_and(|w| w.starts_with(&format!("slot{ir}/r{ax}b")))
        && g_lo.as_deref().is_some_and(|w| w.starts_with(&format!("slot{ig}/g2r")))
        && l_eq.is_none() && l_lo.as_deref().is_some_and(|w| w.starts_with("llb"));
    let mut full = String::from("-");
    if all {
        let bad: Vec<usize> = (0..rs.steps.len()).filter(|&j| check(&with(j, rmax, gmax)).is_some()).collect();
        full = if bad.is_empty() { format!("all {} steps sat", rs.steps.len()) } else { format!("UNSAT steps {:?}", &bad[..bad.len().min(5)]) };
    }
    println!("{} sess{} N={} k={k} | r_max={} fp ({:.3} cm) @blk{jr}/slot{ir}/{ax}: rho=r_max {} / r_max-1 {} | g_max={} us @blk{jg}/slot{ig}: G=g_max {} / g_max-1 {} | L_max={} fp ({:.2} m) @blk{jl}: L_max {} / L_max-1 {} | {full} | A7 {}",
        rs.flight, rs.idx, rs.rest.len(), rmax, rmax as f64 / 655.36,
        r_eq.as_deref().unwrap_or("sat"), r_lo.as_deref().unwrap_or("sat"), gmax,
        g_eq.as_deref().unwrap_or("sat"), g_lo.as_deref().unwrap_or("sat"),
        lmax, lmax as f64 / 65536.0, l_eq.as_deref().unwrap_or("sat"), l_lo.as_deref().unwrap_or("sat"), if ok { "PASS" } else { "FAIL" });
}
