use zkarc_nova::session::load_real_session_geo;
use nova_snark::frontend::{gadgets::num::AllocatedNum, ConstraintSystem, Index, LinearCombination, SynthesisError, Variable};
use nova_snark::provider::PallasEngine;
use nova_snark::traits::{circuit::StepCircuit, Engine};
use std::collections::BTreeMap;
type F = <PallasEngine as Engine>::Scalar;

#[derive(Default)]
struct CountCS { ns: Vec<String>, paths: Vec<String>, naux: usize, ninp: usize }

impl ConstraintSystem<F> for CountCS {
    type Root = Self;
    fn new() -> Self { Self { ninp: 1, ..Default::default() } }
    fn alloc<Fn_, A, AR>(&mut self, _a: A, _f: Fn_) -> Result<Variable, SynthesisError>
    where Fn_: FnOnce() -> Result<F, SynthesisError>, A: FnOnce() -> AR, AR: Into<String> {
        self.naux += 1;
        Ok(Variable::new_unchecked(Index::Aux(self.naux - 1)))
    }
    fn alloc_input<Fn_, A, AR>(&mut self, _a: A, _f: Fn_) -> Result<Variable, SynthesisError>
    where Fn_: FnOnce() -> Result<F, SynthesisError>, A: FnOnce() -> AR, AR: Into<String> {
        self.ninp += 1;
        Ok(Variable::new_unchecked(Index::Input(self.ninp - 1)))
    }
    fn enforce<A, AR, LA, LB, LC>(&mut self, a: A, _la: LA, _lb: LB, _lc: LC)
    where A: FnOnce() -> AR, AR: Into<String>,
        LA: FnOnce(LinearCombination<F>) -> LinearCombination<F>,
        LB: FnOnce(LinearCombination<F>) -> LinearCombination<F>,
        LC: FnOnce(LinearCombination<F>) -> LinearCombination<F> {
        let mut p = self.ns.join("/");
        p.push('/');
        p.push_str(&a().into());
        self.paths.push(p);
    }
    fn push_namespace<NR: Into<String>, N: FnOnce() -> NR>(&mut self, n: N) { self.ns.push(n().into()); }
    fn pop_namespace(&mut self) { self.ns.pop(); }
    fn get_root(&mut self) -> &mut Self { self }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (rs, _) = load_real_session_geo(&a[1], -1, 0, 1.0, Some(&a[2]));
    let i = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(rs.steps.len() / 2);
    let mut cs = CountCS::new();
    let z: Vec<AllocatedNum<F>> = (0..5)
        .map(|j| AllocatedNum::alloc(cs.namespace(|| format!("z{j}")), || Ok(F::from(1u64))).unwrap()).collect();
    let _ = rs.steps[i].synthesize(&mut cs, &z);
    println!("flight {} | k {} | zones {} | step {i} | total {} constraints", rs.flight, rs.prm.k, rs.prm.zones.len(), cs.paths.len());
    let mut g: BTreeMap<String, usize> = BTreeMap::new();
    for p in &cs.paths {
        let key: String = p.split('/').take(2).collect::<Vec<_>>().join("/").chars().filter(|c| !c.is_ascii_digit()).collect();
        *g.entry(key).or_default() += 1;
    }
    if std::env::var("RAW").is_ok() { for (k, v) in &g { println!("{v:7}  {k}"); } }
    let cat = |p: &str| -> &str {
        let leaf = p.trim_start_matches('/');
        if leaf.starts_with("pos") || ["/hm", "/hn", "/zero_d"].iter().any(|t| p.starts_with(t))
            || ["/m_d", "/xo_addc", "/yo_addc", "/xor", "/yor"].iter().any(|t| p.contains(t)) && p.starts_with("slot") { "bind" }
        else if p.starts_with("zone") || p.starts_with("end/") || p.starts_with("cush") || p.starts_with("/cush")
            || p.starts_with("lphi") || p.starts_with("/lphi") || p.starts_with("/sag_ceil")
            || p.starts_with("rem_r") || p.starts_with("/rem_r") { "geo" }
        else { "arc" }
    };
    let mut c: BTreeMap<&str, usize> = BTreeMap::new();
    for p in &cs.paths { *c.entry(cat(p)).or_default() += 1; }
    println!("BREAKDOWN,fold_step,{},{},{},{},{}", rs.prm.k, cs.paths.len(), c.get("bind").unwrap_or(&0), c.get("geo").unwrap_or(&0), c.get("arc").unwrap_or(&0));
}
