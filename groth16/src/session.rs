use super::*;
use ark_crypto_primitives::sponge::{
    constraints::CryptographicSpongeVar,
    poseidon::{constraints::PoseidonSpongeVar, PoseidonSponge},
    Absorb, CryptographicSponge,
};
use ark_relations::r1cs::ConstraintSynthesizer;

pub static CNT_BIND: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
pub static CNT_GEO: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
fn tally(c: &std::sync::atomic::AtomicUsize, n: usize) { c.fetch_add(n, std::sync::atomic::Ordering::Relaxed); }

const PACK_W: usize = 41;
const PACK_OFF: i64 = 1 << (PACK_W - 1);
const G_BITS: usize = 21;
const RHO_BITS: usize = 24;
const SIG_BITS: usize = 24;
const CURV_BITS: usize = 26;
const KO_NBITS: usize = 12;
const KO_GBITS: usize = 56;
const KO_DBITS: usize = 114;
const KO_HBITS: usize = 56;
const KO_CBITS: usize = 32;

#[derive(Clone, Debug)]
pub struct SessionParams {
    pub k: usize,
    pub g_max: i64,
    pub rho: i64,
    pub l_max: i64,
    pub margin: i64,
    pub zones: Vec<Vec<(i64, i64)>>,
}

#[derive(Clone, Debug)]
pub struct Block {
    pub theta: i64,
    pub phi: i64,
    pub ll: i64,
    pub sig: Vec<i64>,
    pub hyp: Vec<(i64, i64, i64)>,
}

#[derive(Clone)]
pub struct SessionCircuit<F: PrimeField> {
    pub prm: SessionParams,
    pub r: F,
    pub s0: (i64, i64, i64),
    pub rest: Vec<(i64, i64, i64)>,
    pub blocks: Vec<Block>,
    pub commit: F,
}

fn pow2<F: PrimeField>(e: u64) -> F {
    F::from(2u64).pow([e])
}

pub fn pack_native<F: PrimeField>(t: i64, x: i64, y: i64) -> F {
    F::from(t as u64) * pow2::<F>(2 * PACK_W as u64)
        + F::from((x + PACK_OFF) as u64) * pow2::<F>(PACK_W as u64)
        + F::from((y + PACK_OFF) as u64)
}

pub fn recorder_commit<F: PrimeField + Absorb>(r: F, s0: (i64, i64, i64), rest: &[(i64, i64, i64)]) -> F {
    let mut sp = PoseidonSponge::new(&poseidon_config::<F>());
    sp.absorb(&r);
    sp.absorb(&pack_native::<F>(s0.0, s0.1, s0.2));
    for s in rest {
        sp.absorb(&pack_native::<F>(s.0, s.1, s.2));
    }
    sp.squeeze_field_elements(1)[0]
}

fn fp128<F: PrimeField>(x: i128) -> F {
    let a = x.unsigned_abs();
    let f = F::from((a >> 64) as u64) * pow2::<F>(64) + F::from(a as u64);
    if x < 0 { -f } else { f }
}

fn bits128<F: PrimeField>(cs: ConstraintSystemRef<F>, v: &FpVar<F>, val: i128, nbits: usize) -> Result<(), SynthesisError> {
    let u = if val < 0 { 0u128 } else { val as u128 };
    let mut acc = FpVar::<F>::zero();
    let mut coeff = F::one();
    for i in 0..nbits {
        let b = Boolean::new_witness(cs.clone(), || Ok(((u >> i) & 1) == 1))?;
        let bf: FpVar<F> = b.into();
        acc += bf * FpVar::constant(coeff);
        coeff.double_in_place();
    }
    acc.enforce_equal(v)
}

fn val<F: PrimeField>(v: &FpVar<F>) -> i64 {
    fp_to_i64(v.value().unwrap_or(F::zero()))
}

fn between<F: PrimeField>(cs: ConstraintSystemRef<F>, v: &FpVar<F>, lo: i64, hi: i64, nbits: usize) -> Result<(), SynthesisError> {
    let vv = val(v);
    enforce_bits(cs.clone(), &(v - FpVar::constant(fp_from_i64::<F>(lo))), vv - lo, nbits)?;
    enforce_bits(cs, &(FpVar::constant(fp_from_i64::<F>(hi)) - v), hi - vv, nbits)
}

#[allow(clippy::too_many_arguments)]
fn arc_point<F: PrimeField>(
    cs: ConstraintSystemRef<F>, px: &FpVar<F>, py: &FpVar<F>, cos: &FpVar<F>, sin: &FpVar<F>,
    sig: &FpVar<F>, phis: &FpVar<F>,
) -> Result<(FpVar<F>, FpVar<F>, FpVar<F>), SynthesisError> {
    let (a, b, pabs) = ab_var(cs.clone(), phis)?;
    let ca = mulr_var(cs.clone(), cos, &a)?;
    let sb = mulr_var(cs.clone(), sin, &b)?;
    let mx = mulr_var(cs.clone(), sig, &(&ca - &sb))?;
    let sa = mulr_var(cs.clone(), sin, &a)?;
    let cb = mulr_var(cs.clone(), cos, &b)?;
    let my = mulr_var(cs, sig, &(&sa + &cb))?;
    Ok((px + &mx, py + &my, pabs))
}

#[allow(clippy::too_many_arguments)]
fn ko_zone<F: PrimeField>(
    cs: ConstraintSystemRef<F>, verts: &[(i64, i64)], hyp: (i64, i64, i64),
    px: &FpVar<F>, py: &FpVar<F>, ex: &FpVar<F>, ey: &FpVar<F>, cush: &FpVar<F>,
) -> Result<(), SynthesisError> {
    let (av, bv, betav) = (hyp.0 as i128, hyp.1 as i128, hyp.2 as i128);
    let a = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(hyp.0)))?;
    let b = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(hyp.1)))?;
    between(cs.clone(), &a, -(1 << KO_NBITS), 1 << KO_NBITS, KO_NBITS + 2)?;
    between(cs.clone(), &b, -(1 << KO_NBITS), 1 << KO_NBITS, KO_NBITS + 2)?;
    let nrm = &a * &a + &b * &b;
    let nrmv = av * av + bv * bv;
    bits128(cs.clone(), &(&nrm - FpVar::one()), nrmv - 1, 2 * KO_NBITS + 2)?;
    let beta = FpVar::new_witness(cs.clone(), || Ok(fp128::<F>(betav)))?;
    let cv = val(cush) as i128;
    let c2n = &(cush * cush) * &nrm;
    let c2nv = cv * cv * nrmv;
    for (x, y) in [(px, py), (ex, ey)] {
        let g = &a * x + &b * y - &beta;
        let gv = av * val(x) as i128 + bv * val(y) as i128 - betav;
        bits128(cs.clone(), &g, gv, KO_GBITS)?;
        bits128(cs.clone(), &(&(&g * &g) - &c2n - FpVar::one()), gv * gv - c2nv - 1, KO_DBITS)?;
    }
    for v in verts {
        let h = &beta - (&a * FpVar::constant(fp_from_i64::<F>(v.0)) + &b * FpVar::constant(fp_from_i64::<F>(v.1)));
        bits128(cs.clone(), &h, betav - av * v.0 as i128 - bv * v.1 as i128, KO_HBITS)?;
    }
    Ok(())
}

impl<F: PrimeField> ConstraintSynthesizer<F> for SessionCircuit<F> {
    fn generate_constraints(self, cs: ConstraintSystemRef<F>) -> Result<(), SynthesisError> {
        let prm = &self.prm;
        let k = prm.k;
        assert_eq!(self.blocks.len(), self.rest.len().div_ceil(k));
        let w = |v: i64| FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(v)));

        let c_pub = FpVar::new_input(cs.clone(), || Ok(self.commit))?;
        let x0 = FpVar::new_input(cs.clone(), || Ok(fp_from_i64::<F>(self.s0.1)))?;
        let y0 = FpVar::new_input(cs.clone(), || Ok(fp_from_i64::<F>(self.s0.2)))?;
        let t0 = FpVar::new_input(cs.clone(), || Ok(fp_from_i64::<F>(self.s0.0)))?;
        let tend_pub = FpVar::new_input(cs.clone(), || Ok(fp_from_i64::<F>(self.rest.last().unwrap().0)))?;

        let (c2w, cw) = (FpVar::constant(pow2::<F>(2 * PACK_W as u64)), FpVar::constant(pow2::<F>(PACK_W as u64)));
        let off = FpVar::constant(fp_from_i64::<F>(PACK_OFF));
        let pack = |cs: ConstraintSystemRef<F>, t: &FpVar<F>, x: &FpVar<F>, y: &FpVar<F>| -> Result<FpVar<F>, SynthesisError> {
            let n0 = cs.num_constraints();
            let (xo, yo) = (x + &off, y + &off);
            enforce_bits(cs.clone(), &xo, val(x) + PACK_OFF, PACK_W)?;
            enforce_bits(cs.clone(), &yo, val(y) + PACK_OFF, PACK_W)?;
            tally(&CNT_BIND, cs.num_constraints() - n0);
            Ok(t * &c2w + xo * &cw + yo)
        };

        let mut sponge = PoseidonSpongeVar::new(cs.clone(), &poseidon_config::<F>());
        let r = FpVar::new_witness(cs.clone(), || Ok(self.r))?;
        let n0 = cs.num_constraints();
        sponge.absorb(&r)?;
        tally(&CNT_BIND, cs.num_constraints() - n0);
        let pk0 = pack(cs.clone(), &t0, &x0, &y0)?;
        let n0 = cs.num_constraints();
        sponge.absorb(&pk0)?;
        tally(&CNT_BIND, cs.num_constraints() - n0);

        let (mut px, mut py, mut tp) = (x0.clone(), y0.clone(), t0.clone());
        for (j, blk) in self.rest.chunks(k).enumerate() {
            let b = &self.blocks[j];
            assert_eq!(b.sig.len(), blk.len());
            let theta = w(b.theta)?;
            let phi = w(b.phi)?;
            let ll = w(b.ll)?;
            between(cs.clone(), &ll, 0, prm.l_max, SIG_BITS)?;
            let (cos, sin) = cos_sin_reduced(cs.clone(), &theta)?;
            let ng = cs.num_constraints();
            let (ex, ey, pabs) = arc_point(cs.clone(), &px, &py, &cos, &sin, &ll, &phi)?;
            let lphi = mulr_var(cs.clone(), &ll, &pabs)?;
            let lv = val(&lphi);
            let s = (lv + 7).div_euclid(8);
            let sag = w(s)?;
            let rem8 = &sag * FpVar::constant(fp_from_i64::<F>(8)) - &lphi;
            enforce_bits(cs.clone(), &rem8, 8 * s - lv, 3)?;
            tally(&CNT_GEO, cs.num_constraints() - ng);

            let mut sp = FpVar::<F>::zero();
            let mut spv = 0i64;
            let (pxs, pys) = (px.clone(), py.clone());
            for (i, smp) in blk.iter().enumerate() {
                let (ti, xi, yi) = (w(smp.0)?, w(smp.1)?, w(smp.2)?);
                let dt = &ti - &tp;
                let dtv = smp.0 - val(&tp);
                enforce_bits(cs.clone(), &(&dt - FpVar::one()), dtv - 1, G_BITS)?;
                enforce_bits(cs.clone(), &(FpVar::constant(fp_from_i64::<F>(prm.g_max)) - &dt), prm.g_max - dtv, G_BITS)?;
                let pki = pack(cs.clone(), &ti, &xi, &yi)?;
                let n0 = cs.num_constraints();
                sponge.absorb(&pki)?;
                tally(&CNT_BIND, cs.num_constraints() - n0);
                let si = w(b.sig[i])?;
                enforce_bits(cs.clone(), &(&si - &sp), b.sig[i] - spv, SIG_BITS)?;
                let phis_v = if b.ll == 0 { 0 } else {
                    (((b.phi as i128) * (b.sig[i] as i128) * 2 + b.ll as i128).div_euclid(2 * b.ll as i128)) as i64
                };
                let phis = w(phis_v)?;
                let e = &phis * &ll - &phi * &si;
                let ev = ((phis_v as i128) * (b.ll as i128) - (b.phi as i128) * (b.sig[i] as i128)) as i64;
                enforce_bits(cs.clone(), &(&ll + &e), b.ll + ev, CURV_BITS)?;
                enforce_bits(cs.clone(), &(&ll - &e), b.ll - ev, CURV_BITS)?;
                let (qx, qy, _) = arc_point(cs.clone(), &pxs, &pys, &cos, &sin, &si, &phis)?;
                between(cs.clone(), &(&xi - &qx), -prm.rho, prm.rho, RHO_BITS)?;
                between(cs.clone(), &(&yi - &qy), -prm.rho, prm.rho, RHO_BITS)?;
                sp = si;
                spv = b.sig[i];
                tp = ti;
                px = xi;
                py = yi;
            }
            enforce_bits(cs.clone(), &(&ll - &sp), b.ll - spv, SIG_BITS)?;
            let ng = cs.num_constraints();
            let cush = &sag + FpVar::constant(fp_from_i64::<F>(prm.margin));
            enforce_bits(cs.clone(), &cush, s + prm.margin, KO_CBITS)?;
            for (zi, verts) in prm.zones.iter().enumerate() {
                ko_zone(cs.clone(), verts, b.hyp[zi], &pxs, &pys, &ex, &ey, &cush)?;
            }
            tally(&CNT_GEO, cs.num_constraints() - ng);
        }
        tp.enforce_equal(&tend_pub)?;
        let n0 = cs.num_constraints();
        let c = sponge.squeeze_field_elements(1)?[0].clone();
        c.enforce_equal(&c_pub)?;
        tally(&CNT_BIND, cs.num_constraints() - n0);
        Ok(())
    }
}

#[allow(clippy::type_complexity)]
pub fn synthetic(k: usize, n: usize, kappas: &[f64]) -> (SessionParams, (i64, i64, i64), Vec<(i64, i64, i64)>, Vec<Block>) {
    let q = |v: f64| (v * 65536.0).round() as i64;
    let v = 15.0;
    let jit = [0i64, 4000, -3000, 8000, -6000, 2000, -1000, 5000];
    let (mut x, mut y, mut h, mut t) = (100.0f64, -50.0f64, 0.7f64, 1_000_000i64);
    let s0 = (t, q(x), q(y));
    let (mut rest, mut blocks) = (Vec::new(), Vec::new());
    let (mut i, mut j) = (0, 0);
    while i < n {
        let kap = kappas[j % kappas.len()];
        let (bx, by, bh) = (x, y, h);
        let (mut sig, mut s_acc) = (Vec::new(), 0.0);
        for _ in 0..k.min(n - i) {
            let dt = 100_000 + jit[i % jit.len()];
            t += dt;
            s_acc += v * dt as f64 * 1e-6;
            let a = kap * s_acc;
            (x, y) = if kap.abs() < 1e-12 { (bx + s_acc * bh.cos(), by + s_acc * bh.sin()) } else {
                (bx + ((bh + a).sin() - bh.sin()) / kap, by - ((bh + a).cos() - bh.cos()) / kap)
            };
            rest.push((t, q(x), q(y)));
            sig.push(q(s_acc));
            i += 1;
        }
        h = bh + kap * s_acc;
        blocks.push(Block { theta: q(bh), phi: q(kap * s_acc), ll: q(s_acc), sig, hyp: vec![(-1, 0, -q(1000.0))] });
        j += 1;
    }
    let zone = vec![(q(1000.0), q(-100.0)), (q(1100.0), q(-100.0)), (q(1100.0), q(100.0)), (q(1000.0), q(100.0))];
    let l_max = blocks.iter().map(|b| b.ll).max().unwrap();
    (SessionParams { k, g_max: 150_000, rho: q(0.05), l_max, margin: q(1.0), zones: vec![zone] }, s0, rest, blocks)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Fr;
    use ark_relations::r1cs::ConstraintSystem;

    fn sat(c: SessionCircuit<Fr>) -> (bool, usize) {
        let cs = ConstraintSystem::<Fr>::new_ref();
        c.generate_constraints(cs.clone()).unwrap();
        (cs.is_satisfied().unwrap(), cs.num_constraints())
    }

    fn honest(k: usize, n: usize) -> SessionCircuit<Fr> {
        let (prm, s0, rest, blocks) = synthetic(k, n, &[0.05, -0.12, 0.0, 0.1]);
        let r = Fr::from(31337u64);
        let commit = recorder_commit::<Fr>(r, s0, &rest);
        SessionCircuit { prm, r, s0, rest, blocks, commit }
    }

    #[test]
    fn honest_accepted() {
        for k in [4usize, 8] {
            let (ok, nc) = sat(honest(k, 2 * k + 3));
            assert!(ok, "k={k}");
            println!("k={k}: {} constraints for {} samples ({:.0}/sample)", nc, 2 * k + 3, nc as f64 / (2 * k + 3) as f64);
        }
    }

    #[test]
    fn binding_enforced() {
        let full = honest(8, 19);
        let mut c = honest(8, 18);
        c.commit = full.commit;
        assert!(!sat(c).0, "truncated session accepted");
        let mut c = honest(8, 19);
        c.rest[5].1 += 1;
        assert!(!sat(c).0, "tampered sample accepted");
    }

    #[test]
    fn gap_and_reversal_rejected() {
        let mut c = honest(8, 19);
        for i in 3..19 { c.rest[i].0 += 60_000; }
        c.commit = recorder_commit::<Fr>(c.r, c.s0, &c.rest);
        assert!(!sat(c).0, "gap > G_max accepted");
        let mut c = honest(8, 19);
        c.rest[3].0 = c.rest[2].0;
        c.commit = recorder_commit::<Fr>(c.r, c.s0, &c.rest);
        assert!(!sat(c).0, "time reversal accepted");
    }

    #[test]
    fn residual_and_zone_rejected() {
        let mut c = honest(8, 19);
        c.rest[4].1 += (0.12 * 65536.0) as i64;
        c.commit = recorder_commit::<Fr>(c.r, c.s0, &c.rest);
        assert!(!sat(c).0, "residual > rho accepted");
        let mut c = honest(8, 19);
        let q = |v: f64| (v * 65536.0).round() as i64;
        c.prm.zones[0] = vec![(q(100.0), q(-100.0)), (q(1100.0), q(-100.0)), (q(1100.0), q(100.0)), (q(100.0), q(100.0))];
        for b in c.blocks.iter_mut() { b.hyp[0] = (-1, 0, -q(100.0)); }
        assert!(!sat(c).0, "zone crossing accepted");
    }
}

pub fn arc_point_native(p: (i64, i64), theta: i64, sig: i64, phis: i64) -> (i64, i64) {
    let (c, s) = cos_sin_reduced_ref(theta);
    let pa = phis.abs();
    let (a, b) = if pa > INNER_FP {
        let pb = horner_ref(&BO_C, pa);
        (horner_ref(&AO_C, pa), if phis < 0 { -pb } else { pb })
    } else {
        (a_ref(phis), b_ref(phis))
    };
    (p.0 + mr(sig, mr(c, a) - mr(s, b)), p.1 + mr(sig, mr(s, a) + mr(c, b)))
}

pub fn phis_native(phi: i64, sig: i64, ll: i64) -> i64 {
    if ll == 0 { 0 } else { (((phi as i128) * (sig as i128) * 2 + ll as i128).div_euclid(2 * ll as i128)) as i64 }
}
