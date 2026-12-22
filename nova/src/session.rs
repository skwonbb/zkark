use super::*;
use nova_snark::frontend::gadgets::boolean::AllocatedBit;

pub const PACK_GROUP: usize = 4;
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
pub struct ArcWit {
    pub samples: Vec<(i64, i64, i64)>,
    pub n_active: usize,
    pub theta: i64,
    pub phi: i64,
    pub ll: i64,
    pub sig: Vec<i64>,
    pub hyp: Vec<(i64, i64, i64)>,
}

#[derive(Clone, Debug)]
pub struct SessionStep {
    pub prm: SessionParams,
    pub p: (i64, i64),
    pub t: i64,
    pub n: i64,
    pub r: u128,
    pub w: ArcWit,
}

pub fn fp128<F: PrimeField>(x: i128) -> F {
    let a = x.unsigned_abs();
    let f = F::from((a >> 64) as u64) * F::from(2u64).pow_vartime([64u64]) + F::from(a as u64);
    if x < 0 { -f } else { f }
}

fn pow2<F: PrimeField>(e: u64) -> F {
    F::from(2u64).pow_vartime([e])
}

pub fn pack_native<F: PrimeField>(t: i64, x: i64, y: i64) -> F {
    F::from(t as u64) * pow2::<F>(2 * PACK_W as u64)
        + F::from((x + PACK_OFF) as u64) * pow2::<F>(PACK_W as u64)
        + F::from((y + PACK_OFF) as u64)
}

pub const DEMO_NONCE: u128 = 0x7a6b_4172_635f_6e6f_6e63_655f_7631_0001;

pub fn recorder_commit<F: PrimeField>(r: u128, s0: (i64, i64, i64), rest: &[(i64, i64, i64)]) -> (F, F) {
    let (ark, mds) = poseidon_constants::<F>();
    let r = F::from_u128(r);
    let h0 = poseidon_compress(F::ZERO, &[r, pack_native::<F>(s0.0, s0.1, s0.2), F::ZERO, F::ZERO, F::ZERO], &ark, &mds);
    let mut h = h0;
    for g in rest.chunks(PACK_GROUP) {
        let mut msg = [F::ZERO; 5];
        msg[PACK_GROUP] = r;
        for (j, s) in g.iter().enumerate() {
            msg[j] = pack_native::<F>(s.0, s.1, s.2);
        }
        h = poseidon_compress(h, &msg, &ark, &mds);
    }
    (h0, h)
}

#[derive(Clone)]
struct W<F: PrimeField> {
    var: AllocatedNum<F>,
    val: i128,
}

fn w_alloc<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, name: &str, val: i128) -> Result<W<F>, SynthesisError> {
    let var = AllocatedNum::alloc(cs.namespace(|| name.to_string()), || Ok(fp128::<F>(val)))?;
    Ok(W { var, val })
}
fn w_of<F: PrimeField>(x: &Fp<F>) -> W<F> {
    W { var: x.var.clone(), val: x.val as i128 }
}
fn w_mul<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, a: &W<F>, b: &W<F>, name: &str) -> Result<W<F>, SynthesisError> {
    let var = a.var.mul(cs.namespace(|| name.to_string()), &b.var)?;
    Ok(W { var, val: a.val * b.val })
}
fn w_range<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, x: &W<F>, nbits: usize, name: &str) -> Result<(), SynthesisError> {
    use nova_snark::frontend::LinearCombination;
    let mut lc = LinearCombination::<F>::zero();
    let mut coeff = F::ONE;
    let v = if x.val < 0 { 0u128 } else { x.val as u128 };
    for i in 0..nbits {
        let b = AllocatedBit::alloc(cs.namespace(|| format!("{name}_b{i}")), Some(((v >> i) & 1) == 1))?;
        lc = lc + (coeff, b.get_variable());
        coeff = coeff.double();
    }
    cs.enforce(|| format!("{name}_rc"), |z| z + &lc, |z| z + CS::one(), |z| z + x.var.get_variable());
    Ok(())
}

fn between<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, v: &Fp<F>, lo: i64, hi: i64, nbits: usize, name: &str) -> Result<(), SynthesisError> {
    let a = add_const(cs, v, -lo, &format!("{name}_lo"))?;
    range_check(cs, &a, nbits, &format!("{name}_lor"))?;
    let b = Fp::alloc(cs, &format!("{name}_hi"), hi - v.val)?;
    cs.enforce(|| format!("{name}_hid"), |z| z + (fp::<F>(hi), CS::one()) - v.var.get_variable(), |z| z + CS::one(), |z| z + b.var.get_variable());
    range_check(cs, &b, nbits, &format!("{name}_hir"))
}

fn gate<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, bit: &AllocatedBit, x: &Fp<F>, name: &str) -> Result<Fp<F>, SynthesisError> {
    let on = bit.get_value().unwrap_or(false);
    let out = Fp::alloc(cs, name, if on { x.val } else { 0 })?;
    cs.enforce(|| format!("{name}_g"), |z| z + bit.get_variable(), |z| z + x.var.get_variable(), |z| z + out.var.get_variable());
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn arc_point<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS, px: &Fp<F>, py: &Fp<F>, cos: &Fp<F>, sin: &Fp<F>, sig: &Fp<F>, phis: &Fp<F>,
) -> Result<(Fp<F>, Fp<F>, Fp<F>), SynthesisError> {
    let (a, b, pabs) = ab_var(cs, phis)?;
    let ca = mul_r(cs, cos, &a, "ca")?;
    let sb = mul_r(cs, sin, &b, "sb")?;
    let casb = sub(cs, &ca, &sb, "casb")?;
    let mx = mul_r(cs, sig, &casb, "mx")?;
    let sa = mul_r(cs, sin, &a, "sa")?;
    let cb = mul_r(cs, cos, &b, "cb")?;
    let sacb = add(cs, &sa, &cb, "sacb")?;
    let my = mul_r(cs, sig, &sacb, "my")?;
    let qx = add(cs, px, &mx, "qx")?;
    let qy = add(cs, py, &my, "qy")?;
    Ok((qx, qy, pabs))
}

#[allow(clippy::too_many_arguments)]
fn ko_point<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS, a: &W<F>, b: &W<F>, beta: &W<F>, px: &Fp<F>, py: &Fp<F>, c2n: &W<F>, name: &str,
) -> Result<(), SynthesisError> {
    let ax = w_mul(cs, a, &w_of(px), &format!("{name}_ax"))?;
    let by = w_mul(cs, b, &w_of(py), &format!("{name}_by"))?;
    let g = w_alloc(cs, &format!("{name}_g"), ax.val + by.val - beta.val)?;
    cs.enforce(|| format!("{name}_gd"),
        |z| z + ax.var.get_variable() + by.var.get_variable() - beta.var.get_variable(),
        |z| z + CS::one(), |z| z + g.var.get_variable());
    w_range(cs, &g, KO_GBITS, &format!("{name}_gr"))?;
    let g2 = w_mul(cs, &g, &g, &format!("{name}_g2"))?;
    let d = w_alloc(cs, &format!("{name}_d"), g2.val - c2n.val - 1)?;
    cs.enforce(|| format!("{name}_dd"),
        |z| z + g2.var.get_variable() - c2n.var.get_variable() - CS::one(),
        |z| z + CS::one(), |z| z + d.var.get_variable());
    w_range(cs, &d, KO_DBITS, &format!("{name}_dr"))
}

#[allow(clippy::too_many_arguments)]
fn ko_zone<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS, verts: &[(i64, i64)], hyp: (i64, i64, i64),
    px: &Fp<F>, py: &Fp<F>, ex: &Fp<F>, ey: &Fp<F>, cush: &Fp<F>,
) -> Result<(), SynthesisError> {
    let a = Fp::alloc(cs, "a", hyp.0)?;
    let b = Fp::alloc(cs, "b", hyp.1)?;
    between(cs, &a, -(1 << KO_NBITS), 1 << KO_NBITS, KO_NBITS + 2, "ar")?;
    between(cs, &b, -(1 << KO_NBITS), 1 << KO_NBITS, KO_NBITS + 2, "br")?;
    let (aw, bw) = (w_of(&a), w_of(&b));
    let a2 = w_mul(cs, &aw, &aw, "a2")?;
    let b2 = w_mul(cs, &bw, &bw, "b2")?;
    let nrm = w_alloc(cs, "nrm", a2.val + b2.val)?;
    cs.enforce(|| "nrm_d", |z| z + a2.var.get_variable() + b2.var.get_variable(), |z| z + CS::one(), |z| z + nrm.var.get_variable());
    let nrm1 = w_alloc(cs, "nrm1", nrm.val - 1)?;
    cs.enforce(|| "nrm1_d", |z| z + nrm.var.get_variable() - CS::one(), |z| z + CS::one(), |z| z + nrm1.var.get_variable());
    w_range(cs, &nrm1, 2 * KO_NBITS + 2, "nrm_ge1")?;
    let beta = w_alloc(cs, "beta", hyp.2 as i128)?;
    let cw = w_of(cush);
    let c2 = w_mul(cs, &cw, &cw, "c2")?;
    let c2n = w_mul(cs, &c2, &nrm, "c2n")?;
    ko_point(cs, &aw, &bw, &beta, px, py, &c2n, "kp")?;
    ko_point(cs, &aw, &bw, &beta, ex, ey, &c2n, "ke")?;
    for (j, v) in verts.iter().enumerate() {
        let h = w_alloc(cs, &format!("h{j}"), hyp.2 as i128 - hyp.0 as i128 * v.0 as i128 - hyp.1 as i128 * v.1 as i128)?;
        cs.enforce(|| format!("h{j}_d"),
            |z| z + beta.var.get_variable() - (fp::<F>(v.0), a.var.get_variable()) - (fp::<F>(v.1), b.var.get_variable()),
            |z| z + CS::one(), |z| z + h.var.get_variable());
        w_range(cs, &h, KO_HBITS, &format!("h{j}_r"))?;
    }
    Ok(())
}

impl<F: PrimeField> StepCircuit<F> for SessionStep {
    fn arity(&self) -> usize {
        5
    }

    fn synthesize<CS: ConstraintSystem<F>>(&self, cs: &mut CS, z: &[AllocatedNum<F>]) -> Result<Vec<AllocatedNum<F>>, SynthesisError> {
        let prm = &self.prm;
        let w = &self.w;
        let k = prm.k;
        assert!(k % PACK_GROUP == 0 && w.samples.len() == k && w.sig.len() == k && w.hyp.len() == prm.zones.len());
        assert!(w.n_active >= 1 && w.n_active <= k);

        let px = Fp::wrap(z[0].clone(), self.p.0);
        let py = Fp::wrap(z[1].clone(), self.p.1);
        let t0 = Fp::wrap(z[2].clone(), self.t);
        let h_in = z[3].clone();
        let n_in = Fp::wrap(z[4].clone(), self.n);

        let theta = Fp::alloc(cs, "theta", w.theta)?;
        let phi = Fp::alloc(cs, "phi", w.phi)?;
        let ll = Fp::alloc(cs, "ll", w.ll)?;
        between(cs, &ll, 0, prm.l_max, SIG_BITS, "llb")?;
        let (cos, sin) = cos_sin_reduced(&mut cs.namespace(|| "cs"), &theta)?;

        let (ex, ey, pabs) = arc_point(&mut cs.namespace(|| "end"), &px, &py, &cos, &sin, &ll, &phi)?;
        let lphi = mul_r(cs, &ll, &pabs, "lphi")?;
        let s_val = (lphi.val + 7).div_euclid(8);
        let sag = Fp::alloc(cs, "sag", s_val)?;
        let rem8 = Fp::alloc(cs, "rem8", 8 * s_val - lphi.val)?;
        cs.enforce(|| "sag_ceil",
            |z| z + (fp::<F>(8), sag.var.get_variable()) - lphi.var.get_variable() - rem8.var.get_variable(),
            |z| z + CS::one(), |z| z);
        range_check(cs, &rem8, 3, "rem8_r")?;

        let mut bits: Vec<AllocatedBit> = Vec::with_capacity(k);
        let mut packs: Vec<AllocatedNum<F>> = Vec::with_capacity(k);
        let (mut tp, mut xp, mut yp) = (t0.clone(), px.clone(), py.clone());
        let mut sp = Fp::alloc(cs, "sig0", 0)?;
        cs.enforce(|| "sig0_z", |z| z + sp.var.get_variable(), |z| z + CS::one(), |z| z);
        let mut n_lc = nova_snark::frontend::LinearCombination::<F>::zero() + n_in.var.get_variable();
        for i in 0..k {
            let mut ns = cs.namespace(|| format!("slot{i}"));
            let cs = &mut ns;
            let (tv, xv, yv) = w.samples[i];
            let b = AllocatedBit::alloc(cs.namespace(|| "b"), Some(i < w.n_active))?;
            if i == 0 {
                cs.enforce(|| "b0_one", |z| z + b.get_variable(), |z| z + CS::one(), |z| z + CS::one());
            } else {
                let bp = &bits[i - 1];
                cs.enforce(|| "b_mono", |z| z + b.get_variable(), |z| z + CS::one() - bp.get_variable(), |z| z);
            }
            let ti = Fp::alloc(cs, "t", tv)?;
            let xi = Fp::alloc(cs, "x", xv)?;
            let yi = Fp::alloc(cs, "y", yv)?;
            for (cur, prev, nm) in [(&ti, &tp, "ct"), (&xi, &xp, "cx"), (&yi, &yp, "cy")] {
                cs.enforce(|| nm, |z| z + CS::one() - b.get_variable(),
                    |z| z + cur.var.get_variable() - prev.var.get_variable(), |z| z);
            }
            let dt = sub(cs, &ti, &tp, "dt")?;
            let dtm1 = add_const(cs, &dt, -1, "dtm1")?;
            let g1 = gate(cs, &b, &dtm1, "g1")?;
            range_check(cs, &g1, G_BITS, "g1r")?;
            let gmdt = Fp::alloc(cs, "gmdt", prm.g_max - dt.val)?;
            cs.enforce(|| "gmdt_d", |z| z + (fp::<F>(prm.g_max), CS::one()) - dt.var.get_variable(), |z| z + CS::one(), |z| z + gmdt.var.get_variable());
            let g2 = gate(cs, &b, &gmdt, "g2")?;
            range_check(cs, &g2, G_BITS, "g2r")?;
            let xo = add_const(cs, &xi, PACK_OFF, "xo")?;
            range_check(cs, &xo, PACK_W, "xor")?;
            let yo = add_const(cs, &yi, PACK_OFF, "yo")?;
            range_check(cs, &yo, PACK_W, "yor")?;
            let pv: Option<F> = Some(if i < w.n_active { pack_native::<F>(tv, xv, yv) } else { F::ZERO });
            let m = AllocatedNum::alloc(cs.namespace(|| "m"), || pv.ok_or(SynthesisError::AssignmentMissing))?;
            let (c2w, cw) = (pow2::<F>(2 * PACK_W as u64), pow2::<F>(PACK_W as u64));
            cs.enforce(|| "m_d", |z| z + b.get_variable(),
                |z| z + (c2w, ti.var.get_variable()) + (cw, xo.var.get_variable()) + yo.var.get_variable(),
                |z| z + m.get_variable());
            packs.push(m);
            n_lc = n_lc + b.get_variable();

            let si = Fp::alloc(cs, "sig", w.sig[i])?;
            let dsig = sub(cs, &si, &sp, "dsig")?;
            range_check(cs, &dsig, SIG_BITS, "dsig_r")?;
            let phis_v = if w.ll == 0 { 0 } else {
                (((w.phi as i128) * (w.sig[i] as i128) * 2 + w.ll as i128).div_euclid(2 * w.ll as i128)) as i64
            };
            let phis = Fp::alloc(cs, "phis", phis_v)?;
            let pl = mul_full(cs, &phis, &ll, "pl")?;
            let ps = mul_full(cs, &phi, &si, "ps")?;
            let e = sub(cs, &pl, &ps, "e")?;
            let le = add(cs, &ll, &e, "le")?;
            range_check(cs, &le, CURV_BITS, "le_r")?;
            let lme = sub(cs, &ll, &e, "lme")?;
            range_check(cs, &lme, CURV_BITS, "lme_r")?;
            let (qx, qy, _) = arc_point(&mut cs.namespace(|| "q"), &px, &py, &cos, &sin, &si, &phis)?;
            let rx = sub(cs, &xi, &qx, "rx")?;
            between(cs, &rx, -prm.rho, prm.rho, RHO_BITS, "rxb")?;
            let ry = sub(cs, &yi, &qy, "ry")?;
            between(cs, &ry, -prm.rho, prm.rho, RHO_BITS, "ryb")?;

            bits.push(b);
            tp = ti;
            xp = xi;
            yp = yi;
            sp = si;
        }
        let lsk = sub(cs, &ll, &sp, "lsk")?;
        range_check(cs, &lsk, SIG_BITS, "lsk_r")?;

        let rn = AllocatedNum::alloc(cs.namespace(|| "nonce"), || Ok(F::from_u128(self.r)))?;
        let mut h = h_in;
        for g in 0..k / PACK_GROUP {
            let mut msg: Vec<AllocatedNum<F>> = packs[g * PACK_GROUP..(g + 1) * PACK_GROUP].to_vec();
            msg.push(rn.clone());
            let hc = poseidon_compress_circuit(&mut cs.namespace(|| format!("pos{g}")), &h, &msg, "p")?;
            let bg = &bits[g * PACK_GROUP];
            let on = bg.get_value().unwrap_or(false);
            let prod = AllocatedNum::alloc(cs.namespace(|| format!("hm{g}")), || {
                let (a, c) = (hc.get_value(), h.get_value());
                Ok(if on { a.zip(c).map(|(a, c)| a - c).unwrap_or(F::ZERO) } else { F::ZERO })
            })?;
            cs.enforce(|| format!("hm{g}_d"), |z| z + bg.get_variable(), |z| z + hc.get_variable() - h.get_variable(), |z| z + prod.get_variable());
            let hn = AllocatedNum::alloc(cs.namespace(|| format!("hn{g}")), || {
                Ok(h.get_value().zip(prod.get_value()).map(|(a, c)| a + c).unwrap_or(F::ZERO))
            })?;
            cs.enforce(|| format!("hn{g}_d"), |z| z + h.get_variable() + prod.get_variable(), |z| z + CS::one(), |z| z + hn.get_variable());
            h = hn;
        }
        let n_out = AllocatedNum::alloc(cs.namespace(|| "n_out"), || Ok(fp::<F>(self.n + w.n_active as i64)))?;
        cs.enforce(|| "n_out_d", |z| z + &n_lc, |z| z + CS::one(), |z| z + n_out.get_variable());

        let cush = add_const(cs, &sag, prm.margin, "cush")?;
        range_check(cs, &cush, KO_CBITS, "cush_r")?;
        for (zi, verts) in prm.zones.iter().enumerate() {
            ko_zone(&mut cs.namespace(|| format!("zone{zi}")), verts, w.hyp[zi], &px, &py, &ex, &ey, &cush)?;
        }

        Ok(vec![xp.var, yp.var, tp.var, h, n_out])
    }
}

pub fn arc_point_native(p: (i64, i64), theta: i64, sig: i64, phis: i64) -> (i64, i64) {
    let (c, s) = cos_sin_native(theta);
    let (a, b) = ab_native(phis);
    let casb = mr(c, a) - mr(s, b);
    let sacb = mr(s, a) + mr(c, b);
    (p.0 + mr(sig, casb), p.1 + mr(sig, sacb))
}

pub fn phis_native(phi: i64, sig: i64, ll: i64) -> i64 {
    if ll == 0 { 0 } else { (((phi as i128) * (sig as i128) * 2 + ll as i128).div_euclid(2 * ll as i128)) as i64 }
}

fn cos_sin_native(th: i64) -> (i64, i64) {
    let m = (th + HALFPI_F).div_euclid(PI_F);
    let r = th - m * PI_F;
    let sign = if m.rem_euclid(2) == 1 { -1 } else { 1 };
    (sign * cos_ref(r), sign * sin_ref(r))
}

fn ab_native(phi: i64) -> (i64, i64) {
    let pa = phi.abs();
    if pa > INNER_FP {
        let a = horner_ref(&AO_C, pa);
        let pb = horner_ref(&BO_C, pa);
        (a, if phi < 0 { -pb } else { pb })
    } else {
        (a_ref(phi), b_ref(phi))
    }
}

pub fn build_steps(
    prm: &SessionParams, r: u128, s0: (i64, i64, i64), rest: &[(i64, i64, i64)],
    arcs: &[(i64, i64, i64, Vec<i64>)], hyps: &[Vec<(i64, i64, i64)>],
) -> Vec<SessionStep> {
    let k = prm.k;
    let mut out = Vec::new();
    let (mut p, mut t, mut n) = ((s0.1, s0.2), s0.0, 0i64);
    for (j, blk) in rest.chunks(k).enumerate() {
        let (theta, phi, ll, ref sig) = arcs[j];
        let mut samples = blk.to_vec();
        let na = blk.len();
        let mut sg: Vec<i64> = sig[..na].to_vec();
        while samples.len() < k {
            samples.push(*samples.last().unwrap());
            sg.push(*sg.last().unwrap());
        }
        out.push(SessionStep {
            prm: prm.clone(), p, t, n, r,
            w: ArcWit { samples: samples.clone(), n_active: na, theta, phi, ll, sig: sg, hyp: hyps[j].clone() },
        });
        let last = blk[na - 1];
        p = (last.1, last.2);
        t = last.0;
        n += na as i64;
    }
    out
}

#[derive(Clone, Debug)]
pub struct SessionChain {
    pub steps: Vec<SessionStep>,
}

impl<F: PrimeField> StepCircuit<F> for SessionChain {
    fn arity(&self) -> usize {
        5
    }
    fn synthesize<CS: ConstraintSystem<F>>(&self, cs: &mut CS, z: &[AllocatedNum<F>]) -> Result<Vec<AllocatedNum<F>>, SynthesisError> {
        let mut zc = z.to_vec();
        for (j, st) in self.steps.iter().enumerate() {
            zc = StepCircuit::<F>::synthesize(st, &mut cs.namespace(|| format!("blk{j}")), &zc)?;
        }
        Ok(zc)
    }
}

#[allow(clippy::type_complexity)]
const SC: f64 = 65536.0;
pub fn q(v: f64) -> i64 { (v * SC).round() as i64 }

pub fn synthetic_session(k: usize, n: usize, kappas: &[f64]) -> (SessionParams, (i64, i64, i64), Vec<(i64, i64, i64)>, Vec<(i64, i64, i64, Vec<i64>)>, Vec<Vec<(i64, i64, i64)>>) {
    let v = 15.0;
    let jit = [0i64, 4000, -3000, 8000, -6000, 2000, -1000, 5000];
    let (mut x, mut y, mut h, mut t) = (100.0f64, -50.0f64, 0.7f64, 1_000_000i64);
    let s0 = (t, q(x), q(y));
    let mut rest = Vec::new();
    let mut arcs = Vec::new();
    let mut i = 0;
    let mut j = 0;
    while i < n {
        let kap = kappas[j % kappas.len()];
        let (bx, by, bh) = (x, y, h);
        let mut sig = Vec::new();
        let mut s_acc = 0.0;
        let m = k.min(n - i);
        for _ in 0..m {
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
        arcs.push((q(bh), q(kap * s_acc), q(s_acc), sig));
        j += 1;
    }
    let zone = vec![(q(1000.0), q(-100.0)), (q(1100.0), q(-100.0)), (q(1100.0), q(100.0)), (q(1000.0), q(100.0))];
    let l_max = arcs.iter().map(|a| a.2).max().unwrap();
    let prm = SessionParams { k, g_max: 150_000, rho: q(0.05), l_max, margin: q(1.0), zones: vec![zone] };
    let hyps = vec![vec![(-1, 0, -q(1000.0))]; arcs.len()];
    (prm, s0, rest, arcs, hyps)
}

pub struct RealSession {
    pub flight: String,
    pub idx: usize,
    pub prm: SessionParams,
    pub s0: (i64, i64, i64),
    pub rest: Vec<(i64, i64, i64)>,
    pub r: u128,
    pub steps: Vec<SessionStep>,
}

pub fn load_real_session(path: &str, si: i64, nmax: usize, margin_m: f64) -> RealSession {
    load_real_session_geo(path, si, nmax, margin_m, None).0
}

pub fn load_real_session_geo(path: &str, si: i64, nmax: usize, margin_m: f64, zones_path: Option<&str>) -> (RealSession, Vec<GeoReport>) {
    #[derive(serde::Deserialize)]
    struct Sess { s0: (i64, i64, i64), rest: Vec<(i64, i64, i64)>, arcs: Vec<(i64, i64, i64, Vec<i64>)> }
    #[derive(serde::Deserialize)]
    struct Doc { flight: String, k: usize, g_max_us: i64, sessions: Vec<Sess>, bbox: [i64; 4] }
    let doc: Doc = serde_json::from_str(&std::fs::read_to_string(path).expect("json")).unwrap();
    let k = doc.k;
    let idx = if si < 0 { (0..doc.sessions.len()).max_by_key(|&i| doc.sessions[i].rest.len()).unwrap() } else { si as usize };
    let s = &doc.sessions[idx];
    let nb = if nmax == 0 { s.arcs.len() } else { nmax.div_ceil(k).min(s.arcs.len()) };
    let n = (nb * k).min(s.rest.len()).min(if nmax == 0 { usize::MAX } else { nmax });
    let nb = n.div_ceil(k);
    let rest = s.rest[..n].to_vec();
    let arcs = &s.arcs[..nb];
    let mut p = (s.s0.1, s.s0.2);
    let mut rmax = 0i64;
    for (j, blk) in rest.chunks(k).enumerate() {
        let (th, ph, ll, ref sig) = arcs[j];
        for (i, smp) in blk.iter().enumerate() {
            let qp = arc_point_native(p, th, sig[i], phis_native(ph, sig[i], ll));
            rmax = rmax.max((smp.1 - qp.0).abs()).max((smp.2 - qp.1).abs());
        }
        let l = blk[blk.len() - 1];
        p = (l.1, l.2);
    }
    let margin = q(margin_m);
    let (zones, mut hyps, reports) = match zones_path {
        None => {
            let x0 = doc.bbox[1] + q(100.0);
            let zone = vec![(x0, doc.bbox[2] - q(100.0)), (x0 + q(100.0), doc.bbox[2] - q(100.0)),
                            (x0 + q(100.0), doc.bbox[3] + q(100.0)), (x0, doc.bbox[3] + q(100.0))];
            (vec![zone], vec![vec![(-1i64, 0i64, -x0)]; nb], Vec::new())
        }
        Some(zp) => {
            #[derive(serde::Deserialize)]
            struct Z { kind: String, verts: Vec<(i64, i64)> }
            #[derive(serde::Deserialize)]
            struct G { zones: Vec<Z> }
            let g: G = serde_json::from_str(&std::fs::read_to_string(zp).expect("zones json")).unwrap();
            let zones: Vec<Vec<(i64, i64)>> = g.zones.iter().map(|z| z.verts.clone()).collect();
            let mut reports: Vec<GeoReport> = g.zones.iter().map(|z| GeoReport { kind: z.kind.clone(), ..Default::default() }).collect();
            let mut hyps = Vec::with_capacity(nb);
            let mut p = (s.s0.1, s.s0.2);
            for (j, blk) in rest.chunks(k).enumerate() {
                let (th, ph, ll, _) = arcs[j];
                let (e, cush) = arc_end_cush_native(p, th, ph, ll, margin);
                let mut hj = Vec::new();
                for (zi, verts) in zones.iter().enumerate() {
                    let r = &mut reports[zi];
                    match find_hyp(p, e, cush, verts) {
                        Ok((hyp, slack)) => {
                            if slack < r.min_slack_m { r.min_slack_m = slack; r.min_slack_blk = j; }
                            hj.push(hyp);
                        }
                        Err(short) => { r.fails.push((j, short)); hj.push((1, 0, 0)); }
                    }
                }
                hyps.push(hj);
                let l = blk[blk.len() - 1];
                p = (l.1, l.2);
            }
            (zones, hyps, reports)
        }
    };
    hyps.truncate(nb);
    let l_max = arcs.iter().map(|a| a.2).max().unwrap();
    let prm = SessionParams { k, g_max: doc.g_max_us, rho: rmax, l_max, margin, zones };
    let steps = build_steps(&prm, DEMO_NONCE, s.s0, &rest, arcs, &hyps);
    (RealSession { flight: doc.flight, idx, prm, s0: s.s0, rest, r: DEMO_NONCE, steps }, reports)
}

#[derive(Debug, Clone)]
pub struct GeoReport {
    pub kind: String,
    pub fails: Vec<(usize, f64)>,
    pub min_slack_m: f64,
    pub min_slack_blk: usize,
}
impl Default for GeoReport {
    fn default() -> Self { GeoReport { kind: String::new(), fails: Vec::new(), min_slack_m: f64::INFINITY, min_slack_blk: 0 } }
}

pub fn arc_end_cush_native(p: (i64, i64), theta: i64, phi: i64, ll: i64, margin: i64) -> ((i64, i64), i64) {
    let e = arc_point_native(p, theta, ll, phi);
    let lphi = crate::mr_pub(ll, phi.abs());
    ((e.0, e.1), (lphi + 7).div_euclid(8) + margin)
}

pub const fn ko_nbits() -> usize { KO_NBITS }

pub fn ko_ok_nbits(hyp: (i64, i64, i64), p: (i64, i64), e: (i64, i64), cush: i64, verts: &[(i64, i64)], nbits: usize) -> bool {
    let (a, b, beta) = (hyp.0 as i128, hyp.1 as i128, hyp.2 as i128);
    let lim = 1i128 << nbits;
    if a < -lim || a > lim || b < -lim || b > lim { return false; }
    let nrm = a * a + b * b;
    if nrm < 1 || cush < 0 || cush >= (1i64 << KO_CBITS) { return false; }
    let c2n = (cush as i128) * (cush as i128) * nrm;
    for x in [p, e] {
        let g = a * x.0 as i128 + b * x.1 as i128 - beta;
        if g < 0 || g >= (1i128 << KO_GBITS) { return false; }
        let d = g * g - c2n - 1;
        if d < 0 || d >= (1i128 << KO_DBITS) { return false; }
    }
    verts.iter().all(|v| { let h = beta - a * v.0 as i128 - b * v.1 as i128; h >= 0 && h < (1i128 << KO_HBITS) })
}

fn seg_pt(p: (f64, f64), a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let l2 = dx * dx + dy * dy;
    let t = if l2 == 0.0 { 0.0 } else { (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / l2).clamp(0.0, 1.0) };
    (a.0 + t * dx, a.1 + t * dy)
}

pub fn find_hyp(p: (i64, i64), e: (i64, i64), cush: i64, verts: &[(i64, i64)]) -> Result<((i64, i64, i64), f64), f64> {
    find_hyp_nbits(p, e, cush, verts, KO_NBITS)
}

pub fn find_hyp_nbits(p: (i64, i64), e: (i64, i64), cush: i64, verts: &[(i64, i64)], nbits: usize) -> Result<((i64, i64, i64), f64), f64> {
    let f = |x: (i64, i64)| (x.0 as f64 / 65536.0, x.1 as f64 / 65536.0);
    let (pf, ef) = (f(p), f(e));
    let vf: Vec<(f64, f64)> = verts.iter().map(|&v| f(v)).collect();
    let edges: Vec<((f64, f64), (f64, f64))> = if vf.len() == 2 { vec![(vf[0], vf[1])] } else { (0..vf.len()).map(|i| (vf[i], vf[(i + 1) % vf.len()])).collect() };
    let mut best = (f64::INFINITY, (0.0, 0.0), (0.0, 0.0));
    for &(a, b) in &edges {
        for (s, z) in [(pf, seg_pt(pf, a, b)), (ef, seg_pt(ef, a, b)), (seg_pt(a, pf, ef), a), (seg_pt(b, pf, ef), b)] {
            let d = ((s.0 - z.0).powi(2) + (s.1 - z.1).powi(2)).sqrt();
            if d < best.0 { best = (d, s, z); }
        }
    }
    let cross = |a: (f64, f64), b: (f64, f64)| {
        let o = |u: (f64, f64), v: (f64, f64), w: (f64, f64)| (v.0 - u.0) * (w.1 - u.1) - (v.1 - u.1) * (w.0 - u.0);
        o(pf, ef, a) * o(pf, ef, b) <= 0.0 && o(a, b, pf) * o(a, b, ef) <= 0.0
    };
    let inside = vf.len() > 2 && {
        let mut c = false;
        for i in 0..vf.len() {
            let (a, b) = (vf[i], vf[(i + 1) % vf.len()]);
            if (a.1 > pf.1) != (b.1 > pf.1) && pf.0 < a.0 + (pf.1 - a.1) * (b.0 - a.0) / (b.1 - a.1) { c = !c; }
        }
        c
    };
    if inside || edges.iter().any(|&(a, b)| cross(a, b)) { best.0 = 0.0; }
    let cm = cush as f64 / 65536.0;
    let (dist, s, z) = best;
    if dist <= 0.0 { return Err(cm); }
    let ang = (s.1 - z.1).atan2(s.0 - z.0);
    let mut found: Option<((i64, i64, i64), f64)> = None;
    let try_ab = |a: i64, b: i64, found: &mut Option<((i64, i64, i64), f64)>| {
        if a == 0 && b == 0 { return; }
        let beta = verts.iter().map(|v| a as i128 * v.0 as i128 + b as i128 * v.1 as i128).max().unwrap();
        if beta.abs() >= (1i128 << 62) { return; }
        let hyp = (a, b, beta as i64);
        if ko_ok_nbits(hyp, p, e, cush, verts, nbits) {
            let nn = ((a * a + b * b) as f64).sqrt();
            let sep = [p, e].iter().map(|x| (a as i128 * x.0 as i128 + b as i128 * x.1 as i128 - beta) as f64).fold(f64::INFINITY, f64::min) / nn / 65536.0;
            let slack = sep - cm;
            if found.map(|f| slack > f.1).unwrap_or(true) { *found = Some((hyp, slack)); }
        }
    };
    let sc = (1i64 << nbits) as f64;
    let nstep = 64i32 << (nbits - 8);
    for step in 0..=nstep {
        for sgn in [1.0, -1.0] {
            let th = ang + sgn * step as f64 * (0.25 / sc);
            try_ab((sc * th.cos()).round() as i64, (sc * th.sin()).round() as i64, &mut found);
        }
        if found.is_some() && step >= 4 { break; }
    }
    if found.is_none() && dist > cm {
        let lim = 1i64 << nbits;
        let w = 0.05f64;
        for dom in 1..=lim {
            for (sa, sb) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
                for xdom in [true, false] {
                    let (lo, hi) = (ang - w, ang + w);
                    let mut minors = Vec::new();
                    for t in [lo, ang, hi] {
                        let r = if xdom { (sa * dom) as f64 * t.tan() } else { (sb * dom) as f64 / t.tan() };
                        if r.is_finite() { minors.push(r); }
                    }
                    if minors.is_empty() { continue; }
                    let mn = minors.iter().cloned().fold(f64::INFINITY, f64::min).floor().max(-(lim as f64)) as i64;
                    let mx = minors.iter().cloned().fold(f64::NEG_INFINITY, f64::max).ceil().min(lim as f64) as i64;
                    if mx - mn > 2 * lim { continue; }
                    for m in mn..=mx {
                        if m.abs() > dom { continue; }
                        let (a, b) = if xdom { (sa * dom, m) } else { (m, sb * dom) };
                        let da = ((b as f64).atan2(a as f64) - ang + std::f64::consts::PI).rem_euclid(2.0 * std::f64::consts::PI) - std::f64::consts::PI;
                        if da.abs() > w { continue; }
                        try_ab(a, b, &mut found);
                    }
                }
            }
        }
    }
    found.ok_or(cm - dist)
}

impl RealSession {
    pub fn io<F: PrimeField>(&self) -> (Vec<F>, Vec<F>) {
        let (h0, c) = recorder_commit::<F>(self.r, self.s0, &self.rest);
        let l = *self.rest.last().unwrap();
        (vec![fp::<F>(self.s0.1), fp::<F>(self.s0.2), fp::<F>(self.s0.0), h0, F::ZERO],
         vec![fp::<F>(l.1), fp::<F>(l.2), fp::<F>(l.0), c, fp::<F>(self.rest.len() as i64)])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ff::Field;
    use nova_snark::frontend::test_cs::TestConstraintSystem;
    use nova_snark::provider::PallasEngine;
    use nova_snark::traits::Engine;
    type Fq = <PallasEngine as Engine>::Scalar;

    fn run(steps: &[SessionStep], z0: [Fq; 5]) -> (bool, [Fq; 5], usize) {
        let (ok, z, n, _) = run_w(steps, z0);
        (ok, z, n)
    }

    fn run_w(steps: &[SessionStep], z0: [Fq; 5]) -> (bool, [Fq; 5], usize, String) {
        let mut z = z0;
        let mut ok = true;
        let mut ncons = 0;
        let mut why = String::new();
        for st in steps {
            let mut cs = TestConstraintSystem::<Fq>::new();
            let zv: Vec<AllocatedNum<Fq>> = z.iter().enumerate()
                .map(|(i, &v)| AllocatedNum::alloc(cs.namespace(|| format!("z{i}")), || Ok(v)).unwrap()).collect();
            let out = st.synthesize(&mut cs, &zv).unwrap();
            ncons = cs.num_constraints();
            if !cs.is_satisfied() {
                ok = false;
                why = format!("step{}/{}", steps.iter().position(|x| std::ptr::eq(x, st)).unwrap(), cs.which_is_unsatisfied().unwrap_or("?"));
                break;
            }
            for i in 0..5 { z[i] = out[i].get_value().unwrap(); }
        }
        (ok, z, ncons, why)
    }

    fn z0_of(s0: (i64, i64, i64), h0: Fq) -> [Fq; 5] {
        [fp::<Fq>(s0.1), fp::<Fq>(s0.2), fp::<Fq>(s0.0), h0, Fq::ZERO]
    }

    #[test]
    fn honest_session_accepted_and_bound() {
        for &k in &[4usize, 8] {
            let (prm, s0, rest, arcs, hyps) = synthetic_session(k, 2 * k + 3, &[0.05, -0.2, 0.0]);
            let r = 12345u128;
            let (h0, c) = recorder_commit::<Fq>(r, s0, &rest);
            let steps = build_steps(&prm, r, s0, &rest, &arcs, &hyps);
            let (ok, zf, nc) = run(&steps, z0_of(s0, h0));
            assert!(ok, "honest session rejected (k={k})");
            assert_eq!(zf[3], c, "final chain != recorder commitment");
            assert_eq!(zf[4], fp::<Fq>(rest.len() as i64));
            assert_eq!(zf[2], fp::<Fq>(rest.last().unwrap().0));
            println!("k={k}: {nc} constraints/step, {:.0}/sample (relation only, no Nova overhead)", nc as f64 / k as f64);
        }
    }

    #[test]
    fn dropped_sample_breaks_binding() {
        let (prm, s0, rest, arcs, hyps) = synthetic_session(8, 19, &[0.05, -0.2, 0.0]);
        let (h0, c) = recorder_commit::<Fq>(7, s0, &rest);
        let mut r2 = rest.clone();
        r2.remove(5);
        let mut a2 = arcs.clone();
        a2[0].3.remove(5);
        let last = *a2[0].3.last().unwrap();
        a2[0].3.push(last);
        let steps = build_steps(&prm, 7, s0, &r2, &a2, &hyps);
        let (_, zf, _) = run(&steps, z0_of(s0, h0));
        assert_ne!(zf[3], c, "dropping a sample must not reproduce the recorder commitment");
    }

    #[test]
    fn nonce_enters_every_permutation() {
        let (prm, s0, rest, arcs, hyps) = synthetic_session(8, 19, &[0.05, -0.2, 0.0]);
        let (h0, c) = recorder_commit::<Fq>(7, s0, &rest);
        let steps = build_steps(&prm, 8, s0, &rest, &arcs, &hyps);
        let (ok, zf, _) = run(&steps, z0_of(s0, h0));
        assert!(ok);
        assert_ne!(zf[3], c, "a wrong nonce must not reproduce c from the public h0");
        let steps = build_steps(&prm, 7, s0, &rest, &arcs, &hyps);
        assert_eq!(run(&steps, z0_of(s0, h0)).1[3], c);
    }

    fn reject_reason(f: impl Fn(&mut Vec<SessionStep>)) -> String {
        let (prm, s0, rest, arcs, hyps) = synthetic_session(8, 19, &[0.05, -0.2, 0.0]);
        let (h0, _) = recorder_commit::<Fq>(7, s0, &rest);
        let mut steps = build_steps(&prm, 7, s0, &rest, &arcs, &hyps);
        f(&mut steps);
        let (ok, _, _, why) = run_w(&steps, z0_of(s0, h0));
        assert!(!ok, "mutated witness was accepted");
        println!("rejected at {why}");
        why
    }

    #[test]
    fn gap_over_gmax_rejected() {
        let w = reject_reason(|st| { for i in 3..8 { st[0].w.samples[i].0 += 60_000; } });
        assert!(w.starts_with("step0/slot3/g2r"), "{w}");
    }

    #[test]
    fn time_reversal_rejected() {
        let w = reject_reason(|st| { st[0].w.samples[3].0 = st[0].w.samples[2].0; });
        assert!(w.starts_with("step0/slot3/g1r"), "{w}");
    }

    #[test]
    fn residual_over_rho_rejected() {
        let w = reject_reason(|st| { st[0].w.samples[4].1 += q(0.12); });
        assert!(w.starts_with("step0/slot4/rxb"), "{w}");
    }

    #[test]
    fn sigma_order_rejected() {
        let w = reject_reason(|st| {
            let s2 = st[0].w.samples[2];
            st[0].w.samples[3].1 = s2.1;
            st[0].w.samples[3].2 = s2.2;
            st[0].w.sig[3] = st[0].w.sig[2] - 1;
        });
        assert!(w.starts_with("step0/slot3/dsig_r"), "{w}");
    }

    #[test]
    fn zone_crossing_rejected() {
        let w = reject_reason(|st| {
            for s in st.iter_mut() {
                s.prm.zones[0] = vec![(q(100.0), q(-100.0)), (q(1100.0), q(-100.0)), (q(1100.0), q(100.0)), (q(100.0), q(100.0))];
                s.w.hyp[0] = (-1, 0, -q(100.0));
            }
        });
        assert!(w.contains("/zone0/"), "{w}");
    }

    #[test]
    fn inactive_slot_must_copy() {
        let w = reject_reason(|st| { let l = st.len() - 1; st[l].w.samples[6].1 += 10; });
        assert!(w.starts_with("step2/slot6/cx"), "{w}");
    }
}
