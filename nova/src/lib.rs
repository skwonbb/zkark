use ff::PrimeField;
use nova_snark::frontend::{num::AllocatedNum, ConstraintSystem, SynthesisError};
use nova_snark::traits::circuit::StepCircuit;

pub mod session;
pub mod zkdirect;

const SCALE: i64 = 1 << 16;
const HALF: i64 = 1 << 15;
const REM_BITS: usize = 16;
const Q_BITS: usize = 48;
const Q_OFFSET: i64 = 1 << 47;
const COS_C: [i64; 4] = [65536, -32763, 2721, -84];
const SIN_C: [i64; 3] = [65521, -10868, 496];
const A_C: [i64; 3] = [65536, -10922, 542];
const B_C: [i64; 2] = [32767, -2705];
const INNER_FP: i64 = 32768;
const AO_C: [i64; 5] = [64754, 2905, -14764, 2233, 27];
const BO_C: [i64; 5] = [184, 31939, 1419, -3914, 498];
const PI_F: i64 = 205887;
const HALFPI_F: i64 = 102944;
const U_BITS: usize = 18;
const M2_OFFSET: i64 = 1 << 19;
const M2_BITS: usize = 20;
const PHI_BITS: usize = 18;

pub fn fp<F: PrimeField>(x: i64) -> F {
    if x >= 0 {
        F::from(x as u64)
    } else {
        -F::from((-x) as u64)
    }
}

pub fn mr_pub(a: i64, b: i64) -> i64 { mr(a, b) }
fn mr(a: i64, b: i64) -> i64 {
    (((a as i128) * (b as i128) + HALF as i128).div_euclid(SCALE as i128)) as i64
}
fn horner_ref(coeffs: &[i64], u: i64) -> i64 {
    let mut acc = *coeffs.last().unwrap();
    for &c in coeffs.iter().rev().skip(1) {
        acc = mr(acc, u) + c;
    }
    acc
}
fn cos_ref(xf: i64) -> i64 {
    horner_ref(&COS_C, mr(xf, xf))
}
fn sin_ref(xf: i64) -> i64 {
    mr(horner_ref(&SIN_C, mr(xf, xf)), xf)
}
fn a_ref(xf: i64) -> i64 {
    horner_ref(&A_C, mr(xf, xf))
}
fn b_ref(xf: i64) -> i64 {
    mr(horner_ref(&B_C, mr(xf, xf)), xf)
}

#[derive(Clone)]
struct Fp<F: PrimeField> {
    var: AllocatedNum<F>,
    val: i64,
}

impl<F: PrimeField> Fp<F> {
    fn alloc<CS: ConstraintSystem<F>>(cs: &mut CS, name: &str, val: i64) -> Result<Self, SynthesisError> {
        let var = AllocatedNum::alloc(cs.namespace(|| name.to_string()), || Ok(fp::<F>(val)))?;
        Ok(Fp { var, val })
    }
    fn wrap(var: AllocatedNum<F>, val: i64) -> Self {
        Fp { var, val }
    }
}

fn range_check<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS,
    x: &Fp<F>,
    nbits: usize,
    name: &str,
) -> Result<(), SynthesisError> {
    use nova_snark::frontend::gadgets::boolean::{AllocatedBit, Boolean};
    let mut lc = nova_snark::frontend::LinearCombination::<F>::zero();
    let mut coeff = F::ONE;
    for i in 0..nbits {
        let bit = ((x.val >> i) & 1) == 1;
        let b = AllocatedBit::alloc(cs.namespace(|| format!("{name}_bit{i}")), Some(bit))?;
        lc = lc + (coeff, b.get_variable());
        let _ = Boolean::from(b);
        coeff = coeff.double();
    }
    cs.enforce(
        || format!("{name}_recompose"),
        |z| z + &lc,
        |z| z + CS::one(),
        |z| z + x.var.get_variable(),
    );
    Ok(())
}

fn mul_r<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS,
    a: &Fp<F>,
    b: &Fp<F>,
    name: &str,
) -> Result<Fp<F>, SynthesisError> {
    let tt = (a.val as i128) * (b.val as i128) + HALF as i128;
    let q = tt.div_euclid(SCALE as i128) as i64;
    let rem = tt.rem_euclid(SCALE as i128) as i64;
    let qf = Fp::alloc(cs, &format!("{name}_q"), q)?;
    let remf = Fp::alloc(cs, &format!("{name}_rem"), rem)?;
    let ab = a.var.mul(cs.namespace(|| format!("{name}_ab")), &b.var)?;
    cs.enforce(
        || format!("{name}_mulr"),
        |z| z + ab.get_variable() + (fp::<F>(HALF), CS::one()),
        |z| z + CS::one(),
        |z| z + (fp::<F>(SCALE), qf.var.get_variable()) + remf.var.get_variable(),
    );
    range_check(cs, &remf, REM_BITS, &format!("{name}_remrange"))?;
    let qshift = Fp::alloc(cs, &format!("{name}_qsh"), q + Q_OFFSET)?;
    cs.enforce(
        || format!("{name}_qshift"),
        |z| z + qf.var.get_variable() + (fp::<F>(Q_OFFSET), CS::one()),
        |z| z + CS::one(),
        |z| z + qshift.var.get_variable(),
    );
    range_check(cs, &qshift, Q_BITS, &format!("{name}_qrange"))?;
    Ok(qf)
}

fn add_const<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS,
    a: &Fp<F>,
    c: i64,
    name: &str,
) -> Result<Fp<F>, SynthesisError> {
    let out = Fp::alloc(cs, name, a.val + c)?;
    cs.enforce(
        || format!("{name}_addc"),
        |z| z + a.var.get_variable() + (fp::<F>(c), CS::one()),
        |z| z + CS::one(),
        |z| z + out.var.get_variable(),
    );
    Ok(out)
}

fn horner<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS,
    u: &Fp<F>,
    coeffs: &[i64],
    name: &str,
) -> Result<Fp<F>, SynthesisError> {
    let mut acc = Fp::alloc(cs, &format!("{name}_c{}", coeffs.len() - 1), *coeffs.last().unwrap())?;
    for (i, &c) in coeffs.iter().rev().skip(1).enumerate() {
        let m = mul_r(cs, &acc, u, &format!("{name}_h{i}"))?;
        acc = add_const(cs, &m, c, &format!("{name}_a{i}"))?;
    }
    Ok(acc)
}

fn mux<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS,
    bit: &nova_snark::frontend::gadgets::boolean::AllocatedBit,
    x1: &Fp<F>, x0: &Fp<F>, name: &str,
) -> Result<Fp<F>, SynthesisError> {
    let diff = sub(cs, x1, x0, &format!("{name}_d"))?;
    let on = bit.get_value().unwrap_or(false);
    let prod = Fp::alloc(cs, &format!("{name}_p"), if on { diff.val } else { 0 })?;
    cs.enforce(|| format!("{name}_prod"),
        |z| z + bit.get_variable(), |z| z + diff.var.get_variable(), |z| z + prod.var.get_variable());
    add(cs, x0, &prod, &format!("{name}_o"))
}

fn ab_var<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS, phi: &Fp<F>,
) -> Result<(Fp<F>, Fp<F>, Fp<F>), SynthesisError> {
    ab_var_sel(cs, phi, None)
}

fn ab_var_sel<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS, phi: &Fp<F>, outer_override: Option<bool>,
) -> Result<(Fp<F>, Fp<F>, Fp<F>), SynthesisError> {
    use nova_snark::frontend::gadgets::boolean::AllocatedBit;
    let pv = phi.val;
    let pabs = Fp::alloc(cs, "pabs", pv.abs())?;
    range_check(cs, &pabs, PHI_BITS, "pabs_range")?;
    let neg = AllocatedBit::alloc(cs.namespace(|| "neg"), Some(pv < 0))?;
    let p_pabs = Fp::alloc(cs, "p_pabs", if pv < 0 { pv.abs() } else { 0 })?;
    cs.enforce(|| "p_pabs_def",
        |z| z + neg.get_variable(), |z| z + pabs.var.get_variable(), |z| z + p_pabs.var.get_variable());
    cs.enforce(|| "phi_sign",
        |z| z + pabs.var.get_variable() - (fp::<F>(2), p_pabs.var.get_variable()),
        |z| z + CS::one(), |z| z + phi.var.get_variable());

    let u = mul_r(cs, phi, phi, "ab_u")?;
    let a_in = horner(cs, &u, &A_C, "Ain")?;
    let b_in_h = horner(cs, &u, &B_C, "Bin")?;
    let b_in = mul_r(cs, &b_in_h, phi, "Bin_x")?;
    let a_out = horner(cs, &pabs, &AO_C, "Aout")?;
    let pb = horner(cs, &pabs, &BO_C, "Bout")?;
    let p_pb = Fp::alloc(cs, "p_pb", if pv < 0 { pb.val } else { 0 })?;
    cs.enforce(|| "p_pb_def",
        |z| z + neg.get_variable(), |z| z + pb.var.get_variable(), |z| z + p_pb.var.get_variable());
    let b_out = Fp::alloc(cs, "b_out", pb.val - 2 * if pv < 0 { pb.val } else { 0 })?;
    cs.enforce(|| "b_out_def",
        |z| z + pb.var.get_variable() - (fp::<F>(2), p_pb.var.get_variable()),
        |z| z + CS::one(), |z| z + b_out.var.get_variable());

    let pi_slack = Fp::alloc(cs, "pi_slack", PI_F - pv.abs())?;
    cs.enforce(|| "pi_slack_def",
        |z| z + (fp::<F>(PI_F), CS::one()) - pabs.var.get_variable(),
        |z| z + CS::one(), |z| z + pi_slack.var.get_variable());
    range_check(cs, &pi_slack, PHI_BITS, "pi_slack_range")?;

    let outer_v = outer_override.unwrap_or(pv.abs() > INNER_FP);
    let outer = AllocatedBit::alloc(cs.namespace(|| "outer"), Some(outer_v))?;
    let o_pabs = Fp::alloc(cs, "o_pabs", if outer_v { pv.abs() } else { 0 })?;
    cs.enforce(|| "o_pabs_def",
        |z| z + outer.get_variable(), |z| z + pabs.var.get_variable(), |z| z + o_pabs.var.get_variable());
    let d_v = if outer_v { pv.abs() - INNER_FP - 1 } else { INNER_FP - pv.abs() };
    let d = Fp::alloc(cs, "sel_d", d_v)?;
    cs.enforce(|| "sel_d_def",
        |z| z + (fp::<F>(2), o_pabs.var.get_variable()) - (fp::<F>(2 * INNER_FP + 1), outer.get_variable())
              - pabs.var.get_variable() + (fp::<F>(INNER_FP), CS::one()),
        |z| z + CS::one(), |z| z + d.var.get_variable());
    range_check(cs, &d, PHI_BITS, "sel_d_range")?;

    let a = mux(cs, &outer, &a_out, &a_in, "muxA")?;
    let b = mux(cs, &outer, &b_out, &b_in, "muxB")?;
    Ok((a, b, pabs))
}

fn cos_sin_reduced<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS,
    theta: &Fp<F>,
) -> Result<(Fp<F>, Fp<F>), SynthesisError> {
    use nova_snark::frontend::gadgets::boolean::AllocatedBit;
    let th = theta.val;
    let m = (th + HALFPI_F).div_euclid(PI_F);
    let r = th - m * PI_F;
    let p = m.rem_euclid(2);
    let m2 = (m - p) / 2;

    let r_f = Fp::alloc(cs, "r", r)?;
    let m2_f = Fp::alloc(cs, "m2", m2)?;
    let p_b = AllocatedBit::alloc(cs.namespace(|| "p"), Some(p == 1))?;

    cs.enforce(
        || "theta_recon",
        |z| z + (fp::<F>(2 * PI_F), m2_f.var.get_variable()) + (fp::<F>(PI_F), p_b.get_variable()) + r_f.var.get_variable(),
        |z| z + CS::one(),
        |z| z + theta.var.get_variable(),
    );
    let u = add_const(cs, &r_f, HALFPI_F, "redu")?;
    range_check(cs, &u, U_BITS, "redu_lo")?;
    let hi = Fp::alloc(cs, "redhi", PI_F - 1 - (r + HALFPI_F))?;
    cs.enforce(
        || "redhi_def",
        |z| z + (fp::<F>(PI_F - 1), CS::one()) - u.var.get_variable() - hi.var.get_variable(),
        |z| z + CS::one(),
        |z| z,
    );
    range_check(cs, &hi, U_BITS, "redhi_range")?;
    let m2sh = add_const(cs, &m2_f, M2_OFFSET, "m2sh")?;
    range_check(cs, &m2sh, M2_BITS, "m2_range")?;

    let cos_r_val = cos_ref(r);
    let sin_r_val = sin_ref(r);
    let u2 = mul_r(cs, &r_f, &r_f, "cs_u")?;
    let cos_r = horner(cs, &u2, &COS_C, "cos")?;
    let sin_inner = horner(cs, &u2, &SIN_C, "sin")?;
    let sin_r = mul_r(cs, &sin_inner, &r_f, "sin_x")?;
    debug_assert_eq!(cos_r.val, cos_r_val);
    debug_assert_eq!(sin_r.val, sin_r_val);

    let sign = if p == 1 { -1 } else { 1 };
    let cos_t = Fp::alloc(cs, "cos_t", sign * cos_r.val)?;
    let sin_t = Fp::alloc(cs, "sin_t", sign * sin_r.val)?;
    let p_cos = AllocatedNum::alloc(cs.namespace(|| "p_cos"), || {
        Ok(if p == 1 { fp::<F>(cos_r.val) } else { F::ZERO })
    })?;
    cs.enforce(
        || "p_cos_def",
        |z| z + p_b.get_variable(),
        |z| z + cos_r.var.get_variable(),
        |z| z + p_cos.get_variable(),
    );
    cs.enforce(
        || "cos_t_sign",
        |z| z + cos_r.var.get_variable() - (fp::<F>(2), p_cos.get_variable()),
        |z| z + CS::one(),
        |z| z + cos_t.var.get_variable(),
    );
    let p_sin = AllocatedNum::alloc(cs.namespace(|| "p_sin"), || {
        Ok(if p == 1 { fp::<F>(sin_r.val) } else { F::ZERO })
    })?;
    cs.enforce(
        || "p_sin_def",
        |z| z + p_b.get_variable(),
        |z| z + sin_r.var.get_variable(),
        |z| z + p_sin.get_variable(),
    );
    cs.enforce(
        || "sin_t_sign",
        |z| z + sin_r.var.get_variable() - (fp::<F>(2), p_sin.get_variable()),
        |z| z + CS::one(),
        |z| z + sin_t.var.get_variable(),
    );
    Ok((cos_t, sin_t))
}

fn pow5<F: PrimeField>(x: F) -> F { let x2 = x * x; x2 * x2 * x }

const POS_T: usize = 6;
const POS_RF: usize = 8;
const POS_RP: usize = 60;
const POS_ROUNDS: usize = POS_RF + POS_RP;

fn poseidon_constants<F: PrimeField>() -> (Vec<[F; POS_T]>, [[F; POS_T]; POS_T]) {
    let mut mds = [[F::ZERO; POS_T]; POS_T];
    for i in 0..POS_T {
        for j in 0..POS_T {
            let d = F::from(i as u64) - F::from((POS_T + j) as u64);
            mds[i][j] = Option::<F>::from(d.invert()).unwrap();
        }
    }
    let mut ark = Vec::with_capacity(POS_ROUNDS);
    let mut s = F::from(0x7a41_7263_3031_3030u64);
    let delta = F::from(7u64);
    for _ in 0..POS_ROUNDS {
        let mut row = [F::ZERO; POS_T];
        for k in 0..POS_T {
            s = pow5(s) + delta;
            row[k] = s;
        }
        ark.push(row);
    }
    (ark, mds)
}

fn poseidon_perm<F: PrimeField>(mut st: [F; POS_T], ark: &[[F; POS_T]], mds: &[[F; POS_T]; POS_T]) -> [F; POS_T] {
    let half = POS_RF / 2;
    for r in 0..POS_ROUNDS {
        for i in 0..POS_T { st[i] += ark[r][i]; }
        if r < half || r >= half + POS_RP { for i in 0..POS_T { st[i] = pow5(st[i]); } }
        else { st[0] = pow5(st[0]); }
        let mut ns = [F::ZERO; POS_T];
        for i in 0..POS_T { for j in 0..POS_T { ns[i] += mds[i][j] * st[j]; } }
        st = ns;
    }
    st
}

fn poseidon_compress<F: PrimeField>(h: F, msg: &[F], ark: &[[F; POS_T]], mds: &[[F; POS_T]; POS_T]) -> F {
    let mut st = [F::ZERO; POS_T];
    st[0] = h;
    for (k, &m) in msg.iter().enumerate() { st[1 + k] = m; }
    poseidon_perm(st, ark, mds)[0]
}

fn poseidon_compress_circuit<F: PrimeField, CS: ConstraintSystem<F>>(
    cs: &mut CS, h: &AllocatedNum<F>, msg: &[AllocatedNum<F>], name: &str,
) -> Result<AllocatedNum<F>, SynthesisError> {
    let miss = || SynthesisError::AssignmentMissing;
    let (ark, mds) = poseidon_constants::<F>();
    let half = POS_RF / 2;
    let mut st: Vec<AllocatedNum<F>> = Vec::with_capacity(POS_T);
    st.push(h.clone());
    st.extend(msg.iter().cloned());
    debug_assert_eq!(st.len(), POS_T);

    for r in 0..POS_ROUNDS {
        let full = r < half || r >= half + POS_RP;
        let mut base_var = [st[0].get_variable(); POS_T];
        let mut base_c = [F::ZERO; POS_T];
        let mut base_v = [Option::<F>::None; POS_T];
        for j in 0..POS_T {
            let sj = st[j].get_value().map(|v| v + ark[r][j]);
            if full || j == 0 {
                let stv = st[j].get_variable();
                let arkj = ark[r][j];
                let x2 = AllocatedNum::alloc(cs.namespace(|| format!("{name}_r{r}_x2_{j}")), || sj.map(|s| s * s).ok_or_else(miss))?;
                cs.enforce(|| format!("{name}_r{r}_c2_{j}"),
                    |lc| lc + stv + (arkj, CS::one()), |lc| lc + stv + (arkj, CS::one()), |lc| lc + x2.get_variable());
                let x4 = AllocatedNum::alloc(cs.namespace(|| format!("{name}_r{r}_x4_{j}")), || sj.map(|s| { let q = s * s; q * q }).ok_or_else(miss))?;
                cs.enforce(|| format!("{name}_r{r}_c4_{j}"), |lc| lc + x2.get_variable(), |lc| lc + x2.get_variable(), |lc| lc + x4.get_variable());
                let y = AllocatedNum::alloc(cs.namespace(|| format!("{name}_r{r}_y_{j}")), || sj.map(pow5).ok_or_else(miss))?;
                cs.enforce(|| format!("{name}_r{r}_c5_{j}"), |lc| lc + x4.get_variable(), |lc| lc + stv + (arkj, CS::one()), |lc| lc + y.get_variable());
                base_var[j] = y.get_variable();
                base_c[j] = F::ZERO;
                base_v[j] = sj.map(pow5);
            } else {
                base_var[j] = st[j].get_variable();
                base_c[j] = ark[r][j];
                base_v[j] = sj;
            }
        }
        let mut ns: Vec<AllocatedNum<F>> = Vec::with_capacity(POS_T);
        for i in 0..POS_T {
            let val = base_v.iter().enumerate().try_fold(F::ZERO, |acc, (j, v)| v.map(|vj| acc + mds[i][j] * vj));
            let nsi = AllocatedNum::alloc(cs.namespace(|| format!("{name}_r{r}_ns_{i}")), || val.ok_or_else(miss))?;
            let cconst: F = (0..POS_T).map(|j| mds[i][j] * base_c[j]).fold(F::ZERO, |a, b| a + b);
            cs.enforce(|| format!("{name}_r{r}_mds_{i}"),
                |mut lc| { for j in 0..POS_T { lc = lc + (mds[i][j], base_var[j]); } lc + (cconst, CS::one()) },
                |lc| lc + CS::one(),
                |lc| lc + nsi.get_variable());
            ns.push(nsi);
        }
        st = ns;
    }
    Ok(st[0].clone())
}

fn add<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, a: &Fp<F>, b: &Fp<F>, name: &str) -> Result<Fp<F>, SynthesisError> {
    let out = Fp::alloc(cs, name, a.val + b.val)?;
    cs.enforce(
        || format!("{name}_add"),
        |z| z + a.var.get_variable() + b.var.get_variable(),
        |z| z + CS::one(),
        |z| z + out.var.get_variable(),
    );
    Ok(out)
}
fn sub<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, a: &Fp<F>, b: &Fp<F>, name: &str) -> Result<Fp<F>, SynthesisError> {
    let out = Fp::alloc(cs, name, a.val - b.val)?;
    cs.enforce(
        || format!("{name}_sub"),
        |z| z + a.var.get_variable() - b.var.get_variable(),
        |z| z + CS::one(),
        |z| z + out.var.get_variable(),
    );
    Ok(out)
}

fn mul_full<F: PrimeField, CS: ConstraintSystem<F>>(cs: &mut CS, a: &Fp<F>, b: &Fp<F>, name: &str) -> Result<Fp<F>, SynthesisError> {
    let val = ((a.val as i128) * (b.val as i128)) as i64;
    let var = a.var.mul(cs.namespace(|| name.to_string()), &b.var)?;
    Ok(Fp { var, val })
}

#[cfg(test)]
mod tests {
    use super::*;
    use nova_snark::frontend::test_cs::TestConstraintSystem;
    use nova_snark::provider::PallasEngine;
    use nova_snark::traits::Engine;
    type Fq = <PallasEngine as Engine>::Scalar;

    fn ab_sat(phi_f: i64, outer_override: Option<bool>) -> bool {
        let mut cs = TestConstraintSystem::<Fq>::new();
        let phi = Fp::alloc(&mut cs, "phi", phi_f).unwrap();
        ab_var_sel(&mut cs, &phi, outer_override).unwrap();
        cs.is_satisfied()
    }

    #[test]
    fn ab_piece_selection_enforced() {
        let cases = [0, 19660, -19660, INNER_FP, -INNER_FP, INNER_FP + 1, -(INNER_FP + 1), 65536, -131072, PI_F, -PI_F];
        for &p in &cases {
            let honest = p.abs() > INNER_FP;
            assert!(ab_sat(p, None), "honest piece rejected at φ_fp={p}");
            assert!(!ab_sat(p, Some(!honest)), "wrong piece accepted at φ_fp={p}");
        }
    }

    #[test]
    fn ab_phi_above_pi_rejected() {
        for &p in &[PI_F + 1, -(PI_F + 1), 220000, -250000] {
            assert!(!ab_sat(p, None), "|φ|>π accepted at φ_fp={p}");
        }
    }
}
