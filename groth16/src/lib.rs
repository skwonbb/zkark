use ark_ff::PrimeField;
use ark_r1cs_std::{
    alloc::AllocVar, boolean::Boolean, eq::EqGadget, fields::fp::FpVar, fields::FieldVar,
    select::CondSelectGadget, R1CSVar,
};
use ark_relations::r1cs::{ConstraintSystemRef, SynthesisError};

pub mod session;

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

pub fn fp_from_i64<F: PrimeField>(x: i64) -> F {
    if x >= 0 {
        F::from(x as u64)
    } else {
        -F::from((-x) as u64)
    }
}

pub fn fp_to_i64<F: PrimeField>(x: F) -> i64 {
    let small = |f: F| -> Option<u64> {
        let bi = f.into_bigint();
        let limbs = bi.as_ref();
        if limbs[1..].iter().all(|&l| l == 0) {
            Some(limbs[0])
        } else {
            None
        }
    };
    if let Some(v) = small(x) {
        v as i64
    } else if let Some(v) = small(-x) {
        -(v as i64)
    } else {
        0
    }
}

fn enforce_bits<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    v: &FpVar<F>,
    val: i64,
    nbits: usize,
) -> Result<(), SynthesisError> {
    let mut acc = FpVar::<F>::zero();
    let mut coeff = F::one();
    for i in 0..nbits {
        let bit = ((val >> i) & 1) == 1;
        let bvar = Boolean::new_witness(cs.clone(), || Ok(bit))?;
        let term = FpVar::conditionally_select(&bvar, &FpVar::constant(coeff), &FpVar::zero())?;
        acc += term;
        coeff = coeff + coeff;
    }
    acc.enforce_equal(v)?;
    Ok(())
}

pub fn mulr_var<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    a: &FpVar<F>,
    b: &FpVar<F>,
) -> Result<FpVar<F>, SynthesisError> {
    let av = fp_to_i64(a.value().unwrap_or(F::zero()));
    let bv = fp_to_i64(b.value().unwrap_or(F::zero()));
    let tt = (av as i128) * (bv as i128) + HALF as i128;
    let q = tt.div_euclid(SCALE as i128) as i64;
    let rem = tt.rem_euclid(SCALE as i128) as i64;

    let qv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(q)))?;
    let remv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(rem)))?;

    let t = a * b + FpVar::constant(fp_from_i64::<F>(HALF));
    let rhs = &qv * FpVar::constant(fp_from_i64::<F>(SCALE)) + &remv;
    t.enforce_equal(&rhs)?;
    enforce_bits(cs.clone(), &remv, rem, REM_BITS)?;
    let q_shift = &qv + FpVar::constant(fp_from_i64::<F>(Q_OFFSET));
    enforce_bits(cs.clone(), &q_shift, q + Q_OFFSET, Q_BITS)?;
    Ok(qv)
}

fn horner_u<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    u: &FpVar<F>,
    coeffs: &[i64],
) -> Result<FpVar<F>, SynthesisError> {
    let mut acc = FpVar::constant(fp_from_i64::<F>(*coeffs.last().unwrap()));
    for &c in coeffs.iter().rev().skip(1) {
        let m = mulr_var(cs.clone(), &acc, u)?;
        acc = m + FpVar::constant(fp_from_i64::<F>(c));
    }
    Ok(acc)
}

pub fn cos_var<F: PrimeField>(cs: ConstraintSystemRef<F>, x: &FpVar<F>) -> Result<FpVar<F>, SynthesisError> {
    let u = mulr_var(cs.clone(), x, x)?;
    horner_u(cs, &u, &COS_C)
}
pub fn sin_var<F: PrimeField>(cs: ConstraintSystemRef<F>, x: &FpVar<F>) -> Result<FpVar<F>, SynthesisError> {
    let u = mulr_var(cs.clone(), x, x)?;
    let inner = horner_u(cs.clone(), &u, &SIN_C)?;
    mulr_var(cs, &inner, x)
}
pub fn a_var<F: PrimeField>(cs: ConstraintSystemRef<F>, x: &FpVar<F>) -> Result<FpVar<F>, SynthesisError> {
    let u = mulr_var(cs.clone(), x, x)?;
    horner_u(cs, &u, &A_C)
}
pub fn b_var<F: PrimeField>(cs: ConstraintSystemRef<F>, x: &FpVar<F>) -> Result<FpVar<F>, SynthesisError> {
    let u = mulr_var(cs.clone(), x, x)?;
    let inner = horner_u(cs.clone(), &u, &B_C)?;
    mulr_var(cs, &inner, x)
}

fn ab_var<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    phi: &FpVar<F>,
) -> Result<(FpVar<F>, FpVar<F>, FpVar<F>), SynthesisError> {
    ab_var_sel(cs, phi, None)
}

fn ab_var_sel<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    phi: &FpVar<F>,
    outer_override: Option<bool>,
) -> Result<(FpVar<F>, FpVar<F>, FpVar<F>), SynthesisError> {
    let phi_v = fp_to_i64(phi.value().unwrap_or(F::zero()));
    let pabs = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(phi_v.abs())))?;
    enforce_bits(cs.clone(), &pabs, phi_v.abs(), PHI_BITS)?;
    (&pabs * &pabs).enforce_equal(&(phi * phi))?;
    let neg_b = Boolean::new_witness(cs.clone(), || Ok(phi_v < 0))?;
    let phi_sel = FpVar::conditionally_select(&neg_b, &pabs.negate()?, &pabs)?;
    phi.enforce_equal(&phi_sel)?;

    let u = mulr_var(cs.clone(), phi, phi)?;
    let a_in = horner_u(cs.clone(), &u, &A_C)?;
    let b_in = mulr_var(cs.clone(), &horner_u(cs.clone(), &u, &B_C)?, phi)?;
    let a_out = horner_u(cs.clone(), &pabs, &AO_C)?;
    let pb = horner_u(cs.clone(), &pabs, &BO_C)?;
    let b_out = FpVar::conditionally_select(&neg_b, &pb.negate()?, &pb)?;
    let pabs_v = phi_v.abs();
    let pi_slack = FpVar::constant(fp_from_i64::<F>(PI_F)) - &pabs;
    enforce_bits(cs.clone(), &pi_slack, PI_F - pabs_v, PHI_BITS)?;

    let outer_v = outer_override.unwrap_or(pabs_v > INNER_FP);
    let outer_b = Boolean::new_witness(cs.clone(), || Ok(outer_v))?;
    let outer_fp: FpVar<F> = outer_b.clone().into();
    let two = FpVar::constant(fp_from_i64::<F>(2));
    let inner_c = FpVar::constant(fp_from_i64::<F>(INNER_FP));
    let d = (&outer_fp * &two - FpVar::one()) * (&pabs - &inner_c) - &outer_fp;
    let d_v = if outer_v { pabs_v - INNER_FP - 1 } else { INNER_FP - pabs_v };
    enforce_bits(cs.clone(), &d, d_v, PHI_BITS)?;
    let a = FpVar::conditionally_select(&outer_b, &a_out, &a_in)?;
    let b = FpVar::conditionally_select(&outer_b, &b_out, &b_in)?;
    Ok((a, b, pabs))
}

const PI_F: i64 = 205887;
const HALFPI_F: i64 = 102944;
const U_BITS: usize = 18;
const M2_OFFSET: i64 = 1 << 19;
const M2_BITS: usize = 20;

pub fn cos_sin_reduced<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    theta: &FpVar<F>,
) -> Result<(FpVar<F>, FpVar<F>), SynthesisError> {
    let th = fp_to_i64(theta.value().unwrap_or(F::zero()));
    let m = (th + HALFPI_F).div_euclid(PI_F);
    let r = th - m * PI_F;
    let p = m.rem_euclid(2);
    let m2 = (m - p) / 2;

    let r_v = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(r)))?;
    let m2_v = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(m2)))?;
    let p_b = Boolean::new_witness(cs.clone(), || Ok(p == 1))?;
    let p_fp = FpVar::conditionally_select(&p_b, &FpVar::one(), &FpVar::zero())?;

    let m_fp = &m2_v * FpVar::constant(fp_from_i64::<F>(2)) + &p_fp;
    let recon = &m_fp * FpVar::constant(fp_from_i64::<F>(PI_F)) + &r_v;
    theta.enforce_equal(&recon)?;

    let u = &r_v + FpVar::constant(fp_from_i64::<F>(HALFPI_F));
    let u_val = r + HALFPI_F;
    enforce_bits(cs.clone(), &u, u_val, U_BITS)?;
    let hi = FpVar::constant(fp_from_i64::<F>(PI_F - 1)) - &u;
    enforce_bits(cs.clone(), &hi, PI_F - 1 - u_val, U_BITS)?;
    let m2_shift = &m2_v + FpVar::constant(fp_from_i64::<F>(M2_OFFSET));
    enforce_bits(cs.clone(), &m2_shift, m2 + M2_OFFSET, M2_BITS)?;

    let cos_r = cos_var(cs.clone(), &r_v)?;
    let sin_r = sin_var(cs.clone(), &r_v)?;
    let cos_t = FpVar::conditionally_select(&p_b, &cos_r.negate()?, &cos_r)?;
    let sin_t = FpVar::conditionally_select(&p_b, &sin_r.negate()?, &sin_r)?;
    Ok((cos_t, sin_t))
}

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
pub fn cos_ref(xf: i64) -> i64 {
    horner_ref(&COS_C, mr(xf, xf))
}
pub fn sin_ref(xf: i64) -> i64 {
    mr(horner_ref(&SIN_C, mr(xf, xf)), xf)
}
pub fn a_ref(xf: i64) -> i64 {
    horner_ref(&A_C, mr(xf, xf))
}
pub fn b_ref(xf: i64) -> i64 {
    mr(horner_ref(&B_C, mr(xf, xf)), xf)
}
pub fn cos_sin_reduced_ref(th: i64) -> (i64, i64) {
    let m = (th + HALFPI_F).div_euclid(PI_F);
    let r = th - m * PI_F;
    let sign = if m.rem_euclid(2) == 1 { -1 } else { 1 };
    (sign * cos_ref(r), sign * sin_ref(r))
}

const PHI_BITS: usize = 18;

use ark_crypto_primitives::sponge::poseidon::{find_poseidon_ark_and_mds, PoseidonConfig};

pub fn poseidon_config<F: PrimeField>() -> PoseidonConfig<F> {
    let (ark, mds) = find_poseidon_ark_and_mds::<F>(F::MODULUS_BIT_SIZE as u64, 2, 8, 57, 0);
    PoseidonConfig::new(8, 57, 5, mds, ark, 2, 1)
}

pub fn mulr<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    a: i64,
    b: i64,
    claimed_o: i64,
) -> Result<(), SynthesisError> {
    let av = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(a)))?;
    let bv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<F>(b)))?;
    let o = mulr_var(cs.clone(), &av, &bv)?;
    let claimed = FpVar::new_input(cs.clone(), || Ok(fp_from_i64::<F>(claimed_o)))?;
    o.enforce_equal(&claimed)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_pallas::Fr;
    use ark_relations::r1cs::ConstraintSystem;
    use std::f64::consts::PI;
    const E_COS: i64 = 8;
    const E_SIN: i64 = 12;
    const E_A: i64 = 4;
    const E_B: i64 = 4;

    #[test]
    fn mulr_ok() {
        let cs = ConstraintSystem::<Fr>::new_ref();
        mulr(cs.clone(), 98304, 131072, 196608).unwrap();
        assert!(cs.is_satisfied().unwrap());
    }
    #[test]
    fn mulr_bad() {
        let cs = ConstraintSystem::<Fr>::new_ref();
        mulr(cs.clone(), 98304, 131072, 196609).unwrap();
        assert!(!cs.is_satisfied().unwrap());
    }
    #[test]
    fn mulr_neg() {
        let cs = ConstraintSystem::<Fr>::new_ref();
        mulr(cs.clone(), -65536, 131072, -131072).unwrap();
        assert!(cs.is_satisfied().unwrap());
    }

    fn check<FN, RF>(name: &str, lo: f64, hi: f64, gadget: FN, refn: RF, truef: impl Fn(f64) -> f64, tol: f64)
    where
        FN: Fn(ConstraintSystemRef<Fr>, &FpVar<Fr>) -> Result<FpVar<Fr>, SynthesisError>,
        RF: Fn(i64) -> i64,
    {
        let mut maxerr = 0f64;
        for k in -40..=40 {
            let x = lo + (hi - lo) * (k as f64 + 40.0) / 80.0;
            let xf = (x * SCALE as f64).round() as i64;
            let cs = ConstraintSystem::<Fr>::new_ref();
            let xv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<Fr>(xf))).unwrap();
            let yv = gadget(cs.clone(), &xv).unwrap();
            assert!(cs.is_satisfied().unwrap(), "{} unsatisfied", name);
            let got = fp_to_i64(yv.value().unwrap());
            assert_eq!(got, refn(xf), "{} gadget≠ref at x={}", name, x);
            maxerr = maxerr.max((got as f64 / SCALE as f64 - truef(x)).abs());
        }
        println!("[E4] minimax {} max err vs true = {:.2e}", name, maxerr);
        assert!(maxerr < tol, "{} err {} >= {}", name, maxerr, tol);
    }

    #[test]
    fn minimax_cos() {
        check("cos", -PI / 2.0, PI / 2.0, cos_var, cos_ref, |x| x.cos(), E_COS as f64 / SCALE as f64);
    }
    #[test]
    fn minimax_sin() {
        check("sin", -PI / 2.0, PI / 2.0, sin_var, sin_ref, |x| x.sin(), E_SIN as f64 / SCALE as f64);
    }
    #[test]
    fn minimax_a() {
        check("A", -0.5, 0.5, a_var, a_ref, |x| if x == 0.0 { 1.0 } else { x.sin() / x }, E_A as f64 / SCALE as f64);
    }
    #[test]
    fn minimax_b() {
        check("B", -0.5, 0.5, b_var, b_ref, |x| if x == 0.0 { 0.0 } else { (1.0 - x.cos()) / x }, E_B as f64 / SCALE as f64);
    }

    fn ab_sat(phi_f: i64, outer_override: Option<bool>) -> bool {
        let cs = ConstraintSystem::<Fr>::new_ref();
        let pv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<Fr>(phi_f))).unwrap();
        let _ = ab_var_sel(cs.clone(), &pv, outer_override).unwrap();
        cs.is_satisfied().unwrap()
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

    #[test]
    fn reduction_full_range() {
        let mut maxerr = 0f64;
        for k in -60..=60 {
            let th = k as f64 * (3.0 * PI / 60.0);
            let thf = (th * SCALE as f64).round() as i64;
            let cs = ConstraintSystem::<Fr>::new_ref();
            let thv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<Fr>(thf))).unwrap();
            let (cv, sv) = cos_sin_reduced(cs.clone(), &thv).unwrap();
            assert!(cs.is_satisfied().unwrap(), "unsat at θ={}", th);
            let (cg, sg) = (fp_to_i64(cv.value().unwrap()), fp_to_i64(sv.value().unwrap()));
            let (cr, sr) = cos_sin_reduced_ref(thf);
            assert_eq!((cg, sg), (cr, sr), "gadget≠ref at θ={}", th);
            maxerr = maxerr.max((cg as f64 / SCALE as f64 - th.cos()).abs());
            maxerr = maxerr.max((sg as f64 / SCALE as f64 - th.sin()).abs());
        }
        println!("[E4] reduced cos/sin (full range) max err = {:.2e}", maxerr);
        assert!(maxerr < 2e-4);
    }

    #[test]
    fn reduction_bad_r_out_of_range() {
        let cs = ConstraintSystem::<Fr>::new_ref();
        let thv = FpVar::new_witness(cs.clone(), || Ok(fp_from_i64::<Fr>(131072))).unwrap();
        let _ = cos_sin_reduced(cs.clone(), &thv).unwrap();
        assert!(cs.is_satisfied().unwrap());
    }

}
