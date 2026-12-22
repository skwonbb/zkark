#![allow(non_snake_case)]
use nova_snark::{
    errors::NovaError,
    frontend::{
        num::AllocatedNum,
        r1cs::{NovaShape, NovaWitness},
        shape_cs::ShapeCS,
        solver::SatisfyingAssignment,
        Circuit, ConstraintSystem, SynthesisError,
    },
    nova::nifs::NIFSRelaxed,
    r1cs::{R1CSShape, RelaxedR1CSInstance, RelaxedR1CSWitness},
    traits::{
        circuit::StepCircuit,
        commitment::CommitmentEngineTrait,
        snark::{DigestHelperTrait, RelaxedR1CSSNARKTrait},
        Engine, ROConstants,
    },
};
use serde::{Deserialize, Serialize};
use std::marker::PhantomData;

type Ck<E> = <<E as Engine>::CE as CommitmentEngineTrait<E>>::CommitmentKey;
type Dk<E> = <<E as Engine>::CE as CommitmentEngineTrait<E>>::DerandKey;
type Cm<E> = <<E as Engine>::CE as CommitmentEngineTrait<E>>::Commitment;

struct Wrap<'a, F: ff::PrimeField, C: StepCircuit<F>> {
    z: Option<Vec<F>>,
    sc: &'a C,
}
impl<F: ff::PrimeField, C: StepCircuit<F>> Circuit<F> for Wrap<'_, F, C> {
    fn synthesize<CS: ConstraintSystem<F>>(self, cs: &mut CS) -> Result<(), SynthesisError> {
        let ar = self.sc.arity();
        let zero = vec![F::ZERO; ar];
        let zi = (0..ar)
            .map(|i| AllocatedNum::alloc(cs.namespace(|| format!("zi_{i}")), || Ok(self.z.as_ref().unwrap_or(&zero)[i])))
            .collect::<Result<Vec<_>, _>>()?;
        let zo = self.sc.synthesize(&mut cs.namespace(|| "F"), &zi)?;
        for (j, v) in zi.iter().enumerate() {
            v.inputize(cs.namespace(|| format!("input {j}")))?;
        }
        for (j, v) in zo.iter().enumerate() {
            v.inputize(cs.namespace(|| format!("output {j}")))?;
        }
        Ok(())
    }
}

#[derive(Serialize, Deserialize)]
#[serde(bound = "")]
pub struct ProverKey<E: Engine, S: RelaxedR1CSSNARKTrait<E>> {
    pub shape: R1CSShape<E>,
    ck: Ck<E>,
    pk: S::ProverKey,
    digest: E::Scalar,
}

#[derive(Serialize, Deserialize)]
#[serde(bound = "")]
pub struct VerifierKey<E: Engine, S: RelaxedR1CSSNARKTrait<E>> {
    dk: Dk<E>,
    vk: S::VerifierKey,
    digest: E::Scalar,
}

#[derive(Serialize, Deserialize)]
#[serde(bound = "")]
pub struct ZkDirectSNARK<E: Engine, S: RelaxedR1CSSNARKTrait<E>, C> {
    comm_W: Cm<E>,
    U_rand: RelaxedR1CSInstance<E>,
    nifs: NIFSRelaxed<E>,
    blind_W: E::Scalar,
    blind_E: E::Scalar,
    snark: S,
    #[serde(skip)]
    _p: PhantomData<C>,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct ProveTimes {
    pub witness_ms: f64,
    pub zk_ms: f64,
    pub spartan_ms: f64,
}

impl<E: Engine, S: RelaxedR1CSSNARKTrait<E>, C: StepCircuit<E::Scalar>> ZkDirectSNARK<E, S, C> {
    pub fn setup(sc: &C) -> Result<(ProverKey<E, S>, VerifierKey<E, S>), NovaError> {
        let mut cs: ShapeCS<E> = ShapeCS::new();
        let _ = Wrap::<E::Scalar, C> { z: None, sc }.synthesize(&mut cs);
        let shape = cs.r1cs_shape()?;
        let ck = R1CSShape::commitment_key(&[&shape], &[&*S::ck_floor()])?;
        let (pk, vk) = S::setup(&ck, &shape)?;
        let digest = vk.digest();
        let dk = E::CE::derand_key(&ck);
        Ok((ProverKey { shape, ck, pk, digest }, VerifierKey { dk, vk, digest }))
    }

    pub fn prove(pk: &ProverKey<E, S>, sc: &C, z0: &[E::Scalar]) -> Result<(Self, ProveTimes), NovaError> {
        let mut tm = ProveTimes::default();
        let t = std::time::Instant::now();
        let mut cs = SatisfyingAssignment::<E>::new();
        let _ = Wrap::<E::Scalar, C> { z: Some(z0.to_vec()), sc }.synthesize(&mut cs);
        let (u, w) = cs.r1cs_instance_and_witness(&pk.shape, &pk.ck).map_err(|_| NovaError::UnSat {
            reason: "Unable to generate a satisfying witness".to_string(),
        })?;
        let U = RelaxedR1CSInstance::from_r1cs_instance_unchecked(u.comm_W(), u.X());
        let W = RelaxedR1CSWitness::from_r1cs_witness(&pk.shape, &w);
        tm.witness_ms = t.elapsed().as_secs_f64() * 1e3;

        let t = std::time::Instant::now();
        let (U_rand, W_rand) = pk.shape.sample_random_instance_witness(&pk.ck)?;
        let ro = ROConstants::<E>::default();
        let (nifs, (Uf, Wf)) = NIFSRelaxed::prove(&pk.ck, &ro, &pk.digest, &pk.shape, &U, &W, &U_rand, &W_rand)?;
        let (dWf, blind_W, blind_E) = Wf.derandomize();
        let dUf = Uf.derandomize(&E::CE::derand_key(&pk.ck), &blind_W, &blind_E);
        tm.zk_ms = t.elapsed().as_secs_f64() * 1e3;

        let t = std::time::Instant::now();
        let snark = S::prove(&pk.ck, &pk.pk, &pk.shape, &dUf, &dWf)?;
        tm.spartan_ms = t.elapsed().as_secs_f64() * 1e3;
        Ok((Self { comm_W: *u.comm_W(), U_rand, nifs, blind_W, blind_E, snark, _p: PhantomData }, tm))
    }

    pub fn verify(&self, vk: &VerifierKey<E, S>, io: &[E::Scalar]) -> Result<(), NovaError> {
        if self.U_rand.X().len() != io.len() {
            return Err(NovaError::ProofVerifyError { reason: "io length".to_string() });
        }
        let U = RelaxedR1CSInstance::from_r1cs_instance_unchecked(&self.comm_W, io);
        let ro = ROConstants::<E>::default();
        let Uf = self.nifs.verify(&ro, &vk.digest, &U, &self.U_rand)?;
        let dUf = Uf.derandomize(&vk.dk, &self.blind_W, &self.blind_E);
        self.snark.verify(&vk.vk, &dUf)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ff::Field;
    use crate::fp;
    use crate::session::{build_steps, recorder_commit, synthetic_session, q, SessionChain};
    use nova_snark::{
        provider::{ipa_pc, PallasEngine},
        spartan::{direct::DirectSNARK, snark::RelaxedR1CSSNARK},
    };
    type E = PallasEngine;
    type S = RelaxedR1CSSNARK<E, ipa_pc::EvaluationEngine<E>>;
    type F = <E as Engine>::Scalar;
    type Z = ZkDirectSNARK<E, S, SessionChain>;

    fn setup_chain() -> (SessionChain, Vec<F>, Vec<F>) {
        let (prm, s0, rest, arcs, hyps) = synthetic_session(4, 11, &[0.05, -0.2, 0.0]);
        let (h0, c) = recorder_commit::<F>(99, s0, &rest);
        let steps = build_steps(&prm, 99, s0, &rest, &arcs, &hyps);
        let z0 = vec![fp::<F>(s0.1), fp::<F>(s0.2), fp::<F>(s0.0), h0, F::ZERO];
        let l = *rest.last().unwrap();
        let zf = vec![fp::<F>(l.1), fp::<F>(l.2), fp::<F>(l.0), c, fp::<F>(rest.len() as i64)];
        (SessionChain { steps }, z0, zf)
    }

    #[test]
    fn zk_direct_honest_accepted_and_io_bound() {
        let (ch, z0, zf) = setup_chain();
        let (pk, vk) = Z::setup(&ch).unwrap();
        let (pf, _) = Z::prove(&pk, &ch, &z0).unwrap();
        let io = [z0.clone(), zf.clone()].concat();
        pf.verify(&vk, &io).expect("honest ZK proof rejected");
        let mut bad = io.clone();
        bad[5 + 3] += F::ONE;
        assert!(pf.verify(&vk, &bad).is_err(), "tampered commitment accepted");
        let mut bad = io.clone();
        bad[5 + 4] += F::ONE;
        assert!(pf.verify(&vk, &bad).is_err(), "tampered sample count accepted");
        let b = bincode::serialize(&pf).unwrap();
        let pf2: Z = bincode::deserialize(&b).unwrap();
        pf2.verify(&vk, &io).unwrap();
    }

    #[test]
    fn zk_direct_unsat_witness_rejected() {
        let (mut ch, z0, zf) = setup_chain();
        let (pk, vk) = Z::setup(&ch).unwrap();
        ch.steps[0].w.samples[2].1 += q(0.5);
        let io = [z0.clone(), zf].concat();
        match Z::prove(&pk, &ch, &z0) {
            Err(_) => {}
            Ok((pf, _)) => assert!(pf.verify(&vk, &io).is_err(), "unsatisfied witness accepted"),
        }
    }

    #[test]
    fn zk_direct_transcript_is_rerandomized() {
        let (ch, z0, zf) = setup_chain();
        let (pk, vk) = Z::setup(&ch).unwrap();
        let io = [z0.clone(), zf.clone()].concat();
        let (a, _) = Z::prove(&pk, &ch, &z0).unwrap();
        let (b, _) = Z::prove(&pk, &ch, &z0).unwrap();
        a.verify(&vk, &io).unwrap();
        b.verify(&vk, &io).unwrap();
        assert_ne!(a.blind_W, b.blind_W);
        assert_ne!(a.U_rand.u(), b.U_rand.u());
        let (dpk, dvk) = DirectSNARK::<E, S, SessionChain>::setup(ch.clone()).unwrap();
        let d = DirectSNARK::<E, S, SessionChain>::prove(&dpk, ch, &z0).unwrap();
        d.verify(&dvk, &io).unwrap();
    }
}
