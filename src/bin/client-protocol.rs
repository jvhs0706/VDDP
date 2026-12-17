//! Client protocol (Pi_Cli) for the histogram setting.
//!
//! Each client holds one data point as a one-hot vector x in {0,1}^d. The client:
//!   1. additively secret-shares x and a blinding factor rho among `n_ser` servers and
//!      publishes one Pedersen commitment per share, <c>_i = Com(<x>_i; <rho>_i);
//!   2. proves with LegoGroth16 that the committed witness is one-hot, and with CP_link that
//!      it is the vector committed in c = sum_i <c>_i = Com(x; rho).
//! Each server checks that the share it received opens its commitment <c>_i. The verifier
//! recomputes c from the published share commitments and accepts iff the proof verifies
//! against it. The verifier never sees x, the shares, or rho.

use ark_bls12_381::{Bls12_381, Fr, G1Affine, G1Projective};
use ark_ec::CurveGroup;
use ark_ff::{One, Zero};
use ark_r1cs_std::{alloc::AllocVar, eq::EqGadget, fields::fp::FpVar};
use ark_relations::r1cs::{
    ConstraintSynthesizer, ConstraintSystem, ConstraintSystemRef, SynthesisError,
};
use ark_serialize::CanonicalSerialize;
use ark_std::UniformRand;
use clap::Parser;
use legogroth16::{
    generate_random_parameters_incl_cp_link, ProofWithLink, ProvingKeyWithLink,
};
use rand_chacha::ChaCha20Rng;
use rand_core::{OsRng, RngCore, SeedableRng};
use rayon::prelude::*;
use std::time::Instant;
use vddp::{
    create_random_proof_with_prepared, link_generators, pedersen_bases, pedersen_commit,
    prepare_prover, prepare_verifier, verify_with_prepared, PreparedProver, PreparedVerifier,
};

#[derive(Parser, Debug)]
#[command(
    author,
    version,
    about = "Secret-share and commit a private one-hot vector, and prove it is one-hot"
)]
struct Args {
    /// Dimension of the private one-hot vector.
    #[arg(long)]
    d: usize,

    /// Number of servers the client secret-shares with.
    #[arg(long, default_value_t = 2)]
    n_ser: usize,

    /// Print machine-readable benchmark key/value lines.
    #[arg(long, default_value_t = false)]
    benchmark_output: bool,
}

#[derive(Clone, Debug)]
struct OneHotCircuit {
    vector: Vec<Fr>,
}

impl ConstraintSynthesizer<Fr> for OneHotCircuit {
    fn generate_constraints(self, cs: ConstraintSystemRef<Fr>) -> Result<(), SynthesisError> {
        // LegoGroth16 commits to the first `d` witnesses allocated, so all vector entries must be
        // allocated before any constraint: multiplying FpVars allocates intermediate witnesses.
        let value_vars: Vec<FpVar<Fr>> = self
            .vector
            .iter()
            .map(|&value| FpVar::<Fr>::new_witness(cs.clone(), || Ok(value)))
            .collect::<Result<_, _>>()?;

        let mut sum = FpVar::<Fr>::Constant(Fr::zero());
        for value_var in value_vars {
            (value_var.clone() * (value_var.clone() - Fr::one()))
                .enforce_equal(&FpVar::<Fr>::Constant(Fr::zero()))?;
            sum += value_var;
        }

        sum.enforce_equal(&FpVar::<Fr>::Constant(Fr::one()))
    }
}

/// Additive shares of `x` and `rho` for `n_ser` servers, with each server's commitment.
///
/// Share compression: servers `0..n_ser-1` receive only a 32-byte seed, from which they expand
/// their share and blinding share with a PRG (ChaCha20); only the last server receives an explicit
/// share `x - sum_i PRG(s_i)`. Any proper subset of shares remains (pseudo)uniformly random, so
/// the secret-sharing guarantee holds computationally under PRG security, consistent with the
/// computational (IND-CDP) privacy notion of VDDP. Each server still checks its expanded share
/// against its published commitment.
struct SharedSubmission {
    seeds: Vec<[u8; 32]>,
    last_share: Vec<Fr>,
    last_blind: Fr,
    commitments: Vec<G1Affine>,
}

impl SharedSubmission {
    /// The share and blinding share held by server `i` (servers with seeds expand them).
    fn server_share(&self, i: usize) -> (Vec<Fr>, Fr) {
        if i < self.seeds.len() {
            expand_seed(&self.seeds[i], self.last_share.len())
        } else {
            (self.last_share.clone(), self.last_blind)
        }
    }

    /// Bytes the client sends to server `i`.
    fn message_to_server(&self, i: usize) -> Result<Vec<u8>, ark_serialize::SerializationError> {
        if i < self.seeds.len() {
            Ok(self.seeds[i].to_vec())
        } else {
            let mut bytes = Vec::new();
            self.last_share.serialize_compressed(&mut bytes)?;
            self.last_blind.serialize_compressed(&mut bytes)?;
            Ok(bytes)
        }
    }
}

/// Expands a server seed into a pseudorandom share vector and blinding share.
fn expand_seed(seed: &[u8; 32], d: usize) -> (Vec<Fr>, Fr) {
    let mut prg = ChaCha20Rng::from_seed(*seed);
    let share = (0..d).map(|_| Fr::rand(&mut prg)).collect();
    let blind = Fr::rand(&mut prg);
    (share, blind)
}

fn sample_index(d: usize, rng: &mut OsRng) -> usize {
    let bound = d as u64;
    let acceptance_zone = u64::MAX - (u64::MAX % bound);

    loop {
        let candidate = rng.next_u64();
        if candidate < acceptance_zone {
            return (candidate % bound) as usize;
        }
    }
}

/// Splits `x` and `rho` into `n_ser` additive shares and commits to each share.
fn share_and_commit(x: &[Fr], rho: Fr, n_ser: usize, bases: &[G1Affine]) -> SharedSubmission {
    let mut rng = OsRng;
    let d = x.len();
    let seeds: Vec<[u8; 32]> = (0..n_ser - 1)
        .map(|_| {
            let mut seed = [0u8; 32];
            rng.fill_bytes(&mut seed);
            seed
        })
        .collect();

    let expanded: Vec<(Vec<Fr>, Fr, G1Affine)> = seeds
        .par_iter()
        .map(|seed| {
            let (share, blind) = expand_seed(seed, d);
            let commitment = pedersen_commit(bases, &share, blind).into_affine();
            (share, blind, commitment)
        })
        .collect();

    let mut last_share = x.to_vec();
    let mut last_blind = rho;
    let mut commitments = Vec::with_capacity(n_ser);
    for (share, blind, commitment) in expanded {
        for (acc, value) in last_share.iter_mut().zip(&share) {
            *acc -= value;
        }
        last_blind -= blind;
        commitments.push(commitment);
    }
    commitments.push(pedersen_commit(bases, &last_share, last_blind).into_affine());

    SharedSubmission {
        seeds,
        last_share,
        last_blind,
        commitments,
    }
}

/// Server-side check that a received share opens the published share commitment.
fn server_accepts_share(
    bases: &[G1Affine],
    share: &[Fr],
    blind: Fr,
    commitment: &G1Affine,
) -> bool {
    pedersen_commit(bases, share, blind).into_affine() == *commitment
}

/// Client proof. Using `rho` as the CP_link blinding makes link_d = Com(x; rho) = sum_i <c>_i,
/// which the verifier recomputes from the published share commitments.
fn prove_client(
    x: Vec<Fr>,
    rho: Fr,
    pk: &ProvingKeyWithLink<Bls12_381>,
    prep: &PreparedProver,
) -> Result<ProofWithLink<Bls12_381>, String> {
    let mut rng = OsRng;
    let v = Fr::rand(&mut rng);
    create_random_proof_with_prepared(OneHotCircuit { vector: x }, v, rho, pk, prep, &mut rng)
}

/// Verifier-side check: combine the share commitments into c and verify the proof against it.
fn verify_client(
    pvk: &PreparedVerifier,
    share_commitments: &[G1Affine],
    proof: &ProofWithLink<Bls12_381>,
) -> bool {
    let combined = share_commitments
        .iter()
        .fold(G1Projective::zero(), |acc, c| acc + c);
    if combined.into_affine() != proof.link_d {
        return false;
    }
    verify_with_prepared(pvk, proof, &[])
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    if args.d == 0 {
        return Err("d must be at least 1".into());
    }
    if args.n_ser == 0 {
        return Err("n-ser must be at least 1".into());
    }

    let mut rng = OsRng;
    let bases = pedersen_bases(args.d);
    let selected_index = sample_index(args.d, &mut rng);
    let mut vector = vec![Fr::zero(); args.d];
    vector[selected_index] = Fr::one();

    // Client: secret-share and commit.
    let share_start = Instant::now();
    let rho = Fr::rand(&mut rng);
    let submission = share_and_commit(&vector, rho, args.n_ser, &bases);
    let share_time = share_start.elapsed();

    let circuit = OneHotCircuit {
        vector: vector.clone(),
    };
    let cs = ConstraintSystem::<Fr>::new_ref();
    circuit.clone().generate_constraints(cs.clone())?;
    let constraints_count = cs.num_constraints();

    let setup_start = Instant::now();
    let pk = generate_random_parameters_incl_cp_link::<Bls12_381, _, _>(
        circuit.clone(),
        link_generators(&bases),
        args.d as u32,
        &mut rng,
    )
    .map_err(|e| format!("setup failed: {e:?}"))?;
    let prep = prepare_prover(circuit, &pk)?;
    let pvk = prepare_verifier(&pk.vk);
    let setup_time = setup_start.elapsed();

    // Client: prove.
    let proving_start = Instant::now();
    let proof = prove_client(vector, rho, &pk, &prep)?;
    let proving_time = proving_start.elapsed();

    let mut proof_bytes = Vec::new();
    proof.serialize_compressed(&mut proof_bytes)?;

    // Sent to the verifier: the share commitments (plus the proof).
    let mut output_bytes = Vec::new();
    submission.commitments.serialize_compressed(&mut output_bytes)?;

    // Sent to the servers: a seed to each of the first n_ser - 1 servers, an explicit share to
    // the last one.
    let mut server_messages_size = 0usize;
    for i in 0..args.n_ser {
        server_messages_size += submission.message_to_server(i)?.len();
    }
    let upload_size = output_bytes.len() + proof_bytes.len() + server_messages_size;

    // Servers: recover (expand) their shares and check them against the published commitments.
    // They run in parallel; report the slowest.
    let mut server_check_ms = 0.0f64;
    let mut shares_ok = true;
    for i in 0..args.n_ser {
        let start = Instant::now();
        let (share, blind) = submission.server_share(i);
        shares_ok &= server_accepts_share(&bases, &share, blind, &submission.commitments[i]);
        server_check_ms = server_check_ms.max(start.elapsed().as_secs_f64() * 1000.0);
    }

    // Verifier.
    let verifying_start = Instant::now();
    let verified = verify_client(&pvk, &submission.commitments, &proof);
    let verifying_time = verifying_start.elapsed();

    if !(verified && shares_ok) {
        return Err(format!("verification failed: proof={verified}, shares={shares_ok}").into());
    }

    if args.benchmark_output {
        println!("dimension={}", args.d);
        println!("n-ser={}", args.n_ser);
        println!("constraints-count={constraints_count}");
        println!("setup-time-ms={:.6}", setup_time.as_secs_f64() * 1000.0);
        println!("share-commit-time-ms={:.6}", share_time.as_secs_f64() * 1000.0);
        println!("proving-time-ms={:.6}", proving_time.as_secs_f64() * 1000.0);
        println!("server-share-check-time-ms={:.6}", server_check_ms);
        println!("output-size-bytes={}", output_bytes.len());
        println!("output-size-kb={:.6}", output_bytes.len() as f64 / 1024.0);
        println!("server-messages-size-bytes={}", server_messages_size);
        println!("server-messages-size-kb={:.6}", server_messages_size as f64 / 1024.0);
        println!("proof-size-bytes={}", proof_bytes.len());
        println!("proof-size-kb={:.6}", proof_bytes.len() as f64 / 1024.0);
        println!("upload-size-bytes={}", upload_size);
        println!("upload-size-kb={:.6}", upload_size as f64 / 1024.0);
        println!(
            "verifying-time-ms={:.6}",
            verifying_time.as_secs_f64() * 1000.0
        );
    } else {
        println!("Dimension: {}", args.d);
        println!("Servers: {}", args.n_ser);
        println!("Constraint count: {constraints_count}");
        println!("Setup time: {setup_time:?}");
        println!("Share + commit time: {share_time:?}");
        println!("Proving time: {proving_time:?}");
        println!("Server share check time (max): {server_check_ms:.3} ms");
        println!("Commitments to verifier: {} bytes", output_bytes.len());
        println!("Messages to all servers: {} bytes", server_messages_size);
        println!("Proof size: {} bytes", proof_bytes.len());
        println!("Total upload: {} bytes", upload_size);
        println!("Verifying time: {verifying_time:?}");
        println!("Verification result: {verified}");
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn circuit_is_satisfied(vector: Vec<Fr>) -> bool {
        let cs = ConstraintSystem::<Fr>::new_ref();
        OneHotCircuit { vector }
            .generate_constraints(cs.clone())
            .unwrap();
        cs.is_satisfied().unwrap()
    }

    #[test]
    fn accepts_one_hot_vector() {
        assert!(circuit_is_satisfied(vec![
            Fr::zero(),
            Fr::one(),
            Fr::zero(),
        ]));
    }

    #[test]
    fn rejects_zero_hot_vector() {
        assert!(!circuit_is_satisfied(vec![Fr::zero(); 3]));
    }

    #[test]
    fn rejects_two_hot_vector() {
        assert!(!circuit_is_satisfied(vec![
            Fr::one(),
            Fr::one(),
            Fr::zero(),
        ]));
    }

    #[test]
    fn shares_reconstruct_and_commitments_combine() {
        let bases = pedersen_bases(4);
        let x = vec![Fr::zero(), Fr::zero(), Fr::one(), Fr::zero()];
        let rho = Fr::rand(&mut OsRng);
        let sub = share_and_commit(&x, rho, 3, &bases);
        assert_eq!(sub.seeds.len(), 2);
        let mut sum = vec![Fr::zero(); 4];
        let mut blind_sum = Fr::zero();
        for i in 0..3 {
            let (share, blind) = sub.server_share(i);
            assert!(server_accepts_share(&bases, &share, blind, &sub.commitments[i]));
            for (acc, v) in sum.iter_mut().zip(&share) {
                *acc += v;
            }
            blind_sum += blind;
        }
        assert_eq!(sum, x);
        assert_eq!(blind_sum, rho);
        // Seeded servers receive 32 bytes; only the last server receives a full share.
        assert_eq!(sub.message_to_server(0).unwrap().len(), 32);
        assert!(sub.message_to_server(2).unwrap().len() > 32 * 4);
        let combined = sub
            .commitments
            .iter()
            .fold(G1Projective::zero(), |acc, c| acc + c);
        assert_eq!(combined, pedersen_commit(&bases, &x, rho));
    }

    #[test]
    fn honest_client_accepted_and_tampering_rejected() {
        let d = 4;
        let bases = pedersen_bases(d);
        let x = vec![Fr::zero(), Fr::one(), Fr::zero(), Fr::zero()];
        let rho = Fr::rand(&mut OsRng);
        let sub = share_and_commit(&x, rho, 2, &bases);
        let pk = generate_random_parameters_incl_cp_link::<Bls12_381, _, _>(
            OneHotCircuit { vector: x.clone() },
            link_generators(&bases),
            d as u32,
            &mut OsRng,
        )
        .unwrap();
        let prep = prepare_prover(OneHotCircuit { vector: x.clone() }, &pk).unwrap();
        let pvk = prepare_verifier(&pk.vk);
        let proof = prove_client(x.clone(), rho, &pk, &prep).unwrap();
        assert!(verify_client(&pvk, &sub.commitments, &proof));

        // Bit-for-bit check against legogroth16::create_proof_incl_cp_link.
        let (r, s, v) = (Fr::rand(&mut OsRng), Fr::rand(&mut OsRng), Fr::rand(&mut OsRng));
        let expected = legogroth16::create_proof_incl_cp_link(
            OneHotCircuit { vector: x.clone() },
            &pk,
            r,
            s,
            v,
            rho,
        )
        .unwrap();
        let actual = vddp::create_proof_with_prepared(
            OneHotCircuit { vector: x.clone() },
            r,
            s,
            v,
            rho,
            &pk,
            &prep,
        )
        .unwrap();
        assert_eq!(actual, expected);

        // A share commitment that does not match the proved vector is rejected: here the
        // second server's share is shifted, i.e. the shares no longer add up to x.
        let mut bad_commitments = sub.commitments.clone();
        bad_commitments[1] = (bad_commitments[1] + bases[0]).into_affine();
        assert!(!verify_client(&pvk, &bad_commitments, &proof));

        // A server rejects a share that does not open its commitment.
        let (mut bad_share, blind) = sub.server_share(0);
        bad_share[0] += Fr::one();
        assert!(!server_accepts_share(&bases, &bad_share, blind, &sub.commitments[0]));

        // A proof generated for a different blinding (i.e. a different commitment) is rejected.
        let other = prove_client(x, rho + Fr::one(), &pk, &prep).unwrap();
        assert!(!verify_client(&pvk, &sub.commitments, &other));
    }
}
