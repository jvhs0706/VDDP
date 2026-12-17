use ark_bls12_381::{Bls12_381, Fr, G1Affine, G1Projective};
use ark_ec::{AffineRepr, CurveGroup};
use ark_ff::{Field, PrimeField, Zero};
use legogroth16::{
    generate_random_parameters_incl_cp_link, ProofWithLink, ProvingKeyWithLink,
};
use vddp::{
    create_random_proof_with_prepared, link_generators, pedersen_bases, pedersen_commit,
    prepare_prover, prepare_verifier, verify_with_prepared, PreparedProver, PreparedVerifier,
};
use ark_r1cs_std::{
    alloc::AllocVar,
    eq::EqGadget,
    fields::{fp::FpVar, FieldVar},
};
use ark_relations::r1cs::{ConstraintSynthesizer, ConstraintSystem, ConstraintSystemRef, SynthesisError};
use ark_serialize::CanonicalSerialize;
use ark_std::{test_rng, One, UniformRand};
use ark_crypto_primitives::sponge::poseidon::{PoseidonConfig, PoseidonSponge};
use ark_crypto_primitives::sponge::poseidon::constraints::PoseidonSpongeVar;
use ark_crypto_primitives::sponge::{CryptographicSponge, FieldBasedCryptographicSponge};
use ark_crypto_primitives::sponge::constraints::CryptographicSpongeVar;
use clap::Parser;
use rand_core::OsRng;
use serde::Deserialize;
use std::{fmt::Write as _, fs, time::Instant};

#[derive(Parser, Debug)]
#[command(author, version, about)]
struct Args {
    /// Path to TOML parameters for the complex circuit.
    #[arg(long, default_value = "params/example_params.toml")]
    params: String,

    /// Print machine-readable benchmark key/value lines.
    #[arg(long, default_value_t = false)]
    benchmark_output: bool,
}

#[derive(Clone, Deserialize, Debug)]
struct Params {
    d: usize,
    #[serde(default, alias = "N")]
    n: usize,
    #[serde(default)]
    sensitivity: usize,
    nu_i: Vec<usize>,
    tau_i: Vec<u64>,
}

#[derive(Clone, Debug)]
struct ComplexCircuit<F: PrimeField> {
    secret: Option<F>,
    phi: Option<F>,
    rho: Option<F>,
    psi: Option<F>,
    poseidon_config: PoseidonConfig<F>,
    params: Params,
    plus_bits: Vec<Vec<Vec<u8>>>,
    minus_bits: Vec<Vec<Vec<u8>>>,
    /// Square-root witnesses of the Legendre PRF relation, in PRF stream order (precomputed in
    /// parallel, so circuit synthesis does no field square roots).
    sqrt_witnesses: Vec<F>,
    /// Noise vector r (one entry per dimension). These are the first `d` witnesses allocated
    /// by the circuit, so LegoGroth16 commits to exactly this vector (`proof.d`) and CP_link
    /// re-commits to it under the shared Pedersen bases (`link_d`).
    noise: Vec<F>,
}

/// One client's additive share (vector and blinding factor) sent to this server, together
/// with the public commitment to that share.
struct ClientShare {
    share: Vec<Fr>,
    blind: Fr,
    commitment: G1Affine,
}

fn load_params(path: &str) -> Result<Params, String> {
    let contents = fs::read_to_string(path).map_err(|e| format!("failed to read {path}: {e}"))?;
    toml::from_str(&contents).map_err(|e| format!("failed to parse TOML params: {e}"))
}

fn sample_secret() -> Fr {
    let mut rng = OsRng;
    Fr::rand(&mut rng)
}

/// Simulates the `n` clients that secret-share with this server. Each additive share of a
/// client's histogram (and of its blinding factor) is uniformly distributed over Fr from the
/// server's point of view, so uniform sampling gives the same server workload. Each client
/// commits to its share; the commitments are what the verifier aggregates homomorphically.
fn sample_client_shares(n: usize, bases: &[G1Affine]) -> Vec<ClientShare> {
    let d = bases.len() - 1;
    let mut rng = OsRng;
    (0..n)
        .map(|_| {
            let share: Vec<Fr> = (0..d).map(|_| Fr::rand(&mut rng)).collect();
            let blind = Fr::rand(&mut rng);
            let commitment = pedersen_commit(bases, &share, blind).into_affine();
            ClientShare {
                share,
                blind,
                commitment,
            }
        })
        .collect()
}

/// Native [V < tau] for a little-endian bit vector V of any width (nu may exceed 128).
fn bits_less_than(bits: &[u8], tau: u64) -> bool {
    if bits.iter().skip(64).any(|bit| *bit != 0) {
        return false;
    }
    let low = bits.iter().take(64).enumerate().fold(0u64, |acc, (index, bit)| {
        if *bit == 0 { acc } else { acc | (1u64 << index) }
    });
    low < tau
}

fn u128_to_fr<F: PrimeField>(mut value: u128) -> F {
    let mut result = F::zero();
    let mut power = F::one();
    let two = F::from(2u64);

    while value > 0 {
        if value & 1 == 1 {
            result += power;
        }
        power *= two;
        value >>= 1;
    }

    result
}

/// Quadratic non-residue t of the BLS12-381 scalar field used by the Legendre PRF relation.
const LPRF_NON_RESIDUE: u64 = 7;

/// Largest per-level precision nu. Coin values V < 2^nu are compared on their bits, and the
/// is-zero check on the sum of the high bits needs nu < 254 (the field has 255 bits).
const MAX_NU: usize = 250;

/// Legendre PRF bit of x and the square-root witness for the in-circuit relation
/// sqrt^2 = x (t + (1 - t) b): b = 1 iff x is a square (or zero), witness sqrt(x); otherwise
/// b = 0 and the witness is sqrt(t x). One `sqrt` call decides the bit.
fn legendre_bit_and_witness(x: Fr) -> (u8, Fr) {
    match x.sqrt() {
        Some(root) => (1, root),
        None => (
            0,
            (x * Fr::from(LPRF_NON_RESIDUE))
                .sqrt()
                .expect("t x is a square when x is a non-residue"),
        ),
    }
}

/// Evaluates the Legendre PRF on `seed + 1, ..., seed + bit_count` in parallel, returning the
/// bits and their square-root witnesses (stream order).
fn legendre_prf_stream(seed: Fr, bit_count: usize) -> (Vec<u8>, Vec<Fr>) {
    use rayon::prelude::*;
    (0..bit_count)
        .into_par_iter()
        .map(|index| legendre_bit_and_witness(seed + Fr::from((index as u64) + 1)))
        .unzip()
}

/// Splits the LPRF stream (seeded by sigma + phi) into the plus/minus coin groups of every
/// block and level: `[block][level] -> nu_level bits`, little-endian.
fn expand_bits_from_prf(
    secret: Fr,
    phi: Fr,
    params: &Params,
) -> (Vec<Vec<Vec<u8>>>, Vec<Vec<Vec<u8>>>, Vec<Fr>) {
    let per_block_bits = 2 * params.nu_i.iter().sum::<usize>();
    let seed = secret + phi;
    let (stream, sqrt_witnesses) = legendre_prf_stream(seed, params.d * per_block_bits);
    let mut cursor = 0usize;

    let mut plus_bits = vec![vec![vec![]; params.nu_i.len()]; params.d];
    let mut minus_bits = vec![vec![vec![]; params.nu_i.len()]; params.d];
    for block_index in 0..params.d {
        for (i_index, &width) in params.nu_i.iter().enumerate() {
            plus_bits[block_index][i_index] = stream[cursor..cursor + width].to_vec();
            cursor += width;
            minus_bits[block_index][i_index] = stream[cursor..cursor + width].to_vec();
            cursor += width;
        }
    }
    (plus_bits, minus_bits, sqrt_witnesses)
}

fn create_poseidon_config() -> PoseidonConfig<Fr> {
    // Create deterministic Poseidon parameters for BLS12-381
    // These are the test parameters used in arkworks
    let mut rng = test_rng();
    let mut mds = vec![vec![]; 3];
    for i in 0..3 {
        for _ in 0..3 {
            mds[i].push(Fr::rand(&mut rng));
        }
    }

    let mut ark = vec![vec![]; 8 + 24];
    for i in 0..8 + 24 {
        for _ in 0..3 {
            ark[i].push(Fr::rand(&mut rng));
        }
    }

    PoseidonConfig::<Fr>::new(8, 24, 31, mds, ark, 2, 1)
}

fn compute_poseidon_hash(sigma: Fr, rho: Fr, config: &PoseidonConfig<Fr>) -> Fr {
    let mut sponge = PoseidonSponge::<Fr>::new(config);
    sponge.absorb(&sigma);
    sponge.absorb(&rho);
    sponge.squeeze_native_field_elements(1)[0]
}

/// Noise vector r_j = sum_i 2^i (1[V_{+,i,j} < tau_i] - 1[V_{-,i,j} < tau_i]), as field elements.
fn compute_noise(
    params: &Params,
    plus_bits: &[Vec<Vec<u8>>],
    minus_bits: &[Vec<Vec<u8>>],
) -> Vec<Fr> {
    let mut outputs = Vec::with_capacity(params.d);

    for block_index in 0..params.d {
        let mut r_j = Fr::zero();
        for i_index in 0..params.nu_i.len() {
            let plus_indicator = if bits_less_than(&plus_bits[block_index][i_index], params.tau_i[i_index]) {
                Fr::one()
            } else {
                Fr::zero()
            };
            let minus_indicator = if bits_less_than(&minus_bits[block_index][i_index], params.tau_i[i_index]) {
                Fr::one()
            } else {
                Fr::zero()
            };
            let r_i = plus_indicator - minus_indicator;
            r_j += u128_to_fr::<Fr>(1u128 << i_index) * r_i;
        }
        outputs.push(r_j);
    }

    outputs
}

fn compute_actual_error_stats(
    params: &Params,
    plus_bits: &[Vec<Vec<u8>>],
    minus_bits: &[Vec<Vec<u8>>],
) -> (f64, f64) {
    let mut abs_sum = 0.0f64;
    let mut sq_sum = 0.0f64;

    for block_index in 0..params.d {
        let mut r_j = 0.0f64;
        for i_index in 0..params.nu_i.len() {
            let plus_indicator = if bits_less_than(&plus_bits[block_index][i_index], params.tau_i[i_index]) {
                1.0
            } else {
                0.0
            };
            let minus_indicator = if bits_less_than(&minus_bits[block_index][i_index], params.tau_i[i_index]) {
                1.0
            } else {
                0.0
            };
            r_j += (1u128 << i_index) as f64 * (plus_indicator - minus_indicator);
        }

        abs_sum += r_j.abs();
        sq_sum += r_j * r_j;
    }

    let d = params.d as f64;
    (abs_sum / d, sq_sum / d)
}

/// b (b - 1) = 0, as a single R1CS constraint.
fn enforce_boolean<F: PrimeField>(bit: &FpVar<F>) -> Result<(), SynthesisError> {
    bit.mul_equals(
        &(bit.clone() - FpVar::<F>::Constant(F::one())),
        &FpVar::<F>::Constant(F::zero()),
    )
}

/// Legendre PRF relation for one (boolean-constrained) bit, Eq. (3) of the paper, in two R1CS
/// constraints: with x = seed + (index + 1) and the public non-residue t,
///   p = x * b,      sqrt^2 = t x + (1 - t) p  ( = x (t + (1 - t) b) ).
/// For x != 0 this forces b = 1 iff x is a quadratic residue. x = 0 (where both values of b
/// satisfy it) requires sigma + phi + index + 1 = 0, which happens with probability at most
/// (#bits) / |F| because phi is sampled after sigma is committed; this replaces the extra
/// inverse constraint of the earlier implementation.
fn constrain_legendre_prf_bit<F: PrimeField>(
    cs: ConstraintSystemRef<F>,
    seed_var: &FpVar<F>,
    bit_index: usize,
    bit_var: &FpVar<F>,
    sqrt_value: F,
) -> Result<(), SynthesisError> {
    let offset = F::from((bit_index as u64) + 1);
    let x_var = seed_var.clone() + FpVar::<F>::Constant(offset);
    let t = F::from(LPRF_NON_RESIDUE);

    let sqrt_witness = FpVar::<F>::new_witness(cs, || Ok(sqrt_value))?;
    let p = x_var.clone() * bit_var.clone();
    let target = x_var * FpVar::<F>::Constant(t) + p * FpVar::<F>::Constant(F::one() - t);
    sqrt_witness.mul_equals(&sqrt_witness, &target)
}

/// A value that may be a known constant, so that products with constants cost nothing.
enum MaybeConst<F: PrimeField> {
    Const(bool),
    Var(FpVar<F>),
}

/// [V < tau] for the boolean-constrained little-endian bits of V and a public 1 <= tau < 2^nu.
/// With h = bitlength(tau):
///   * bits k >= h must all be zero: one is-zero check on their sum (no per-bit cost);
///   * the low h bits are compared LSB-first, lt' = !v | lt if tau_k = 1 and lt' = !v & lt if
///     tau_k = 0, costing one product per bit once lt is no longer constant.
/// Cost: at most h - 1 products + 3 constraints, instead of a fresh nu-bit decomposition.
fn less_than_constant<F: PrimeField>(
    bits: &[FpVar<F>],
    tau: u64,
) -> Result<FpVar<F>, SynthesisError> {
    let one = || FpVar::<F>::Constant(F::one());
    let nu = bits.len();
    let h = (64 - tau.leading_zeros()) as usize;
    debug_assert!(tau >= 1 && h <= nu);

    let mut lt = MaybeConst::Const(false);
    for (k, v) in bits.iter().enumerate().take(h) {
        let tau_k = (tau >> k) & 1 == 1;
        lt = match (tau_k, lt) {
            (true, MaybeConst::Const(false)) => MaybeConst::Var(one() - v.clone()),
            (true, MaybeConst::Const(true)) => MaybeConst::Const(true),
            (true, MaybeConst::Var(l)) => MaybeConst::Var(one() - v.clone() * (one() - l)),
            (false, MaybeConst::Const(false)) => MaybeConst::Const(false),
            (false, MaybeConst::Const(true)) => MaybeConst::Var(one() - v.clone()),
            (false, MaybeConst::Var(l)) => MaybeConst::Var((one() - v.clone()) * l),
        };
    }
    if h == nu {
        return Ok(match lt {
            MaybeConst::Const(c) => FpVar::<F>::Constant(if c { F::one() } else { F::zero() }),
            MaybeConst::Var(l) => l,
        });
    }
    // Sum of at most MAX_NU (< field bits) bits cannot wrap around, so it is zero iff all bits are.
    let high_sum = bits[h..]
        .iter()
        .fold(FpVar::<F>::Constant(F::zero()), |acc, b| acc + b.clone());
    let high_zero: FpVar<F> = high_sum.is_zero()?.into();
    Ok(match lt {
        MaybeConst::Const(true) => high_zero,
        MaybeConst::Const(false) => FpVar::<F>::Constant(F::zero()),
        MaybeConst::Var(l) => l * high_zero,
    })
}

impl<F: PrimeField> ConstraintSynthesizer<F> for ComplexCircuit<F> {
    fn generate_constraints(self, cs: ConstraintSystemRef<F>) -> Result<(), SynthesisError> {
        let secret_native = self.secret.ok_or(SynthesisError::AssignmentMissing)?;
        let phi_native = self.phi.ok_or(SynthesisError::AssignmentMissing)?;
        let rho_native = self.rho.ok_or(SynthesisError::AssignmentMissing)?;
        let psi_native = self.psi.ok_or(SynthesisError::AssignmentMissing)?;

        // LegoGroth16 commits to the first `d` witnesses allocated, so the noise vector must be
        // allocated before any other witness.
        let noise_vars: Vec<FpVar<F>> = self
            .noise
            .iter()
            .map(|&r| FpVar::<F>::new_witness(cs.clone(), || Ok(r)))
            .collect::<Result<_, _>>()?;

        let secret_var = FpVar::<F>::new_witness(cs.clone(), || Ok(secret_native))?;
        let phi_var = FpVar::<F>::new_input(cs.clone(), || Ok(phi_native))?;
        let rho_var = FpVar::<F>::new_witness(cs.clone(), || Ok(rho_native))?;
        let psi_var = FpVar::<F>::new_input(cs.clone(), || Ok(psi_native))?;

        // Enforce Poseidon commitment: psi = Poseidon(sigma, rho)
        // Run the Poseidon sponge in-circuit and enforce equality with the public psi.
        let mut sponge_var = PoseidonSpongeVar::<F>::new(cs.clone(), &self.poseidon_config);
        sponge_var.absorb(&secret_var)?;
        sponge_var.absorb(&rho_var)?;
        let psi_computed = sponge_var.squeeze_field_elements(1)?;
        psi_computed[0].enforce_equal(&psi_var)?;

        // Seed is sigma + phi (computed in-circuit)
        let seed_var = secret_var.clone() + phi_var;
        let mut prf_bit_index = 0usize;

        for block_index in 0..self.params.d {
            let mut r_sum = FpVar::<F>::Constant(F::zero());
            for (i_index, &width) in self.params.nu_i.iter().enumerate() {
                let tau = self.params.tau_i[i_index];
                let mut indicators = Vec::with_capacity(2);
                for group in [&self.plus_bits, &self.minus_bits] {
                    let mut bit_vars = Vec::with_capacity(width);
                    for &bit in &group[block_index][i_index] {
                        let bit_var =
                            FpVar::<F>::new_witness(cs.clone(), || Ok(F::from(bit as u64)))?;
                        enforce_boolean(&bit_var)?;
                        constrain_legendre_prf_bit(
                            cs.clone(),
                            &seed_var,
                            prf_bit_index,
                            &bit_var,
                            self.sqrt_witnesses[prf_bit_index],
                        )?;
                        prf_bit_index += 1;
                        bit_vars.push(bit_var);
                    }
                    // B_{c,i} = [V_{c,i} < tau_i]
                    indicators.push(less_than_constant(&bit_vars, tau)?);
                }
                let r_i = indicators[0].clone() - indicators[1].clone();
                r_sum += FpVar::<F>::Constant(u128_to_fr::<F>(1u128 << i_index)) * r_i;
            }

            // The committed noise entry must equal the PRF-derived noise. The output
            // y_j = <x>_j + r_j is checked outside the circuit, homomorphically, against the
            // aggregated client commitments (see `verify_server_output`).
            r_sum.enforce_equal(&noise_vars[block_index])?;
        }

        Ok(())
    }
}

/// Everything the server derives from its seed before proving.
struct ServerState {
    circuit: ComplexCircuit<Fr>,
    phi: Fr,
    psi: Fr,
    noise: Vec<Fr>,
    actual_avg_abs_error: f64,
    actual_avg_sq_error: f64,
    /// Server work after receiving phi and before proving: LPRF evaluation (noise bits) and the
    /// square-root witnesses. Reported as part of the prover's time.
    witness_time: std::time::Duration,
}

/// Samples the server seed sigma, the commitment randomness rho, and the verifier's public coin
/// phi, then expands the LPRF stream and builds the circuit witness.
fn prepare_server(params: &Params) -> ServerState {
    let secret = sample_secret();
    let phi = sample_secret();
    let rho = sample_secret();
    let poseidon_config = create_poseidon_config();
    let psi = compute_poseidon_hash(secret, rho, &poseidon_config);

    // Online server work starts once phi is known.
    let witness_start = Instant::now();
    let (plus_bits, minus_bits, sqrt_witnesses) = expand_bits_from_prf(secret, phi, params);
    let noise = compute_noise(params, &plus_bits, &minus_bits);
    let witness_time = witness_start.elapsed();
    let (actual_avg_abs_error, actual_avg_sq_error) =
        compute_actual_error_stats(params, &plus_bits, &minus_bits);

    let circuit = ComplexCircuit::<Fr> {
        secret: Some(secret),
        phi: Some(phi),
        rho: Some(rho),
        psi: Some(psi),
        poseidon_config,
        params: params.clone(),
        plus_bits,
        minus_bits,
        sqrt_witnesses,
        noise: noise.clone(),
    };

    ServerState {
        circuit,
        phi,
        psi,
        noise,
        actual_avg_abs_error,
        actual_avg_sq_error,
        witness_time,
    }
}

/// Server-side aggregation (AggrShare): sums the accepted clients' shares and blinding factors.
fn aggregate_shares(clients: &[ClientShare], d: usize) -> (Vec<Fr>, Fr) {
    let mut share = vec![Fr::zero(); d];
    let mut blind = Fr::zero();
    for client in clients {
        for (acc, value) in share.iter_mut().zip(&client.share) {
            *acc += value;
        }
        blind += client.blind;
    }
    (share, blind)
}

/// Server proof. The circuit commits to the noise r; CP_link re-commits to r under the shared
/// Pedersen bases with blinding `-<rho>_i`, so that link_d = Com(y; 0) - <c>_i. As a result
/// link_d is a function of public values only (y and the client commitments), and the
/// verifier sees nothing about <x>_i or r beyond y = <x>_i + r.
fn prove_server(
    circuit: ComplexCircuit<Fr>,
    aggregated_blind: Fr,
    pk: &ProvingKeyWithLink<Bls12_381>,
    prep: &PreparedProver,
) -> Result<ProofWithLink<Bls12_381>, String> {
    let mut rng = OsRng;
    let v = Fr::rand(&mut rng);
    create_random_proof_with_prepared(circuit, v, -aggregated_blind, pk, prep, &mut rng)
}

/// Verifier-side check of one server's output.
///
/// The verifier aggregates the accepted clients' share commitments into <c>_i and accepts iff
///   (1) link_d == Com(y; 0) - <c>_i, so by binding y = <x>_i + r where r is the vector
///       committed in link_d and <x>_i is the vector committed in <c>_i; and
///   (2) the LegoGroth16 proof with CP_link verifies, i.e. link_d commits to the same vector
///       as the circuit's committed witnesses, and that vector is the noise derived from
///       LPRF(sigma + phi) with psi = Poseidon(sigma, rho).
fn verify_server_output(
    bases: &[G1Affine],
    pvk: &PreparedVerifier,
    client_commitments: &[G1Affine],
    y: &[Fr],
    phi: Fr,
    psi: Fr,
    proof: &ProofWithLink<Bls12_381>,
) -> bool {
    let aggregated = client_commitments
        .iter()
        .fold(G1Projective::zero(), |acc, c| acc + c);
    let expected_link_d = pedersen_commit(bases, y, Fr::zero()) - aggregated;
    if expected_link_d.into_affine() != proof.link_d {
        return false;
    }
    verify_with_prepared(pvk, proof, &[phi, psi])
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    let params = load_params(&args.params)?;

    if params.tau_i.len() != params.nu_i.len() {
        return Err(format!("tau_i length ({}) must match nu_i length ({})", params.tau_i.len(), params.nu_i.len()).into());
    }
    if params.sensitivity == 0 {
        return Err("sensitivity must be >= 1".into());
    }
    if params.nu_i.is_empty() {
        return Err("nu_i must not be empty".into());
    }
    for (i, &width) in params.nu_i.iter().enumerate() {
        if width == 0 || width > MAX_NU {
            return Err(format!("nu_i[{i}] must be in 1..={MAX_NU}, got {width}").into());
        }
        if params.tau_i[i] == 0 || (width < 64 && params.tau_i[i] >= 1u64 << width) {
            return Err(format!(
                "tau_i[{i}] must be in 1..2^nu_i-1, got tau={}, nu={}",
                params.tau_i[i], width
            )
            .into());
        }
    }

    // Public, transparent commitment key shared by clients, servers and the verifier.
    let bases = pedersen_bases(params.d);

    // Clients: each of the n clients sends this server a share and publishes its commitment.
    let client_start = Instant::now();
    let clients = sample_client_shares(params.n, &bases);
    let client_time = client_start.elapsed();
    let client_commitments: Vec<G1Affine> = clients.iter().map(|c| c.commitment).collect();
    let mut commitment_bytes = Vec::new();
    G1Affine::generator().serialize_compressed(&mut commitment_bytes)?;
    let commitment_size = commitment_bytes.len();

    // Server.
    let ServerState {
        circuit,
        phi,
        psi,
        noise,
        actual_avg_abs_error,
        actual_avg_sq_error,
        witness_time,
    } = prepare_server(&params);
    if !args.benchmark_output {
        println!("Poseidon hash psi = {:?}", psi);
        println!("Public input phi = {:?}", phi);
        println!("Running complex circuit with params: {:?}", params);
    }

    let (aggregated_share, aggregated_blind) = aggregate_shares(&clients, params.d);
    let public_y: Vec<Fr> = aggregated_share
        .iter()
        .zip(&noise)
        .map(|(x, r)| *x + r)
        .collect();

    // Synthesis (witness generation + constraint construction) is also performed inside the
    // prover; it is timed here separately as a diagnostic.
    let synthesis_start = Instant::now();
    let cs = ConstraintSystem::<Fr>::new_ref();
    circuit.clone().generate_constraints(cs.clone())?;
    let synthesis_time = synthesis_start.elapsed();
    let constraints_count = cs.num_constraints();
    if !args.benchmark_output {
        println!("Constraint count: {}", constraints_count);
    }

    let setup_start = Instant::now();
    let mut rng = OsRng;
    let pk = generate_random_parameters_incl_cp_link::<Bls12_381, _, _>(
        circuit.clone(),
        link_generators(&bases),
        params.d as u32,
        &mut rng,
    )
    .map_err(|e| format!("setup failed: {e:?}"))?;
    let prep = prepare_prover(circuit.clone(), &pk)?;
    let pvk = prepare_verifier(&pk.vk);
    let setup_time = setup_start.elapsed();

    let proving_start = Instant::now();
    let proof = prove_server(circuit, aggregated_blind, &pk, &prep)?;
    // Reported prover time = LPRF/witness computation after phi + proof generation.
    let proving_time = proving_start.elapsed() + witness_time;

    let mut proof_bytes = Vec::new();
    proof.serialize_compressed(&mut proof_bytes)?;
    let proof_size = proof_bytes.len();

    let mut output_bytes = Vec::new();
    public_y.serialize_compressed(&mut output_bytes)?;
    let output_size = output_bytes.len();

    // Verification includes aggregating the client commitments and the homomorphic output check.
    let verify_start = Instant::now();
    let verified =
        verify_server_output(&bases, &pvk, &client_commitments, &public_y, phi, psi, &proof);
    let verify_time = verify_start.elapsed();

    let client_time_per_client_ms = if params.n == 0 {
        0.0
    } else {
        client_time.as_secs_f64() * 1000.0 / params.n as f64
    };

    if args.benchmark_output {
        if !verified {
            return Err("proof verification failed".into());
        }
        println!("constraints-count={}", constraints_count);
        println!("synthesis-time-ms={:.6}", synthesis_time.as_secs_f64() * 1000.0);
        println!("actual-average-absolute-error={:.15e}", actual_avg_abs_error);
        println!("actual-average-squared-error={:.15e}", actual_avg_sq_error);
        println!("client-commit-time-ms={:.6}", client_time_per_client_ms);
        println!("commitment-size-bytes={}", commitment_size);
        println!("setup-time-ms={:.6}", setup_time.as_secs_f64() * 1000.0);
        println!("witness-time-ms={:.6}", witness_time.as_secs_f64() * 1000.0);
        println!("proving-time-ms={:.6}", proving_time.as_secs_f64() * 1000.0);
        println!("output-size-bytes={}", output_size);
        println!("output-size-kb={:.6}", (output_size as f64) / 1024.0);
        println!("proof-size-bytes={}", proof_size);
        println!("proof-size-kb={:.6}", (proof_size as f64) / 1024.0);
        println!("verifying-time-ms={:.6}", verify_time.as_secs_f64() * 1000.0);
    } else {
        let mut summary = String::new();
        writeln!(&mut summary, "Client share commitment time (per client): {:.3} ms", client_time_per_client_ms)?;
        writeln!(&mut summary, "Setup time: {:?}", setup_time)?;
        writeln!(&mut summary, "Proving time: {:?}", proving_time)?;
        writeln!(&mut summary, "Proof size: {} bytes", proof_size)?;
        writeln!(&mut summary, "Verifying time: {:?}", verify_time)?;
        writeln!(&mut summary, "Average |r_j| over dimensions: {:.15e}", actual_avg_abs_error)?;
        writeln!(&mut summary, "Average r_j^2 over dimensions: {:.15e}", actual_avg_sq_error)?;
        writeln!(&mut summary, "Verification result: {}", verified)?;
        print!("{}", summary);
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small_params() -> Params {
        Params {
            d: 3,
            n: 2,
            sensitivity: 1,
            nu_i: vec![2, 3],
            tau_i: vec![1, 1],
        }
    }

    struct Run {
        bases: Vec<G1Affine>,
        pvk: PreparedVerifier,
        commitments: Vec<G1Affine>,
        y: Vec<Fr>,
        phi: Fr,
        psi: Fr,
        proof: ProofWithLink<Bls12_381>,
    }

    fn honest_run() -> Run {
        let params = small_params();
        let bases = pedersen_bases(params.d);
        let clients = sample_client_shares(params.n, &bases);
        let state = prepare_server(&params);
        let (share, blind) = aggregate_shares(&clients, params.d);
        let y = share.iter().zip(&state.noise).map(|(x, r)| *x + r).collect();
        let pk = generate_random_parameters_incl_cp_link::<Bls12_381, _, _>(
            state.circuit.clone(),
            link_generators(&bases),
            params.d as u32,
            &mut OsRng,
        )
        .unwrap();
        let prep = prepare_prover(state.circuit.clone(), &pk).unwrap();
        let pvk = prepare_verifier(&pk.vk);
        let proof = prove_server(state.circuit, blind, &pk, &prep).unwrap();
        Run {
            bases,
            pvk,
            commitments: clients.iter().map(|c| c.commitment).collect(),
            y,
            phi: state.phi,
            psi: state.psi,
            proof,
        }
    }

    fn verifies(run: &Run) -> bool {
        verify_server_output(
            &run.bases,
            &run.pvk,
            &run.commitments,
            &run.y,
            run.phi,
            run.psi,
            &run.proof,
        )
    }

    #[test]
    fn prepared_prover_matches_legogroth16_bit_for_bit() {
        let params = small_params();
        let bases = pedersen_bases(params.d);
        let state = prepare_server(&params);
        let pk = generate_random_parameters_incl_cp_link::<Bls12_381, _, _>(
            state.circuit.clone(),
            link_generators(&bases),
            params.d as u32,
            &mut OsRng,
        )
        .unwrap();
        let prep = prepare_prover(state.circuit.clone(), &pk).unwrap();
        let pvk = prepare_verifier(&pk.vk);
        let mut rng = OsRng;
        let (r, s, v, link_v) = (
            Fr::rand(&mut rng),
            Fr::rand(&mut rng),
            Fr::rand(&mut rng),
            Fr::rand(&mut rng),
        );
        let expected =
            legogroth16::create_proof_incl_cp_link(state.circuit.clone(), &pk, r, s, v, link_v)
                .unwrap();
        let actual =
            vddp::create_proof_with_prepared(state.circuit, r, s, v, link_v, &pk, &prep)
                .unwrap();
        assert_eq!(actual, expected);
        let ref_pvk = legogroth16::prepare_verifying_key(&pk.vk.groth16_vk);
        assert!(legogroth16::verify_proof_incl_cp_link(
            &ref_pvk,
            &pk.vk,
            &actual,
            &[state.phi, state.psi]
        )
        .is_ok());
        assert!(verify_with_prepared(&pvk, &actual, &[state.phi, state.psi]));
    }

    #[test]
    fn less_than_constant_is_exact_for_all_small_inputs() {
        use ark_r1cs_std::R1CSVar;
        for nu in 1..=6usize {
            for tau in 1..(1u64 << nu) {
                for v in 0..(1u64 << nu) {
                    let cs = ConstraintSystem::<Fr>::new_ref();
                    let bits: Vec<FpVar<Fr>> = (0..nu)
                        .map(|k| {
                            let b = Fr::from((v >> k) & 1);
                            let var = FpVar::new_witness(cs.clone(), || Ok(b)).unwrap();
                            enforce_boolean(&var).unwrap();
                            var
                        })
                        .collect();
                    let out = less_than_constant(&bits, tau).unwrap();
                    assert!(cs.is_satisfied().unwrap(), "nu={nu} tau={tau} v={v}");
                    let expected = if v < tau { Fr::one() } else { Fr::zero() };
                    assert_eq!(out.value().unwrap(), expected, "nu={nu} tau={tau} v={v}");
                }
            }
        }
    }

    #[test]
    fn less_than_constant_matches_native_for_wide_inputs() {
        use ark_r1cs_std::R1CSVar;
        use rand_core::RngCore;
        let mut rng = OsRng;
        let nu = 200usize;
        for tau in [1u64, 2, 3, 5, 1 << 20, u64::MAX] {
            let mut cases: Vec<Vec<u8>> = vec![vec![0; nu]];
            for high in [0usize, 63, 64, 127, 128, 199] {
                let mut v = vec![0u8; nu];
                v[high] = 1;
                cases.push(v);
            }
            let mut below = vec![0u8; nu];
            for k in 0..64 {
                below[k] = ((tau.saturating_sub(1) >> k) & 1) as u8;
            }
            cases.push(below);
            for _ in 0..8 {
                let mut v: Vec<u8> = (0..nu).map(|_| (rng.next_u32() & 1) as u8).collect();
                if rng.next_u32() & 1 == 1 {
                    v[64..].iter_mut().for_each(|b| *b = 0);
                }
                cases.push(v);
            }
            for v in cases {
                let cs = ConstraintSystem::<Fr>::new_ref();
                let bits: Vec<FpVar<Fr>> = v
                    .iter()
                    .map(|b| FpVar::new_witness(cs.clone(), || Ok(Fr::from(*b as u64))).unwrap())
                    .collect();
                let out = less_than_constant(&bits, tau).unwrap();
                assert!(cs.is_satisfied().unwrap());
                let expected = if bits_less_than(&v, tau) { Fr::one() } else { Fr::zero() };
                assert_eq!(out.value().unwrap(), expected, "tau={tau}");
            }
        }
    }

    #[test]
    fn legendre_relation_accepts_correct_bit_and_rejects_flipped_bit() {
        for _ in 0..32 {
            let seed = Fr::rand(&mut OsRng);
            let x = seed + Fr::from(1u64);
            let (correct, root) = legendre_bit_and_witness(x);
            assert_eq!(correct == 1, x.legendre().is_qr());
            // A cheating prover flipping the bit has no valid witness: sqrt(t x) does not exist
            // when x is a square and vice versa. Try both candidate witnesses.
            let other_root = (x * Fr::from(LPRF_NON_RESIDUE)).sqrt().or(x.sqrt());
            for (bit, witness, should_hold) in [
                (correct as u64, root, true),
                (1 - correct as u64, root, false),
                (1 - correct as u64, other_root.unwrap_or(root), false),
            ] {
                let cs = ConstraintSystem::<Fr>::new_ref();
                let seed_var = FpVar::new_witness(cs.clone(), || Ok(seed)).unwrap();
                let bit_var = FpVar::new_witness(cs.clone(), || Ok(Fr::from(bit))).unwrap();
                enforce_boolean(&bit_var).unwrap();
                constrain_legendre_prf_bit(cs.clone(), &seed_var, 0, &bit_var, witness).unwrap();
                assert_eq!(cs.is_satisfied().unwrap(), should_hold);
            }
        }
    }

    #[test]
    fn commitments_are_additively_homomorphic() {
        let bases = pedersen_bases(4);
        let a: Vec<Fr> = (0..4).map(|_| Fr::rand(&mut OsRng)).collect();
        let b: Vec<Fr> = (0..4).map(|_| Fr::rand(&mut OsRng)).collect();
        let (ra, rb) = (Fr::rand(&mut OsRng), Fr::rand(&mut OsRng));
        let sum: Vec<Fr> = a.iter().zip(&b).map(|(x, y)| *x + y).collect();
        assert_eq!(
            pedersen_commit(&bases, &a, ra) + pedersen_commit(&bases, &b, rb),
            pedersen_commit(&bases, &sum, ra + rb)
        );
    }

    #[test]
    fn honest_server_is_accepted_and_rejected_when_tampered() {
        let run = honest_run();
        assert!(verifies(&run));

        // A shifted output (e.g. noise cancelled or biased) is rejected.
        let mut bad = honest_run();
        bad.y[0] += Fr::one();
        assert!(!verifies(&bad));

        // Dropping a client's commitment (data not matching the committed shares) is rejected.
        let mut bad = honest_run();
        bad.commitments.pop();
        assert!(!verifies(&bad));

        // A different verifier coin phi is rejected.
        let mut bad = honest_run();
        bad.phi += Fr::one();
        assert!(!verifies(&bad));
    }
}
