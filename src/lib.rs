//! Shared commitment and commit-and-prove SNARK utilities for the VDDP client and server protocols.
//!
//! All parties use one transparent Pedersen commitment key `[G_0, ..., G_{d-1}, H]` in G1 of
//! BLS12-381. Its scalar field is Fr, the same field as the circuits and the additive secret
//! shares, so commitments are additively homomorphic over exactly the values the protocol
//! adds up:
//!   - the verifier combines a client's share commitments into a commitment to the client's
//!     data (checked by the client proof), and
//!   - the verifier combines all accepted clients' commitments to one server's shares into a
//!     commitment to that server's aggregated share (checked against the server output).
//!
//! The same key is used as the CP_link commitment key of LegoGroth16, so the proofs link
//! their committed witnesses directly to these commitments.

use ark_bls12_381::{Bls12_381, Fr, G1Affine, G1Projective, G2Affine, G2Projective};
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, VariableBaseMSM};
use ark_ff::{One, PrimeField, UniformRand, Zero};
use ark_groth16::r1cs_to_qap::{LibsnarkReduction, R1CSToQAP};
use ark_poly::GeneralEvaluationDomain;
use ark_relations::r1cs::{
    ConstraintMatrices, ConstraintSynthesizer, ConstraintSystem, OptimizationGoal, SynthesisMode,
};
use blake2::Blake2b512;
use core::ops::Neg;
use dock_crypto_utils::hashing_utils::affine_group_elem_from_try_and_incr;
use legogroth16::{
    prepare_verifying_key, verify_proof, LinkPublicGenerators, PreparedVerifyingKey, Proof,
    ProofWithLink, ProvingKeyWithLink, VerifyingKeyWithLink,
};
use rand_core::RngCore;
use rayon::prelude::*;

/// Domain separation tag for the transparent Pedersen bases.
pub const PEDERSEN_DST: &[u8] = b"VDDP-Pedersen-bases-BLS12-381-G1";

/// Transparent (nothing-up-my-sleeve) Pedersen bases `[G_0, ..., G_{d-1}, H]` in G1, derived by
/// hashing labelled strings to the curve (try-and-increment, with cofactor clearing).
pub fn pedersen_bases(d: usize) -> Vec<G1Affine> {
    (0..=d)
        .into_par_iter()
        .map(|k| {
            let mut label = PEDERSEN_DST.to_vec();
            if k == d {
                label.extend_from_slice(b"-H");
            } else {
                label.extend_from_slice(b"-G-");
                label.extend_from_slice(&(k as u64).to_le_bytes());
            }
            affine_group_elem_from_try_and_incr::<G1Affine, Blake2b512>(&label)
        })
        .collect()
}

/// Pedersen vector commitment `sum_k values[k] * G_k + blind * H`.
pub fn pedersen_commit(bases: &[G1Affine], values: &[Fr], blind: Fr) -> G1Projective {
    assert_eq!(bases.len(), values.len() + 1, "need one base per value plus H");
    msm_slice(&bases[..values.len()], values) + bases[values.len()].into_group() * blind
}

/// CP_link generators: the shared Pedersen key, plus generators for the linear-subspace SNARK.
pub fn link_generators(bases: &[G1Affine]) -> LinkPublicGenerators<Bls12_381> {
    LinkPublicGenerators {
        pedersen_gens: bases.to_vec(),
        g1: G1Affine::generator(),
        g2: G2Affine::generator(),
    }
}

/// Precomputed circuit matrices and filtered MSM bases derived from the offline proving key.
///
/// Precomputing these once during setup avoids `legogroth16::create_random_proof_incl_cp_link`'s
/// per-proof single-threaded R1CS matrix construction, LC inlining, satisfaction check, and
/// zero-base MSM entries, while producing the exact same LegoGroth16 + CP_link proof.
pub struct PreparedProver {
    pub matrices: ConstraintMatrices<Fr>,
    pub num_inputs: usize,
    pub num_constraints: usize,
    a_bases: Vec<G1Affine>,
    a_indices: Vec<usize>,
    b1_bases: Vec<G1Affine>,
    b1_indices: Vec<usize>,
    b2_bases: Vec<G2Affine>,
    b2_indices: Vec<usize>,
    l_bases: Vec<G1Affine>,
    l_indices: Vec<usize>,
}

/// Preprocessed verifying key for both the Groth16 QAP check and the CP_link subspace SNARK.
pub struct PreparedVerifier {
    pub groth16_pvk: PreparedVerifyingKey<Bls12_381>,
    link_c0_pc: <Bls12_381 as Pairing>::G2Prepared,
    link_c1_pc: <Bls12_381 as Pairing>::G2Prepared,
    link_neg_a_pc: <Bls12_381 as Pairing>::G2Prepared,
}

fn filter_nonzero_bases<G: AffineRepr>(query: &[G]) -> (Vec<G>, Vec<usize>) {
    let mut bases = Vec::with_capacity(query.len());
    let mut indices = Vec::with_capacity(query.len());
    for (i, pt) in query.iter().enumerate() {
        if !pt.is_zero() {
            bases.push(*pt);
            indices.push(i);
        }
    }
    (bases, indices)
}

/// Offline prover preprocessing from a representative circuit instance and `pk`.
pub fn prepare_prover<C: ConstraintSynthesizer<Fr>>(
    circuit: C,
    pk: &ProvingKeyWithLink<Bls12_381>,
) -> Result<PreparedProver, String> {
    let cs = ConstraintSystem::<Fr>::new_ref();
    cs.set_optimization_goal(OptimizationGoal::Constraints);
    cs.set_mode(SynthesisMode::Setup);
    circuit
        .generate_constraints(cs.clone())
        .map_err(|e| format!("setup synthesis failed: {e:?}"))?;
    cs.finalize();
    let matrices = cs.to_matrices().ok_or("missing R1CS matrices")?;
    let num_inputs = cs.num_instance_variables();
    let num_constraints = cs.num_constraints();

    let (a_bases, a_indices) = filter_nonzero_bases(&pk.common.a_query[1..]);
    let (b1_bases, b1_indices) = filter_nonzero_bases(&pk.common.b_g1_query[1..]);
    let (b2_bases, b2_indices) = filter_nonzero_bases(&pk.common.b_g2_query[1..]);
    let (l_bases, l_indices) = filter_nonzero_bases(&pk.common.l_query);

    Ok(PreparedProver {
        matrices,
        num_inputs,
        num_constraints,
        a_bases,
        a_indices,
        b1_bases,
        b1_indices,
        b2_bases,
        b2_indices,
        l_bases,
        l_indices,
    })
}

/// Offline verifier preprocessing for Groth16 and CP_link Miller-loop G2 points.
pub fn prepare_verifier(vk: &VerifyingKeyWithLink<Bls12_381>) -> PreparedVerifier {
    assert_eq!(vk.link_pp.l, 2, "CP_link expects 2 commitment rows");
    assert!(vk.link_vk.c.len() >= 2, "CP_link VK missing G2 elements");
    PreparedVerifier {
        groth16_pvk: prepare_verifying_key(&vk.groth16_vk),
        link_c0_pc: <Bls12_381 as Pairing>::G2Prepared::from(vk.link_vk.c[0]),
        link_c1_pc: <Bls12_381 as Pairing>::G2Prepared::from(vk.link_vk.c[1]),
        link_neg_a_pc: <Bls12_381 as Pairing>::G2Prepared::from(
            vk.link_vk.a.into_group().neg().into_affine(),
        ),
    }
}

/// Sparse-aware MSM over indexed scalars: skips `0`, accumulates `1` via mixed point addition,
/// and delegates remaining scalars to Pippenger `msm_bigint`.
fn msm_indexed<G: AffineRepr<ScalarField = Fr>>(
    bases: &[G],
    indices: &[usize],
    scalars: &[Fr],
) -> G::Group {
    const CHUNK: usize = 4096;
    let (ones_sum, rem_bases, rem_bigs) = bases
        .par_chunks(CHUNK)
        .zip(indices.par_chunks(CHUNK))
        .map(|(b_chunk, i_chunk)| {
            let mut ones = G::Group::zero();
            let mut rb = Vec::new();
            let mut rs = Vec::new();
            for (base, &idx) in b_chunk.iter().zip(i_chunk) {
                let s = scalars[idx];
                if s.is_zero() {
                    continue;
                } else if s.is_one() {
                    ones += base;
                } else {
                    rb.push(*base);
                    rs.push(s.into_bigint());
                }
            }
            (ones, rb, rs)
        })
        .reduce(
            || (G::Group::zero(), Vec::new(), Vec::new()),
            |(o1, mut b1, mut s1), (o2, mut b2, mut s2)| {
                b1.append(&mut b2);
                s1.append(&mut s2);
                (o1 + o2, b1, s1)
            },
        );
    if rem_bases.is_empty() {
        ones_sum
    } else {
        G::Group::msm_bigint(&rem_bases, &rem_bigs) + ones_sum
    }
}

/// Sparse-aware MSM over contiguous `(bases, scalars)` slices of equal length.
pub fn msm_slice<G: AffineRepr<ScalarField = Fr>>(bases: &[G], scalars: &[Fr]) -> G::Group {
    assert_eq!(bases.len(), scalars.len());
    const CHUNK: usize = 4096;
    let (ones_sum, rem_bases, rem_bigs) = bases
        .par_chunks(CHUNK)
        .zip(scalars.par_chunks(CHUNK))
        .map(|(b_chunk, s_chunk)| {
            let mut ones = G::Group::zero();
            let mut rb = Vec::new();
            let mut rs = Vec::new();
            for (base, &s) in b_chunk.iter().zip(s_chunk) {
                if s.is_zero() || base.is_zero() {
                    continue;
                } else if s.is_one() {
                    ones += base;
                } else {
                    rb.push(*base);
                    rs.push(s.into_bigint());
                }
            }
            (ones, rb, rs)
        })
        .reduce(
            || (G::Group::zero(), Vec::new(), Vec::new()),
            |(o1, mut b1, mut s1), (o2, mut b2, mut s2)| {
                b1.append(&mut b2);
                s1.append(&mut s2);
                (o1 + o2, b1, s1)
            },
        );
    if rem_bases.is_empty() {
        ones_sum
    } else {
        G::Group::msm_bigint(&rem_bases, &rem_bigs) + ones_sum
    }
}

/// Generates a randomized LegoGroth16 + CP_link proof using precomputed R1CS matrices.
pub fn create_random_proof_with_prepared<C, R>(
    circuit: C,
    v: Fr,
    link_v: Fr,
    pk: &ProvingKeyWithLink<Bls12_381>,
    prep: &PreparedProver,
    rng: &mut R,
) -> Result<ProofWithLink<Bls12_381>, String>
where
    C: ConstraintSynthesizer<Fr>,
    R: RngCore,
{
    let r = Fr::rand(rng);
    let s = Fr::rand(rng);
    create_proof_with_prepared(circuit, r, s, v, link_v, pk, prep)
}

/// Deterministic LegoGroth16 + CP_link prover for explicit `(r, s, v, link_v)` randomness.
/// Produces the exact same group elements as `legogroth16::create_proof_incl_cp_link`.
pub fn create_proof_with_prepared<C: ConstraintSynthesizer<Fr>>(
    circuit: C,
    r: Fr,
    s: Fr,
    v: Fr,
    link_v: Fr,
    pk: &ProvingKeyWithLink<Bls12_381>,
    prep: &PreparedProver,
) -> Result<ProofWithLink<Bls12_381>, String> {
    let cs = ConstraintSystem::<Fr>::new_ref();
    cs.set_mode(SynthesisMode::Prove {
        construct_matrices: false,
    });
    circuit
        .generate_constraints(cs.clone())
        .map_err(|e| format!("prover synthesis failed: {e:?}"))?;

    let prover_cs = cs.borrow().ok_or("failed to borrow CS")?;
    let mut full_assignment =
        Vec::with_capacity(prover_cs.instance_assignment.len() + prover_cs.witness_assignment.len());
    full_assignment.extend_from_slice(&prover_cs.instance_assignment);
    full_assignment.extend_from_slice(&prover_cs.witness_assignment);
    drop(prover_cs);
    drop(cs);

    let h = LibsnarkReduction::witness_map_from_matrices::<Fr, GeneralEvaluationDomain<Fr>>(
        &prep.matrices,
        prep.num_inputs,
        prep.num_constraints,
        &full_assignment,
    )
    .map_err(|e| format!("QAP witness map failed: {e:?}"))?;

    let witness_slice = &full_assignment[prep.num_inputs..];
    let assignment_no_one = &full_assignment[1..];
    let cmt_count = pk.vk.groth16_vk.commit_witness_count as usize;
    let committed = &witness_slice[..cmt_count];
    let uncommitted = &witness_slice[cmt_count..];

    let h_len = pk.common.h_query.len().min(h.len());
    let ((h_acc, l_aux_acc), ((a_msm, b1_msm), b2_msm)) = rayon::join(
        || {
            rayon::join(
                || msm_slice(&pk.common.h_query[..h_len], &h[..h_len]),
                || msm_indexed(&prep.l_bases, &prep.l_indices, uncommitted),
            )
        },
        || {
            rayon::join(
                || {
                    rayon::join(
                        || msm_indexed(&prep.a_bases, &prep.a_indices, assignment_no_one),
                        || {
                            if r.is_zero() {
                                G1Projective::zero()
                            } else {
                                msm_indexed(&prep.b1_bases, &prep.b1_indices, assignment_no_one)
                            }
                        },
                    )
                },
                || msm_indexed(&prep.b2_bases, &prep.b2_indices, assignment_no_one),
            )
        },
    );

    let delta_g1 = pk.common.delta_g1.into_group();
    let g_a = delta_g1 * r + pk.common.a_query[0] + a_msm + pk.vk.groth16_vk.alpha_g1;
    let g1_b = if !r.is_zero() {
        delta_g1 * s + pk.common.b_g1_query[0] + b1_msm + pk.common.beta_g1
    } else {
        G1Projective::zero()
    };
    let g2_b: G2Projective =
        pk.vk.groth16_vk.delta_g2.into_group() * s + pk.common.b_g2_query[0] + b2_msm + pk.vk.groth16_vk.beta_g2;
    let g_c = g_a * s + g1_b * r - delta_g1 * (r * s) + l_aux_acc + h_acc
        - pk.common.eta_delta_inv_g1.into_group() * v;

    let gamma_src = &pk.vk.groth16_vk.gamma_abc_g1[prep.num_inputs..prep.num_inputs + cmt_count];
    let mut link_scalars = Vec::with_capacity(cmt_count + 2);
    link_scalars.extend_from_slice(committed);
    link_scalars.push(link_v);
    link_scalars.push(v);

    let (g_d, (link_d, link_pi)) = rayon::join(
        || msm_slice(gamma_src, committed) + pk.vk.groth16_vk.eta_gamma_inv_g1.into_group() * v,
        || {
            rayon::join(
                || msm_slice(&pk.vk.link_bases[..cmt_count + 1], &link_scalars[..cmt_count + 1]),
                || msm_slice(&pk.link_ek.p[..cmt_count + 2], &link_scalars),
            )
        },
    );

    Ok(ProofWithLink {
        groth16_proof: Proof {
            a: g_a.into_affine(),
            b: g2_b.into_affine(),
            c: g_c.into_affine(),
            d: g_d.into_affine(),
        },
        link_d: link_d.into_affine(),
        link_pi: link_pi.into_affine(),
    })
}

/// Verifies a LegoGroth16 + CP_link proof using preprepared Miller-loop keys.
pub fn verify_with_prepared(
    pvk: &PreparedVerifier,
    proof: &ProofWithLink<Bls12_381>,
    public_inputs: &[Fr],
) -> bool {
    let link_ok = Bls12_381::multi_pairing(
        [proof.link_d, proof.groth16_proof.d, proof.link_pi],
        [
            pvk.link_c0_pc.clone(),
            pvk.link_c1_pc.clone(),
            pvk.link_neg_a_pc.clone(),
        ],
    )
    .is_zero();
    if !link_ok {
        return false;
    }
    verify_proof(&pvk.groth16_pvk, &proof.groth16_proof, public_inputs).is_ok()
}
