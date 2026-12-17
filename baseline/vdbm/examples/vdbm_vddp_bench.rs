// VDBM (Biswas & Cormode, CCS'23) end-to-end cost harness, built on the
// official dp_client crate (github.com/abiswas3/Verifiable-Differential-Privacy).
//
// Install: copy to <vdbm-build>/examples/vdbm_vddp_bench.rs, then
//   cargo build --release --example vdbm_vddp_bench
// Usage:
//   vdbm_vddp_bench --d D --nb NB [--nser K] [--clients N] [--morra percoin|seed]
//                   [--threads T] [--skip-clients]
// Prints one CSV line (header with --header).
//
// Protocol simulated (paper Fig. 2 + Alg. 1, with the fixes discussed in the report):
//  Client i (per dim j): additive shares (x_{i,j,k}, r_{i,j,k}) for k in [K];
//     publishes c_{i,j,k} = Com(x,r); proves Com(x_ij, sum_k r) in {0,1} with the
//     official CDS OR-proof; publishes R_i = sum_{j,k} r so the verifier checks one-hot
//     (sum_j x_ij = 1) via sum_{j,k} c = Com(1, R_i).
//  Server k: checks each received share opens c_{i,j,k} (FIX: missing in official code),
//     samples d*nb private bits v with commitments c' + OR proofs (official create_proof_*),
//     obtains public coins b AFTER sending c' (Morra), outputs y_j, z_j.
//  Verifier: verifies OR proofs, recomputes c^ (Com(1,1)-c' if b=1), checks
//     prod_i c_{i,j,k} * prod c^'_{j,k} = Com(y_j,z_j).
// Everything is single process; communication is counted analytically from
// canonical serialization sizes (32 B per compressed Ristretto point / scalar).

extern crate dp_client as ss;
use curve25519_dalek::constants;
use curve25519_dalek::ristretto::RistrettoPoint;
use curve25519_dalek::scalar::Scalar;
use rand_core::{OsRng, RngCore};
use sha3::{Digest, Sha3_256};
use ss::generic_commitments::{Commitment, CurveCommitment};
use ss::participants::Board;
use ss::sigma_ff::ProofScalar;
use std::time::Instant;

struct Args {
    d: usize,
    nb: usize,
    nser: usize,
    clients: usize,
    morra_seed: bool,
    threads: usize,
    header: bool,
    skip_clients: bool,
}

fn parse() -> Args {
    let mut a = Args { d: 16, nb: 64, nser: 2, clients: 4, morra_seed: false, threads: 1, header: false, skip_clients: false };
    let v: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < v.len() {
        let nxt = || v[i + 1].clone();
        match v[i].as_str() {
            "--d" => { a.d = nxt().parse().unwrap(); i += 1; }
            "--nb" => { a.nb = nxt().parse().unwrap(); i += 1; }
            "--nser" => { a.nser = nxt().parse().unwrap(); i += 1; }
            "--clients" => { a.clients = nxt().parse().unwrap(); i += 1; }
            "--threads" => { a.threads = nxt().parse().unwrap(); i += 1; }
            "--morra" => { a.morra_seed = nxt() == "seed"; i += 1; }
            "--header" => { a.header = true; }
            "--skip-clients" => { a.skip_clients = true; }
            x => panic!("unknown arg {}", x),
        }
        i += 1;
    }
    a
}

fn rand_scalar() -> Scalar { Scalar::random(&mut OsRng) }
fn rand_bit() -> bool { (OsRng.next_u32() & 1) == 1 }

fn prove_bit(com: &CurveCommitment, v: bool, s: Scalar) -> ProofScalar {
    if v { com.create_proof_1(s) } else { com.create_proof_0(s) }
}

// Run f over 0..n split across T threads; collect results in order.
fn par_map<T: Send, F: Fn(usize) -> T + Sync>(n: usize, t: usize, f: F) -> Vec<T> {
    if t <= 1 { return (0..n).map(|i| f(i)).collect(); }
    let chunk = (n + t - 1) / t;
    let f = &f;
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..t).map(|w| {
            sc.spawn(move || {
                let lo = (w * chunk).min(n);
                let hi = ((w + 1) * chunk).min(n);
                (lo..hi).map(|i| f(i)).collect::<Vec<T>>()
            })
        }).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

fn main() {
    let a = parse();
    // Official public parameters (see report: should be hash-to-curve with domain separation).
    let h = RistrettoPoint::from_uniform_bytes(b"this is another secret that should never be disclosed to anyone ");
    let g = constants::RISTRETTO_BASEPOINT_POINT;
    let com = CurveCommitment::new(g, h);
    let board = Board::new(g, h);
    let one = Scalar::one();
    let c11 = com.commit(one, one); // Com(1,1); flipped commitment = c11 - c (opens to (1-v, 1-s))
    let (d, nb, k_ser, n_cl, t) = (a.d, a.nb, a.nser, a.clients, a.threads);
    let ncoins = d * nb;

    // ---------------- Clients ----------------
    // shares[i][j][k] = (x, r); coms[i][j][k]
    let mut t_client = 0.0f64; // per-client prove time (avg)
    let mut t_srv_open = 0.0f64; // per server, all clients: share-opening checks
    let mut t_ver_client = 0.0f64; // verifier, all clients: OR verify + one-hot check
    let mut agg_x = vec![vec![Scalar::zero(); d]; k_ser];
    let mut agg_r = vec![vec![Scalar::zero(); d]; k_ser];
    let mut agg_c = vec![vec![RistrettoPoint::default(); d]; k_ser];
    let mut true_count = vec![0u64; d];
    if !a.skip_clients && n_cl > 0 {
        let mut all = Vec::with_capacity(n_cl);
        let t0 = Instant::now();
        for _ in 0..n_cl {
            let hot = (OsRng.next_u64() as usize) % d;
            let mut sh = vec![vec![(Scalar::zero(), Scalar::zero()); k_ser]; d];
            let mut cs = vec![vec![RistrettoPoint::default(); k_ser]; d];
            let mut proofs = Vec::with_capacity(d);
            let mut rtot = Scalar::zero();
            for j in 0..d {
                let x = if j == hot { one } else { Scalar::zero() };
                let mut xs = Scalar::zero();
                let mut rs = Scalar::zero();
                for k in 0..k_ser {
                    let (xk, rk) = if k + 1 < k_ser { (rand_scalar(), rand_scalar()) } else { (x - xs, rand_scalar()) };
                    xs += xk; rs += rk;
                    sh[j][k] = (xk, rk);
                    cs[j][k] = com.commit(xk, rk);
                }
                rtot += rs;
                proofs.push(prove_bit(&com, j == hot, rs)); // statement: Com(x_j, sum_k r) = sum_k c_{j,k}
            }
            all.push((hot, sh, cs, proofs, rtot));
        }
        t_client = t0.elapsed().as_secs_f64() / n_cl as f64;

        // Server 0 checks its share openings (cost identical for every server).
        let t0 = Instant::now();
        for (_, sh, cs, _, _) in &all {
            for j in 0..d { assert!(com.open(sh[j][0].0, sh[j][0].1, cs[j][0])); }
        }
        t_srv_open = t0.elapsed().as_secs_f64();

        // Verifier: OR-proof on sum_k c_{j,k}, one-hot check.
        let t0 = Instant::now();
        for (_, _, cs, proofs, rtot) in &all {
            let mut tot = RistrettoPoint::default();
            for j in 0..d {
                let cj: RistrettoPoint = cs[j].iter().fold(RistrettoPoint::default(), |acc, c| acc + c);
                assert_eq!(cj, proofs[j].com); // FIX: bind proof statement to published share commitments
                assert!(board.verify(&proofs[j]));
                tot += cj;
            }
            assert_eq!(tot, com.commit(one, *rtot));
        }
        t_ver_client = t0.elapsed().as_secs_f64();

        for (hot, sh, cs, _, _) in &all {
            true_count[*hot] += 1;
            for j in 0..d { for k in 0..k_ser {
                agg_x[k][j] += sh[j][k].0; agg_r[k][j] += sh[j][k].1; agg_c[k][j] += cs[j][k];
            }}
        }
    }

    // ---------------- Server 0: private coins + OR proofs ----------------
    let t0 = Instant::now();
    let priv_coins: Vec<(bool, Scalar, ProofScalar)> = par_map(ncoins, t, |_| {
        let v = rand_bit(); let s = rand_scalar(); let p = prove_bit(&com, v, s); (v, s, p)
    });
    let t_prove = t0.elapsed().as_secs_f64();

    // ---------------- Verifier: OR verification ----------------
    let t0 = Instant::now();
    let oks: Vec<bool> = par_map(ncoins, t, |i| board.verify(&priv_coins[i].2));
    assert!(oks.iter().all(|x| *x));
    let t_verify = t0.elapsed().as_secs_f64();

    // ---------------- Morra (after c' is fixed) ----------------
    // percoin: Alg.1 per coin between server and verifier; each party commits to a fresh
    // m, then both open; each party checks the other's opening (1 commit each).
    let (t_morra_srv, t_morra_ver, coins): (f64, f64, Vec<bool>);
    if !a.morra_seed {
        let t0 = Instant::now();
        let srv: Vec<(Scalar, Scalar, RistrettoPoint)> = par_map(ncoins, t, |_| { let m = rand_scalar(); let r = rand_scalar(); (m, r, com.commit(m, r)) });
        let ver: Vec<(Scalar, Scalar, RistrettoPoint)> = (0..ncoins).map(|_| { let m = rand_scalar(); let r = rand_scalar(); (m, r, RistrettoPoint::default()) }).collect();
        let t_s1 = t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        let ver: Vec<(Scalar, Scalar, RistrettoPoint)> = par_map(ncoins, t, |i| { let (m, r, _) = ver[i]; (m, r, com.commit(m, r)) });
        let t_v1 = t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        let ok: Vec<bool> = par_map(ncoins, t, |i| com.open(ver[i].0, ver[i].1, ver[i].2)); // server checks verifier opening
        assert!(ok.iter().all(|x| *x));
        let t_s2 = t0.elapsed().as_secs_f64();
        let t0 = Instant::now();
        let ok: Vec<bool> = par_map(ncoins, t, |i| com.open(srv[i].0, srv[i].1, srv[i].2)); // verifier checks server opening
        assert!(ok.iter().all(|x| *x));
        let t_v2 = t0.elapsed().as_secs_f64();
        coins = (0..ncoins).map(|i| (srv[i].0 + ver[i].0).to_bytes()[0] & 1 == 1).collect();
        t_morra_srv = t_s1 + t_s2; t_morra_ver = t_v1 + t_v2;
    } else {
        // seed: one Morra instance on a 256-bit seed, expanded with SHA3-256(seed||ctr).
        let t0 = Instant::now();
        let (ms, rs) = (rand_scalar(), rand_scalar()); let cs = com.commit(ms, rs);
        let (mv, rv) = (rand_scalar(), rand_scalar()); let cv = com.commit(mv, rv);
        assert!(com.open(mv, rv, cv) && com.open(ms, rs, cs));
        let seed = (ms + mv).to_bytes();
        let mut out = Vec::with_capacity(ncoins);
        let mut ctr: u64 = 0;
        while out.len() < ncoins {
            let mut hsh = Sha3_256::new();
            hsh.update(b"VDBM-morra-expand"); hsh.update(seed); hsh.update(ctr.to_le_bytes());
            let blk: [u8; 32] = hsh.finalize().into();
            for byte in blk.iter() { for bit in 0..8 { if out.len() < ncoins { out.push((byte >> bit) & 1 == 1); } } }
            ctr += 1;
        }
        coins = out;
        let tt = t0.elapsed().as_secs_f64();
        t_morra_srv = tt; t_morra_ver = tt; // both parties do the same work
    }

    // ---------------- Server: output ----------------
    let t0 = Instant::now();
    let mut y = agg_x[0].clone();
    let mut z = agg_r[0].clone();
    let mut noise = vec![0u64; d];
    for i in 0..ncoins {
        let j = i / nb;
        let (v, s, _) = &priv_coins[i];
        let (vh, sh) = if coins[i] { (!*v, one - s) } else { (*v, *s) };
        if vh { y[j] += one; noise[j] += 1; }
        z[j] += sh;
    }
    let t_out = t0.elapsed().as_secs_f64();

    // ---------------- Verifier: final check ----------------
    let t0 = Instant::now();
    let mut acc = agg_c[0].clone();
    for i in 0..ncoins {
        let c = priv_coins[i].2.com;
        acc[i / nb] += if coins[i] { c11 - c } else { c };
    }
    for j in 0..d { assert_eq!(acc[j], com.commit(y[j], z[j]), "final check failed at dim {}", j); }
    let t_check = t0.elapsed().as_secs_f64();

    // Communication (bytes), server 0 -> verifier (and Morra peer):
    //  compact proof per coin: c' + (e0,e1,v0,v1) = 5*32 = 160 B (d0,d1 recomputable, e = H(.))
    //  as-implemented ProofScalar: 3 points + 5 scalars = 256 B
    //  Morra percoin: commitment + opening (m,r) = 96 B per coin (each direction)
    let morra_b = if a.morra_seed { 96 } else { 96 * ncoins };
    let comm_srv_compact = 160 * ncoins + morra_b + 64 * d;
    let comm_srv_impl = 256 * ncoins + morra_b + 64 * d;
    // client: to each server d*(x,r) = 64 B/dim; public: K*d commitments + d proofs (160 B) + R (32 B)
    let comm_client = k_ser * d * 64 + k_ser * d * 32 + d * 160 + 32;
    let _ = (&true_count, &noise);

    if a.header {
        println!("d,nb,nser,clients,threads,morra,ncoins_per_server,prover_orproof_s,prover_morra_s,prover_output_s,prover_total_s,verifier_orverify_s,verifier_morra_s,verifier_check_s,verifier_total_per_server_s,server_client_opencheck_s,verifier_client_s,client_prove_s,comm_server_compact_kb,comm_server_asimpl_kb,comm_client_kb,us_per_coin_prove,us_per_coin_verify");
    }
    let pt = t_prove + t_morra_srv + t_out;
    let vt = t_verify + t_morra_ver + t_check;
    println!("{},{},{},{},{},{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.3},{:.3},{:.3},{:.2},{:.2}",
        d, nb, k_ser, n_cl, t, if a.morra_seed { "seed" } else { "percoin" }, ncoins,
        t_prove, t_morra_srv, t_out, pt, t_verify, t_morra_ver, t_check, vt,
        t_srv_open, t_ver_client, t_client,
        comm_srv_compact as f64 / 1024.0, comm_srv_impl as f64 / 1024.0, comm_client as f64 / 1024.0,
        1e6 * t_prove / ncoins as f64, 1e6 * t_verify / ncoins as f64);
}
