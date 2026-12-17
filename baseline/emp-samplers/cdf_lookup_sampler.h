#ifndef VDDP_CDF_LOOKUP_SAMPLER_H
#define VDDP_CDF_LOOKUP_SAMPLER_H

// Cumulative-distribution table-lookup discrete Laplace sampler on emp-zk
// (QuickSilver), implementing the table-lookup construction of Pang et al.,
// "Noisette: Certifying Differential Privacy Mechanisms Efficiently"
// (IACR ePrint 2026/074), adapted to public-coin distributed randomness:
//   1. Public-coin randomness (pi_rand): the prover commits private bits r_P,
//      flushes, receives a fresh verifier seed s, and sets coins = r_P XOR PRG(s).
//   2. Inverse-CDF lookup + QuickSilver polynomial-product multiset check over
//      F_{2^128} (F2kOSTriple) with per-sample range checks pMin <= U <= pMax.
//   3. Fair sign application from authenticated coin bits.

#include "emp-tool/emp-tool.h"
#include "emp-zk/emp-zk.h"
#include <algorithm>
#include <cstdint>
#include <future>
#include <iostream>
#include <vector>

using namespace emp;

// Subclass of F2kOSTriple that binds F_{2^128} multiplication corrections into
// the Fiat-Shamir transcript hash and records batch-check failures in CheatRecord.
template <typename IO> class CheckedF2kOSTriple : public F2kOSTriple<IO> {
public:
  using F2kOSTriple<IO>::F2kOSTriple;

  ~CheckedF2kOSTriple() { flush_mul_checks(); }

  void compute_mul_checked(block &valc, block &macc, block vala, block maca,
                           block valb, block macb) {
    if (this->check_cnt == this->BUFFER_SZ)
      flush_mul_checks();
    if (this->authf2k_cnt == this->BUFFER_SZ) {
      this->pre_f2k_buffer_refill();
      this->authf2k_cnt = 0;
    }
    this->andgate_buffer_left_val[this->check_cnt] = vala;
    this->andgate_buffer_left_mac[this->check_cnt] = maca;
    this->andgate_buffer_rght_val[this->check_cnt] = valb;
    this->andgate_buffer_rght_mac[this->check_cnt] = macb;

    block d;
    if (this->party == ALICE) {
      gfmul(vala, valb, &valc);
      d = valc ^ this->auth_buffer_val[this->authf2k_cnt];
      this->auth_buffer_val[this->authf2k_cnt] = valc;
      this->io->send_data(&d, sizeof(block));
      this->io->hash.put(&d, sizeof(block));
    } else {
      this->io->recv_data(&d, sizeof(block));
      this->io->hash.put(&d, sizeof(block));
      gfmul(d, this->delta, &d);
      this->auth_buffer_mac[this->authf2k_cnt] ^= d;
    }
    macc = this->auth_buffer_mac[this->authf2k_cnt];
    this->check_cnt++;
    this->authf2k_cnt++;
  }

  void flush_mul_checks() {
    if (this->check_cnt == 0)
      return;
    this->io->flush();
    block seed = this->io->get_hash_block();
    std::vector<std::future<void>> fut;

    int share_seed_n = this->threads;
    block *share_seed = new block[share_seed_n];
    PRG(&seed).random_block(share_seed, share_seed_n);

    uint32_t task_base, leftover;
    if (this->check_cnt < this->threads) {
      task_base = 0;
      leftover = this->check_cnt;
    } else {
      task_base = this->check_cnt / this->threads;
      leftover = task_base + (this->check_cnt % task_base);
    }
    uint32_t start = 0;
    block *sum = new block[2 * this->threads];
    for (int i = 0; i < this->threads - 1; ++i) {
      fut.push_back(this->pool->enqueue([this, sum, i, start, task_base, share_seed]() {
        this->andgate_correctness_check(sum, i, start, task_base, share_seed[i]);
      }));
      start += task_base;
    }
    this->andgate_correctness_check(sum, this->threads - 1, start, leftover,
                                    share_seed[this->threads - 1]);
    for (auto &f : fut)
      f.get();

    block ope_data[128];
    this->ferret->rcot(ope_data, 128);
    if (this->party == ALICE) {
      uint64_t ch_bits[2];
      for (int i = 0; i < 2; ++i) {
        ch_bits[i] = getLSB(ope_data[64 * i + 63]) ? 1 : 0;
        for (int j = 62; j >= 0; --j) {
          ch_bits[i] <<= 1;
          if (getLSB(ope_data[64 * i + j]))
            ch_bits[i]++;
        }
      }
      block A_star[2];
      A_star[1] = makeBlock(ch_bits[1], ch_bits[0]);
      this->pack.packing(A_star, ope_data);
      for (int i = 0; i < this->threads; ++i) {
        A_star[0] = A_star[0] ^ sum[2 * i];
        A_star[1] = A_star[1] ^ sum[2 * i + 1];
      }
      this->io->send_data(A_star, 2 * sizeof(block));
    } else {
      block B_star;
      this->pack.packing(&B_star, ope_data);
      for (int i = 0; i < this->threads; ++i)
        B_star = B_star ^ sum[i];
      block A_star[2];
      this->io->recv_data(A_star, 2 * sizeof(block));
      block W;
      gfmul(A_star[1], this->delta, &W);
      W = W ^ A_star[0];
      if (cmpBlock(&W, &B_star, 1) != 1) {
        std::cerr << "[cdf_lookup] F2k multiplication check failed\n";
        CheatRecord::put("emp_zk F2k multiplication batch check");
      }
    }
    this->io->flush();
    delete[] share_seed;
    delete[] sum;
    this->check_cnt = 0;
  }
};

template <typename IO> class CDFLookupCore {
public:
  typedef unsigned __int128 u128_t;

  int party = 0;
  size_t len = 0;
  int prob_sz = 0;
  int val_sz = 0;
  GaloisFieldPacking gp;
  IO *io = nullptr;
  block Delta;
  CheckedF2kOSTriple<IO> *ostriple = nullptr;
  PRG prg;
  size_t pi_rand_rounds = 0;
  size_t lookup_muls = 0;

  explicit CDFLookupCore(int _party) : party(_party) {
    ZKBoolCircExec<IO> *exec =
        (ZKBoolCircExec<IO> *)(CircuitExecution::circ_exec);
    io = exec->ostriple->io;
    Delta = exec->ostriple->delta;
    ostriple = new CheckedF2kOSTriple<IO>(party, exec->ostriple->threads,
                                          exec->ostriple->ios,
                                          exec->ostriple->ferret,
                                          exec->ostriple->pool);
  }

  ~CDFLookupCore() { delete ostriple; }

  static block u128_to_block(u128_t v) {
    return makeBlock((uint64_t)(v >> 64), (uint64_t)v);
  }

  static Integer int_from_u128(int width, u128_t v, int owner) {
    bool *b = new bool[width];
    for (int i = 0; i < width; ++i)
      b[i] = (i < 128) ? (bool)((v >> i) & 1) : false;
    Integer r;
    r.bits.resize(width);
    if (owner == PUBLIC) {
      for (int i = 0; i < width; ++i)
        r.bits[i] = Bit(b[i], PUBLIC);
    } else {
      ProtocolExecution::prot_exec->feed((block *)r.bits.data(), owner, b,
                                         width);
    }
    delete[] b;
    return r;
  }

  static uint64_t lower_bound_cdf(const u128_t *cdf, u128_t u, uint64_t n) {
    uint64_t lo = 0, hi = n - 1;
    while (lo < hi) {
      uint64_t mid = lo + (hi - lo) / 2;
      if (u <= cdf[mid])
        hi = mid;
      else
        lo = mid + 1;
    }
    return lo;
  }

  void pi_rand(Bit *out, bool *clear, size_t nbits) {
    bool *rp = new bool[nbits];
    memset(rp, 0, nbits);
    if (party == ALICE)
      prg.random_bool(rp, nbits);
    ProtocolExecution::prot_exec->feed((block *)out, ALICE, rp, nbits);
    io->flush();
    block s;
    if (party == BOB) {
      PRG fresh;
      fresh.random_block(&s, 1);
      io->send_block(&s, 1);
      io->flush();
    } else {
      io->recv_block(&s, 1);
    }
    pi_rand_rounds++;
    bool *y = new bool[nbits];
    PRG(&s).random_bool(y, nbits);
    for (size_t i = 0; i < nbits; ++i) {
      if (y[i])
        out[i] = !out[i];
      if (clear)
        clear[i] = rp[i] ^ y[i];
    }
    delete[] rp;
    delete[] y;
  }

  void pack_authenticated(block &mac, const Integer &prob_min,
                          const Integer &prob_max, const Integer &val,
                          block alpha, block alpha2) {
    block res1, res2, res3;
    vector_inn_prdt_sum_red(&res1, (block *)(prob_min.bits.data()), gp.base,
                            prob_sz + 1);
    vector_inn_prdt_sum_red(&res2, (block *)(prob_max.bits.data()), gp.base,
                            prob_sz + 1);
    vector_inn_prdt_sum_red(&res3, (block *)(val.bits.data()), gp.base,
                            val_sz + 1);
    gfmul(alpha2, res3, &res3);
    gfmul(alpha, res2, &res2);
    mac = res1 ^ res2 ^ res3;
  }

  static block pack_public(u128_t prob_min, u128_t prob_max, u128_t value,
                           block alpha, block alpha2) {
    block ret, tmp;
    gfmul(alpha2, u128_to_block(value), &ret);
    gfmul(alpha, u128_to_block(prob_max), &tmp);
    return ret ^ tmp ^ u128_to_block(prob_min);
  }

  void sample128(const u128_t *probs, const int64_t *vals, size_t n,
                 size_t prob_sz_in, size_t val_sz_in, size_t num,
                 Integer *selected, bool unsign = false, size_t extra_bits = 0,
                 Bit *extra = nullptr) {
    if (prob_sz_in < 1 || prob_sz_in > 126 || val_sz_in < 1 || val_sz_in > 126)
      error("[sample128] unsupported bit widths");
    if (probs[n - 1] != ((((u128_t)1) << prob_sz_in) - 1))
      error("[sample128] final CDF entry must equal 2^prob_sz - 1");
    for (size_t i = 0; i < n; ++i) {
      if (vals[i] < 0 ||
          (val_sz_in < 63 && vals[i] >= (int64_t(1) << val_sz_in)))
        error("[sample128] table value out of range");
      if (i > 0 && probs[i] < probs[i - 1])
        error("[sample128] CDF is not non-decreasing");
    }
    prob_sz = (int)prob_sz_in;
    val_sz = (int)val_sz_in;
    len = n;

    size_t nU = num * prob_sz_in;
    size_t nS = unsign ? 0 : num;
    size_t total = nU + nS + extra_bits;
    Bit *rbits = new Bit[total];
    bool *rclear = new bool[total];
    memset(rclear, 0, total);
    pi_rand(rbits, rclear, total);

    std::vector<uint64_t> indices(num, 0);
    Integer *U = new Integer[num];
    for (size_t i = 0; i < num; ++i) {
      U[i].bits.resize(prob_sz + 1);
      u128_t u = 0;
      for (size_t j = 0; j < prob_sz_in; ++j) {
        U[i].bits[j] = rbits[i * prob_sz_in + j];
        if (rclear[i * prob_sz_in + j])
          u |= ((u128_t)1) << j;
      }
      U[i].bits[prob_sz] = Bit(false, PUBLIC);
      if (party == ALICE)
        indices[i] = lower_bound_cdf(probs, u, n);
    }
    for (size_t i = 0; i < num; ++i) {
      int64_t v = (party == ALICE) ? vals[indices[i]] : 0;
      selected[i] = int_from_u128(val_sz + 1, (u128_t)v, ALICE);
    }

    verify_lookup_and_ranges(indices, U, probs, vals, selected);

    if (!unsign) {
      for (size_t i = 0; i < num; ++i) {
        Bit sign = rbits[nU + i];
        selected[i] = selected[i].select(sign, -selected[i]);
      }
    }
    for (size_t i = 0; i < extra_bits; ++i)
      extra[i] = rbits[nU + nS + i];

    delete[] rbits;
    delete[] rclear;
    delete[] U;
  }

  void verify_lookup_and_ranges(const std::vector<uint64_t> &indices,
                                Integer *U, const u128_t *probs,
                                const int64_t *vals, Integer *selected_vals) {
    size_t num = indices.size();
    auto row_min = [&](uint64_t i) -> u128_t {
      return i == 0 ? (u128_t)0 : probs[i - 1] + 1;
    };

    Integer *pMin = new Integer[num];
    Integer *pMax = new Integer[num];
    for (size_t i = 0; i < num; ++i) {
      u128_t v1 = 0, v2 = 0;
      if (party == ALICE) {
        v1 = row_min(indices[i]);
        v2 = probs[indices[i]];
      }
      pMin[i] = int_from_u128(prob_sz + 1, v1, ALICE);
      pMax[i] = int_from_u128(prob_sz + 1, v2, ALICE);
    }

    // Commit sorted multiset union C = sort(T || S) before challenge derivation.
    size_t clen = num + len;
    std::vector<uint64_t> crow(clen, 0);
    if (party == ALICE) {
      std::vector<uint64_t> sidx(indices);
      std::sort(sidx.begin(), sidx.end());
      size_t a = 0, k = 0;
      for (size_t t = 0; t < clen; ++t) {
        if (k < sidx.size() && a > sidx[k]) {
          crow[t] = sidx[k];
          k++;
        } else {
          crow[t] = a;
          a++;
        }
      }
    }
    std::vector<Integer> Ca(clen), Cb(clen), Cc(clen);
    for (size_t t = 0; t < clen; ++t) {
      u128_t v1 = 0, v2 = 0, v3 = 0;
      if (party == ALICE) {
        v1 = row_min(crow[t]);
        v2 = probs[crow[t]];
        v3 = (u128_t)vals[crow[t]];
      }
      Ca[t] = int_from_u128(prob_sz + 1, v1, ALICE);
      Cb[t] = int_from_u128(prob_sz + 1, v2, ALICE);
      Cc[t] = int_from_u128(val_sz + 1, v3, ALICE);
    }

    io->flush();
    block seed = io->get_hash_block();
    block ch[3];
    PRG(&seed).random_block(ch, 3);
    block alpha = ch[0], beta = ch[1], gamma = ch[2];
    block alpha2;
    gfmul(alpha, alpha, &alpha2);

    std::vector<block> A(len), B(num), C(clen), BMacs(num), CMacs(clen);
    for (size_t i = 0; i < len; ++i)
      A[i] = pack_public(row_min(i), probs[i], (u128_t)vals[i], alpha, alpha2);
    for (size_t i = 0; i < num; ++i) {
      B[i] = A[indices[i]];
      pack_authenticated(BMacs[i], pMin[i], pMax[i], selected_vals[i], alpha,
                         alpha2);
    }
    for (size_t t = 0; t < clen; ++t) {
      C[t] = A[crow[t]];
      pack_authenticated(CMacs[t], Ca[t], Cb[t], Cc[t], alpha, alpha2);
    }

    Bit range_ok;
    for (size_t i = 0; i < num; ++i) {
      Bit b = U[i].geq(pMin[i]) & pMax[i].geq(U[i]);
      range_ok = (i == 0) ? b : (range_ok & b);
    }

    block gamma_beta, one = makeBlock(0, 1);
    gfmul(gamma, beta ^ one, &gamma_beta);
    block prod_g, prod_gmac, prod_a, prod_amac;
    vector_inn_prdt(prod_a, prod_amac, B, BMacs, gamma, B.size());
    block tmp = zero_block, t3 = zero_block;
    for (size_t i = 0; i + 1 < CMacs.size(); ++i) {
      compute_mul_const(tmp, t3, C[i + 1], CMacs[i + 1], beta);
      CMacs[i] = CMacs[i] ^ t3;
      C[i] = C[i] ^ tmp;
    }
    vector_inn_prdt(prod_g, prod_gmac, C, CMacs, gamma_beta, CMacs.size() - 1);
    lookup_muls += (B.size() - 1) + (CMacs.size() - 2);

    if (A.size() > 1) {
      block prod, y;
      for (size_t i = 0; i < A.size() - 1; ++i) {
        gfmul(A[i + 1], beta, &y);
        y = y ^ A[i] ^ gamma_beta;
        if (i == 0)
          prod = y;
        else
          gfmul(prod, y, &prod);
      }
      compute_mul_const(prod_a, prod_amac, prod_a, prod_amac, prod);
    }
    for (size_t i = 0; i < num; ++i)
      compute_mul_const(prod_a, prod_amac, prod_a, prod_amac, beta ^ one);

    bool cheat = !(range_ok.reveal<bool>(BOB));
    block dmac = prod_amac ^ prod_gmac;
    if (party == ALICE) {
      io->send_block(&dmac, 1);
    } else {
      block recv;
      io->recv_block(&recv, 1);
      cheat |= !cmpBlock(&recv, &dmac, 1);
      if (cheat) {
        std::cerr << "[cdf_lookup] lookup/range check failed\n";
        CheatRecord::put("cdf_lookup multiset/range check");
      }
    }
    delete[] pMin;
    delete[] pMax;
  }

  void vector_inn_prdt(block &val, block &mac, const std::vector<block> &X,
                       const std::vector<block> &Macs, block gamma,
                       size_t count) {
    block x = X[0] ^ gamma, m = Macs[0];
    if (party == BOB) {
      block gm;
      gfmul(gamma, Delta, &gm);
      m = m ^ gm;
    }
    for (size_t i = 1; i < count; ++i) {
      block xi = X[i] ^ gamma, mi = Macs[i];
      if (party == BOB) {
        block gm;
        gfmul(gamma, Delta, &gm);
        mi = mi ^ gm;
      }
      ostriple->compute_mul_checked(x, m, x, m, xi, mi);
    }
    val = x;
    mac = m;
  }

  void compute_mul_const(block &val, block &mac, block x, block m, block c) {
    if (party == ALICE)
      gfmul(x, c, &val);
    gfmul(m, c, &mac);
  }
};

template <typename IO> class CDFLookupSampler {
public:
  CDFLookupCore<IO> *sampler;
  typedef typename CDFLookupCore<IO>::u128_t u128_t;

  explicit CDFLookupSampler(int _party) {
    sampler = new CDFLookupCore<IO>(_party);
  }

  ~CDFLookupSampler() { delete sampler; }

  void sample128(const u128_t *probs, const int64_t *vals, size_t n,
                 size_t prob_sz, size_t val_sz, size_t num, Integer *selected,
                 int bucket_width = 1) {
    int pow = 0;
    while ((1 << pow) < bucket_width)
      ++pow;
    if (bucket_width < 1 || (1 << pow) != bucket_width)
      error("[CDFLookupSampler] bucket_width must be a power of two");

    size_t extra = num + num * (size_t)pow;
    Bit *ex = new Bit[extra];
    sampler->sample128(probs, vals, n, prob_sz, val_sz, num, selected,
                       /*unsign=*/true, extra, ex);
    Bit *sign_bits = ex;
    Bit *offset_bits = ex + num;

    Integer f(val_sz + 1, 0, PUBLIC);
    Integer zero_int(val_sz + 1, 0, PUBLIC);
    for (size_t i = 0; i < num; ++i) {
      if (pow > 0) {
        for (int j = 0; j < pow; ++j)
          f.bits[j] = offset_bits[i * pow + j];
        Bit b = selected[i].bits[0];
        Integer f_masked = zero_int.select(b, f);
        selected[i] = selected[i] + f_masked;
      }
      selected[i] = selected[i].select(sign_bits[i], -selected[i]);
    }
    delete[] ex;
  }
};

#endif
