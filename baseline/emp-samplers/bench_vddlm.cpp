// Benchmark harness: one server's discrete Laplace noise over d = N histogram
// bins using the VDDLM threshold-comparison sampling circuit (Algorithm 1),
// evaluated on the same emp-zk (QuickSilver, boolean) backend and harness as
// bench_dlap.cpp with identical setup, public-coin randomness, data commitment,
// addition, reveal, and measurement.
//
//   bench_vddlm <party 1|2> <port> <params_file> <N> <threads> <ip>
//               [width=32] [dump_prefix|-] [data_seed=1]
#include "emp-tool/emp-tool.h"
#include "emp-zk/emp-zk.h"
#include <chrono>
#include <ctime>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace emp;

class CNetIO : public NetIO {
public:
  int last = 0;
  uint64_t turns = 0, flushes = 0, sent = 0, rcvd = 0;
  CNetIO(const char *addr, int port, bool quiet) : NetIO(addr, port, quiet) {}
  void send_data(const void *d, size_t n) {
    last = 1;
    sent += n;
    NetIO::send_data(d, n);
  }
  void recv_data(void *d, size_t n) {
    if (last == 1)
      turns++;
    last = 2;
    rcvd += n;
    NetIO::recv_data(d, n);
  }
  void flush() {
    flushes++;
    NetIO::flush();
  }
};
typedef BoolIO<CNetIO> IO;

static double now_wall() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
static double now_cpu() {
  timespec ts;
  clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

struct Snap {
  double wall, cpu;
  uint64_t sent, rcvd, turns, turns0, flushes;
};

// Public-coin randomness: P commits fresh r_P and flushes; V replies with a
// fresh seed s; both expand y = PRG(s) and set [out] = [r_P] XOR y.
// Optional test-only hooks via VDDP_ATTACK (unset in benchmarks):
//   fixed_rp   : P commits r_P = 0 (must accept with unbiased noise from s).
//   force_zero : P flips 0-coins to 1 in its local view after s (must reject).
//   shift_y    : P flips LSB of y before reveal (must reject).
static std::string attack() {
  const char *a = getenv("VDDP_ATTACK");
  return a ? std::string(a) : std::string();
}

static size_t pi_rand_rounds = 0;
static void pi_rand(IO *io, int party, Bit *out, size_t nbits,
                    bool *clear = nullptr) {
  bool *rp = new bool[nbits];
  memset(rp, 0, nbits);
  if (party == ALICE && attack() != "fixed_rp") {
    PRG prg;
    prg.random_bool(rp, nbits);
  }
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

struct MaybeBit {
  bool is_const;
  bool val;
  Bit b;
};

static MaybeBit less_than_public(const Bit *V, size_t nu, uint64_t tau) {
  MaybeBit lt{true, false, Bit()};
  for (size_t k = 0; k < nu; ++k) {
    bool tk = (k < 64) && ((tau >> k) & 1);
    const Bit &v = V[k];
    if (tk) {
      if (lt.is_const)
        lt = lt.val ? MaybeBit{true, true, Bit()} : MaybeBit{false, false, !v};
      else
        lt = MaybeBit{false, false, !(v & !lt.b)};
    } else {
      if (lt.is_const)
        lt = lt.val ? MaybeBit{false, false, !v} : MaybeBit{true, false, Bit()};
      else
        lt = MaybeBit{false, false, (!v) & lt.b};
    }
  }
  return lt;
}

static Bit to_bit(const MaybeBit &m) {
  return m.is_const ? Bit(m.val, PUBLIC) : m.b;
}

int main(int argc, char **argv) {
  if (argc < 7) {
    std::cerr << "usage: bench_vddlm party port params N threads ip [width] "
                 "[dump_prefix|-] [data_seed]\n";
    return 2;
  }
  int party = atoi(argv[1]), port = atoi(argv[2]);
  std::string params_file = argv[3];
  size_t N = atol(argv[4]);
  int threads = atoi(argv[5]);
  const char *ip = argv[6];
  int width = argc > 7 ? atoi(argv[7]) : 32;
  std::string dump = argc > 8 ? argv[8] : "-";
  uint64_t data_seed = argc > 9 ? atoll(argv[9]) : 1;

  std::ifstream pf(params_file);
  if (!pf)
    error("cannot open params");
  size_t gamma;
  pf >> gamma;
  std::vector<size_t> nu(gamma);
  std::vector<uint64_t> tau(gamma);
  size_t coins_per_side = 0;
  for (size_t i = 0; i < gamma; ++i) {
    pf >> nu[i] >> tau[i];
    if (nu[i] == 0 || nu[i] > 127 || tau[i] == 0 ||
        (nu[i] < 64 && tau[i] >= (uint64_t(1) << nu[i])))
      error("bad (nu, tau)");
    coins_per_side += nu[i];
  }
  if ((int)gamma + 2 > width)
    error("width too small for gamma");
  const size_t coins_per_bin = 2 * coins_per_side;

  std::vector<CNetIO *> nets(threads);
  IO *ios[256];
  for (int i = 0; i < threads; ++i) {
    nets[i] = new CNetIO(party == ALICE ? nullptr : ip, port + i, true);
    ios[i] = new IO(nets[i], party == ALICE);
  }
  auto snap = [&]() {
    Snap s{now_wall(), now_cpu(), 0, 0, 0, nets[0]->turns, 0};
    for (int i = 0; i < threads; ++i) {
      s.sent += nets[i]->sent;
      s.rcvd += nets[i]->rcvd;
      s.turns += nets[i]->turns;
      s.flushes += nets[i]->flushes;
    }
    return s;
  };

  Snap s0 = snap();
  setup_zk_bool<IO>(ios, threads, party);
  sync_zk_bool<IO>();
  Snap s_zk = snap();
  Snap s_f2k = s_zk;
  ZKBoolCircExec<IO> *exec = (ZKBoolCircExec<IO> *)(CircuitExecution::circ_exec);
  IO *io = exec->ostriple->io;
  {
    char c = 1;
    if (party == ALICE) {
      ios[0]->send_data(&c, 1);
      ios[0]->flush();
      ios[0]->recv_data(&c, 1);
    } else {
      ios[0]->recv_data(&c, 1);
      ios[0]->send_data(&c, 1);
      ios[0]->flush();
    }
  }
  Snap s1 = snap();

  uint64_t and0 = exec->num_and();
  std::vector<int64_t> x(N, 0);
  if (party == ALICE) {
    std::mt19937_64 g(data_seed);
    for (size_t i = 0; i < N; ++i)
      x[i] = g() % 1000;
  }
  Integer *X = new Integer[N];
  for (size_t i = 0; i < N; ++i)
    X[i] = Integer(width, x[i], ALICE);
  Snap s_commit = snap();
  uint64_t and_commit = exec->num_and();

  const size_t total_coins = N * coins_per_bin;
  Bit *coins = new Bit[total_coins];
  bool *coin_clear = new bool[total_coins];
  pi_rand(io, party, coins, total_coins, coin_clear);
  if (party == ALICE && attack() == "force_zero") {
    for (size_t i = 0; i < total_coins; ++i)
      if (!coin_clear[i])
        coins[i] = !coins[i];
  }
  delete[] coin_clear;
  Integer *noise = new Integer[N];
  const int rlen = (int)gamma + 1;
  for (size_t j = 0; j < N; ++j) {
    const Bit *cj = coins + j * coins_per_bin;
    Integer Xc[2];
    for (int c = 0; c < 2; ++c) {
      Xc[c].bits.resize(rlen);
      size_t off = c * coins_per_side;
      for (size_t i = 0; i < gamma; ++i) {
        Xc[c].bits[i] = to_bit(less_than_public(cj + off, nu[i], tau[i]));
        off += nu[i];
      }
      Xc[c].bits[gamma] = Bit(false, PUBLIC);
    }
    noise[j] = Xc[0] - Xc[1];
  }
  Snap s_sample = snap();
  uint64_t and_sample = exec->num_and();

  std::vector<int64_t> y(N), e(N);
  for (size_t i = 0; i < N; ++i) {
    Integer ne = noise[i];
    ne.resize(width, true);
    if (dump != "-")
      e[i] = noise[i].reveal<int64_t>(ALICE);
    Integer Y = X[i] + ne;
    if (party == ALICE && attack() == "shift_y")
      Y.bits[0] = !Y.bits[0];
    y[i] = Y.reveal<int64_t>(PUBLIC);
  }
  sync_zk_bool<IO>();
  Snap s2 = snap();
  uint64_t and_end = exec->num_and();
  int64_t and_check_cnt = exec->ostriple->check_cnt;
  int64_t and_check_sz = exec->ostriple->CHECK_SZ;

  bool cheated = finalize_zk_bool<IO>();
  Snap s3 = snap();

  if (dump != "-") {
    std::ofstream o(dump + (party == ALICE ? ".prover" : ".verifier"));
    for (size_t i = 0; i < N; ++i) {
      if (party == ALICE)
        o << x[i] << " " << e[i] << " " << y[i] << "\n";
      else
        o << y[i] << "\n";
    }
  }

  auto ph = [&](const char *name, const Snap &a, const Snap &b) {
    std::ostringstream ss;
    ss << "\"" << name << "\":{\"wall_s\":" << (b.wall - a.wall)
       << ",\"cpu_s\":" << (b.cpu - a.cpu) << ",\"sent_B\":" << (b.sent - a.sent)
       << ",\"rcvd_B\":" << (b.rcvd - a.rcvd)
       << ",\"turns_all\":" << (b.turns - a.turns)
       << ",\"turns_ch0\":" << (b.turns0 - a.turns0)
       << ",\"flushes\":" << (b.flushes - a.flushes) << "}";
    return ss.str();
  };
  std::cout.precision(6);
  std::cout << "RESULT {\"party\":\"" << (party == ALICE ? "prover" : "verifier")
            << "\",\"sampler\":\"vddlm\",\"N\":" << N << ",\"rows\":0"
            << ",\"gamma\":" << gamma << ",\"coins_per_bin\":" << coins_per_bin
            << ",\"width\":" << width << ",\"threads\":" << threads
            << ",\"cheated\":" << (cheated ? 1 : 0)
            << ",\"and_gates_commit\":" << (and_commit - and0)
            << ",\"and_gates_sample\":" << (and_sample - and_commit)
            << ",\"and_gates_add_reveal\":" << (and_end - and_sample)
            << ",\"f2k_lookup_muls\":0,\"f2k_buffer_used\":0,\"f2k_buffer_sz\":0"
            << ",\"and_check_pending\":" << and_check_cnt
            << ",\"and_check_sz\":" << and_check_sz
            << ",\"pi_rand_rounds\":" << pi_rand_rounds << ","
            << ph("setup_zk", s0, s_zk) << "," << ph("setup_f2k", s_zk, s_f2k) << ","
            << ph("barrier", s_f2k, s1) << "," << ph("setup", s0, s_f2k) << ","
            << ph("commit_x", s1, s_commit) << ","
            << ph("sample", s_commit, s_sample) << ","
            << ph("add_reveal", s_sample, s2) << "," << ph("online", s1, s2) << ","
            << ph("finalize", s2, s3) << "," << ph("total", s0, s3) << "}"
            << std::endl;
  delete[] coins;
  delete[] noise;
  delete[] X;
  for (int i = 0; i < threads; ++i)
    delete ios[i];
  return cheated ? 3 : 0;
}
