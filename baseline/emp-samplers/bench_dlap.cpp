// Benchmark harness: one server's discrete Laplace noise over d = N histogram
// bins using the cumulative-distribution lookup sampler of Pang et al.
// ("Noisette: Certifying Differential Privacy Mechanisms Efficiently",
// IACR ePrint 2026/074) on emp-zk (QuickSilver).
//
//   bench_dlap <party 1|2> <port> <table_file> <N> <threads> <ip>
//              [width=32] [dump_prefix|-] [data_seed=1]
//
// Phases (each party records wall time, process CPU time, bytes sent/received,
// and channel direction switches):
//   setup   : setup_zk_bool + F2k sVOLE setup for authenticated table lookup.
//   online  : P commits aggregated histogram x, both parties run public-coin
//             randomness + CDF lookup + range checks + sign, and reveal y = x + e.
//   finalize: deferred F2k multiplication, AND-gate, and reveal-MAC checks.
#include "cdf_lookup_sampler.h"
#include <chrono>
#include <ctime>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace emp;
typedef unsigned __int128 u128_t;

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

static u128_t parse_u128(const std::string &s) {
  u128_t v = 0;
  for (char c : s) {
    if (c < '0' || c > '9')
      error("invalid u128");
    v = v * 10 + (c - '0');
  }
  return v;
}

struct Snap {
  double wall, cpu;
  uint64_t sent, rcvd, turns, turns0, flushes;
};

int main(int argc, char **argv) {
  if (argc < 7) {
    std::cerr << "usage: bench_dlap party port table N threads ip [width] "
                 "[dump_prefix|-] [data_seed]\n";
    return 2;
  }
  int party = atoi(argv[1]), port = atoi(argv[2]);
  std::string table_file = argv[3];
  size_t N = atol(argv[4]);
  int threads = atoi(argv[5]);
  const char *ip = argv[6];
  int width = argc > 7 ? atoi(argv[7]) : 32;
  std::string dump = argc > 8 ? argv[8] : "-";
  uint64_t data_seed = argc > 9 ? atoll(argv[9]) : 1;

  std::ifstream tf(table_file);
  if (!tf)
    error("cannot open table");
  size_t nbits, rows, val_sz;
  tf >> nbits >> rows >> val_sz;
  std::vector<u128_t> probs(rows);
  std::vector<int64_t> vals(rows);
  for (size_t i = 0; i < rows; ++i) {
    std::string p;
    int64_t v;
    tf >> p >> v;
    probs[i] = parse_u128(p);
    vals[i] = v;
  }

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
  CDFLookupSampler<IO> *sd = new CDFLookupSampler<IO>(party);
  sync_zk_bool<IO>();
  Snap s_f2k = snap();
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

  ZKBoolCircExec<IO> *exec = (ZKBoolCircExec<IO> *)(CircuitExecution::circ_exec);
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

  Integer *noise = new Integer[N];
  sd->sample128(probs.data(), vals.data(), rows, nbits, val_sz, N, noise, 1);
  Snap s_sample = snap();
  uint64_t and_sample = exec->num_and();

  std::vector<int64_t> y(N), e(N);
  for (size_t i = 0; i < N; ++i) {
    Integer ne = noise[i];
    ne.resize(width, true);
    if (dump != "-")
      e[i] = noise[i].reveal<int64_t>(ALICE);
    Integer Y = X[i] + ne;
    y[i] = Y.reveal<int64_t>(PUBLIC);
  }
  sync_zk_bool<IO>();
  Snap s2 = snap();
  uint64_t and_end = exec->num_and();
  size_t lookup_muls = sd->sampler->lookup_muls;
  size_t f2k_used = sd->sampler->ostriple->authf2k_cnt;
  int64_t f2k_buf = sd->sampler->ostriple->BUFFER_SZ;
  size_t pirand_rounds = sd->sampler->pi_rand_rounds;
  int64_t and_check_cnt = exec->ostriple->check_cnt;
  int64_t and_check_sz = exec->ostriple->CHECK_SZ;

  delete sd;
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
            << "\",\"N\":" << N << ",\"rows\":" << rows << ",\"n_bits\":" << nbits
            << ",\"val_sz\":" << val_sz << ",\"width\":" << width
            << ",\"threads\":" << threads << ",\"cheated\":" << (cheated ? 1 : 0)
            << ",\"and_gates_commit\":" << (and_commit - and0)
            << ",\"and_gates_sample\":" << (and_sample - and_commit)
            << ",\"and_gates_add_reveal\":" << (and_end - and_sample)
            << ",\"f2k_lookup_muls\":" << lookup_muls
            << ",\"f2k_buffer_used\":" << f2k_used << ",\"f2k_buffer_sz\":" << f2k_buf
            << ",\"and_check_pending\":" << and_check_cnt
            << ",\"and_check_sz\":" << and_check_sz
            << ",\"pi_rand_rounds\":" << pirand_rounds << ","
            << ph("setup_zk", s0, s_zk) << "," << ph("setup_f2k", s_zk, s_f2k) << ","
            << ph("barrier", s_f2k, s1) << "," << ph("setup", s0, s_f2k) << ","
            << ph("commit_x", s1, s_commit) << ","
            << ph("sample", s_commit, s_sample) << ","
            << ph("add_reveal", s_sample, s2) << "," << ph("online", s1, s2) << ","
            << ph("finalize", s2, s3) << "," << ph("total", s0, s3) << "}"
            << std::endl;
  delete[] noise;
  delete[] X;
  for (int i = 0; i < threads; ++i)
    delete ios[i];
  return cheated ? 3 : 0;
}
