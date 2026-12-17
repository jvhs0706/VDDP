#!/usr/bin/env python3
"""User-space network emulator (no root): TCP relay with one-way delay and a
shared per-direction bandwidth cap, for emp NetIO's `threads` parallel
connections.

    netem_proxy.py --listen-base Q --target-base P --n K --rtt-ms R --mbps B

The prover (emp ALICE, the NetIO server) listens on P..P+K-1; the verifier
connects to Q..Q+K-1; the proxy forwards Q+i <-> P+i.  Each chunk read at time
a on one side is serialised on the shared link of its direction
(start = max(a, link_free); link_free = start + 8*len/B) and delivered at
link_free + R/2.  Precise sleeps use time.sleep (~50-100 us jitter), so this
is good for RTT >= ~1 ms.  Writes the run's byte/chunk counts to --stats.
"""
import argparse
import json
import queue
import signal
import socket
import sys
import threading
import time


class Link:
    def __init__(self, bps):
        self.bps = bps
        self.free = 0.0
        self.lock = threading.Lock()
        self.bytes = 0
        self.chunks = 0

    def schedule(self, nbytes, arrival):
        with self.lock:
            start = max(arrival, self.free)
            self.free = start + (8.0 * nbytes / self.bps if self.bps else 0.0)
            self.bytes += nbytes
            self.chunks += 1
            return self.free


def pump(src, dst, link, owd, stop):
    q = queue.Queue()

    def reader():
        try:
            while True:
                data = src.recv(1 << 20)
                if not data:
                    break
                t = link.schedule(len(data), time.monotonic()) + owd
                q.put((t, data))
        except OSError:
            pass
        q.put((None, None))

    def writer():
        try:
            while True:
                t, data = q.get()
                if data is None:
                    break
                d = t - time.monotonic()
                if d > 0:
                    time.sleep(d)
                dst.sendall(data)
        except OSError:
            pass
        try:
            dst.shutdown(socket.SHUT_WR)
        except OSError:
            pass

    th = [threading.Thread(target=reader, daemon=True),
          threading.Thread(target=writer, daemon=True)]
    for x in th:
        x.start()
    return th


def connect_retry(host, port, timeout=120):
    t0 = time.time()
    while True:
        try:
            s = socket.create_connection((host, port))
            s.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
            return s
        except OSError:
            if time.time() - t0 > timeout:
                raise
            time.sleep(0.01)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--listen-base", type=int, required=True)
    ap.add_argument("--target-base", type=int, required=True)
    ap.add_argument("--target-host", default="127.0.0.1")
    ap.add_argument("--n", type=int, default=1)
    ap.add_argument("--rtt-ms", type=float, default=0.0)
    ap.add_argument("--mbps", type=float, default=0.0, help="0 = unlimited")
    ap.add_argument("--stats", default=None)
    a = ap.parse_args()
    owd = a.rtt_ms / 2000.0
    bps = a.mbps * 1e6
    up, down = Link(bps), Link(bps)  # verifier->prover, prover->verifier
    stop = threading.Event()
    threads = []
    listeners = []
    for i in range(a.n):
        ls = socket.socket()
        ls.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        ls.bind(("127.0.0.1", a.listen_base + i))
        ls.listen(1)
        listeners.append(ls)
    print("READY", flush=True)

    def serve(i):
        c, _ = listeners[i].accept()
        c.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        s = connect_retry(a.target_host, a.target_base + i)
        threads.extend(pump(c, s, up, owd, stop))
        threads.extend(pump(s, c, down, owd, stop))

    acc = [threading.Thread(target=serve, args=(i,)) for i in range(a.n)]
    for x in acc:
        x.start()
    for x in acc:
        x.join()
    for x in list(threads):
        x.join()
    if a.stats:
        json.dump(dict(v2p_bytes=up.bytes, v2p_chunks=up.chunks,
                       p2v_bytes=down.bytes, p2v_chunks=down.chunks),
                  open(a.stats, "w"))


if __name__ == "__main__":
    main()
