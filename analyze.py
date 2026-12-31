#!/usr/bin/env python3
"""Incremental analysis of Patoshi re-mining output.

Tests whether each mining thread restarts at the TOP of its punit range and
decrements, versus starting at a random (or continued) position.

Rationale: a punit holds a difficulty-1 solution only ~3.8% of the time, so a
thread sweeps its range many times per block, re-rolling nTime between passes.
Each roll gives a fresh solution set.  The header we hold is the FINAL nTime,
so the solutions we enumerate are those of the winning pass.  If that pass
began at the top of the punit and decremented, the real nonce must be the
HIGHEST solution in its punit -- no solution may sit above it.

  Test 1 (robust)      : among same-punit extras, are they all BELOW the real
                         nonce?  Null (random start) = 50/50.
  Test 2 (lockstep)    : if all 5 threads start at the top together, they share
                         an offset at every instant, so the real nonce should
                         have the MAXIMUM offset-within-punit across all five
                         real punits.  Null = uniform rank.

Group 1 is Patoshi's gap; no thread mined there, so its solutions are excluded
from both tests and reported separately.
"""
import sys, math, os, time
from functools import lru_cache
from collections import defaultdict

PUNIT = 0x4000 * 10**4
# Beside this script in the repo. python3 -I keeps the script directory off
# sys.path, so resolve it from __file__ rather than relying on the cwd.
import os as _os
HEADERS = _os.environ.get("REMINE_HEADERS") or _os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "headers.dat")
# organofcorti NPW 16.7 total hashrates; thread counts from our partition table
ERAS = [("Feb-Jun 2009", 0, 1243814400, 4.350, 5.0),
        ("Jun-Oct 2009", 1243814400, 1254355200, 2.617, 3.5),
        ("Oct 2009+",    1254355200, 1<<62,     1.000, 2.0)]
REAL_GROUPS = {0, 2, 3, 4, 5}
GAP_GROUP = 1


_HDR = None
def block_time(b):
    global _HDR
    if _HDR is None:
        try: _HDR = open(HEADERS,'rb').read()
        except OSError: _HDR = b""
    if not _HDR or (b+1)*80 > len(_HDR): return None
    return int.from_bytes(_HDR[b*80+68:b*80+72], 'little')


def era_of(b):
    t = block_time(b)
    if t is None: return None
    for e in ERAS:
        if e[1] <= t < e[2]: return e
    return None


def load(csv_path, done_path):
    done = set()
    if os.path.exists(done_path):
        with open(done_path) as f:
            for line in f:
                line = line.strip()
                if line.isdigit():
                    done.add(int(line))
    blocks = defaultdict(list)
    with open(csv_path) as f:
        for line in f:
            p = line.rstrip("\n").split(",")
            if len(p) != 6:
                continue                      # torn final line
            try:
                b, _outer, match, S, _lsb, grp = (int(x) for x in p)
            except ValueError:
                continue
            if done and b not in done:
                continue                      # block still in flight
            blocks[b].append((S, match, grp))
    return blocks, done


def binom_p(k, n):
    """Exact two-sided binomial p-value for k successes in n, p=0.5."""
    if n == 0:
        return 1.0
    k = min(k, n - k)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / 2.0 ** n
    return min(1.0, 2 * tail)


def z_to_p(z):
    """Two-sided p-value from a z-score."""
    return math.erfc(abs(z) / math.sqrt(2))


def fmt_p(p):
    if p == 0:
        return "< 1e-300"
    if p < 1e-4:
        return f"{p:.2e}"
    return f"{p:.4f}"


def analyse(blocks):
    n_blocks = len(blocks)
    no_real = 0
    gap_hits = 0
    gap_blocks = 0

    # Test 1
    t1_below = t1_above = 0
    t1_blocks = 0
    # Test 2
    t2_is_max = 0
    t2_exp = 0.0
    t2_var = 0.0
    t2_blocks = 0
    t2_ranks = []
    overshoots = []
    t2x_is_max = 0; t2x_exp = 0.0; t2x_var = 0.0; t2x_blocks = 0

    for b, sols in blocks.items():
        real = [s for s in sols if s[1] == 1]
        g = [s for s in sols if s[2] == GAP_GROUP]
        if g:
            gap_hits += len(g)
            gap_blocks += 1
        if not real:
            no_real += 1
            continue
        rS, _, rG = real[0]
        r_off = rS - rG * PUNIT

        # --- Test 1: extras sharing the real nonce's punit
        same = [s for s in sols if s[2] == rG and s[1] != 1]
        if same:
            t1_blocks += 1
            for S, _, _ in same:
                if S - rG * PUNIT < r_off:
                    t1_below += 1
                else:
                    t1_above += 1
                    overshoots.append((b, S - rS))

        # --- Test 2: all non-gap solutions, compared by offset within punit
        cand = [s for s in sols if s[2] in REAL_GROUPS]
        k = len(cand) - 1                      # extras besides the real one
        if k >= 1 and not same:                # cross-punit extras only
            offs = [S - G * PUNIT for S, _, G in cand]
            rank_x = sum(1 for o in offs if o > r_off) + 1
            t2x_blocks += 1
            if rank_x == 1:
                t2x_is_max += 1
            px = 1.0 / (k + 1)
            t2x_exp += px
            t2x_var += px * (1 - px)
        if k >= 1:
            t2_blocks += 1
            offs = [S - G * PUNIT for S, _, G in cand]
            rank = sum(1 for o in offs if o > r_off) + 1   # 1 = highest
            t2_ranks.append((rank, len(offs)))
            if rank == 1:
                t2_is_max += 1
            p = 1.0 / (k + 1)
            t2_exp += p
            t2_var += p * (1 - p)

    out = []
    A = out.append
    A(f"blocks completed            : {n_blocks:,}")
    A(f"  with no in-range solution : {no_real:,}   (real nonce above the punit cap)")
    A(f"solutions recorded          : {sum(len(v) for v in blocks.values()):,}")
    A(f"gap-group (1) solutions     : {gap_hits:,} across {gap_blocks:,} blocks"
      f"   [excluded from both tests]")
    A("")

    A("TEST 1  same-punit extras: do they all lie BELOW the real nonce?")
    n1 = t1_below + t1_above
    if n1 == 0:
        A(f"  no same-punit extras yet (expect ~3.8% of blocks, "
          f"~{0.0381*n_blocks:.0f} so far)")
    else:
        frac = t1_below / n1
        z = (t1_below - n1 / 2) / math.sqrt(n1 / 4)
        A(f"  blocks contributing       : {t1_blocks:,}")
        A(f"  extras below real nonce   : {t1_below:,}")
        A(f"  extras above real nonce   : {t1_above:,}")
        A(f"  fraction below            : {frac:.4f}   (null = 0.5000)")
        pex = binom_p(t1_below, n1)
        A(f"  z = {z:+.2f}   exact binomial p = {fmt_p(pex)}")
        A(f"  -> {verdict1(frac, pex, n1)}")
    A("")

    A("TEST 2  is the real nonce the HIGHEST-offset solution across the 5 punits?")
    if t2_blocks == 0:
        A(f"  no multi-solution blocks yet (expect ~19.1% of blocks, "
          f"~{0.1907*n_blocks:.0f} so far)")
    else:
        sd = math.sqrt(t2_var) if t2_var > 0 else float("inf")
        z = (t2_is_max - t2_exp) / sd if t2_var > 0 else 0.0
        A(f"  blocks with >=1 extra     : {t2_blocks:,}")
        A(f"  real nonce was the max    : {t2_is_max:,}")
        A(f"  expected under null       : {t2_exp:.1f}  (sd {sd:.1f})")
        A(f"  z = {z:+.2f}   p = {fmt_p(z_to_p(z))}")
        mr = sum(r / n for r, n in t2_ranks) / len(t2_ranks)
        null_mr = sum((n + 1) / (2 * n) for _, n in t2_ranks) / len(t2_ranks)
        A(f"  mean normalised rank      : {mr:.4f}   (null {null_mr:.4f}; "
          f"lower = nearer the top)")
        A(f"  -> {verdict2(t2_is_max, t2_exp, z, t2_blocks)}")
    A("")

    A("TEST 3  overshoot distance d = missed_solution - real_nonce  (same punit)")
    if not overshoots:
        A("  no violations yet")
    else:
        ds = sorted(d for _, d in overshoots)
        n = len(ds)
        A(f"  violations                : {n}")
        A(f"  d range                   : {ds[0]:,} .. {ds[-1]:,}")
        A(f"  W estimate = max*(n+1)/n  : {ds[-1]*(n+1)/n:,.0f}"
          f"   (punit/32 = {PUNIT//32:,})")
        A("  by hashrate era:")
        A("    era            n    max d        W_mle    per-thr Mh/s   W/rate (s)")
        for nm, t0, t1, tot, thr in ERAS:
            g = sorted(d for b, d in overshoots if (era_of(b) or (None,))[0] == nm)
            if not g:
                A(f"    {nm:<13} {0:>3}        -            -       {tot/thr:>6.3f}         -")
                continue
            k = len(g); W = g[-1]*(k+1)/k; r = tot/thr
            A(f"    {nm:<13} {k:>3}  {g[-1]:>10,}  {W:>11,.0f}       {r:>6.3f}    {W/(r*1e6):>7.2f}")
        A("    -> W constant across eras = a NONCE count;"
          " W/rate constant = a TIME interval")
    A("")

    A("TEST 2b cross-punit extras ONLY (independent of Test 1; tests lockstep alone)")
    if t2x_blocks == 0:
        A("  none yet")
    else:
        sdx = math.sqrt(t2x_var) if t2x_var > 0 else float("inf")
        zx = (t2x_is_max - t2x_exp) / sdx if t2x_var > 0 else 0.0
        A(f"  blocks                    : {t2x_blocks:,}")
        A(f"  real nonce was the max    : {t2x_is_max:,}")
        A(f"  expected under null       : {t2x_exp:.1f}  (sd {sdx:.1f})")
        A(f"  z = {zx:+.2f}   p = {fmt_p(z_to_p(zx))}")
        A(f"  -> {verdict2(t2x_is_max, t2x_exp, zx, t2x_blocks)}")
    return "\n".join(out)


def verdict1(frac, p, n):
    if n < 8:
        return "too few extras to call yet"
    if p < 1e-3 and frac > 0.9:
        return "STRONG support: threads restart at the top and decrement"
    if p < 1e-3 and frac > 0.5:
        return "significant downward bias, but not the absolute rule"
    if p < 1e-3 and frac < 0.5:
        return "significant UPWARD bias: start at bottom and increment?"
    if p > 0.05:
        return "consistent with a random (or continued) start position"
    return "inconclusive"


def verdict2(obs, exp, z, n):
    if n < 30:
        return "too few multi-solution blocks to call yet"
    if z > 3 and obs > 0.9 * n:
        return "STRONG support: 5 threads in lockstep from the top of each punit"
    if z > 3:
        return "significant, but threads are not in strict lockstep"
    if abs(z) < 2:
        return "consistent with a random (or continued) start position"
    return "inconclusive"


def main():
    csv = sys.argv[1] if len(sys.argv) > 1 else "patoshi.csv"
    done = sys.argv[2] if len(sys.argv) > 2 else "patoshi.done"
    watch = 0
    if "--watch" in sys.argv:
        i = sys.argv.index("--watch")
        watch = int(sys.argv[i + 1]) if len(sys.argv) > i + 1 else 300
    while True:
        blocks, _ = load(csv, done)
        print("=" * 72)
        print(f"Patoshi re-mining analysis   {time.strftime('%Y-%m-%d %H:%M:%S')}")
        print("=" * 72)
        print(analyse(blocks))
        if not watch:
            break
        sys.stdout.flush()
        time.sleep(watch)


if __name__ == "__main__":
    main()
