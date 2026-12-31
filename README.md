# Patoshi re-miner

Re-mines the first 50,000 Bitcoin blocks to recover **every** nonce that solves
each header at difficulty 1, not just the one that was published. The extra
solutions are what make the tests below possible: they say where in its range a
mining thread *was* when it found the block it did.

The key quantity is the **inner nonce**, `ByteReverse(nNonce)`. Patoshi's
partitioning is only visible in that space. The partition unit is

    punit = 0x4000 * 10^4 = 163,840,000

and his threads swept partitions 0, 2, 3, 4 and 5 of it. Partition 1 is a gap
no thread ever touched.

## Files

| file | what |
|---|---|
| `remine.c` | the scanner; SHA-NI, two-lane, one thread per block |
| `sha256_ni.h`, `sha256d_ni_fast.h` | the hash kernels it compiles against |
| `headers.dat` | the 50,000 block headers, 80 bytes each, in height order |
| `sat.map` | one bit per block: 1 = attributed to Patoshi |
| `patoshi.csv` | **the raw scan output** — every solution found |
| `patoshi.done` | which blocks the scan has completed, so it can resume |
| `analyze.py` | reads the raw output, computes tests 1, 2 and 2b |

## Build and run

    make                 # needs SHA-NI; ~50x slower without it
    make scan            # rewrites patoshi.csv / patoshi.done
    make analyze         # or: python3 -I analyze.py patoshi.csv patoshi.done

`patoshi.csv` is committed, so `make analyze` reproduces the published numbers
without re-running the scan, which takes days.

## Raw output format

    block,outerNonce,isRealSolution,innerNonce,nonceLSB,punit

`isRealSolution` is 1 for the nonce actually in the chain and 0 for the extra
solutions the scan found. `punit` is `innerNonce / 163840000`.

## The tests

A punit holds a difficulty-1 solution only about 3.8% of the time, so a thread
sweeps its range many times per block, re-rolling `nTime` between passes. The
header we hold carries the *final* `nTime`, so the solutions enumerated are
those of the winning pass.

**Test 1 — does a thread restart at the top of its range?** If a pass begins at
the top of the punit and decrements, the real nonce must be the highest
solution in its punit. Null hypothesis (a random start) is 50/50 per extra
solution.

**Test 2 — were the threads synchronised?** If all five start at the top
together they share an offset at every instant, so the real nonce should carry
the maximum offset-within-punit across all five punits. Null is a uniform rank.

**Test 2b** repeats test 2 using cross-punit extras only, which makes it
independent of test 1 and isolates lockstep.

Current result over 19,515 completed blocks:

    TEST 1    z = +18.07    exact binomial p = 2.27e-88
    TEST 2    z =  +8.13    p = 4.28e-16
    TEST 2b   z =  +0.61    p = 0.5411

So the top-down restart is overwhelming, and the apparent lockstep in test 2 is
carried entirely by test 1 rather than by synchronisation: once the same-punit
information is removed, 2b is null.
