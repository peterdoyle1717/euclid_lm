# v=4..50 oneshot sweep — provenance

Single chunked-C-binary sweep run on doob the night the tool moved into
orchestrator. Pipeline per CLERS, in one OS process per chunk:

    CLERS → all-bends/quat LM solve (in memory) → realize Euclidean OBJ
        → euclid_check (length / dent / defect / embed_fast)
        → stripped float prover (LAPACK σ-witness, no collision check)
        → TSV row; OBJ kept only on prover REJECT.

No `.bends` files written. No per-net subprocess spawning. Failed OBJs
land in `fail_objs/` per chunk worker.

## Numbers

| metric | value |
|---|---|
| total cases | 8,239,684 |
| ACCEPT | 8,238,659 |
| REJECT | 1,025 |
| fail_objs/ count | 1,025 |
| `.bends` files written | 0 |
| Elapsed wall | 26:50.87 |
| User CPU | 32,302.93 s |
| System CPU | 9,638.66 s |
| Max RSS | 35,572 KB |
| Throughput | 5,115 cases/wall-sec |
| Mean user CPU per case | 3,920 µs |

## v=4..30 agreement

Verdict diff vs the original v=4..30 disk-bends sweep at
`/tmp/oneshot/parts/*.tsv` is empty: 79,281 ACCEPT / 68 REJECT, identical
CLERS lists on both sides. The LM-solve and prover changes between the
two sweeps did not flip any verdicts on v=4..30.

## REJECT-by-v

```
v= 4..7     0
v= 8        1
v= 9..11    0
v=12       1
v=13       1
v=14       1
v=15       1
v=16       3
v=17       0
v=18       1
v=19       2
v=20       3
v=21       3
v=22       4
v=23       2
v=24       8
v=25       4
v=26       8
v=27       5
v=28       7
v=29       6
v=30       7
v=31       9
v=32      13
v=33       8
v=34      13
v=35      14
v=36      17
v=37      16
v=38      26
v=39      24
v=40      29
v=41      30
v=42      38
v=43      44
v=44      70
v=45      65
v=46      65
v=47      80
v=48     128
v=49     123
v=50     145
total   1025
```

v=4..30 sub-total = 68 (matches the original baseline). v=31..50 adds
957 new REJECTs.

## Build & run command on doob

```
cd ~/Dropbox/neo/orchestrator/tools/euclid_oneshot
make
scripts/run_doob_vrange.sh 4 50 /tmp/oneshot_4_50
```

The script splits the v=4..50 CLERS list (one per OBJ filename under
`~/neo/data/objs/v$v/`) into 96 chunks, runs `parallel --nice 19 -j 96
--env OPENBLAS_NUM_THREADS` with `OPENBLAS_NUM_THREADS=1`, and writes
to `/tmp/oneshot_4_50/{parts,fail_objs,run.stderr,run.stdout,
manifest.txt,commands.txt,summary.txt}`.

## Build flags used by the original (pre-orchestrator) run

The binary that produced the numbers above was built in
`~/Dropbox/neo/ideal/src/oneshot_c_lapack` with:

```
cc -O3 -std=c11 -Wall -Wextra -DSKIP_PROVER_MAIN \
   -D_POSIX_C_SOURCE=200809L \
   -DPROVER_NO_COLLISION -DPROVER_CONST_SEED -DPROVER_SEED_VAL=0.001 \
   -DPROVER_USE_LAPACK \
   -DLM_MARCH_LIBONLY -DHAVE_SUPERLU \
   -I/usr/include/superlu \
   -o src/oneshot_c_lapack \
   src/oneshot_c.c src/euclid_prover_float.c src/lm_march_c.c \
   ../euclid_check/src/{mesh,obj_parse,length,dent,defect,embed_fast}.o \
   -lm -lsuperlu -lblas -llapack
```

The orchestrator copy uses the same flags; sources are vendored
under `tools/euclid_oneshot/src/{,euclid_check/}`.

## Linkage on doob

```
ldd .../oneshot_c_lapack | grep -iE 'blas|lapack|superlu'
liblapack.so.3   => /lib/x86_64-linux-gnu/liblapack.so.3
libblas.so.3     => /lib/x86_64-linux-gnu/libblas.so.3
libopenblas.so.0 => /lib/x86_64-linux-gnu/libopenblas.so.0  (transitive)
libsuperlu.so.7  => /lib/x86_64-linux-gnu/libsuperlu.so.7
```

`OPENBLAS_NUM_THREADS=1` was active throughout (propagated via
`parallel --env OPENBLAS_NUM_THREADS`).

## Failed OBJs

The 1,025 failed OBJs live on doob at:

    /tmp/oneshot_4_50/fail_objs/v<V>_<CLERS>.obj

Filename pattern: `v8_CCCACACCAABE.obj`, …, `v50_CCC…BE.obj`. Not committed
here — they are large and reproducible from CLERS via the binary. The
CLERS list and verdict TSV are committed at:

    tools/euclid_oneshot/data/failures_4_50.tsv         (full TSV row)
    tools/euclid_oneshot/data/failures_4_50_clers.tsv   (v\tCLERS only)

## Status notes

- The float prover is **operationally trusted but not rigorous**. For
  v ≤ 50 a separate rigorous run (the molasses prover) on official
  LM-sparse-solver OBJs is the canonical proof of record. For v > 50 the
  oneshot prover is used for triage/discovery.
- Sample REJECT row at v=50 (REJECT reason `sigma_fail`):
  `50  CCCCAC…ADEBE  OK  OK  REJECT  -  4.50e-13  2.72e-6  1  -1.72e-13
   /tmp/oneshot_4_50/fail_objs/v50_CCCCAC…ADEBE.obj
   REJECT sigma_fail rho=2.29e-12`.
- All REJECTs in this sweep are sigma-witness failures (the CONST_SEED
  σ-search runs `max_tries=80` cheap-fail Choleskys before giving up).
  A future run with smarter σ-seeding may move some of these to ACCEPT;
  the rigorous interpretation lives with molasses, not with this tool.
