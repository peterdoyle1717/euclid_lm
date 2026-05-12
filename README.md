# euclid_lm

LM-sparse Euclidean solver and OBJ-generation tool for the neoplatonic
proof pipeline.

This is the **official OBJ-generation route** consumed by
`neoplatonic-proof-pipeline`.  It does not produce a proof — the rigorous
verdicts come from `euclid_prover` (the "molasses" run) applied to the
OBJs this tool writes.

## What it does

For each CLERS string on the input list, in one OS process per chunk:

1. decode CLERS to a face list,
2. compute initial bends via the LM (Levenberg–Marquardt) sparse solver
   (all-bends / quat parameterisation, SuperLU sparse linear solve),
3. realize Euclidean coordinates from the bends (in-process; no
   intermediate `.bends` files),
4. write a unit-edge OBJ at full `%.17g` double precision.

In `--objs-out-root DIR` mode the binary stops at step 4 and writes one
OBJ per CLERS to `DIR/v<V>/<CLERS>.obj`.

The binary also includes an in-memory **nonrigorous** triage path
(euclid_check + LAPACK σ-witness float prover) used for fast discovery
during development.  That path is **not** the rigorous proof of record.
The rigorous proof lives with the separate `euclid_prover` repo, which is
applied to the OBJs this tool emits.

## Build

System packages: SuperLU, BLAS (OpenBLAS recommended), LAPACK.

```
make            # bin/euclid_oneshot
make smoke      # 3-CLERS verification, no external data
make clean
```

- macOS: Accelerate.framework + homebrew SuperLU (`brew install superlu`).
- Linux/Debian: `apt install libsuperlu-dev libopenblas-dev liblapack-dev`.

## Run a chunk

```
OPENBLAS_NUM_THREADS=1 \
bin/euclid_oneshot \
    --input-list chunk.txt \
    --out-dir runs/example \
    --objs-out-root runs/example/objs
```

Output:
- `runs/example/objs/v<V>/<CLERS>.obj` — unit-edge OBJs, one per case
- `runs/example/parts/<chunk>.tsv`     — per-chunk verdict TSV from the
                                         in-memory triage path (informational)
- `runs/example/fail_objs/v<V>_<CLERS>.obj` — OBJs the triage path flagged

In the production OBJ-only role only the OBJ tree matters; the
TSV/fail_objs are discovery-time artifacts.

## Doob batch

```
scripts/run_doob_vrange.sh VMIN VMAX OUTDIR [WORKERS]
```

96 workers, `nice 19`, `OPENBLAS_NUM_THREADS=1` per worker, one chunk
worker per OS process.

## Provenance

This tree was extracted on 2026-05-11 from
`~/Dropbox/neo/orchestrator/tools/euclid_oneshot/` at orchestrator commit
`13ef4fd`.  See [`docs/v4_50_run.md`](docs/v4_50_run.md) for the v=4..50
reference run that drove the extraction.

## Sources

- `src/euclid_oneshot.c`      — chunk driver, CLERS decode, in-memory pipeline
- `src/lm_march.c`            — LM-sparse solver (`LM_MARCH_LIBONLY` library mode)
- `src/euclid_prover_float.c` — interval-stripped LAPACK σ-witness prover
                                (linked in but not executed in `--objs-out-root` mode)
- `src/euclid_check/*`        — vendored mesh / obj_parse / length / dent /
                                defect / embed_fast (numerical QC, linked in)

The `euclid_check` files are a verbatim vendor from
`~/Dropbox/neo/euclid_check/`, carried in by the original extraction
into the orchestrator.

## License

MIT.
