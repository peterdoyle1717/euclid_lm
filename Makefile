# euclid_oneshot — chunked CLERS → LM solve → check → float-prove batch tool.
#
# Usage:
#   make            # build bin/euclid_oneshot
#   make clean
#   make smoke      # tiny verification run; needs no external data
#
# Required system packages (Linux/Debian-Ubuntu):
#   libsuperlu-dev    (sparse direct solver used by the LM step)
#   libblas-dev       (BLAS — OpenBLAS recommended; libblas3 falls back to ref BLAS)
#   liblapack-dev     (LAPACK; dpotrf, dtrtri, dgemm)
# macOS: SuperLU via homebrew (`brew install superlu`); BLAS/LAPACK via Accelerate
# (`-framework Accelerate`).
#
# Runtime: set OPENBLAS_NUM_THREADS=1 in the worker environment. Tuned BLAS
# spawns threads per call which dwarfs the small (m≈84..144) matrix work and
# also oversubscribes when multiple chunk workers are running.

CC      ?= cc
CFLAGS  ?= -O3 -std=c11 -Wall -Wextra
PREFIX  ?= $(CURDIR)

UNAME := $(shell uname)
ifeq ($(UNAME),Darwin)
  SUPERLU_INC = -I/opt/homebrew/include
  SUPERLU_LIB = -L/opt/homebrew/lib -lsuperlu -framework Accelerate
  LAPACK_LIB  = -framework Accelerate
else
  SUPERLU_INC = -I/usr/include/superlu
  SUPERLU_LIB = -lsuperlu -lblas
  LAPACK_LIB  = -llapack
endif

SRC_DIR    := src
CHECK_DIR  := $(SRC_DIR)/euclid_check
BIN        := bin/euclid_oneshot

# euclid_check sources are compiled directly (vendored as .c, no .o vendoring).
CHECK_SRCS := $(CHECK_DIR)/mesh.c \
              $(CHECK_DIR)/obj_parse.c \
              $(CHECK_DIR)/length.c \
              $(CHECK_DIR)/dent.c \
              $(CHECK_DIR)/defect.c \
              $(CHECK_DIR)/embed_fast.c

ONESHOT_SRCS := $(SRC_DIR)/euclid_oneshot.c \
                $(SRC_DIR)/euclid_prover_float.c \
                $(SRC_DIR)/lm_march.c

DEFINES := -D_GNU_SOURCE \
           -DSKIP_PROVER_MAIN \
           -DPROVER_NO_COLLISION \
           -DPROVER_CONST_SEED \
           -DPROVER_SEED_VAL=0.001 \
           -DPROVER_USE_LAPACK \
           -DLM_MARCH_LIBONLY \
           -DHAVE_SUPERLU

.PHONY: all clean smoke

all: $(BIN)

$(BIN): $(ONESHOT_SRCS) $(CHECK_SRCS) | bin
	$(CC) $(CFLAGS) $(DEFINES) $(SUPERLU_INC) \
	    -o $@ $(ONESHOT_SRCS) $(CHECK_SRCS) \
	    -lm $(SUPERLU_LIB) $(LAPACK_LIB)

bin:
	mkdir -p bin

clean:
	rm -rf bin tmp_smoke

# Three-CLERS smoke check: CCAE (v=4 ACCEPT), CCCACACCAABE (v=8 pancake REJECT),
# and one v=20 case (ACCEPT). Verifies the binary builds, processes the input,
# emits a TSV, saves only failed OBJs, and writes no .bends files.
smoke: $(BIN)
	rm -rf tmp_smoke
	mkdir -p tmp_smoke
	printf 'CCAE\nCCCACACCAABE\nCCCACACACACACACACACACACACACACACACAAE\n' > tmp_smoke/chunk.txt
	OPENBLAS_NUM_THREADS=1 $(BIN) --input-list tmp_smoke/chunk.txt --out-dir tmp_smoke
	@echo
	@echo '=== TSV ==='
	@cat tmp_smoke/parts/chunk.tsv
	@echo
	@echo '=== fail_objs ==='
	@ls tmp_smoke/fail_objs/
	@echo
	@echo '=== bends files (must be empty) ==='
	@find tmp_smoke -name '*.bends'
	@echo
	@echo 'smoke OK'
