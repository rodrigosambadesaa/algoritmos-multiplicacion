CC=gcc
CFLAGS=-O3 -std=c11 -Wall -Wextra -Wpedantic
LDFLAGS=-lm

BIN=build/benchmark
SRC=src/benchmark.c third_party/bigint/bigint.c

.PHONY: all benchmark report clean

all: benchmark

benchmark: $(BIN)
	./$(BIN)

$(BIN): $(SRC)
	mkdir -p build
	$(CC) $(CFLAGS) $(SRC) -o $(BIN) $(LDFLAGS)

report:
	python scripts/generate_report.py

clean:
	rm -rf build data/results.csv reports/*.png reports/informe.md reports/machine_specs.md
