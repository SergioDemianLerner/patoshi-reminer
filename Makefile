# SHA-NI is required: the scan is ~50x slower without it.
CFLAGS ?= -O3 -march=native -pthread -Wall -Wextra
remine: remine.c sha256_ni.h sha256d_ni_fast.h
	$(CC) $(CFLAGS) -o $@ remine.c
.PHONY: clean scan analyze
clean:
	rm -f remine
scan: remine
	./remine --headers headers.dat --satmap sat.map \
	         --out patoshi.csv --done patoshi.done --patoshi -f 0 -t 50000
analyze:
	python3 -I analyze.py patoshi.csv patoshi.done
