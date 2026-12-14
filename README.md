# Ten spherical packings on the unit sphere

The unmodified checker reports **L3, T = 48.6539**. The Judge conversion gives **41.318742857 points**. Three packings beat the frozen records and seven match. Two gains meet the full target; L4 requires three.

| N | Gain in cosine | Gain / target | Instance score |
|---:|---:|---:|---:|
| 161 | 1.473489e-8 | 0.01771 | 76.5394 |
| 250 | 1.782758e-6 | 3.30 | 100 |
| 400 | 2.201106e-5 | 64.55 | 100 |

The frozen reference set (2026-11-03) is the built-in table `a9458f93be3a` (Kottwitz 1991 for 72; Hardin–Sloane–Smith 1994–96 for 85, 100, 130; Buddenhagen–Kottwitz 1997 for 110; Lai–Yue–Hao–Glover–Lü 2023 for 150; A. Jay 2026 for 161 and 400; J. Farland 2026 for 218; I. Vahteristo 2026, arXiv:2610.19988 for 250).

## Verify the submitted coordinates

From the package root, with `CHECKER` set to the task's `tests/check.py`:

```sh
python -B "$CHECKER" submission
python certify.py
```

The first command checks `submission/tammes.json`; its captured output is in `check_output.txt`. The second uses only the Python standard library. It scans all 184,089 pairs and writes `contacts.json`, including zero-based edge lists, exact maximizing pairs and upper bounds rounded out to 32 decimal places. See [Proof.md](Proof.md) for the definitions.

## Rebuild the submission

The files under `checkpoints/` are the ten selected outputs of the C++ search, before linear programming or precision refinement. With NumPy and SciPy installed:

```sh
python polish.py
python certify.py
python -B "$CHECKER" submission
```

`polish.py` solves a sequence of sparse minimax linear programs with HiGHS. It then uses 52-digit decimal residuals and least-squares corrections to equalize the active contacts before writing 25 fractional digits per coordinate.

## Generate the checkpoints from scratch

Run in a fresh working tree. The replay selects the successful random streams and mutations rather than rerunning the entire screening sweep.

```sh
clang++ -std=c++17 -O3 -pthread -Wall -Wextra -Werror search.cpp -o search
clang++ -std=c++17 -O3 -pthread -Wall -Wextra -Werror modes.cpp -o modes
python replay.py
python polish.py scratch/rebuilt
python certify.py
python -B "$CHECKER" submission
```

`python replay.py 161 250 400` runs just the three improved instances. Each replay creates a fresh `scratch/run-N` directory, stores the last state in `scratch/rebuilt/N` and compares it with the corresponding checkpoint. The coordinates used by the search come from the seeded generator, not the comparison files. Run the full replay before using `scratch/rebuilt` to regenerate all ten entries.

The reference build used Apple Clang 21.0.0 on arm64, Python 3.13.13, NumPy 2.5.5 and SciPy 1.18.1. Floating-point contraction, random-number transformations and LP tie breaking may vary across toolchains; the checkpoint route separates polishing from search-path sensitivity.

## Explore new seeds

`./search 3000 0 1 2 3 4 5 6 7` runs 3,000 starts each on the first eight sizes. `./search 6000 8 9` covers the remaining two. Indices follow increasing size. The program writes improvements under `scratch/`. Use `START` to set the first restart index. `OFFSET=100000` selects symmetry reduction, `OFFSET=110000` adds annealing in the reduced space, and `OFFSET=200000` selects unrestricted annealing. The negative offsets and input suffixes for refinement are listed in `replay.py`.

## Additional campaigns

These programs take a round count, a starting stream number and one to eight **sizes**, one per worker. Stream numbers increase by one across the size list. Run the commands sequentially. The first five programs below target 130, 150, 161 and 218. The last two use the tangent data prepared by `modes.py` from the current submission. For the historical 161-point starting state, use `replay.py` instead.

```sh
mkdir -p scratch
for code in population orbits billiards splice radii flips modes; do
    clang++ -std=c++17 -O3 -pthread "$code.cpp" -o "scratch/$code"
done
scratch/population 10 700 161 218 161 218 150 130
scratch/orbits 9000 40 218 161
scratch/orbits 3500 42 150 130
scratch/billiards 500 50 218 161 150 130
scratch/splice 18 61 161 218
scratch/radii 52 80 161 218 161 218
python -B modes.py
scratch/modes 7000 90 85 100 110 161 161 218 218
scratch/flips 3200 101 161 218 110 150 100 85 130
python -B screen.py scratch/[0-9]*.[pobsrmf][0-9]*
```

Export `CHECKER` before screening. `screen.py` polishes each vector file and compares the independently certified upper bound with the retained one. When the bound decreases it runs the unmodified checker on a temporary submission and writes the best combined result to `scratch/candidate.json` and its report to `scratch/candidate.txt`. It leaves the submitted file unchanged.


## Note on $N = 161$ and literature context

The from-scratch $N = 161$ packing ($c_{\mathrm{hi}} = 0.958127159881111$, 311 contacts) beats the frozen benchmark table entry (`0.958127174616`) and reproduces Henry Cohn's Table of Spherical Codes (https://spherical-codes.org/, 2026-11-24 entry `0.958127159882`) rather than setting a new record beyond Cohn's table.
