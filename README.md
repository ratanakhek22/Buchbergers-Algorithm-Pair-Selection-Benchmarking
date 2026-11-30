# Buchberger's Algorithm: Pair Selection Benchmarking

A Python implementation of Buchberger's algorithm with pluggable **pair selection strategies**, plus the scripts used to generate test ideals, run large batches of experiments, and summarize the results.

Final research project for **MATH 431/530, Computational Algebraic Geometry (Fall 2026)**, Group 5: **Sovannratana Khek** and **Kieran Carter**. The accompanying paper is *Pair Selection Strategy in Buchberger's Algorithm* (see [The paper](#the-paper)).

---

## Contents

- [The project](#the-project)
- [Main findings](#main-findings)
- [Repository layout](#repository-layout)
- [Installation](#installation)
- [Quick start](#quick-start)
- [How the implementation works](#how-the-implementation-works)
- [Command-line guide](#command-line-guide)
  - [`main.py`: one run](#mainpy-one-run)
  - [`scripts/generate_tests.py`: make input ideals](#scriptsgenerate_testspy-make-input-ideals)
  - [`scripts/batch_run.py`: run many experiments](#scriptsbatch_runpy-run-many-experiments)
  - [`scripts/summarize.py`: clean and summarize results](#scriptssummarizepy-clean-and-summarize-results)
- [File formats](#file-formats)
- [Example output](#example-output)
- [Reproducing the paper's experiments](#reproducing-the-papers-experiments)
- [Limitations](#limitations)
- [Future optimizations](#future-optimizations)
- [The paper](#the-paper)
- [References](#references)

---

## The project

Buchberger's algorithm computes a Gröbner basis of an ideal by repeatedly picking a pair of basis polynomials, forming their S-polynomial and reducing it. The final reduced Gröbner basis does not depend on the order in which pairs are picked, but the **amount of work** does, often by orders of magnitude. A poor choice produces S-polynomials that reduce to zero, intermediate polynomials that turn out to be redundant, and a pair list that grows out of control.

Published comparisons disagree on which selection strategy is best:

- **Giovini et al. (1991)** found the *sugar* strategy best, mainly under lex order, on classic benchmark systems.
- **Peifer et al. (2020)** found that simpler degree-based strategies (*Degree*, *Normal*) beat Sugar on random binomial ideals under grevlex.

This repository implements five strategies (First, Random, Normal, Degree and Sugar) in one shared implementation, runs them on the input families from both papers, and compares them under the same conditions.

## Main findings

From the full run (Cyclic-3 to 6, Katsura-2 to 6, and 4 × 100 random binomial ideals, under lex and grlex, with and without pair-elimination criteria):

- **No strategy is best everywhere.**
- **Cyclic and Katsura:** under grlex, Normal, Degree and Sugar stay close. Under lex, Normal breaks down (it does not finish Katsura-4 or Cyclic-5 without the criteria), and Sugar has the fewest polynomial additions at the largest finished size in every lex setting. This matches Giovini et al.
- **Random binomial ideals:** with the criteria, Normal and Degree are best in all eight settings under both orders, Sugar needs 1.5 to 2.5 times as many additions, and First and Random need 9 to 30 times as many. This matches Peifer et al.
- **The pair-elimination criteria** remove most of the work (Normal, Degree and Sugar need only about 3–20% of the additions) and can change the ranking.

The full tables and discussion are in the paper.

## Repository layout

```
.
├── main.py                  # Buchberger's algorithm, one run per call, writes one result line
├── progress.py              # optional live progress display (-v)
├── rules/                   # pair selection strategies
│   ├── __init__.py          # RULES_MAP: name -> function
│   ├── simple.py            # first, random, normal, degree
│   └── sugar.py             # sugar (plus sugar bookkeeping helpers)
├── scripts/
│   ├── generate_tests.py    # writes input ideals (Cyclic, Katsura, random binomials)
│   ├── batch_run.py         # runs main.py over many cases/settings, resumable
│   ├── summarize.py         # cleans results, prints tables, writes CSVs and plots
│   └── cases/               # input ideals (only example.json is committed)
├── output/                  # results, one .jsonl file per case (only example.jsonl is committed)
├── docs/images/             # example plots used in this README
└── requirements.txt
```

Generated cases (`scripts/cases/*`) and results (`output/*`) are ignored by git, except the two example files, so running experiments does not fill up the repository.

## Installation

Requires **Python 3.10 or newer** (developed and tested on 3.13).

```bash
git clone https://github.com/ratanakhek22/Buchbergers-Algorithm-Pair-Selection-Benchmarking.git
cd Buchbergers-Algorithm-Pair-Selection-Benchmarking
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
pip install python-flint           # strongly recommended, see below
```

**python-flint is recommended.** SymPy uses it automatically for coefficient arithmetic when it is installed: arithmetic mod 32003 then runs in C, and coefficients print as plain residues (`32002`) instead of `32002 mod 32003`. Results are identical either way, but timings are not comparable between a machine with python-flint and one without. Use the same setup on every machine whose timings you compare.

Run all commands from the **repository root**, so that `main.py` can import `rules`.

## Quick start

Run the worked example from the paper (Section 3: ⟨x² − y, y² − 1, xy − 1⟩ under lex) with the Sugar strategy and the pair-elimination criteria:

```bash
python main.py -tc scripts/cases/example.json -r sugar -o lex -c 1
```

```
Beginning Test with rule: sugar
example|lex|sugar|0|crit1|rep0: 6 pairs, 14 additions, 0.001s, correct=True
```

The full result record is appended to `output/example.jsonl`. Running the same command again skips it, because that run ID is already recorded.

A small end-to-end experiment:

```bash
python scripts/generate_tests.py katsura -n 2 3 4
python scripts/batch_run.py --cases "scripts/cases/katsura*.json"
python scripts/summarize.py
```

## How the implementation works

### Algorithm

`main.py` implements Buchberger's algorithm as in Cox, Little and O'Shea [CLO, Ch. 2 §10], with the selection step left to a rule σ:

1. Start with G = F and B = all pairs (i, j), i < j.
2. While B is not empty: pick (i, j) = σ(G, B), remove it from B, compute S(gᵢ, gⱼ) and its remainder r on division by G.
3. If r ≠ 0, append it to G and add the pairs (l, t) for the new index t.

Details held fixed for every strategy:

| Setting | Choice |
|---|---|
| Field | ℤ/32003 (coefficients stay small, so coefficient growth does not affect the comparison) |
| Arithmetic | SymPy's low-level ring API (`sympy.polys.rings`), lex or grlex |
| Division | Our own implementation of [CLO, Ch. 2 §3, Thm 3]: divisors tried in index order, first divisor that works is used, every term fully reduced (not just the leading term) |
| Pair list | Plain Python list plus a set for membership tests; the rule returns an index; removal by swap-with-last |
| Pair criteria (optional, `-c 1`) | CLO's two criteria [Ch. 2 §10, Thm 9]: skip (i, j) if LM(gᵢ) and LM(gⱼ) are relatively prime, or if some k ≠ i, j has LM(gₖ) dividing the lcm and (i, k), (j, k) already handled |

### Selection strategies (`rules/`)

Every rule has the signature `rule(B, G, state) -> index into B`. `state` holds the ring (for monomial comparisons), a seeded random generator, the sugar values when needed, and caches. Each rule picks the pair with the smallest key:

| Rule | Picks | Key (smallest wins) |
|---|---|---|
| `first` | The pair added to B earliest | `(j, i)` |
| `random` | A pair uniformly at random | (seeded `random.Random`) |
| `normal` | The smallest lcm of the leading monomials in the monomial order; ties by First | `(order(lcm), j, i)` |
| `degree` | The smallest total degree of that lcm; ties by First | `(deg(lcm), j, i)` |
| `sugar` | The smallest pair sugar; ties by Normal | `(sugar(i, j), order(lcm), j, i)` |

**Sugar** follows Giovini et al. Each polynomial carries a "sugar" value, the degree it would have if the inputs had been homogenized:

- An input's sugar is its total degree.
- A pair's sugar is computed without forming the S-polynomial: `sug(i, j) = deg(lcm) + max(sug(gᵢ) − deg LM(gᵢ), sug(gⱼ) − deg LM(gⱼ))`.
- Each division step `p − c·x^β·gₗ` raises the running sugar to `max(s, |β| + sug(gₗ))`.

Sugar is only tracked on Sugar runs, so the bookkeeping does not slow the other strategies.

To add a new strategy, write a function with the same signature in `rules/` and add one line to `RULES_MAP` in `rules/__init__.py`. It then appears automatically as a `-r` choice in `main.py`.

### Metrics

Following Peifer et al., the main cost is **polynomial additions**: one for each S-polynomial and one for each reduction step of the division. Multiplication by a term is folded into the subtraction, and lcm computations, divisibility tests and pair eliminations are not counted. Each run also records:

- pairs processed, pairs eliminated by the criteria, and reductions to zero
- the size of the final G and of the reduced Gröbner basis
- total time, and the part of it spent inside the selection rule
- the full order in which pairs were processed

### Correctness check

After every finished run, `main.py` computes the reduced Gröbner basis of the input with `sympy.groebner` (outside the timed section) and checks that **every leading monomial of that basis is divisible by a leading monomial of our G**. This holds exactly when G is a Gröbner basis. The result is stored as `"correct"`. (Comparing `groebner(G)` with `groebner(F)` would not be a valid check, since G always generates the same ideal as F.)

## Command-line guide

### `main.py`: one run

Runs Buchberger's algorithm once on one case file and appends one JSON line to `<output>/<case>.jsonl`. If a line with the same run ID already exists, it prints a message and does nothing.

```bash
python main.py -tc <case.json> [options]
```

| Flag | Default | Meaning |
|---|---|---|
| `-tc`, `--testcase` | *(required)* | Path to a case file (see [File formats](#file-formats)) |
| `-r`, `--rule` | `normal` | Selection strategy: `first`, `random`, `normal`, `degree`, `sugar` |
| `-o`, `--order` | `lex` | Monomial order: `lex`, `grlex` |
| `-c`, `--criterion` | `0` | `1` = use CLO's two pair-elimination criteria |
| `-s`, `--seed` | `0` | Seed for the `random` rule (ignored by the others) |
| `-R`, `--rep` | `0` | Repeat index, so timing repeats get distinct run IDs |
| `-p`, `--paircutoff` | none | Stop after this many processed pairs (run recorded as not finished) |
| `-t`, `--timeout` | none | Stop after this many seconds (checked between pairs) |
| `-O`, `--output` | `output/` | Folder for the result files |
| `-v`, `--verbose` | off | Live three-line progress display (pair, B, G) on stderr. Leave off for timed runs, since printing slows the run |

Run ID format: `case|order|rule|seed|crit{0,1}|rep{k}`, for example `katsura4|lex|sugar|0|crit1|rep0`.

Examples:

```bash
python main.py -tc scripts/cases/katsura4.json -r sugar -o lex -c 1
python main.py -tc scripts/cases/cyclic5.json -r random -o grlex -s 3
python main.py -tc scripts/cases/katsura5.json -r normal -p 5000 -t 600 -v
```

### `scripts/generate_tests.py`: make input ideals

Writes one JSON file per ideal to `<output>/cases/` (default `scripts/cases/`). It has one subcommand per family. `-o` belongs to the main command, so it must come **before** the family name.

| Subcommand | Arguments | Files written |
|---|---|---|
| `cyclic` | `-n N [N ...]` | `cyclicN.json` |
| `katsura` | `-n N [N ...]` | `katsuraN.json` |
| `binomial` | `-n VARS -d MAXDEG -s GENS [--dist weighted\|uniform] [--seed S] [--count C]` | `binomial_{n}-{d}-{s}_{dist}_seed{k}.json` for k = S … S+C−1 |

The families:

- **Cyclic-n**, in variables x₀…xₙ₋₁. For k = 1, …, n−1, the sum of all products of k cyclically consecutive variables, plus x₀x₁⋯xₙ₋₁ − 1.
- **Katsura-n**, in variables u₀…uₙ. For m = 0, …, n−1, Σₗ uₗu₍ₘ₋ₗ₎ − uₘ (with u₋ₗ = uₗ and uₗ = 0 for |l| > n), plus u₀ + 2u₁ + ⋯ + 2uₙ − 1.
- **Random binomials,** following Peifer et al.'s *n-d-s* distributions: s binomials c₁x^a + c₂x^b in n variables, with non-constant monomials of degree ≤ d and nonzero coefficients uniform mod 32003.
  - *weighted:* picks a degree uniformly, then a monomial of that degree.
  - *uniform:* picks uniformly among all monomials of degree 1…d.

Cyclic and Katsura are deterministic. Each binomial file is fully determined by (n, d, s, dist, seed).

```bash
python scripts/generate_tests.py cyclic -n 3 4 5 6
python scripts/generate_tests.py katsura -n 2 3 4 5 6
python scripts/generate_tests.py binomial -n 3 -d 20 -s 4  --dist weighted --count 100
python scripts/generate_tests.py -o somewhere cyclic -n 4      # -> somewhere/cases/cyclic4.json
```

### `scripts/batch_run.py`: run many experiments

Runs `main.py` over every combination of case × order × criteria × rule (× Random seeds × repeats). Each run is a **separate process with a hard timeout**, so a crash or a runaway run only ends that run.

```bash
python scripts/batch_run.py --cases "<glob>" ["<glob>" ...] [options]
```

| Flag | Default | Meaning |
|---|---|---|
| `--cases` | *(required)* | Case files or glob patterns (quote them) |
| `--rules` | all five | Subset of `first random normal degree sugar` |
| `--orders` | `lex grlex` | Monomial orders |
| `--criteria` | `0 1` | Criteria off, on, or both |
| `--random-seeds` | `5` | The `random` rule runs with seeds 0…k−1 |
| `--repeats` | `3` | Timing repeats per run (counts are identical across repeats) |
| `--max-pairs` | `5000` | Pair cap passed to `main.py` |
| `--max-seconds` | `600` | Time cap passed to `main.py` |
| `--kill-margin` | `60` | Extra seconds before the hard kill |
| `-O`, `--output` | `output/` | Results folder |
| `--dry-run` | off | List the runs without running them |

Behavior:

- **Resumable.** Run IDs already in the output are skipped, so you can stop with Ctrl-C and rerun the same command. The run that was interrupted is redone from scratch, and finished runs are never rewritten or duplicated.
- **Skips larger cases after a failure.** Cases run smallest n first. Once a setting (family, order, rule, seed, criteria) fails to finish at some n, larger n for that setting are recorded as `skipped` instead of run.
- **Records failures.** A run that hits the cap is recorded by `main.py` with `"finished": false`. A run that is killed or skipped is recorded by the runner with a `reason`. Either way, the resume check knows about it.
- **Crashes are not recorded.** If `main.py` exits with an error, the runner prints the last error line and moves on. The run is retried on the next start, after you fix the bug.
- **Raising the caps later:** "did not finish" and "skipped" records stay in the output. Delete those lines, or use a new `-O` folder, to retry them.

**Running in parallel:** run one batch per terminal, each on a **different set of case files**. Results are written one file per case, so separate case sets never touch the same file. Keep all sizes of a family in one batch, so the skip-larger rule sees them in order. Do not split one case across batches by order or criteria. Parallel runs make timings noisier, but counts are unaffected.

```bash
python scripts/batch_run.py --cases "scripts/cases/katsura*"            # terminal 1
python scripts/batch_run.py --cases "scripts/cases/cyclic*"             # terminal 2
python scripts/batch_run.py --cases "scripts/cases/binomial_3-20-4_*"   # terminal 3
python scripts/batch_run.py --cases "scripts/cases/binomial_3-20-10_*"  # terminal 4
```

### `scripts/summarize.py`: clean and summarize results

Reads every `output/*.jsonl`, cleans the data, prints summary tables, and writes CSVs and plots to `output/summary/`.

```bash
python scripts/summarize.py [-i output] [-O output/summary] [--include-example]
```

| Flag | Default | Meaning |
|---|---|---|
| `-i`, `--input` | `output/` | Folder with the `.jsonl` results |
| `-O`, `--out` | `output/summary/` | Where to write the summary |
| `--include-example` | off | Keep the worked-example runs (set aside by default) |

**Data cleaning.** Every step prints how many lines it affected, and the same messages are saved to `cleaning_log.txt`:

1. Drop lines that are not valid JSON (half-written by an interrupted run).
2. Drop lines without a run ID (placeholders).
3. Drop old-format run IDs without `|rep` (from before timing repeats existed).
4. Keep only the most recent line for duplicated run IDs.
5. Set aside the worked example (unless `--include-example`).
6. Label each run `finished`, `capped`, `killed` or `skipped`.
7. Drop finished runs with `correct=False`, with a warning. These would indicate a bug, never a result.
8. Report which git commits produced the data (not filtered).
9. If a run finished in some repeats but hit the time cap in others, count it as finished and time it over the finished repeats only.

**Aggregation.**

- **Counts are deterministic,** so repeats are collapsed. Counts come from one repeat, and time is the median.
- **Random's counts** are the median over its seeds, and it only counts as finished if every seed finished.
- **For binomials,** `additions_median_common` uses only the ideals that *every* rule finished. That is the fair column for comparing rules.

**Outputs:**

| File | Contents |
|---|---|
| `clean_runs.csv` | One row per kept run |
| `cleaning_log.txt` | What was dropped or changed, and why |
| `fixed_cases.csv` | Cyclic / Katsura: one row per case × order × criteria × rule |
| `binomial_summary.csv` | Binomials: finish rate, median/mean/quartiles of additions, median pairs and time, per setting × order × criteria × rule |
| `binomial_wins.csv` | How often each rule had the fewest additions (ties split) |
| `criteria_effect.csv` | Median ratio of additions with the criteria to without, per rule |
| `fixed_cases.png` | Additions vs n for Cyclic and Katsura |
| `binomial_additions.png` | Median additions per rule for each binomial setting |

## File formats

**Case file** (`scripts/cases/*.json`): one ideal.

```json
{
  "family": "example",
  "n": 2,
  "seed": null,
  "modulus": 32003,
  "variables": ["x", "y"],
  "polynomials": ["x**2 - y", "y**2 - 1", "x*y - 1"]
}
```

| Field | Meaning |
|---|---|
| `family`, `n` | `cyclic`, `katsura`, `binomial` or `example`, and the size |
| `seed` | Generation seed for binomials, `null` otherwise |
| `d`, `s`, `dist` | Binomials only: max degree, number of generators, distribution |
| `modulus` | The prime p of the field ℤ/p |
| `variables` | Variable names; the first is the largest under lex |
| `polynomials` | Python-syntax strings with integer coefficients |

The case ID is the file name without `.json`. The monomial order is not stored; `main.py` takes it from `-o`, so the same file can be run under both orders.

**Result record** (`output/<case>.jsonl`): one JSON object per line, one line per run.

| Field | Meaning |
|---|---|
| `run_id` | `case\|order\|rule\|seed\|crit{0,1}\|rep{k}` |
| `case`, `family`, `n`, `case_seed` | From the case file |
| `order`, `rule`, `seed`, `criteria` | Run settings |
| `finished` | `false` if the run hit the pair or time cap |
| `pairs_processed`, `pairs_eliminated`, `zero_reductions` | Pair counts |
| `poly_addition` | Polynomial additions (main metric) |
| `pair_order` | Processed pairs in order, 1-based (as in the paper) |
| `G_size`, `G_size_reduced` | Size of the final G and of the reduced Gröbner basis |
| `correct` | Gröbner-basis check (see above); `null` if not finished |
| `reduced_basis` | The reduced Gröbner basis as strings |
| `time_total_elapsed`, `time_rule_overhead` | Seconds in total and inside the selection rule |
| `commit`, `python`, `sympy` | Git commit and versions that produced the record |
| `reason` | Only on records written by the batch runner: `killed: …` or `skipped: …` |

## Example output

These plots come from `scripts/summarize.py` on the full results used in the paper. They show the scripts working end to end, and what a summary looks like.

**Cyclic and Katsura** (`fixed_cases.png`): polynomial additions against n on a log scale, one panel per family × order × criteria setting. A missing point means the run did not finish within the cap. Under lex, the strategies separate and Normal stops finishing; under grlex, Normal, Degree and Sugar overlap.

![Polynomial additions for Cyclic-n and Katsura-n](docs/images/fixed_cases.png)

**Random binomial ideals** (`binomial_additions.png`): bars show median additions over the ideals each rule finished, whiskers the 25th–75th percentile, and the percentage under each rule is how many of the 100 ideals it finished. With the criteria (second and fourth columns), Normal and Degree are lowest in every setting.

![Median polynomial additions for random binomial ideals](docs/images/binomial_additions.png)

**Figure from the paper** (`katsura_lex.png`): Katsura-n under lex, with the criteria off and on. Normal does not finish Katsura-4 without the criteria, and Sugar stays lowest at n = 4 in both settings.

![Katsura-n under lex, criteria off and on](docs/images/katsura_lex.png)

## Reproducing the paper's experiments

```bash
# 1. Inputs
python scripts/generate_tests.py cyclic  -n 3 4 5 6
python scripts/generate_tests.py katsura -n 2 3 4 5 6
python scripts/generate_tests.py binomial -n 3 -d 20 -s 4  --dist weighted --count 100
python scripts/generate_tests.py binomial -n 3 -d 20 -s 4  --dist uniform  --count 100
python scripts/generate_tests.py binomial -n 3 -d 20 -s 10 --dist weighted --count 100
python scripts/generate_tests.py binomial -n 3 -d 20 -s 10 --dist uniform  --count 100

# 2. All runs with the defaults: 5 rules, lex + grlex, criteria off + on,
#    5 Random seeds, 3 repeats, caps 5,000 pairs / 600 s (split across terminals as above)
python scripts/batch_run.py --cases "scripts/cases/*.json"

# 3. Tables, CSVs and plots
python scripts/summarize.py
```

The full run takes many hours in pure Python. Most of the time goes to the large lex cases that eventually hit the cap.

## Limitations

- **Small inputs.** The largest finished cases are Cyclic-6 and Katsura-6 under grlex, and Cyclic-5 and Katsura-4 under lex. There is one instance per size, and 100 binomial ideals per setting (Peifer et al. used 10,000).
- **Time is a poor measure here.** Every selection scans the whole pair list, which dominates the run when B gets large. In the worst case (Normal on Katsura-4 under lex with the criteria) 198 of 216 seconds were spent selecting pairs. Polynomial additions are the primary metric for this reason.
- **Pair elimination.** We use CLO's two criteria. Both source papers use the more thorough Gebauer–Möller rules, so absolute counts are not comparable to theirs.
- **Settings that differ from Peifer et al.:**
  - We reduce by the first divisor in index order. Peifer et al. reduce by the divisor with the smallest leading term.
  - We use lex and grlex. They use grevlex.
- **Not implemented:** homogenized input (Giovini et al.'s "H" row), double sugar, and the "fussy" sugar variant.
- **Independent check.** Correctness is checked against SymPy on every run, but not yet against an independent system such as Macaulay2.

## Future optimizations

**Faster arithmetic.**

- **A C-backed polynomial library.** Arithmetic currently goes through SymPy's pure-Python polynomial dictionaries (with python-flint only for the coefficients). Moving all polynomial arithmetic to C would speed up every run without changing any count:
  - python-flint's `nmod_mpoly` (FLINT's multivariate polynomials mod p), which supports lex, deglex and degrevlex
  - or a CAS kernel such as Singular or Macaulay2
- **A lower-level language.** Rewriting the core loop (selection, S-polynomials, division, criteria) in C++ or Rust would remove interpreter overhead from the parts that are not arithmetic. The selection scan and criterion checks are a large share of the run time today. Python could stay as the driver, calling the core through bindings (pybind11 or PyO3), so the scripts and file formats would not change.

**Faster bookkeeping.** These matter even before a rewrite:

- **A priority queue for the pair list.** Each selection currently scans all of B. That costs O(|B|) per pick, and B can hold tens of thousands of pairs. Normal, Degree and Sugar have keys that never change once a pair is created, so a heap (`heapq`) would make each pick O(log |B|). This is the single biggest measured cost after arithmetic.
- **Gebauer–Möller pair elimination.** Applying the criteria when pairs are created, not when they are selected, means fewer pairs ever enter B. It would also match both source papers.
- **Faster criterion 2.** Scan only the polynomials whose leading monomial divides the lcm, using an index by variable or degree, instead of all of G.

**Better result storage.** JSON Lines works well for an append-only log that survives crashes, and it is easy to read. It gets slow and awkward once there are tens of thousands of runs, or several writers.

- **SQLite** is the natural next step. It is in Python's standard library, gives safe concurrent writes in WAL mode, and allows SQL queries such as "all lex runs where Normal didn't finish." It also makes the resume check a single indexed lookup.
- **Parquet** (via pandas or pyarrow) is better if the main use is analysis rather than logging. It is columnar, compressed and fast to load. A good split: write runs to SQLite, then export to Parquet for analysis.
- Either way, the `reduced_basis` and `pair_order` fields belong in a separate table or file, since they are large and rarely needed.

**Experiments.**

- **More options to match Peifer et al.:** grevlex as a third monomial order, and a division option that reduces by the divisor with the smallest leading term.
- **Parallel workers inside `batch_run.py`.** A worker pool, with a single process writing results, would replace splitting batches by hand. It is safe only with a single writer, or once storage is SQLite.
- **Larger samples and larger inputs,** once the speedups above are in.
- **A learned selection strategy**, as in Peifer et al. The results show that the best strategy depends on the input family, the monomial order and the criteria setting, which is what an adaptive strategy could exploit. It would plug in as `rules/ml.py` with the same `rule(B, G, state)` interface.

**Tooling.**

- **pytest tests:**
  - the worked example's pair orders for First and Sugar
  - Giovini et al.'s bound that degree ≤ sugar for every polynomial
  - the S-polynomial and division on hand-computed cases
- **A script that exports case files to Macaulay2 syntax** (`**` → `^`), for independent checks.
- **A term-level cost metric** (the size of each subtraction). Polynomial additions treat a 2-term and a 500-term subtraction the same.

## The paper

**Sovannratana Khek and Kieran Carter, *Pair Selection Strategy in Buchberger's Algorithm*.** Final project paper for MATH 431/530 (Computational Algebraic Geometry), Fall 2026.

The paper:

- defines the five selection strategies and Sugar's bookkeeping
- proves that Buchberger's algorithm terminates with a Gröbner basis for any selection strategy
- works through an example comparing First and Sugar
- presents the benchmark results produced by this repository (Section 4)

All results, tables and figures in Section 4 were produced with the code and scripts in this repository. <!-- Add the PDF to the repo (e.g. docs/paper.pdf) and link it here: [Read the paper](docs/paper.pdf) -->

## References

- **[CLO]** D. Cox, J. Little, and D. O'Shea, *Ideals, Varieties, and Algorithms*, 4th edition, Springer, 2015.
- **[Giovini et al.]** A. Giovini, T. Mora, G. Niesi, L. Robbiano, and C. Traverso, "'One sugar cube, please' or selection strategies in the Buchberger algorithm," *Proceedings of ISSAC '91* (1991), 49–54.
- **[Peifer et al.]** D. Peifer, M. Stillman, and D. Halpern-Leistner, "Learning selection strategies in Buchberger's algorithm," *Proceedings of the 37th International Conference on Machine Learning*, PMLR 119 (2020), 7575–7585.
- **[Gebauer–Möller]** R. Gebauer and H. M. Möller, "On an installation of Buchberger's algorithm," *Journal of Symbolic Computation* 6 (1988), 275–286.
