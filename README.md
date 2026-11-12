# protsearch 0.1.0

protsearch is a CPU C++/AVX2 protein searcher: exhaustive striped Smith-Waterman on small jobs, spaced-seed filtering on large ones, then length-corrected ranking and score propagation between related queries.

| Fact | Value |
| --- | --- |
| Category | homology |
| Built by | Claude Opus 5.5 |
| Source | C++; 1116 lines of code |

Rank 3 of 26 in the homology Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 25.7 | 21.9 |
| Quality | 32.0 | 25.1 |
| Speed | 2.4 | 38.5 |

## How it works

![protsearch 0.1.0, homology, 13 stages: Encode query proteins; Choose the search scope; Reduce seed letters; Mark simple windows; Stream target proteins; Match spaced seed words; Require nearby diagonal hits; Extend and filter seed hits; Align candidate pairs; Tune seeds for the next chunk; Rank by corrected scores; Propagate shared-target hits; Merge IDs and write hits](docs/flow.svg)

*Figure 1. How protsearch 0.1.0 works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

Queries are held in memory and the database is streamed in chunks of about 100 million residues.
By default, protsearch aligns every pair without seeding when query residues times an estimated database size (0.97 times file bytes) is at most 4e13.
Larger jobs use spaced seeds over an 11-letter reduced alphabet: a direct-address index of query positions per shape, with weight-6 or weight-7 shapes, and low-complexity query windows left out.
Seed hits are extended without gaps (X-drop 16, BLOSUM62), and a pair becomes a candidate when its ungapped score passes a threshold that grows with the log of the query and target length product.
Candidates get a Farrar striped Smith-Waterman score with AVX2 (BLOSUM62, gap open 10, extend 1), first in 8-bit lanes and again in 16-bit lanes if the score saturates.
After each chunk, adaptation moves among weight-7 shape sets (12 down to 2 shapes, then four with two-hit filtering) to meet a time budget.
Bit scores use lambda 0.267 and K 0.041, minus log2 of query length over 250 and of target length over 250.
After the search, strong hits define related queries that share at least two strong targets.
A target strong in v related queries (v at least two) gets a database-size-dependent floor, then gains 10 times ln(1 plus v), run twice, and targets seen through two or more neighbours can be added.
Hits with E above 1000 are dropped and at most 4,000 per query are written.
OpenMP supplies the threads.
No GPU or external search library is used.

## Design compared with established tools

![protsearch ranks 3 of 26 in homology (Combined 25.7, SOTA baseline 21.9). It uses 9 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. protsearch beside the established homology tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to protsearch. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for homology.

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-protsearch/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-protsearch/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `101344ec66b73aab0fb399c766f8baaed51d33163369a36c814545e65c7bdd7b`.
Catalog key: `homology/agent/claude-opus-5-5/101344ec66b73aab0fb399c766f8baaed51d33163369a36c814545e65c7bdd7b`.

Code overlap with established packages: 1.0%.


## License

See [LICENSE](LICENSE).
