# protsearch — notes

CPU-only (no GPU was available in this run class). C++17 + OpenMP + AVX2,
single source file `src/main.cpp`, built by `build.sh` into `bin/protsearch`.
`run.sh <queries.faa> <db.faa> <out.tsv> <threads>` runs the binary (if
`bin/` is missing it compiles into a private `/tmp` directory first).

## Algorithm

1. **Input.** Queries are loaded whole. The database is streamed in chunks of
   ~1e8 residues, so memory stays bounded (sequence chunk + all db ids +
   hit lists). Residues are encoded 0..19, anything else is X (20).
2. **Mode selection** from the work estimate `query residues x db residues`
   (the db size is estimated from the file size):
   * work <= 4e13 (e.g. the 15k all-against-all set): **exhaustive**
     Smith-Waterman for every query/target pair, no seeding.
   * otherwise seed-filter-extend with an adaptive sensitivity level.
3. **Seeding.** Spaced seeds over the 11-letter reduced alphabet
   `KREDQN C G H ILV M F Y W P STA`. The weight-7 shape set (span 8-12) was
   chosen by greedy forward selection on a dev set with reversed decoys
   (dev/mini queries vs dev/mini db + reversed copy of each entry): each
   step adds the shape that most increases AUC1, so every prefix of the list
   is a good subset. A direct-address index (11^w buckets) of all query
   positions is built per shape; low-complexity query windows (12-mer with
   >=6 identical residues or <=4 distinct) are not indexed. Each db sequence
   is scanned for all shapes; index heads and entry lists are
   software-prefetched in two passes before the hits are processed.
4. **Ungapped filter.** For each seed hit the BLOSUM62 score of the seed span
   must be >= 16, then the hit is X-drop extended (X=16) in both directions;
   a per-target diagonal hash skips hits already covered by an earlier
   extension on that diagonal (lowest level: two-hit, second hit within 40
   residues on the diagonal). A (query,target) pair becomes a candidate
   when its best ungapped segment reaches `ungap + 3.15*ln(qlen*tlen/185^2)`
   (length-adjusted: the expected random maximum grows with the search
   space).
5. **Gapped alignment.** Candidates are scored with a Farrar striped
   Smith-Waterman (BLOSUM62, gap open 10, extend 1; 10/1 measured +0.5 AUC1
   over 11/1 on dev), first with 32 lanes of unsigned 8-bit saturating
   arithmetic, re-run with 16 lanes of 16-bit only when the 8-bit score
   saturates (exact either way). In seeded mode the target is clipped to the
   window `[diag-64, diag+qlen+64]` around the best ungapped diagonal (no
   AUC change on dev, faster on long targets). In seeded mode the query's
   low-complexity positions score like X in the SW profile. Only the score
   is computed (no traceback).
6. **Statistics and ranking.** Karlin-Altschul style: bits =
   (0.267*S - ln 0.041)/ln 2. Hits are ranked by a pairwise, length-corrected
   score `bits - log2(qlen/250) - log2(tlen/250)`, reported in the bitscore
   column; the reported e-value `62500 * Ndbseqs * 2^-score` is monotone
   with it. Length correction measured +1.4 AUC1 points on dev/mini over
   plain bitscore. Hits with e-value > 1000 are dropped (a list that
   reaches its end before any false positive gains from a longer tail:
   cutoff 10 -> 1000 gave +1 AUC1 on dev/mini and the decoy sets); at most
   4000 per query are kept.
7. **Adaptive sensitivity** (seeded mode). Levels, most sensitive first:
   0: 8 weight-6 shapes; 1: 12 weight-7 shapes; 2: 8; 3: 6; 4: 4; 5: 3;
   6: 2 weight-7 shapes; 7: 4 weight-7 shapes, two-hit. Large jobs start at
   level 2. After every chunk of ~1e8 db residues the time per residue is
   measured and the total run time is projected; if it exceeds 90% of the
   budget (4500 s for dbs < 6e9 residues, 28800 s above) the level goes up
   one step, and it comes down again (not below 1) when the cheaper level's
   projection is well under budget. This keeps the 2 h / 24 h caps safe on
   unknown hardware and data.

8. **Neighbourhood re-ranking (post-processing on the hit lists).** A hit is
   "strong" when its ranking score is >= 28 + 0.5*log2(Ndb/15000) (up to
   200 per query; the half-weight size shift was tuned on a 615k-entry
   decoy-rich simulation: shift weight 0 / 0.25 / 0.5 / 1 gave AUC1
   0.442 / 0.460 / 0.464 / 0.453).
   * Query-query propagation (used for every dataset): two queries are
     related when
     they share >= max(2, 0.1*min(|S1|,|S2|)) strong targets (at most 64
     related queries kept). Each target gains `10*ln(1+v)`, v = number of
     related queries for which it is strong; targets with v >= 2 not found
     directly are added at `30 + 10*ln(1+v)` (base shifted like the
     threshold); an existing hit with v >= 2 is first raised to that base. Simulated with 3000 dev domains as queries against
     mini db + reversed decoys at level 2: AUC1 0.399 -> 0.470; dev/mini db
     large simulation (3000 queries vs 15k domains + 600k reversed/shuffled
     decoys, level 2): 0.375 -> 0.464; dev/mini db
     all-against-all (exhaustive SW, 15177 x 15177, 160 s at 8 threads):
     0.476 -> 0.616 (final configuration: 0.615, 164 s, 1.0 GB peak RSS).
   * An alternative for all-against-all (target-neighbourhood sharing,
     `linkmode=1`) reached 0.599 and is off by default.
   * The propagation is applied twice (second round uses the updated
     scores): +1.5 AUC1 on the decoy simulation, small gains elsewhere.
   Scores only go up, so every reported e-value stays <= 1000.

No GPU code. No external homology software or libraries are used.

## Dev measurements

dev/mini (200 queries x 15k domains), AUC1 family:
exhaustive SW 11/1 bitscore ranking 0.461; + length-corrected ranking 0.4735;
+ gap open 10 0.479 (the default path for small jobs such as all-vs-all).

Decoy dev set (mini + reversed copies), AUC1 family and single-thread CPU
seconds: exhaustive 0.461; level 1 0.439 (4.2 s); level 2 0.429 (2.9 s);
level 3 0.420; level 4 0.405 (2.2 s); level 6 0.356 (1.0 s).

## Commands run

```
search/build.sh
search/run.sh dev/mini/queries.faa dev/mini/db.faa /tmp/o1.tsv 8
python3 devtools/ev.py dev/mini /tmp/o1.tsv      # wraps the official score.py
# tuning runs: search/bin/protsearch q db out 8 level=N allpairs=0 adapt=0 \
#     [ungap= coremin= gapo= shapes=a,b,.. winmargin= swmask= budget=]
# greedy shape selection: devtools/greedy.sh (not part of the submission)
# scale / validity: synthetic 1M-sequence db, devtools/check.py on the output
```
