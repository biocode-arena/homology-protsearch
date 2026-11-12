// protsearch: seed-filter-extend protein homology search.
// Queries are indexed with several spaced seeds over an 11-letter reduced
// alphabet; the database is streamed in chunks, each target is scanned for
// seed hits, hits are X-drop ungapped extended, and passing (query,target)
// pairs are scored with a striped AVX2 Smith-Waterman (BLOSUM62, 11/1).
#include <immintrin.h>
#include <omp.h>
#include <sys/stat.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <vector>

using namespace std;

static const int NA = 21;      // 20 aa + X
static const uint8_t SENT = 21;  // sequence boundary sentinel
static int8_t B62[22][22];
static uint8_t ENC[256];
static uint8_t RED[22];

static const int b62raw[20][20] = {
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0},
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3},
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3},
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3},
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1},
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2},
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2},
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3},
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3},
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3},
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1},
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2},
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1},
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1},
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2},
    {1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2},
    {0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0},
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3},
    {-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1},
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4}};

static void init_tables() {
  const char* aa = "ARNDCQEGHILKMFPSTWYV";
  memset(ENC, 20, sizeof ENC);
  for (int i = 0; i < 20; i++) {
    ENC[(uint8_t)aa[i]] = i;
    ENC[(uint8_t)tolower(aa[i])] = i;
  }
  ENC['U'] = ENC['u'] = 4;   // selenocysteine -> C
  ENC['O'] = ENC['o'] = 11;  // pyrrolysine -> K
  for (int i = 0; i < 22; i++)
    for (int j = 0; j < 22; j++) {
      int v;
      if (i == SENT || j == SENT) v = -100;
      else if (i == 20 || j == 20) v = -1;
      else v = b62raw[i][j];
      B62[i][j] = (int8_t)v;
    }
  // reduced alphabet: KREDQN C G H ILV M F Y W P STA
  const char* groups[11] = {"KREDQN", "C", "G", "H", "ILV", "M", "F", "Y", "W", "P", "STA"};
  memset(RED, 255, sizeof RED);
  for (int g = 0; g < 11; g++)
    for (const char* p = groups[g]; *p; p++) RED[ENC[(uint8_t)*p]] = g;
}

// ---------------------------------------------------------------- FASTA
struct SeqSet {
  vector<uint8_t> res;  // residues, SENT-separated, res[0] = SENT
  vector<uint64_t> off;
  vector<uint32_t> len;
  void clear() {
    res.clear();
    off.clear();
    len.clear();
    res.push_back(SENT);
  }
  size_t size() const { return off.size(); }
};

struct IdArena {
  vector<char> buf;
  vector<uint64_t> off;
  void add(const char* s, size_t n) {
    off.push_back(buf.size());
    buf.insert(buf.end(), s, s + n);
    buf.push_back(0);
  }
  const char* get(size_t i) const { return buf.data() + off[i]; }
};

struct FastaReader {
  FILE* f;
  vector<char> buf;
  size_t pos = 0, end = 0;
  bool eof = false;
  bool pending_header = false;
  string header;
  FastaReader(const char* path) {
    f = fopen(path, "rb");
    if (!f) {
      fprintf(stderr, "cannot open %s\n", path);
      exit(1);
    }
    buf.resize(1 << 24);
  }
  ~FastaReader() {
    if (f) fclose(f);
  }
  inline int getc_() {
    if (pos == end) {
      if (eof) return -1;
      end = fread(buf.data(), 1, buf.size(), f);
      pos = 0;
      if (end == 0) {
        eof = true;
        return -1;
      }
    }
    return (unsigned char)buf[pos++];
  }
  // read line into s (without newline); returns false at EOF with nothing read
  bool getline_(string& s) {
    s.clear();
    int c = getc_();
    if (c < 0) return false;
    while (c >= 0 && c != '\n') {
      s.push_back((char)c);
      c = getc_();
    }
    return true;
  }
  // Read sequences until maxres residues are loaded (at least one sequence).
  bool next_chunk(SeqSet& ss, IdArena& ids, size_t maxres) {
    ss.clear();
    string line;
    if (!pending_header) {
      while (getline_(line)) {
        if (!line.empty() && line[0] == '>') {
          header = line;
          pending_header = true;
          break;
        }
      }
    }
    if (!pending_header) return false;
    while (pending_header) {
      // parse id
      size_t a = 1, b = 1;
      while (b < header.size() && !isspace((unsigned char)header[b])) b++;
      ids.add(header.data() + a, b - a);
      ss.off.push_back(ss.res.size());
      pending_header = false;
      // read sequence lines until next header
      while (true) {
        int c = getc_();
        if (c < 0) break;
        if (c == '>') {
          header = ">";
          string rest;
          getline_(rest);
          header += rest;
          pending_header = true;
          break;
        }
        // bulk scan the line
        while (c >= 0 && c != '\n') {
          if (c > ' ' && c != '*') ss.res.push_back(ENC[c]);
          c = getc_();
        }
      }
      ss.len.push_back((uint32_t)(ss.res.size() - ss.off.back()));
      ss.res.push_back(SENT);
      if (ss.res.size() >= maxres) break;
    }
    return true;
  }
};

// ---------------------------------------------------------------- seeds
struct Shape {
  int span, weight;
  vector<int> pos;
};
static Shape make_shape(const char* s) {
  Shape sh;
  sh.span = strlen(s);
  for (int i = 0; i < sh.span; i++)
    if (s[i] == '1') sh.pos.push_back(i);
  sh.weight = sh.pos.size();
  return sh;
}

struct Entry {
  uint32_t g;    // position in query residue array
  uint32_t qid;
};

struct ShapeIndex {
  Shape sh;
  vector<uint32_t> start;  // size 11^w + 1
  vector<Entry> ent;
};

static inline bool seed_key(const uint8_t* red, const Shape& sh, uint32_t& key) {
  uint32_t k = 0;
  for (int p : sh.pos) {
    uint8_t r = red[p];
    if (r == 255) return false;
    k = k * 11 + r;
  }
  key = k;
  return true;
}

// Low-complexity check on a window: fraction of most common residue.
static void mask_lowcomplex(const uint8_t* s, int L, vector<uint8_t>& mask, int win = 12, int maxsame = 6) {
  mask.assign(L, 0);
  if (L < win) return;
  int cnt[22] = {0};
  for (int i = 0; i < win; i++) cnt[s[i]]++;
  for (int i = 0; i + win <= L; i++) {
    if (i > 0) {
      cnt[s[i - 1]]--;
      cnt[s[i + win - 1]]++;
    }
    int mx = 0, distinct = 0;
    for (int a = 0; a < 21; a++) {
      if (cnt[a] > mx) mx = cnt[a];
      distinct += cnt[a] > 0;
    }
    if (mx >= maxsame || distinct <= 4)
      for (int j = i; j < i + win; j++) mask[j] = 1;
  }
}

static void build_index(ShapeIndex& ix, const SeqSet& q, const vector<vector<uint8_t>>& qred,
                        const vector<vector<uint8_t>>& qmask) {
  const Shape& sh = ix.sh;
  size_t nkeys = 1;
  for (int i = 0; i < sh.weight; i++) nkeys *= 11;
  ix.start.assign(nkeys + 1, 0);
  size_t nq = q.size();
  for (int pass = 0; pass < 2; pass++) {
    for (size_t i = 0; i < nq; i++) {
      int L = q.len[i];
      const uint8_t* r = qred[i].data();
      for (int p = 0; p + sh.span <= L; p++) {
        if (qmask[i][p]) continue;
        uint32_t k;
        if (!seed_key(r + p, sh, k)) continue;
        if (pass == 0) ix.start[k + 1]++;
        else ix.ent[ix.start[k]++] = Entry{(uint32_t)(q.off[i] + p), (uint32_t)i};
      }
    }
    if (pass == 0) {
      for (size_t k = 0; k < nkeys; k++) ix.start[k + 1] += ix.start[k];
      ix.ent.resize(ix.start[nkeys]);
    } else {
      for (size_t k = nkeys; k > 0; k--) ix.start[k] = ix.start[k - 1];
      ix.start[0] = 0;
    }
  }
}

// ---------------------------------------------------------------- SW
struct QProfile {
  int seglen;
  vector<__m256i> prof;  // [NA][seglen]
  int seg8;
  vector<__m256i> prof8;  // [NA][seg8], scores + 4
};

static void build_profile(QProfile& qp, const uint8_t* q, int L) {
  int seg = (L + 15) / 16;
  qp.seglen = seg;
  qp.prof.resize((size_t)NA * seg);
  for (int a = 0; a < NA; a++) {
    for (int i = 0; i < seg; i++) {
      alignas(32) int16_t v[16];
      for (int j = 0; j < 16; j++) {
        int p = j * seg + i;
        v[j] = p < L ? B62[a][q[p]] : 0;
      }
      qp.prof[(size_t)a * seg + i] = _mm256_load_si256((const __m256i*)v);
    }
  }
  int s8 = (L + 31) / 32;
  qp.seg8 = s8;
  qp.prof8.resize((size_t)NA * s8);
  for (int a = 0; a < NA; a++) {
    for (int i = 0; i < s8; i++) {
      alignas(32) uint8_t v[32];
      for (int j = 0; j < 32; j++) {
        int p = j * s8 + i;
        v[j] = (uint8_t)((p < L ? B62[a][q[p]] : -4) + 4);
      }
      qp.prof8[(size_t)a * s8 + i] = _mm256_load_si256((const __m256i*)v);
    }
  }
}

static inline __m256i shift_in8(__m256i v) {
  __m256i t = _mm256_permute2x128_si256(v, v, 0x08);
  return _mm256_alignr_epi8(v, t, 15);
}

// 8-bit unsigned striped SW; returns 255 when the score may have saturated.
static int sw_striped8(const QProfile& qp, const uint8_t* d, int L, vector<__m256i>& H1, vector<__m256i>& H2,
                       vector<__m256i>& E, int gapo, int gape) {
  int seg = qp.seg8;
  if ((int)H1.size() < seg) {
    H1.resize(seg);
    H2.resize(seg);
    E.resize(seg);
  }
  __m256i zero = _mm256_setzero_si256();
  __m256i vGapO = _mm256_set1_epi8(gapo + gape);
  __m256i vGapE = _mm256_set1_epi8(gape);
  __m256i vBias = _mm256_set1_epi8(4);
  __m256i* pH = H1.data();
  __m256i* pHL = H2.data();
  __m256i* pE = E.data();
  for (int i = 0; i < seg; i++) {
    pH[i] = zero;
    pHL[i] = zero;
    pE[i] = zero;
  }
  __m256i vMax = zero;
  for (int j = 0; j < L; j++) {
    const __m256i* prof = qp.prof8.data() + (size_t)d[j] * seg;
    __m256i vF = zero;
    __m256i vH = shift_in8(pH[seg - 1]);
    swap(pH, pHL);
    for (int i = 0; i < seg; i++) {
      vH = _mm256_adds_epu8(vH, prof[i]);
      vH = _mm256_subs_epu8(vH, vBias);
      __m256i vE = pE[i];
      vH = _mm256_max_epu8(vH, vE);
      vH = _mm256_max_epu8(vH, vF);
      vMax = _mm256_max_epu8(vMax, vH);
      pH[i] = vH;
      __m256i vHo = _mm256_subs_epu8(vH, vGapO);
      vE = _mm256_subs_epu8(vE, vGapE);
      pE[i] = _mm256_max_epu8(vE, vHo);
      vF = _mm256_subs_epu8(vF, vGapE);
      vF = _mm256_max_epu8(vF, vHo);
      vH = pHL[i];
    }
    vF = shift_in8(vF);
    int i = 0;
    while (!_mm256_testz_si256(_mm256_subs_epu8(vF, _mm256_subs_epu8(pH[i], vGapO)),
                               _mm256_subs_epu8(vF, _mm256_subs_epu8(pH[i], vGapO)))) {
      __m256i h = _mm256_max_epu8(pH[i], vF);
      pH[i] = h;
      vMax = _mm256_max_epu8(vMax, h);
      pE[i] = _mm256_max_epu8(pE[i], _mm256_subs_epu8(h, vGapO));
      vF = _mm256_subs_epu8(vF, vGapE);
      if (++i >= seg) {
        vF = shift_in8(vF);
        i = 0;
      }
    }
  }
  __m128i m = _mm_max_epu8(_mm256_castsi256_si128(vMax), _mm256_extracti128_si256(vMax, 1));
  m = _mm_max_epu8(m, _mm_srli_si128(m, 8));
  m = _mm_max_epu8(m, _mm_srli_si128(m, 4));
  m = _mm_max_epu8(m, _mm_srli_si128(m, 2));
  m = _mm_max_epu8(m, _mm_srli_si128(m, 1));
  int r = _mm_extract_epi8(m, 0);
  return r >= 250 ? 255 : r;
}

static inline __m256i shift_in(__m256i v, __m256i fill_lane0) {
  // shift 16-bit lanes up by one across the whole 256-bit register
  __m256i t = _mm256_permute2x128_si256(v, v, 0x08);
  __m256i r = _mm256_alignr_epi8(v, t, 14);
  return _mm256_or_si256(r, fill_lane0);
}

struct SWBuf {
  vector<__m256i> H1, H2, E;
};

static int sw_striped(const QProfile& qp, const uint8_t* d, int L, SWBuf& b, int gapo, int gape) {
  int seg = qp.seglen;
  if ((int)b.H1.size() < seg) {
    b.H1.resize(seg);
    b.H2.resize(seg);
    b.E.resize(seg);
  }
  __m256i zero = _mm256_setzero_si256();
  __m256i vGapO = _mm256_set1_epi16(gapo + gape);
  __m256i vGapE = _mm256_set1_epi16(gape);
  __m256i neglane = _mm256_setr_epi16(-32768, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
  __m256i* pH = b.H1.data();
  __m256i* pHL = b.H2.data();
  __m256i* pE = b.E.data();
  for (int i = 0; i < seg; i++) {
    pH[i] = zero;
    pHL[i] = zero;
    pE[i] = _mm256_set1_epi16(-30000);
  }
  __m256i vMax = zero;
  for (int j = 0; j < L; j++) {
    const __m256i* prof = qp.prof.data() + (size_t)d[j] * seg;
    __m256i vF = _mm256_set1_epi16(-30000);
    __m256i vH = shift_in(pH[seg - 1], zero);
    swap(pH, pHL);
    for (int i = 0; i < seg; i++) {
      vH = _mm256_adds_epi16(vH, prof[i]);
      __m256i vE = pE[i];
      vH = _mm256_max_epi16(vH, vE);
      vH = _mm256_max_epi16(vH, vF);
      vH = _mm256_max_epi16(vH, zero);
      vMax = _mm256_max_epi16(vMax, vH);
      pH[i] = vH;
      __m256i vHo = _mm256_subs_epi16(vH, vGapO);
      vE = _mm256_subs_epi16(vE, vGapE);
      pE[i] = _mm256_max_epi16(vE, vHo);
      vF = _mm256_subs_epi16(vF, vGapE);
      vF = _mm256_max_epi16(vF, vHo);
      vH = pHL[i];
    }
    // lazy F
    vF = shift_in(vF, neglane);
    int i = 0;
    while (_mm256_movemask_epi8(_mm256_cmpgt_epi16(vF, _mm256_subs_epi16(pH[i], vGapO)))) {
      __m256i h = _mm256_max_epi16(pH[i], vF);
      pH[i] = h;
      vMax = _mm256_max_epi16(vMax, h);
      __m256i ho = _mm256_subs_epi16(h, vGapO);
      pE[i] = _mm256_max_epi16(pE[i], ho);
      vF = _mm256_subs_epi16(vF, vGapE);
      if (++i >= seg) {
        vF = shift_in(vF, neglane);
        i = 0;
      }
    }
  }
  __m128i m = _mm_max_epi16(_mm256_castsi256_si128(vMax), _mm256_extracti128_si256(vMax, 1));
  m = _mm_max_epi16(m, _mm_srli_si128(m, 8));
  m = _mm_max_epi16(m, _mm_srli_si128(m, 4));
  m = _mm_max_epi16(m, _mm_srli_si128(m, 2));
  return (int16_t)_mm_extract_epi16(m, 0);
}

// ---------------------------------------------------------------- search
struct Hit {
  uint32_t qid;
  uint64_t tid;
  float score;  // ranking score
  int raw;
  uint32_t tlen;
};

struct Params {
  vector<string> shapes;
  int ungap_min = 30;
  int xdrop = 16;
  double evalue_max = 1000.0;
  int max_hits = 4000;
  int threads = 8;
  size_t chunk_res = 100000000;
  int rank_mode = 1;
  int mask = 1;
  double trans_beta = 10.0, trans_T = 28.0, trans_base = 30.0;
  int trans_minsh = 2, qq_m = 2;
  double qq_beta = 10.0, qq_frac = 0.1, qq_shift = 0.5;
  int qq_maxrel = 64, linkmode = 0, qq_iters = 2, qq_floor = 1;
  int winmargin = 64, swmask = -1;
  int coremin = 16, sw8 = 1, gapo = 10, gape = 1;
  double tlen_w = 1.0;
  int lenadj = 1, segmin = 14, pairpen = 1000;
  int twohit = 1, window = 40, mindist = 0, logcap = 14;
};

static const double LAMBDA = 0.267, KAPPA = 0.041, LN2 = 0.6931471805599453;
static inline double bits_of(int s) { return (LAMBDA * s - log(KAPPA)) / LN2; }

struct DV {
  int32_t ext, last;
};
struct Acc {
  uint32_t qid;
  int best, second;
  int dg;  // target position facing query position 0 on the best segment's diagonal
};
struct Diag {
  vector<uint64_t> key;
  vector<DV> val;
  vector<uint32_t> used;
  uint32_t mask;
  Diag(int logcap) {
    key.assign(1u << logcap, 0);
    val.assign(1u << logcap, DV{0, 0});
    mask = (1u << logcap) - 1;
  }
  void clear() {
    for (uint32_t u : used) key[u] = 0;
    used.clear();
  }
  inline DV* find_or_insert(uint64_t k) {
    uint32_t h = (uint32_t)((k * 0x9E3779B97F4A7C15ULL) >> 40) & mask;
    while (true) {
      if (key[h] == k) return &val[h];
      if (key[h] == 0) {
        if (used.size() * 2 > mask) {
          clear();
          h = (uint32_t)((k * 0x9E3779B97F4A7C15ULL) >> 40) & mask;
        }
        key[h] = k;
        val[h] = DV{-1, -1000000};
        used.push_back(h);
        return &val[h];
      }
      h = (h + 1) & mask;
    }
  }
};

int main(int argc, char** argv) {
  if (argc < 4) {
    fprintf(stderr, "usage: %s queries.faa db.faa out.tsv [threads] [key=val...]\n", argv[0]);
    return 1;
  }
  init_tables();
  Params P;
  if (argc > 4) P.threads = atoi(argv[4]);
  string sens = "auto";
  int allpairs = -1, ungap_set = -1, twohit_set = -1, level_set = -1, adapt = 1, nshapes_set = -1;
  double budget_set = -1;
  for (int i = 5; i < argc; i++) {
    string a = argv[i];
    size_t e = a.find('=');
    if (e == string::npos) continue;
    string k = a.substr(0, e), v = a.substr(e + 1);
    if (k == "allpairs") allpairs = atoi(v.c_str());
    else if (k == "shapes") {
      P.shapes.clear();
      size_t s = 0;
      while (s <= v.size()) {
        size_t c = v.find(',', s);
        if (c == string::npos) c = v.size();
        if (c > s) P.shapes.push_back(v.substr(s, c - s));
        s = c + 1;
      }
    } else if (k == "ungap") ungap_set = atoi(v.c_str());
    else if (k == "xdrop") P.xdrop = atoi(v.c_str());
    else if (k == "evalue") P.evalue_max = atof(v.c_str());
    else if (k == "rank") P.rank_mode = atoi(v.c_str());
    else if (k == "twohit") twohit_set = atoi(v.c_str());
    else if (k == "nshapes") nshapes_set = atoi(v.c_str());
    else if (k == "level") level_set = atoi(v.c_str());
    else if (k == "budget") budget_set = atof(v.c_str());
    else if (k == "adapt") adapt = atoi(v.c_str());
    else if (k == "window") P.window = atoi(v.c_str());
    else if (k == "mindist") P.mindist = atoi(v.c_str());
    else if (k == "logcap") P.logcap = atoi(v.c_str());
    else if (k == "lenadj") P.lenadj = atoi(v.c_str());
    else if (k == "segmin") P.segmin = atoi(v.c_str());
    else if (k == "pairpen") P.pairpen = atoi(v.c_str());
    else if (k == "coremin") P.coremin = atoi(v.c_str());
    else if (k == "sw8") P.sw8 = atoi(v.c_str());
    else if (k == "gapo") P.gapo = atoi(v.c_str());
    else if (k == "gape") P.gape = atoi(v.c_str());
    else if (k == "tlenw") P.tlen_w = atof(v.c_str());
    else if (k == "winmargin") P.winmargin = atoi(v.c_str());
    else if (k == "swmask") P.swmask = atoi(v.c_str());
    else if (k == "tbeta") P.trans_beta = atof(v.c_str());
    else if (k == "tT") P.trans_T = atof(v.c_str());
    else if (k == "tbase") P.trans_base = atof(v.c_str());
    else if (k == "tminsh") P.trans_minsh = atoi(v.c_str());
    else if (k == "qqbeta") P.qq_beta = atof(v.c_str());
    else if (k == "qqm") P.qq_m = atoi(v.c_str());
    else if (k == "qqfrac") P.qq_frac = atof(v.c_str());
    else if (k == "qqmaxrel") P.qq_maxrel = atoi(v.c_str());
    else if (k == "linkmode") P.linkmode = atoi(v.c_str());
    else if (k == "qqiters") P.qq_iters = atoi(v.c_str());
    else if (k == "qqfloor") P.qq_floor = atoi(v.c_str());
    else if (k == "qqshift") P.qq_shift = atof(v.c_str());
    else if (k == "mask") P.mask = atoi(v.c_str());
    else if (k == "sens") sens = v;
    else if (k == "chunk") P.chunk_res = (size_t)atof(v.c_str());
  }
  omp_set_num_threads(P.threads);
  double t0 = omp_get_wtime();

  // load queries
  SeqSet Q;
  IdArena qids;
  {
    FastaReader fr(argv[1]);
    fr.next_chunk(Q, qids, (size_t)-1);
  }
  size_t nq = Q.size();
  size_t qres = 0;
  for (size_t i = 0; i < nq; i++) qres += Q.len[i];
  struct stat st;
  stat(argv[2], &st);
  double dres_est = (double)st.st_size * 0.97;

  static const vector<string> SH_HIGH = {"11101011", "110010111", "1011000111", "11010010011", "111100011",
                                         "1100101011", "10110110001", "1110000111"};
  // weight-7 shapes in greedy-selection order (each prefix is a good subset)
  static const vector<string> SH_MID = {"1111011001",  "11011111",     "1010111011", "10110001111",
                                        "1111010011",  "10110011011",  "1100101111", "11111001001",
                                        "11010110011", "10111111",     "100110110011", "111001011001"};
  static const vector<string> SH_LOW = {"111010111", "1100101111", "10110001111", "11010110011"};
  struct Level {
    const vector<string>* shapes;
    int nshapes, ungap, twohit;
  };
  const Level LEVELS[] = {{&SH_HIGH, 8, 30, 0}, {&SH_MID, 12, 32, 0}, {&SH_MID, 8, 32, 0}, {&SH_MID, 6, 32, 0},
                          {&SH_MID, 4, 32, 0},  {&SH_MID, 3, 33, 0},  {&SH_MID, 2, 34, 0}, {&SH_MID, 4, 38, 1}};
  const int NLEVEL = 8;
  double work = (double)qres * dres_est;
  if (allpairs < 0) allpairs = (sens == "auto" && work <= 4e13) ? 1 : 0;
  int level = work < 5e13 ? 1 : 2;
  if (level_set >= 0) level = level_set;
  double budget = budget_set > 0 ? budget_set : (dres_est < 6e9 ? 4500.0 : 28800.0);
  bool user_shapes = !P.shapes.empty();
  auto apply_level = [&](int lv) {
    if (!user_shapes) {
      P.shapes = *LEVELS[lv].shapes;
      P.shapes.resize(LEVELS[lv].nshapes);
    }
    if (nshapes_set > 0 && (int)P.shapes.size() > nshapes_set) P.shapes.resize(nshapes_set);
    P.ungap_min = ungap_set >= 0 ? ungap_set : LEVELS[lv].ungap;
    P.twohit = twohit_set >= 0 ? twohit_set : LEVELS[lv].twohit;
  };
  apply_level(level);
  if (P.swmask < 0) P.swmask = allpairs ? 0 : 1;
  fprintf(stderr, "queries %zu (%zu aa), db est %.3g aa, level %d allpairs %d budget %.0fs\n", nq, qres, dres_est, level,
          allpairs, budget);

  // reduced query sequences and masks
  vector<vector<uint8_t>> qred(nq), qmask(nq);
  vector<QProfile> prof(nq);
#pragma omp parallel for schedule(dynamic, 16)
  for (size_t i = 0; i < nq; i++) {
    const uint8_t* s = Q.res.data() + Q.off[i];
    int L = Q.len[i];
    qred[i].resize(L);
    for (int p = 0; p < L; p++) qred[i][p] = RED[s[p]];
    if (P.mask) mask_lowcomplex(s, L, qmask[i]);
    else qmask[i].assign(L, 0);
    if (P.swmask) {
      vector<uint8_t> tmp(s, s + L);
      for (int p = 0; p < L; p++)
        if (qmask[i][p]) tmp[p] = 20;
      build_profile(prof[i], tmp.data(), L);
    } else
      build_profile(prof[i], s, L);
  }
  int maxspan = 0;
  vector<ShapeIndex> idx;
  auto build_all = [&]() {
    idx.clear();
    idx.resize(P.shapes.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t s = 0; s < P.shapes.size(); s++) {
      idx[s].sh = make_shape(P.shapes[s].c_str());
      build_index(idx[s], Q, qred, qmask);
    }
    maxspan = 0;
    for (auto& ix : idx) maxspan = max(maxspan, ix.sh.span);
  };
  if (!allpairs) build_all();
  fprintf(stderr, "index built %.1fs\n", omp_get_wtime() - t0);

  // per-query hit lists
  vector<vector<Hit>> qhits(nq);
  vector<double> qlog(nq);
  for (size_t i = 0; i < nq; i++) qlog[i] = log(max(Q.len[i], 1u) / 185.0);
  IdArena dids;
  FastaReader dr(argv[2]);
  SeqSet D;
  uint64_t dbase = 0, dres_total = 0;
  double logn = log(dres_est);
  // raw score threshold from e-value bound using the estimated db size
  vector<int> minraw(nq);
  for (size_t i = 0; i < nq; i++) {
    // E = m n 2^-bits <= emax  => bits >= log2(m n / emax)
    double bits = log2((double)Q.len[i] * dres_est / P.evalue_max);
    int s = (int)ceil((bits * LN2 + log(KAPPA)) / LAMBDA);
    minraw[i] = max(s, 1);
  }
  (void)logn;
  int nthreads = P.threads;
  vector<vector<Hit>> thits(nthreads);
  uint64_t n_seed = 0, n_ext = 0, n_sw = 0;
  double t_sw = 0, t_key = 0, t_ext = 0;
  double lvl_rate[8] = {0, 0, 0, 0, 0, 0, 0, 0};
  while (dr.next_chunk(D, dids, P.chunk_res)) {
    size_t nd = D.size();
    double tchunk0 = omp_get_wtime();
#pragma omp parallel reduction(+ : n_seed, n_ext, n_sw, t_sw, t_key, t_ext)
    {
      int tid = omp_get_thread_num();
      Diag diag(P.logcap);
      vector<uint8_t> red;
      vector<pair<uint32_t, uint32_t>> rng;
      vector<int32_t> cand_idx(nq, -1);
      vector<Acc> cands;
      SWBuf swb, swb16;
      vector<Hit>& out = thits[tid];
#pragma omp for schedule(dynamic, 64)
      for (size_t t = 0; t < nd; t++) {
        const uint8_t* d = D.res.data() + D.off[t];
        int L = D.len[t];
        red.resize(L + maxspan);
        for (int p = 0; p < L; p++) red[p] = RED[d[p]];
        for (int p = L; p < L + maxspan; p++) red[p] = 255;
        diag.clear();
        cands.clear();
        const double tlog = log(L / 185.0);
        const int ns = idx.size();
        double tk0 = omp_get_wtime();
        if (!allpairs) {
          rng.resize((size_t)L * ns);
          // pass 1: seed keys, prefetch index heads
          for (int p = 0; p < L; p++)
            for (int si = 0; si < ns; si++) {
              uint32_t k;
              const ShapeIndex& ix = idx[si];
              if (p + ix.sh.span > L || !seed_key(red.data() + p, ix.sh, k)) k = UINT32_MAX;
              else _mm_prefetch((const char*)&ix.start[k], _MM_HINT_T0);
              rng[(size_t)p * ns + si].first = k;
            }
          // pass 2: entry ranges, prefetch entries
          for (size_t r = 0; r < (size_t)L * ns; r++) {
            uint32_t k = rng[r].first;
            if (k == UINT32_MAX) {
              rng[r] = {0, 0};
              continue;
            }
            const ShapeIndex& ix = idx[r % ns];
            uint32_t b = ix.start[k], e = ix.start[k + 1];
            rng[r] = {b, e};
            if (b < e) _mm_prefetch((const char*)&ix.ent[b], _MM_HINT_T0);
          }
        }
        double tk1 = omp_get_wtime();
        t_key += tk1 - tk0;
        for (int p = 0; p < (allpairs ? 0 : L); p++) {
          for (int si = 0; si < ns; si++) {
            const ShapeIndex& ix = idx[si];
            uint32_t b = rng[(size_t)p * ns + si].first, e = rng[(size_t)p * ns + si].second;
            n_seed += e - b;
            for (uint32_t x = b; x < e; x++) {
              const Entry en = ix.ent[x];
              uint64_t dk = ((uint64_t)(en.qid + 1) << 32) | (uint32_t)(en.g - (uint32_t)p);
              const uint8_t* qa = Q.res.data() + en.g;
              const uint8_t* da = d + p;
              if (!P.twohit && P.coremin > -100) {
                int core = 0;
                for (int c = 0; c < ix.sh.span; c++) core += B62[qa[c]][da[c]];
                if (core < P.coremin) continue;
              }
              DV* ve = diag.find_or_insert(dk);
              if (p < ve->ext) continue;
              int last = ve->last;
              ve->last = p;
              if (P.twohit && (p - last > P.window || p - last < P.mindist)) continue;
              n_ext++;
              if (P.twohit && P.coremin > -100) {
                int core = 0;
                for (int c = 0; c < ix.sh.span; c++) core += B62[qa[c]][da[c]];
                if (core < P.coremin) continue;
              }
              // right extension from seed start
              int sc = 0, best = 0, i = 0, bi = 0;
              for (;; i++) {
                uint8_t qc = qa[i], dc = da[i];
                if (qc == SENT || dc == SENT) break;
                sc += B62[qc][dc];
                if (sc > best) {
                  best = sc;
                  bi = i;
                }
                if (i >= ix.sh.span && sc < best - P.xdrop) break;
              }
              ve->ext = p + max(i, bi + 1);
              int sl = 0, bl = 0;
              for (int j = -1;; j--) {
                sl += B62[qa[j]][da[j]];
                if (sl > bl) bl = sl;
                if (sl < bl - P.xdrop) break;
              }
              int tot = best + bl;
              if (tot >= P.segmin) {
                int32_t& ci = cand_idx[en.qid];
                if (ci < 0) {
                  ci = cands.size();
                  cands.push_back(Acc{en.qid, tot, 0, p - (int)(en.g - Q.off[en.qid])});
                } else {
                  Acc& ac = cands[ci];
                  if (tot > ac.best) {
                    ac.second = ac.best;
                    ac.best = tot;
                    ac.dg = p - (int)(en.g - Q.off[en.qid]);
                  } else if (tot > ac.second)
                    ac.second = tot;
                }
              }
            }
          }
        }
        // keep pairs whose best segment, or best two segments, pass the length-adjusted threshold
        {
          size_t w = 0;
          for (size_t c = 0; c < cands.size(); c++) {
            Acc ac = cands[c];
            cand_idx[ac.qid] = -1;
            double thr = P.ungap_min + (P.lenadj ? (qlog[ac.qid] + tlog) * 3.1486 : 0.0);
            int sc2 = ac.best + (ac.second > 0 ? ac.second - P.pairpen : 0);
            if (max(ac.best, sc2) >= thr) cands[w++] = ac;
          }
          cands.resize(w);
        }
        double tsw0 = omp_get_wtime();
        t_ext += tsw0 - tk1;
        if (allpairs) {
          cands.clear();
          for (size_t qi = 0; qi < nq; qi++) cands.push_back(Acc{(uint32_t)qi, 0, 0, 0});
        }
        for (auto& c : cands) {
          if (L == 0 || Q.len[c.qid] == 0) continue;
          n_sw++;
          int lo = 0, hi = L;
          if (!allpairs && P.winmargin >= 0) {
            lo = max(0, c.dg - P.winmargin);
            hi = min(L, c.dg + (int)Q.len[c.qid] + P.winmargin);
            if (hi <= lo) lo = 0, hi = L;
          }
          int s = P.sw8 ? sw_striped8(prof[c.qid], d + lo, hi - lo, swb.H1, swb.H2, swb.E, P.gapo, P.gape) : 255;
          if (s == 255) s = sw_striped(prof[c.qid], d + lo, hi - lo, swb16, P.gapo, P.gape);
          if (s >= minraw[c.qid]) out.push_back(Hit{c.qid, dbase + t, 0.f, s, (uint32_t)L});
        }
        t_sw += omp_get_wtime() - tsw0;
      }
    }
    dbase += nd;
    uint64_t cres = 0;
    for (size_t t = 0; t < nd; t++) cres += D.len[t];
    dres_total += cres;
    if (adapt && !allpairs && cres > 0) {
      double now = omp_get_wtime();
      double rate = (now - tchunk0) / cres;
      lvl_rate[level] = rate;
      double remaining = max(0.0, dres_est - (double)dres_total);
      double elapsed = now - t0;
      int nl = level;
      if (elapsed + rate * remaining > budget * 0.9 && level < NLEVEL - 1) nl = level + 1;
      else if (level > 1 && remaining > 0) {
        double r2 = lvl_rate[level - 1] > 0 ? lvl_rate[level - 1] : rate * 2.0;
        if (elapsed + r2 * remaining < budget * 0.7 && (level_set < 0 || level - 1 >= level_set)) nl = level - 1;
      }
      if (nl != level) {
        level = nl;
        apply_level(level);
        build_all();
        fprintf(stderr, "switch to level %d (elapsed %.0fs, projected %.0fs)\n", level, elapsed,
                elapsed + rate * remaining);
      }
    }
    // merge
    for (auto& th : thits) {
      for (auto& h : th) qhits[h.qid].push_back(h);
      th.clear();
      th.shrink_to_fit();
    }
    for (size_t i = 0; i < nq; i++) {
      auto& v = qhits[i];
      if (v.size() > (size_t)P.max_hits * 2) {
        nth_element(v.begin(), v.begin() + P.max_hits, v.end(),
                    [](const Hit& a, const Hit& b) { return a.raw > b.raw; });
        v.resize(P.max_hits);
      }
    }
    fprintf(stderr, "chunk done: %zu db seqs so far, %.1fs, seeds %.3g ext %.3g sw %.3g swtime %.1f key %.1f ext %.1f\n", (size_t)dbase,
            omp_get_wtime() - t0, (double)n_seed, (double)n_ext, (double)n_sw, t_sw, t_key, t_ext);
  }

  // output
  double ndb = (double)dbase;
  bool has_dup_q = false;
  {
    unordered_map<string, int> seen;
    for (size_t i = 0; i < nq; i++)
      if (!seen.emplace(qids.get(i), 1).second) has_dup_q = true;
  }
  FILE* fo = fopen(argv[3], "w");
  if (!fo) {
    fprintf(stderr, "cannot write %s\n", argv[3]);
    return 1;
  }
#pragma omp parallel for schedule(dynamic, 16)
  for (size_t i = 0; i < nq; i++) {
    auto& v = qhits[i];
    double m = Q.len[i];
    for (auto& h : v) {
      // pairwise (length-corrected) significance: bits - log2(m * tlen)
      double bits = bits_of(h.raw);
      h.score = (float)(P.rank_mode ? bits - log2(m / 250.0) - P.tlen_w * log2(h.tlen / 250.0) : bits);
    }
    sort(v.begin(), v.end(), [](const Hit& a, const Hit& b) {
      if (a.score != b.score) return a.score > b.score;
      return a.tid < b.tid;
    });
    if (v.size() > (size_t)P.max_hits) v.resize(P.max_hits);
    size_t w = 0;
    for (auto& h : v)
      if (62500.0 * ndb * pow(2.0, -(double)h.score) <= P.evalue_max) v[w++] = h;
    v.resize(w);
  }
  // Transitive rerank: when targets are themselves queries (all-against-all), a hit (q,t) gains
  // beta*ln(1+n) where n = number of shared strong neighbours of q and t.
  if (P.trans_beta > 0) {
    unordered_map<string, int32_t> qmap;
    for (size_t i = 0; i < nq; i++) qmap.emplace(qids.get(i), (int32_t)i);
    vector<vector<int32_t>> tq(nq);
    size_t nlinked = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : nlinked)
    for (size_t i = 0; i < nq; i++) {
      tq[i].resize(qhits[i].size());
      for (size_t j = 0; j < qhits[i].size(); j++) {
        auto it = qmap.find(dids.get(qhits[i][j].tid));
        tq[i][j] = it == qmap.end() ? -1 : it->second;
        nlinked += tq[i][j] >= 0 && tq[i][j] != (int32_t)i;
      }
    }
    fprintf(stderr, "linked hits %zu\n", nlinked);
    size_t nall = 0;
    for (size_t i = 0; i < nq; i++) nall += qhits[i].size();
    bool linked_mode = P.linkmode && nlinked > 0 && nlinked * 2 > nall;
    if (linked_mode) {
      vector<vector<uint64_t>> strong(nq);
      for (size_t i = 0; i < nq; i++) {
        for (size_t j = 0; j < qhits[i].size() && strong[i].size() < 200; j++)
          if (qhits[i][j].score >= P.trans_T && tq[i][j] != (int32_t)i) strong[i].push_back(qhits[i][j].tid);
        sort(strong[i].begin(), strong[i].end());
      }
      // db index -> query index for linked targets
      vector<int32_t> tid2q(dbase, -1);
      for (size_t i = 0; i < nq; i++)
        for (size_t j = 0; j < qhits[i].size(); j++)
          if (tq[i][j] >= 0) tid2q[qhits[i][j].tid] = tq[i][j];
      vector<vector<Hit>> added(nq);
#pragma omp parallel for schedule(dynamic, 16)
      for (size_t i = 0; i < nq; i++) {
        auto& v = qhits[i];
        const auto& sq = strong[i];
        if (sq.empty()) continue;
        auto shared = [&](int32_t t) {
          int sh = 0;
          for (uint64_t x : strong[t]) sh += binary_search(sq.begin(), sq.end(), x);
          return sh;
        };
        for (size_t j = 0; j < v.size(); j++) {
          int32_t t = tq[i][j];
          if (t < 0 || t == (int32_t)i) continue;
          int sh = shared(t);
          if (sh) v[j].score += (float)(P.trans_beta * log1p((double)sh));
        }
        if (P.trans_base > -1000) {
          // new hits: targets reached through >= 2 strong neighbours
          vector<uint64_t> have;
          for (auto& h : v) have.push_back(h.tid);
          sort(have.begin(), have.end());
          vector<uint64_t> reach;
          for (uint64_t k : sq) {
            int32_t kq = tid2q[k];
            if (kq < 0) continue;
            for (uint64_t x : strong[kq])
              if (!binary_search(have.begin(), have.end(), x)) reach.push_back(x);
          }
          sort(reach.begin(), reach.end());
          for (size_t a = 0; a < reach.size();) {
            size_t b = a;
            while (b < reach.size() && reach[b] == reach[a]) b++;
            int32_t t = tid2q[reach[a]];
            if ((int)(b - a) >= P.trans_minsh && t >= 0 && t != (int32_t)i) {
              int sh = shared(t);
              added[i].push_back(Hit{(uint32_t)i, reach[a],
                                     (float)(P.trans_base + P.trans_beta * log1p((double)sh)), 0, 0});
            }
            a = b;
          }
        }
      }
#pragma omp parallel for schedule(dynamic, 16)
      for (size_t i = 0; i < nq; i++) {
        auto& v = qhits[i];
        v.insert(v.end(), added[i].begin(), added[i].end());
        sort(v.begin(), v.end(), [](const Hit& a, const Hit& b) {
          if (a.score != b.score) return a.score > b.score;
          return a.tid < b.tid;
        });
        if (v.size() > (size_t)P.max_hits) v.resize(P.max_hits);
      }
    } else if (P.qq_beta > 0 && nq >= 2) {
     for (int iter = 0; iter < P.qq_iters; iter++) {
      // Query-query propagation: queries that share >= qq_m strong targets are related; each target
      // gains beta*ln(1+v), v = number of related queries for which it is strong, and targets with
      // v >= minsh that were not found directly are added with a base score.
      double shift = P.qq_shift * max(0.0, log2(max(ndb, 1.0) / 15000.0));
      double T = P.trans_T + shift, base = P.trans_base + shift;
      vector<vector<uint64_t>> strong(nq);
      unordered_map<uint64_t, vector<int32_t>> inv;
      for (size_t i = 0; i < nq; i++) {
        for (size_t j = 0; j < qhits[i].size() && strong[i].size() < 200; j++)
          if (qhits[i][j].score >= T && tq[i][j] != (int32_t)i) strong[i].push_back(qhits[i][j].tid);
        sort(strong[i].begin(), strong[i].end());
        for (uint64_t t : strong[i]) inv[t].push_back((int32_t)i);
      }
      vector<vector<Hit>> added(nq);
      size_t nadd = 0;
#pragma omp parallel reduction(+ : nadd)
      {
        vector<int32_t> cnt(nq, 0), touched;
        vector<uint64_t> reach, have;
        vector<pair<int, int32_t>> rel;
#pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < nq; i++) {
          if (strong[i].empty()) continue;
          touched.clear();
          for (uint64_t t : strong[i]) {
            auto it = inv.find(t);
            if (it == inv.end()) continue;
            for (int32_t q2 : it->second) {
              if (q2 == (int32_t)i) continue;
              if (cnt[q2]++ == 0) touched.push_back(q2);
            }
          }
          reach.clear();
          rel.clear();
          for (int32_t q2 : touched) {
            double need = max((double)P.qq_m, P.qq_frac * min(strong[i].size(), strong[q2].size()));
            if (cnt[q2] >= need) rel.push_back({cnt[q2], q2});
            cnt[q2] = 0;
          }
          if (rel.size() > (size_t)P.qq_maxrel) {
            partial_sort(rel.begin(), rel.begin() + P.qq_maxrel, rel.end(), greater<pair<int, int32_t>>());
            rel.resize(P.qq_maxrel);
          }
          for (auto& r : rel)
            for (uint64_t t : strong[r.second]) reach.push_back(t);
          if (reach.empty()) continue;
          sort(reach.begin(), reach.end());
          auto& v = qhits[i];
          have.clear();
          for (auto& h : v) have.push_back(h.tid);
          vector<size_t> ord(v.size());
          for (size_t j = 0; j < v.size(); j++) ord[j] = j;
          sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return v[a].tid < v[b].tid; });
          sort(have.begin(), have.end());
          const char* qn = qids.get(i);
          for (size_t a = 0; a < reach.size();) {
            size_t b = a;
            while (b < reach.size() && reach[b] == reach[a]) b++;
            int vote = b - a;
            auto pos = lower_bound(have.begin(), have.end(), reach[a]);
            if (pos != have.end() && *pos == reach[a]) {
              Hit& h = v[ord[pos - have.begin()]];
              float s0 = h.score;
              if (vote >= P.trans_minsh && P.trans_base > -1000 && P.qq_floor) s0 = max(s0, (float)base);
              h.score = s0 + (float)(P.qq_beta * log1p((double)vote));
            } else if (vote >= P.trans_minsh && P.trans_base > -1000 && strcmp(dids.get(reach[a]), qn) != 0) {
              added[i].push_back(Hit{(uint32_t)i, reach[a], (float)(base + P.qq_beta * log1p((double)vote)), 0, 0});
              nadd++;
            }
            a = b;
          }
        }
      }
      fprintf(stderr, "query-query propagation: T %.1f, %zu added\n", T, nadd);
#pragma omp parallel for schedule(dynamic, 16)
      for (size_t i = 0; i < nq; i++) {
        auto& v = qhits[i];
        v.insert(v.end(), added[i].begin(), added[i].end());
        sort(v.begin(), v.end(), [](const Hit& a, const Hit& b) {
          if (a.score != b.score) return a.score > b.score;
          return a.tid < b.tid;
        });
        if (v.size() > (size_t)P.max_hits) v.resize(P.max_hits);
      }
     }
    }
  }
  unordered_map<string, int> qseen;  // guard against duplicate query ids (merge into first block)
  vector<char> qdone(nq, 0);
  for (size_t i0 = 0; i0 < nq; i0++) {
    if (qdone[i0]) continue;
    // gather all query records with this id (normally exactly one)
    vector<Hit> merged;
    const char* qn = qids.get(i0);
    for (size_t i = i0; i < (has_dup_q ? nq : i0 + 1); i++) {
      if (i != i0 && (qdone[i] || strcmp(qids.get(i), qn) != 0)) continue;
      qdone[i] = 1;
      merged.insert(merged.end(), qhits[i].begin(), qhits[i].end());
    }
    sort(merged.begin(), merged.end(), [](const Hit& a, const Hit& b) {
      if (a.score != b.score) return a.score > b.score;
      return a.tid < b.tid;
    });
    unordered_map<string, int> tseen;
    int nout = 0;
    for (auto& h : merged) {
      if (nout >= P.max_hits) break;
      if (!tseen.emplace(dids.get(h.tid), 1).second) continue;
      nout++;
      // e-value on the pairwise scale times the number of db sequences
      double ev = 62500.0 * ndb * pow(2.0, -(double)h.score);
      fprintf(fo, "%s\t%s\t%.3g\t%.2f\n", qn, dids.get(h.tid), ev, h.score);
    }
  }
  (void)qseen;
  fclose(fo);
  fprintf(stderr, "done %.1fs\n", omp_get_wtime() - t0);
  return 0;
}
