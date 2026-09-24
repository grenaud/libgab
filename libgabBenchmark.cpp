/*
 * libgabBenchmark.cpp
 *
 * Correctness + performance benchmark suite for libgab.h.
 * Does NOT modify libgab.h/.cpp or any other library file - it only
 * exercises the public inline functions declared there.
 *
 * Build/run: ./runBenchmark.sh   (see that script for the raw g++ command)
 *
 * Usage: ./libgabBenchmark [scale]
 *   scale : multiplier applied to the iteration count of every benchmark
 *           (default 1.0). Use e.g. 0.1 for a quick smoke run or 5 for a
 *           heavier run.
 */

#include "libgab.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <algorithm>
#include <set>
#include <sys/stat.h>

using namespace std;
using Clock = chrono::steady_clock;

// ---------------------------------------------------------------------
// Minimal test harness (no external test framework is installed)
// ---------------------------------------------------------------------
static unsigned long g_pass = 0;
static unsigned long g_fail = 0;

#define CHECK(cond)                                                        \
    do {                                                                   \
        if (cond) { g_pass++; }                                            \
        else {                                                             \
            g_fail++;                                                      \
            cerr << "  [FAIL] " << __FILE__ << ":" << __LINE__             \
                 << "  (" << #cond << ")" << endl;                         \
        }                                                                  \
    } while (0)

#define CHECK_EQ(actual, expected)                                         \
    do {                                                                   \
        auto _a = (actual);                                                \
        auto _e = (expected);                                              \
        if (_a == _e) { g_pass++; }                                        \
        else {                                                             \
            g_fail++;                                                      \
            cerr << "  [FAIL] " << __FILE__ << ":" << __LINE__             \
                 << "  expected [" << _e << "] got [" << _a << "]"         \
                 << "  (" << #actual << ")" << endl;                       \
        }                                                                  \
    } while (0)

#define CHECK_NEAR(actual, expected, tol)                                  \
    do {                                                                   \
        double _a = (double)(actual);                                     \
        double _e = (double)(expected);                                   \
        if (fabs(_a - _e) <= (tol)) { g_pass++; }                          \
        else {                                                             \
            g_fail++;                                                      \
            cerr << "  [FAIL] " << __FILE__ << ":" << __LINE__             \
                 << "  expected ~" << _e << " got " << _a                  \
                 << "  (" << #actual << ")" << endl;                       \
        }                                                                  \
    } while (0)

static void section(const string & name) {
    cout << "\n=== " << name << " ===\n";
}

// double return version so callers can sum up total wall time if desired
template <typename F>
double benchmark(const string & name, unsigned long iterations, F f) {
    // warm-up (helps avoid first-touch page-fault noise)
    for (unsigned long i = 0; i < min<unsigned long>(iterations, 100); i++) f(i);

    auto start = Clock::now();
    for (unsigned long i = 0; i < iterations; i++) f(i);
    auto end = Clock::now();

    double secs = chrono::duration<double>(end - start).count();
    double nsPerOp = (secs * 1e9) / double(iterations);
    double opsPerSec = double(iterations) / secs;

    printf("  %-42s %10lu iters  %10.2f ns/op  %14.0f ops/s  (%.4fs)\n",
           name.c_str(), iterations, nsPerOp, opsPerSec, secs);
    return secs;
}

static double SCALE = 1.0;
static unsigned long N(unsigned long base) {
    unsigned long v = (unsigned long)(base * SCALE);
    return v == 0 ? 1 : v;
}

// volatile sink to prevent the optimizer from eliding benchmarked work
static volatile unsigned long long sinkU64 = 0;
static volatile double sinkD = 0;
static volatile char sinkC = 0;
static volatile int sinkI = 0;

// ---------------------------------------------------------------------
// DNA / base utilities
// ---------------------------------------------------------------------
static void testDNAUtils() {
    section("DNA/base utilities - correctness");

    CHECK_EQ(isValidDNA('A'), true);
    CHECK_EQ(isValidDNA('n'), true);
    CHECK_EQ(isValidDNA('Z'), false);

    CHECK_EQ(isResolvedDNA('N'), false);
    CHECK_EQ(isResolvedDNA('t'), true);

    CHECK_EQ(isAmbiguousUIPAC('R'), true);
    CHECK_EQ(isAmbiguousUIPAC('A'), false);

    CHECK_EQ(base2int('N'), 0);
    CHECK_EQ(base2int('a'), 1);
    CHECK_EQ(base2int('C'), 2);
    CHECK_EQ(base2int('g'), 3);
    CHECK_EQ(base2int('T'), 4);

    CHECK_EQ(baseResolved2int('A'), 0);
    CHECK_EQ(baseResolved2int('c'), 1);
    CHECK_EQ(baseResolved2int('G'), 2);
    CHECK_EQ(baseResolved2int('t'), 3);

    CHECK_EQ(complement('A'), 'T');
    CHECK_EQ(complement('c'), 'g');
    CHECK_EQ(complement('N'), 'N');
    CHECK_EQ(complementInt(0), 3);
    CHECK_EQ(complementInt(2), 1);

    CHECK_EQ(reverseComplement("ATCG"), "CGAT");
    CHECK_EQ(reverseComplement(""), "");

    // dimer2index: A,C,G,T -> {0,1,2}/{3,4,5}/{6,7,8}/{9,10,11}
    CHECK_EQ(dimer2index('A', 'C'), 0);
    CHECK_EQ(dimer2index('A', 'T'), 2);
    CHECK_EQ(dimer2index('T', 'G'), 11);
    CHECK_EQ(dimer2indexInt(0, 1), 0);
    CHECK_EQ(dimer2indexInt(3, 2), 11);

    // twoBases2index: 16 possibilities incl. same-base pairs
    CHECK_EQ(twoBases2index('A', 'A'), 0);
    CHECK_EQ(twoBases2index('T', 'T'), 15);
    CHECK_EQ(twoBases2index('G', 'C'), 9);

    // allelePair2Int table from the doc comment
    CHECK_EQ(allelePair2Int('A', 'A'), 0);
    CHECK_EQ(allelePair2Int('A', 'T'), 3);
    CHECK_EQ(allelePair2Int('G', 'G'), 10);
    CHECK_EQ(allelePair2Int('t', 'c'), 13);

    CHECK_EQ(isPotentialTransition('A', 'G'), true);
    CHECK_EQ(isPotentialTransition('A', 'C'), false);
    CHECK_EQ(isPotentialTransition('C', 'T'), true);
    CHECK_EQ(isPotentialTransition('G', 'A'), true);
    CHECK_EQ(isPotentialTransition('T', 'C'), true);

    CHECK_EQ(dinucleotide2uipac('A', 'G'), 'R');
    CHECK_EQ(dinucleotide2uipac('G', 'A'), 'R'); // order independent
    CHECK_EQ(dinucleotide2uipac('C', 'T'), 'Y');
    CHECK_EQ(dinucleotide2uipac('A', 'A'), 'A');

    string s1 = "TAT";
    CHECK_EQ(seq2uint64(s1), (uint64_t)51); // T=3,A=0,T=3 -> 0b110011 = 51

    string longSeq = randomDNASeq(31);
    CHECK_EQ(longSeq.size(), (size_t)31);
    bool allACGT = true;
    for (char c : longSeq) if (string("ACGT").find(c) == string::npos) allACGT = false;
    CHECK(allACGT);
}

static void benchDNAUtils() {
    section("DNA/base utilities - benchmark");
    string seq = randomDNASeq(150);

    benchmark("isValidDNA", N(20000000), [&](unsigned long i) {
        sinkI = isValidDNA(seq[i % seq.size()]);
    });
    benchmark("base2int", N(20000000), [&](unsigned long i) {
        sinkI = base2int(seq[i % seq.size()]);
    });
    benchmark("complement", N(20000000), [&](unsigned long i) {
        sinkC = complement(seq[i % seq.size()]);
    });
    benchmark("reverseComplement(150bp)", N(500000), [&](unsigned long) {
        string r = reverseComplement(seq);
        sinkI = (int)r.size();
    });
    string seq32 = randomDNASeq(30);
    benchmark("seq2uint64(30bp)", N(2000000), [&](unsigned long) {
        sinkU64 = seq2uint64(seq32);
    });
    benchmark("randomDNASeq(150bp)", N(500000), [&](unsigned long) {
        string r = randomDNASeq(150, false);
        sinkI = (int)r.size();
    });
    benchmark("dinucleotide2uipac", N(20000000), [&](unsigned long i) {
        sinkC = dinucleotide2uipac(seq[i % seq.size()], seq[(i + 1) % seq.size()]);
    });
}

// ---------------------------------------------------------------------
// String utilities
// ---------------------------------------------------------------------
static void testStringUtils() {
    section("String utilities - correctness");

    CHECK_EQ(starsWith("hello world", "hello"), true);
    CHECK_EQ(starsWith("hi", "hello"), false);

    CHECK_EQ(boolStringify(true), string("true"));
    CHECK_EQ(boolStringify(false), string("false"));

    {
        string bp = "A"; CHECK_EQ(validOneBP(bp), true);
        string bp2 = "N"; CHECK_EQ(validOneBP(bp2), false);
        string bp3 = "AC"; CHECK_EQ(validOneBP(bp3), false);
    }
    CHECK_EQ(validAltBP(string(".")), true);
    CHECK_EQ(validAltBP(string("G")), true);
    CHECK_EQ(validAltBP(string("N")), false);

    {
        vector<string> t = allTokens("a:b:c", ':');
        CHECK_EQ(t.size(), (size_t)3);
        CHECK_EQ(t[0], string("a"));
        CHECK_EQ(t[2], string("c"));
    }
    {
        vector<string> t = allTokens("", ':');
        CHECK_EQ(t.size(), (size_t)1);
        CHECK_EQ(t[0], string(""));
    }
    {
        vector<string> t = allTokens(":a::b:", ':');
        // leading/trailing/double delimiters produce empty tokens
        CHECK_EQ(t.size(), (size_t)5);
        CHECK_EQ(t[0], string(""));
        CHECK_EQ(t[2], string(""));
    }
    {
        vector<string> t = allTokensWhiteSpaces("f1\tf2   f3  f4\tf5");
        CHECK_EQ(t.size(), (size_t)5);
        CHECK_EQ(t[3], string("f4"));
    }
    {
        vector<string> a = allTokensWhiteSpaces("  a  b\tc ");
        vector<string> b = splitWS("  a  b\tc ");
        CHECK_EQ(a.size(), b.size());
        for (size_t i = 0; i < a.size(); i++) CHECK_EQ(a[i], b[i]);
    }

    CHECK_EQ(isInsert("A,B,C"), false);
    CHECK_EQ(isInsert("AB,C"), true);
    CHECK_EQ(isInsert(""), false);

    {
        unique_ptr<map<string,string>> m(info2map("NS=3;DP=14;AF=0.5;DB;H2"));
        CHECK_EQ((*m)["NS"], string("3"));
        CHECK_EQ((*m)["DP"], string("14"));
        CHECK_EQ((*m)["AF"], string("0.5"));
        CHECK_EQ((*m)["DB"], string(""));
        CHECK_EQ((*m)["H2"], string(""));
    }

    CHECK_EQ(string2uint("123"), (unsigned int)123);

    CHECK_EQ(stringify<int>(42), string("42"));
    CHECK_EQ(stringify<double>(3.5), string("3.5"));
    CHECK_EQ(destringify<int>("42"), 42);
    CHECK_NEAR(destringify<double>("3.14"), 3.14, 1e-9);
    CHECK_EQ(destringify<bool>("1"), true);
    CHECK_EQ(destringify<bool>("0"), false);

    {
        string s = printIntAsWhitePaddedString(10, 5);
        CHECK_EQ(s.size(), (size_t)5);
        string t = s; trimWhiteSpacesBothEnds(&t);
        CHECK_EQ(destringify<int>(t), 10);
    }
    {
        string s = printDoubleAsWhitePaddedString(12.34, 3, 2);
        string t = s; trimWhiteSpacesBothEnds(&t);
        CHECK_NEAR(destringify<double>(t), 12.34, 0.01);
    }

    CHECK_EQ(isInt("19"), true);
    CHECK_EQ(isInt("boo"), false);
    CHECK_EQ(isInt("123.3"), false);
    CHECK_EQ(isPositiveInt("19"), true);
    CHECK_EQ(isPositiveInt("-19"), false);
    CHECK_EQ(isPositiveInt("boo"), false);

    {
        string b = var2binary((unsigned char)5);
        CHECK_EQ(b, string("00000101"));
    }

    CHECK_EQ(editDistTwoStrings("TEST", "TEST"), 0);
    CHECK_EQ(editDistTwoStrings("TEST", "TAST"), 1);
    CHECK_EQ(editDistTwoStrings("TEST", "FAST"), 2);
    {
        string a = "TEST", b = "FAST";
        CHECK_EQ(hammingDistance(a, b), 2);
    }

    CHECK_EQ(strEndsWith("hello.bam", ".bam"), true);
    CHECK_EQ(strEndsWith("hello.bam", ".sam"), false);
    CHECK_EQ(strBeginsWith("chr10", "chr"), true);
    CHECK_EQ(strBeginsWith("10", "chr"), false);

    {
        vector<int> v{1, 2, 3};
        CHECK_EQ(vectorToString(v, ","), string("1,2,3"));
        vector<int> empty;
        CHECK_EQ(vectorToString(empty, ","), string(""));
    }
    {
        int arr[] = {5, 7, 8, 9, 1, 2};
        CHECK_EQ(arrayToString(arr, 6, "-"), string("5-7-8-9-1-2"));
    }
    {
        vector<int> v{1, 2, 3};
        CHECK_EQ(iteratorToString(v, ","), string("1,2,3"));
    }

    CHECK_EQ(zeroPad(5, 3), string("005"));
    CHECK_EQ(zeroPad(123, 3), string("123"));

    CHECK_EQ(thousandSeparator(1234567), string("1,234,567"));
    CHECK_EQ(thousandSeparator(999), string("999"));
    CHECK_EQ(thousandSeparator(1000), string("1,000"));

    {
        string s = "   asdsa ad asd\t\n ";
        trimWhiteSpacesBothEnds(&s);
        CHECK_EQ(s, string("asdsa ad asd"));
    }

    CHECK_EQ(isStringNatNumber("1239"), true);
    CHECK_EQ(isStringNatNumber("12a9"), false);

    CHECK_EQ(removeDigitsDots("chr1.fa.gz.123"), string("chr1.fa.gz"));
    CHECK_EQ(removeDigitsDots("plainname"), string("plainname"));
}

static void benchStringUtils() {
    section("String utilities - benchmark");

    string csv = "field1:field2:field3:field4:field5:field6:field7:field8";
    benchmark("allTokens(':' delim, 8 fields)", N(2000000), [&](unsigned long) {
        vector<string> t = allTokens(csv, ':');
        sinkI = (int)t.size();
    });

    string ws = "f1\tf2   f3  f4\tf5  f6\tf7";
    benchmark("allTokensWhiteSpaces(7 fields)", N(1000000), [&](unsigned long) {
        vector<string> t = allTokensWhiteSpaces(ws);
        sinkI = (int)t.size();
    });

    benchmark("trimWhiteSpacesBothEnds", N(2000000), [&](unsigned long) {
        string s = "   padded string here   ";
        trimWhiteSpacesBothEnds(&s);
        sinkI = (int)s.size();
    });

    benchmark("stringify<int>", N(5000000), [&](unsigned long i) {
        sinkI = (int)stringify((int)i).size();
    });
    benchmark("destringify<int>", N(5000000), [&](unsigned long) {
        sinkI = destringify<int>("123456");
    });

    benchmark("isInt", N(5000000), [&](unsigned long) {
        sinkI = isInt("123456");
    });
    benchmark("isInteger", N(5000000), [&](unsigned long) {
        sinkI = isInteger("123456");
    });

    string vcfInfo = "NS=3;DP=14;AF=0.5;DB;H2;AC=1,2;AN=4";
    benchmark("info2map(7 fields)", N(500000), [&](unsigned long) {
        map<string,string> * m = info2map(vcfInfo);
        sinkI = (int)m->size();
        delete m;
    });

    string s1 = "TESTSTRINGOFLENGTHFOR", s2 = "TASTSTRINGOFLENGTHFOR";
    benchmark("editDistTwoStrings(21 chars)", N(5000000), [&](unsigned long) {
        sinkI = editDistTwoStrings(s1, s2);
    });
    benchmark("hammingDistance(21 chars)", N(5000000), [&](unsigned long) {
        sinkI = hammingDistance(s1, s2);
    });

    vector<int> v100;
    for (int i = 0; i < 100; i++) v100.push_back(i);
    benchmark("vectorToString(100 ints)", N(500000), [&](unsigned long) {
        string s = vectorToString(v100, ",");
        sinkI = (int)s.size();
    });

    benchmark("thousandSeparator(uint)", N(5000000), [&](unsigned long i) {
        sinkI = (int)thousandSeparator((unsigned int)(i % 1000000000)).size();
    });
}

// ---------------------------------------------------------------------
// Math / stats utilities
// ---------------------------------------------------------------------
static void testMathUtils() {
    section("Math/stats utilities - correctness");

    CHECK_NEAR(oplus<double>(log10(0.5), log10(0.5)), log10(1.0), 1e-9);
    CHECK_NEAR(oplusnatl<long double>(log(0.5L), log(0.5L)), log(1.0L), 1e-9);
    CHECK_NEAR(oplusl<long double>(log10l(0.25L), log10l(0.75L)), log10l(1.0L), 1e-9);
    CHECK_NEAR(oplusInit<double>(0.0, log10(0.5)), log10(0.5), 1e-9); // x==0 => discarded

    CHECK_EQ(nChoosek(5, 2), (uint64_t)10);
    CHECK_EQ(nChoosek(6, 3), (uint64_t)20);
    CHECK_EQ(nChoosek(10, 0), (uint64_t)1);
    CHECK_EQ(nChoosek(10, 10), (uint64_t)1);
    CHECK_EQ(nChoosek(44, 2), nChoosek(44, 42));

    CHECK_NEAR(poisson_pmf(0, 1.0), exp(-1.0), 1e-9);
    CHECK_NEAR(poisson_pmf(1, 1.0), exp(-1.0), 1e-9);
    CHECK_NEAR(poisson_pmf(2, 2.0), (4.0 / 2.0) * exp(-2.0), 1e-9);

    {
        vector<double> x{1, 2, 3, 4, 5};
        vector<double> y{2, 4, 6, 8, 10};
        CHECK_NEAR(correlation(x, y), 1.0, 1e-9);
        vector<double> yInv{10, 8, 6, 4, 2};
        CHECK_NEAR(correlation(x, yInv), -1.0, 1e-9);
    }

    {
        vector<double> v{2, 4, 4, 4, 5, 5, 7, 9};
        pair<double,double> ms = computeMeanSTDDEV(v);
        CHECK_NEAR(ms.first, 5.0, 1e-9);
        CHECK_NEAR(ms.second, 2.13809, 1e-4);
    }

    {
        static const int arr[] = {1, 4, 10, 16, 20, 22, 100};
        vector<int> v(arr, arr + 7);
        vector<int> d = vectorDist(v);
        vector<int> expected{3, 3, 6, 4, 2, 2, 78};
        CHECK_EQ(d.size(), expected.size());
        bool same = (d == expected);
        CHECK(same);
    }

    {
        vector<int> v{5, 9, 1, 9, 3}; // ties allowed
        pair<int,int> fs = firstAndSecondHighestVector(v);
        CHECK_EQ(fs.first, 9);
        CHECK_EQ(fs.second, 9);
    }
    {
        double arr[] = {-1747.38, -393.709, -463.553, -742.378};
        pair<double,double> fs = firstAndSecondHighestArray(arr, 4);
        CHECK_NEAR(fs.first, -393.709, 1e-6);
        CHECK_NEAR(fs.second, -463.553, 1e-6);
    }

    {
        // sanity: jackknife CI should be finite and bracket a stable estimate
        // when leave-one-out estimates are all identical to the full estimate.
        double S = 0.25;
        vector<double> pseudo(20, 0.25);
        pair<double,double> ci = computeJackknifeConfIntervals(S, pseudo);
        CHECK(isfinite(ci.first));
        CHECK(isfinite(ci.second));
        CHECK_NEAR(ci.first, 0.25, 1e-9);
        CHECK_NEAR(ci.second, 0.25, 1e-9);
    }

    {
        map<string,int> m; m["a"] = 1; m["b"] = 2; m["c"] = 3;
        vector<string> keys = allKeysMap(m);
        sort(keys.begin(), keys.end());
        vector<string> expected{"a", "b", "c"};
        CHECK(keys == expected);
    }
}

static void benchMathUtils() {
    section("Math/stats utilities - benchmark");

    benchmark("oplus (log-sum-exp base10)", N(10000000), [&](unsigned long i) {
        sinkD = oplus<double>(-1.0 - (i % 100) * 0.001, -2.0);
    });
    benchmark("oplusnatl (natural log-sum-exp)", N(10000000), [&](unsigned long i) {
        sinkD = oplusnatl<long double>(-1.0L - (i % 100) * 0.001L, -2.0L);
    });
    benchmark("nChoosek(44,k)", N(2000000), [&](unsigned long i) {
        sinkU64 = nChoosek(44, 1 + (i % 43));
    });
    benchmark("poisson_pmf", N(5000000), [&](unsigned long i) {
        sinkD = poisson_pmf(double(i % 50), 20.0);
    });

    vector<double> x, y;
    for (int i = 0; i < 1000; i++) { x.push_back(i * 0.37); y.push_back(i * 0.71 + 3.0); }
    benchmark("correlation(1000 pts)", N(50000), [&](unsigned long) {
        sinkD = correlation(x, y);
    });
    benchmark("computeMeanSTDDEV(1000 pts)", N(100000), [&](unsigned long) {
        pair<double,double> r = computeMeanSTDDEV(x);
        sinkD = r.first + r.second;
    });

    vector<int> sortedVec;
    for (int i = 0; i < 1000; i++) sortedVec.push_back(i * 3);
    benchmark("vectorDist(1000 sorted ints)", N(50000), [&](unsigned long) {
        vector<int> d = vectorDist(sortedVec);
        sinkI = (int)d.size();
    });

    vector<double> jk(200, 0.42);
    benchmark("computeJackknifeConfIntervals(200)", N(100000), [&](unsigned long) {
        pair<double,double> ci = computeJackknifeConfIntervals(0.42, jk);
        sinkD = ci.first + ci.second;
    });
}

// ---------------------------------------------------------------------
// RNG utilities
// ---------------------------------------------------------------------
static void testRNGUtils() {
    section("RNG utilities - correctness (statistical sanity checks)");

    {
        unsigned long trueCount = 0, total = 20000;
        for (unsigned long i = 0; i < total; i++) if (randomBool()) trueCount++;
        double frac = double(trueCount) / total;
        CHECK(frac > 0.35 && frac < 0.65); // should be ~0.5
    }
    {
        int lo = 10, hi = 20;
        int minSeen = 1000, maxSeen = -1000;
        double sum = 0;
        int total = 20000;
        for (int i = 0; i < total; i++) {
            int v = randomInt(lo, hi);
            CHECK(v >= lo && v <= hi);
            minSeen = min(minSeen, v);
            maxSeen = max(maxSeen, v);
            sum += v;
        }
        CHECK_EQ(minSeen, lo);
        CHECK_EQ(maxSeen, hi);
        double mean = sum / total;
        CHECK(fabs(mean - 15.0) < 1.0); // midpoint of [10,20]
    }
    {
        int total = 20000;
        double sum = 0;
        for (int i = 0; i < total; i++) {
            double p = randomProb();
            CHECK(p >= 0.0 && p <= 1.0);
            sum += p;
        }
        double mean = sum / total;
        CHECK(fabs(mean - 0.5) < 0.05);
    }
    {
        for (int i = 0; i < 5000; i++) {
            for (int base = 0; base <= 3; base++) {
                int r = randomBPExceptInt(base);
                CHECK(r >= 0 && r <= 3);
                CHECK(r != base);
            }
        }
    }
    {
        // transitions only
        CHECK_EQ(randomBPExceptIntTS(0), 2);
        CHECK_EQ(randomBPExceptIntTS(1), 3);
        CHECK_EQ(randomBPExceptIntTS(2), 0);
        CHECK_EQ(randomBPExceptIntTS(3), 1);
    }
    {
        for (int i = 0; i < 2000; i++) {
            int a = 0, c = 1, g = 2, t = 3;
            int ra = randomBPExceptIntTV(a);
            CHECK(ra == 1 || ra == 3); // transversion from A is C or T
            int rg = randomBPExceptIntTV(g);
            CHECK(rg == 1 || rg == 3);
            int rc = randomBPExceptIntTV(c);
            CHECK(rc == 0 || rc == 2);
            int rt = randomBPExceptIntTV(t);
            CHECK(rt == 0 || rt == 2);
        }
    }
    {
        // uniqueness check on 48-bit random values: collisions should be rare
        std::set<unsigned int> seen;
        int total = 2000;
        for (int i = 0; i < total; i++) seen.insert(randomUint());
        CHECK(seen.size() > (size_t)(total * 0.99));
    }
}

static void benchRNGUtils() {
    section("RNG utilities - benchmark");

    benchmark("randomBool", N(5000000), [&](unsigned long) { sinkI = randomBool(); });
    benchmark("randomInt(1,1000000)", N(5000000), [&](unsigned long) { sinkI = randomInt(1, 1000000); });
    benchmark("randomProb", N(5000000), [&](unsigned long) { sinkD = randomProb(); });
    benchmark("randomUint", N(5000000), [&](unsigned long) { sinkU64 = randomUint(); });
    benchmark("randomBPExceptInt", N(5000000), [&](unsigned long i) { sinkI = randomBPExceptInt(i % 4); });
    benchmark("randomBPExceptIntTV", N(5000000), [&](unsigned long i) { sinkI = randomBPExceptIntTV(i % 4); });
}

// ---------------------------------------------------------------------
// Chromosome-name comparison utilities
// ---------------------------------------------------------------------
static void testChrUtils() {
    section("Chromosome comparison utilities - correctness");

    CHECK_EQ(compare2Chrs("1", "2"), -1);
    CHECK_EQ(compare2Chrs("2", "1"), 1);
    CHECK_EQ(compare2Chrs("1", "1"), 0);
    CHECK_EQ(compare2Chrs("10", "2"), 1);   // numeric-aware: 10 > 2
    CHECK_EQ(compare2Chrs("2", "10"), -1);
    CHECK_EQ(compare2Chrs("10", "MT"), -1); // numbers sort before non-numeric
    CHECK_EQ(compare2Chrs("MT", "10"), 1);
    // Regression test for a fixed bug: once a shared non-numeric prefix
    // ("chr") is stripped, the numeric suffixes must compare numerically
    // (chr10 > chr2) even when they diverge at their very first character.
    // This used to fall back to plain lexicographic string comparison and
    // incorrectly return -1 here.
    CHECK_EQ(compare2Chrs("chr10", "chr2"), 1);
    CHECK_EQ(compare2Chrs("chr2", "chr10"), -1);
    CHECK_EQ(compare2Chrs("chrX", "chrUn"), -1); // common prefix 'chr', then shorter suffix "X" sorts first

    CHECK_EQ(cmp2Chrs("1", "2"), true);
    CHECK_EQ(cmp2Chrs("2", "1"), false);

    {
        string humanchr[] = {"1","2","3","4","5","6","7","8","9","10","11","12",
                              "13","14","15","16","17","18","19","20","21","22","X","Y","MT"};
        vector<string> v(humanchr, humanchr + 25);
        // shuffle deterministically then re-sort
        vector<string> shuffled = v;
        reverse(shuffled.begin(), shuffled.end());
        sort(shuffled.begin(), shuffled.end(), cmp2Chrs);
        // numeric chromosomes must come out in numeric order 1..22
        for (int i = 0; i < 22; i++) {
            CHECK_EQ(shuffled[i], stringify(i + 1));
        }
    }
    {
        // Same regression, with a shared "chr" prefix (this is the exact
        // shape that used to sort wrong: chr9/chr10/.../chr22 interleaved
        // lexicographically instead of numerically).
        vector<string> chrN;
        for (int i = 1; i <= 22; i++) chrN.push_back("chr" + stringify(i));
        vector<string> shuffled = chrN;
        reverse(shuffled.begin(), shuffled.end());
        sort(shuffled.begin(), shuffled.end(), cmp2Chrs);
        for (int i = 0; i < 22; i++) {
            CHECK_EQ(shuffled[i], string("chr") + stringify(i + 1));
        }
    }
}

static void benchChrUtils() {
    section("Chromosome comparison utilities - benchmark");

    benchmark("compare2Chrs(numeric)", N(3000000), [&](unsigned long i) {
        sinkI = compare2Chrs(stringify(i % 22 + 1), stringify((i + 1) % 22 + 1));
    });
    benchmark("compare2Chrs(chrN form)", N(3000000), [&](unsigned long i) {
        sinkI = compare2Chrs("chr" + stringify(i % 22 + 1), "chr" + stringify((i + 1) % 22 + 1));
    });

    vector<string> chrs;
    string raw[] = {"chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18",
                    "chr19","chr1","chr20","chr21","chr22","chrX","chrY","chrMT","chrUn"};
    for (auto & s : raw) chrs.push_back(s);
    benchmark("sort(18 chr names, cmp2Chrs)", N(200000), [&](unsigned long) {
        vector<string> c = chrs;
        sort(c.begin(), c.end(), cmp2Chrs);
        sinkI = (int)c.size();
    });
}

// ---------------------------------------------------------------------
// Filesystem / environment utilities
// ---------------------------------------------------------------------
static string g_scratchDir;

static void setupScratch(const char * argv0) {
    string base = "/tmp/libgabBenchmarkScratch";
    // Use the harness scratchpad if present via env var, else /tmp fallback.
    const char * envScratch = getenv("LIBGAB_BENCH_SCRATCH");
    if (envScratch) base = string(envScratch);
    mkdir(base.c_str(), 0755);
    g_scratchDir = base;
}

static void testFileUtils(const char * argv0) {
    section("Filesystem/environment utilities - correctness");

    CHECK_EQ(isDirectory(g_scratchDir), true);
    CHECK_EQ(isDirectory(g_scratchDir + "/does_not_exist_xyz"), false);

    string unixFile = g_scratchDir + "/unix.txt";
    string dosFile  = g_scratchDir + "/dos.txt";
    string macFile  = g_scratchDir + "/mac.txt";
    {
        ofstream f(unixFile, ios::binary); f << "line1\nline2\n"; }
    {
        ofstream f(dosFile, ios::binary); f << "line1\r\nline2\r\n"; }
    {
        ofstream f(macFile, ios::binary); f << "line1\rline2\r"; }

    CHECK_EQ(isFile(unixFile), true);
    CHECK_EQ(isFile(g_scratchDir), false); // a directory is not a "file"

    CHECK_EQ(isDos(unixFile), false);
    CHECK_EQ(isDos(dosFile), true);
    CHECK_EQ(isMac(unixFile), false);
    CHECK_EQ(isMac(macFile), true);
    CHECK_EQ(isMac(dosFile), false); // CRLF is not classified as Mac-only

    {
        vector<string> entries = getdir(g_scratchDir);
        bool foundUnix = false;
        for (auto & e : entries) if (e == "unix.txt") foundUnix = true;
        CHECK(foundUnix);
    }

    CHECK_EQ(getHomeDir().empty(), false);

    {
        string full = getFullPath(g_scratchDir);
        CHECK(strEndsWith(full, "/"));
        CHECK(isDirectory(full));
    }

    {
        char * rp = getRealpath(argv0);
        CHECK(rp != nullptr);
    }

    {
        string cwd = getCWD(argv0);
        CHECK(strEndsWith(cwd, "/"));
    }

    {
        string out = runCmdAndCaptureSTDOUTandSTDERR("echo hello_libgab");
        CHECK(out.find("hello_libgab") != string::npos);
    }

    {
        int fdMax = returnOpenFileDescriptorsMax();
        CHECK(fdMax > 0);
        int fdOpen = returnOpenFileDescriptors();
        CHECK(fdOpen > 0 && fdOpen <= fdMax);
        string stats = returnFileDescriptorStats();
        CHECK(stats.find("fds currently open") != string::npos);
    }

    {
        // Real (not synthetic) test: programName must contain a '/' so that
        // directoryProgram resolves to the binary's own directory (the repo
        // root, since libgabBenchmark is built there) rather than being
        // silently treated as an absolute path rooted at "/".
        char * selfPath = getRealpath(argv0);
        CHECK(selfPath != nullptr);
        string version = returnGitHubVersion(string(selfPath), ".");

        // Independently derive the expected value from .git/logs/HEAD the
        // same way the library does, so this check stays valid across commits.
        string repoDir = getCWD(selfPath); // trailing-slash directory of the binary
        ifstream logFile((repoDir + ".git/logs/HEAD").c_str());
        string line, expectedVersion = "NA";
        while (getline(logFile, line)) {
            vector<string> tok = allTokens(line, ' ');
            if (tok.size() > 1) expectedVersion = tok[1];
        }
        CHECK_EQ(version, expectedVersion);
        CHECK_EQ(version.size(), (size_t)40); // a real git object id, not "NA"

        // determineGHTag reads .git/ORIG_HEAD, which a plain clone does not
        // have - so "NA" here is the correct, expected result, not a failure.
        string tag = determineGHTag(string(selfPath), ".");
        CHECK_EQ(tag, string("NA"));
    }

    CHECK_EQ(getDateString().size(), (size_t)10); // YYYY-MM-DD
    CHECK_EQ(getTimeString().size(), (size_t)8);  // HH:MM:SS
}

static void benchFileUtils() {
    section("Filesystem/environment utilities - benchmark (lower iteration counts: I/O bound)");

    string unixFile = g_scratchDir + "/unix.txt";
    benchmark("isFile", N(200000), [&](unsigned long) { sinkI = isFile(unixFile); });
    benchmark("isDirectory", N(200000), [&](unsigned long) { sinkI = isDirectory(g_scratchDir); });
    benchmark("isDos (gzstream read)", N(20000), [&](unsigned long) { sinkI = isDos(unixFile); });
    benchmark("getdir(scratch dir)", N(20000), [&](unsigned long) {
        vector<string> e = getdir(g_scratchDir); sinkI = (int)e.size();
    });
    benchmark("runCmdAndCaptureSTDOUTandSTDERR(echo)", N(2000), [&](unsigned long) {
        string o = runCmdAndCaptureSTDOUTandSTDERR("echo x");
        sinkI = (int)o.size();
    });
    benchmark("returnOpenFileDescriptors", N(5000), [&](unsigned long) {
        sinkI = returnOpenFileDescriptors();
    });
}

// ---------------------------------------------------------------------
int main(int argc, char * argv[]) {
    if (argc > 1) SCALE = atof(argv[1]);
    if (SCALE <= 0) SCALE = 1.0;

    setupScratch(argv[0]);

    cout << "libgab benchmark suite (iteration scale = " << SCALE << ")\n";
    cout << "scratch dir: " << g_scratchDir << "\n";

    testDNAUtils();
    testStringUtils();
    testMathUtils();
    testRNGUtils();
    testChrUtils();
    testFileUtils(argv[0]);

    cout << "\n================= CORRECTNESS SUMMARY =================\n";
    cout << "PASS: " << g_pass << "   FAIL: " << g_fail << "\n";

    if (g_fail == 0) {
        cout << "\nAll correctness checks passed - running benchmarks.\n";
        benchDNAUtils();
        benchStringUtils();
        benchMathUtils();
        benchRNGUtils();
        benchChrUtils();
        benchFileUtils();
    } else {
        cout << "\nSkipping benchmarks because correctness checks failed.\n";
    }

    (void)sinkU64; (void)sinkD; (void)sinkC; (void)sinkI;

    return g_fail == 0 ? 0 : 1;
}
