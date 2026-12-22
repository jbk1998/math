#!/usr/bin/env python3
"""Exact certification of the numerical comparisons listed in the supplement on certified numerical inequalities of
'Cubic Near-Optimality Scaling in the Exponential Random Assignment Problem'.

Scope: this script checks selected named targets of the supplement on certified numerical inequalities in exact rational arithmetic, using the
Taylor brackets below (N = 80) where an exponential bound is required and integer powers where the claim is a
comparison of powers (num:28, num:cutoffs*). It does not check every finite comparison in the text, and it
does not check asymptotic statements ("eventually", o(1)), which are deductions in the text. Claims over
unbounded ranges (labels aux:lower1, aux:supply4, num:fallback2, num:fallback4) are checked here only on the
finite ranges stated in their text and are proved for all values by the algebra cited there. The num:cutoffs
checks are strict two-sided brackets on base-10 logarithms, not nearest-rounding certificates. const:clo is a
consistency check of the definition of c_lo after substitution, not an independent computation.

Only Python's fractions.Fraction and integers are used. exp(x) for rational x >= 0 is bracketed by
truncated Taylor sums: S_N(x) <= exp(x) <= S_N(x) + x^(N+1)/(N+1)! * 1/(1 - x/(N+2))  (valid for x < N+2).
log inequalities are reduced to exp inequalities. No floating point is used in any check.
Run: python3 certify_numerics.py   (exit status 0 iff every check passes)
"""
from fractions import Fraction as F
from math import factorial
import sys

N_TERMS = 80

def exp_lo(x):
    x = F(x); assert x >= 0
    return sum(x**k / factorial(k) for k in range(N_TERMS + 1))

def exp_hi(x):
    x = F(x); assert 0 <= x < N_TERMS + 2
    s = exp_lo(x)
    return s + x**(N_TERMS + 1) / factorial(N_TERMS + 1) / (1 - x / (N_TERMS + 2))

def exp_lt(x, b):   # exp(x) < b, x rational (may be negative)
    x, b = F(x), F(b)
    return exp_hi(x) < b if x >= 0 else 1 < b * exp_lo(-x)

def exp_gt(x, b):   # exp(x) > b
    x, b = F(x), F(b)
    return exp_lo(x) > b if x >= 0 else 1 > b * exp_hi(-x)

def log_lt(a, b):   # log(a) < b  <=>  a < exp(b)
    return exp_gt(b, a)

def log_gt(a, b):   # log(a) > b  <=>  a > exp(b)
    return exp_lt(b, a)

results = []
def check(label, cond, text):
    results.append((label, bool(cond), text))

# ---- Constants (eq:lowconst, eq:upconst) ----
C0 = 16000; Ch = 4 * C0; C1 = 4 * Ch
CV = 409; M = 512 * C0 * CV
ca = F(1, 65 * CV); cVp = F(1, 64 * C0); K0 = 10 * C0 / ca
c3 = cVp / K0; csup = ca / (4 * M); c2 = F(15, 800); hmin = 2000
d0 = csup / (16 * (hmin + 1)); C1p = M * csup / 8
check("const:M", M == 3350528000, "M = 512*C0*C_V = 3,350,528,000")
check("const:K0", K0 == 4253600000, "K0 = 10*C0/c_a = 4,253,600,000")
check("const:C1p", C1p == ca / 32, "C1' = M*csup/8 = c_a/32")
check("const:C1p<C1", C1p < C1, "C1' < C1")
check("const:ca4", ca / 4 == F(1, 106340), "c_a/4 = 1/106340")
check("const:d0<1", d0 < 1, "d0 < 1")
check("const:d0window", C1p / d0 == 2 * M * (hmin + 1), "C1'/d0 = 2M(h_min+1)")
# c_lo: 1024 e^2 c_lo Ch^2 = 1/2 is exact by definition c_lo = 1/(2048 e^2 Ch^2)
check("const:clo", F(1024, 2048) == F(1, 2), "1024 e^2 c_lo Ch^2 = 1/2 (definition of c_lo)")
# display values: c_lo in (1.61e-14, 1.62e-14): c_lo = 1/(2048 Ch^2 e^2)
clo_hi = F(1, 2048 * Ch**2) / exp_lo(2); clo_lo = F(1, 2048 * Ch**2) / exp_hi(2)
check("disp:clo", F(161, 10**16) < clo_lo and clo_hi < F(162, 10**16), "1.61e-14 < c_lo < 1.62e-14")
check("disp:d0", F(876, 10**22) < d0 < F(877, 10**22), "8.76e-20 < d0 < 8.77e-20")
check("disp:C1p", F(117, 10**8) < C1p < F(118, 10**8), "1.17e-6 < C1' < 1.18e-6")
Cup = F(8 * 3 * 32**3) / (c2 * c3 * csup**3)
check("disp:Cup", F(82, 10) * 10**66 < Cup < F(84, 10) * 10**66, "8.2e66 < C_up < 8.4e66")

# ---- Appendix items referenced in the text ----
check("num:log32", log_lt(F(3, 2), F(41, 100)), "log(3/2) < 0.41")
check("num:log8", log_lt(8, F(2693, 660) - 2), "66(2 + log 8) < 269.3, i.e. log 8 < 269.3/66 - 2 = 2.080303...")
check("num:log8b", log_lt(8, F(20803, 10000)) and F(20803, 10000) < F(2693, 660) - 2,
      "log 8 < 2.0803 < 269.3/66 - 2 (sufficient stronger bound displayed in A.2)")
check("num:log826", log_gt(F(1000, 826), F(191, 1000)), "-log(0.826) > 0.191")
check("num:log24000", log_lt(24000, F(101, 10)), "log 24000 < 10.1")
check("num:power", F(879, 1000) * F(13183, 10000) > F(1154, 1000), "0.879 * 1.3183 > 1.154")
check("num:e6", exp_lt(6, 404), "e^6 < 404")
check("num:28", 28**3 * 61**20 > 100**20, "28^3 * 61^20 > 100^20, i.e. 28^(-3/20) < 61/100")
check("num:28b", F(4204, 100) / 1200 < F(1, 28), "42.04/1200 < 1/28")
check("num:e19", exp_gt(F(19075, 1000), 1747 * 106340), "e^19.075 > 1747 * 106340")

# ---- Further arithmetic used in the proofs ----
check("aux:bern", log_lt(2, F(7, 10)), "log 2 < 0.7, hence (1 - log 2)/2 > 0.15 > 1/8")
check("aux:gamma", -1 + 2 * F(41, 100) == F(-18, 100), "-m + 2m*0.41 = -0.18m")
check("aux:prefix102", exp_lt(F(-2, 100), 1 - F(2, 102)), "2/(1 - e^-0.02) < 102")
check("aux:spfluct1", min(F(16, 484), F(40, 440)) >= F(33, 1000), "min(0.16/4.84, 0.4/4.4) >= 0.033")
check("aux:spfluct2", F(1, 8000 * 288) == F(1, 2304000), "eta^3 n/288 >= n^(3/4)/2304000 when eta >= 1/(20 n^(1/12))")
check("aux:rowdev", F(4, 100) / (2 * (2 + F(1, 15))) >= F(96, 10000), "0.04/(2(2+1/15)) >= 0.0096")
check("aux:rowdev2", F(19, 10) / (400 * 140) >= F(1, 30000), "1.9/56000 >= 1/30000")
check("aux:laplace1", F(1, 2) * (1 - F(5, 100) / 2) == F(4875, 10000), "(1 - 0.05/2)/2 = 0.4875")
check("aux:laplace2", F(10000, 4875) < F(2052, 1000), "1/0.4875 < 2.052")
check("aux:laplace3", 1 - F(1, 24000) - F(25, 1000) >= F(974, 1000), "1 - 1/24000 - 0.025 >= 0.974")
check("aux:laplace4", F(95, 100) * F(974, 1000) > F(879, 1000), "0.95 * 0.974 > 0.879")
check("aux:laplace5", F(2052, 1000) / F(5, 100) == F(4104, 100), "2.052/0.05 = 41.04")
check("aux:inflated1", exp_lt(F(14, 100), F(12, 10)), "e^0.14 < 1.2")
check("aux:inflated2", log_gt(48000, 10), "log 48000 > 10")
check("aux:inflated3", F(24, 100) + F(1152, 100) * F(12, 10) <= 30, "0.24 + 11.52*1.2 <= 30 (uses 2.4L <= 0.24 L^2 for L > 10)")
check("aux:doeblin", F(175, 1000) * (1 - F(1, 175)) >= F(174, 1000), "0.175(1 - 1/175) >= 0.174")
check("aux:transform1", F(4000, 174) < 23 and 4000 < 23 * 174 == 4002, "4/0.174 = 4000/174 < 23 (4000 < 23*174 = 4002)")
check("aux:transform2", F(879, 1000) * F(46, 42) + F(879, 1000)**2 * F(529, 328) <= F(221, 100),
      "0.879*46/42 + 0.879^2*529/328 <= 2.21")
check("aux:transform3", 23**2 * F(1, 8) * F(1, 41) == F(529, 328), "23^2/(8*41) = 529/328")
check("aux:nuinf1", F(4000, 191) < F(2095, 100), "4/0.191 < 20.95")
check("aux:nuinf2", F(2095, 100) * F(101, 10) / 24000 + F(6, 24000) < F(91, 10000),
      "20.95*10.1/24000 + 6/24000 < 0.0091")
check("aux:nuinf3", F(4, 3) - F(91, 10000) > F(13183, 10000), "4/3 - 0.0091 > 1.3183 (strict, absorbs o(1))")
check("aux:integ1", F(2102, 1000) / F(154, 1000) < F(1365, 100), "2.102/0.154 < 13.65")
check("aux:integ2", F(4204, 100) * F(61, 100) < F(2565, 100), "42.04*0.61 < 25.65")
check("aux:integ3", 404 * (F(1365, 100) + F(2565, 100)) < 15880, "404(13.65 + 25.65) < 15880")
# aux:integ4 checks only the final budget 15880 + 1 + 1 < 16000; that the o(1) and 6/L terms are each below 1
# eventually is a deduction in the text, not checked here.
check("aux:integ4", 15880 + 1 + 1 < C0, "15880 + o(1) + 6/L < 16000 (final budget only)")
check("aux:supply1", 65 * (F(125, 1000) - F(9, 10000))**2 > 1, "65(0.125 - 0.0009)^2 > 1")
check("aux:supply2", F(35, 100) / 8 == F(4375, 100000) == F(7, 160), "0.35/8 = 0.04375 = 7/160")
check("aux:supply3", 4 * 436 + 3 == 1747 and F(7 * 436, 160) == F(19075, 1000), "4q+3 = 1747 and 7q/160 = 19.075 at q = 436")
check("aux:supply4", all(F(4, 4 * q + 3) < F(7, 160) for q in range(23, 437)) and not F(4, 4 * 22 + 3) < F(7, 160),
      "4/(4q+3) < 7/160 exactly for q >= 23 (checked 23 <= q <= 436 and failure at q = 22; decreasing in q)")
check("aux:wiring1", F(18, 100) * 64 == F(1152, 100), "0.18 * 64 = 11.52")
check("aux:wiring2", F(15, 100) / 8 == c2, "c_2 = 0.15/8")
check("aux:lower1", all(4**j >= 1 + 3 * j for j in range(0, 200)), "4^j >= 1 + 3j (checked j < 200; induction for all j)")

# ---- num:cutoffs: two-sided brackets for the thresholds in Section 11.8 ----
def log10_between(x, lo, hi):  # lo < log10(x) < hi for positive rational x, lo/hi rational; compare x^q with 10^p
    x = F(x)
    def gt(p):  # x > 10^p, p = a/b
        p = F(p); a, b = p.numerator, p.denominator
        X = x**b
        return X > F(10)**a if a >= 0 else X * F(10)**(-a) > 1
    def lt(p):  # x < 10^p, strict
        p = F(p); a, b = p.numerator, p.denominator
        X = x**b
        return X < F(10)**a if a >= 0 else X * F(10)**(-a) < 1
    return gt(lo) and lt(hi)
check("num:cutoffs1", log10_between(F(1200)**12, F(3695, 100), F(3696, 100)), "10^36.95 < 1200^12 < 10^36.96")
check("num:cutoffs2", log10_between(F(C1)**12, F(6489, 100), F(6490, 100)), "10^64.89 < C1^12 < 10^64.90")
check("num:cutoffs3", log10_between(F(2 * M * (hmin + 1))**12, F(15752, 100), F(15753, 100)),
      "10^157.52 < (2M(h_min+1))^12 < 10^157.53")
check("num:cutoffs4", log10_between((C1 / d0)**12, F(29358, 100), F(29359, 100)), "10^293.58 < (C1/d0)^12 < 10^293.59")
check("num:cutoffs6", (C1 / d0) == 2920229233408081920000000 and (C1 / d0)**60 < F(10)**1468,
      "C1/d0 = 2920229233408081920000000 and (C1/d0)^60 < 10^1468, so (C1/d0)^12 < 10^293.6")
check("num:cutoffs5", (C1 / d0).denominator == 1, "C1/d0 is an integer")
check("num:cutoffs7", log10_between(F(4 * C1)**12, F(7212, 100), F(7213, 100)) and 4 * C1 == 1024000,
      "4C1 = 1024000 and 10^72.12 < (4C1)^12 < 10^72.13 (Corollary quarter)")
check("num:cutoffs8", (2 * C1 / d0) == 5840458466816163840000000
      and log10_between((2 * C1 / d0)**12, F(29719, 100), F(29720, 100)),
      "2C1/d0 = 5840458466816163840000000 and 10^297.19 < (2C1/d0)^12 < 10^297.20 (Corollary penalty)")

# Expectation corollaries: fallback permutation, Lemma lem:fallback / item num:fallback
check("num:fallback1", F(2) < F(9, 4), "sqrt(2) < 3/2 (since 2 < 9/4), hence 2(4 + sqrt 2) < 2(4 + 3/2) = 11")
check("num:fallback2", all(F((2*m - 1) * 2 * m, m * m) <= 4 for m in range(1, 2001)),
      "(2m-1)2m/m^2 = 4 - 2/m <= 4 (checked m <= 2000; algebraic identity for all m)")
check("num:fallback3", d0 < F(1, 4), "d0 < 1/4")
check("num:fallback4", all(F(n - 1, 2 * n) >= F(1, 4) for n in range(2, 2001)),
      "(n-1)/(2n) >= 1/4 for n >= 2 (checked n <= 2000; equivalent to n >= 2)")

# Further consequences (item num:quarter): fallback excess 7 against C_up d0^3, and c_lo against C_up
CupD03 = Cup * d0**3
check("num:quarter1", CupD03 == F(192) / (c2 * c3 * (hmin + 1)**3) == F(44602228736000000000, 8012006001),
      "C_up d0^3 = 192/(c2 c3 (h_min+1)^3) = 44602228736000000000/8012006001")
check("num:quarter2", CupD03 > 5 * 10**9 and 5 * 10**9 > 11 and 11 > 7,
      "C_up d0^3 > 5e9 > 11 > 7")
check("num:quarter3", clo_hi < Cup and clo_hi < 16 * Cup, "c_lo < C_up and c_lo < 16 C_up (c_lo < 1.62e-14)")

ok = all(r[1] for r in results)
for label, good, text in results:
    print(f"{'PASS' if good else 'FAIL'}  {label:16s} {text}")
print(f"\n{sum(r[1] for r in results)}/{len(results)} checks passed")
sys.exit(0 if ok else 1)
