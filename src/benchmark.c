#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "../third_party/bigint/bigint.h"

#define BASE 10000U
#define BASE_DIGITS 4U
#define PI_D 3.14159265358979323846

typedef struct
{
    uint32_t *d;
    size_t n;
} BigNum;

typedef struct
{
    int sign;
    BigNum mag;
} SignedBigNum;

typedef struct
{
    const char *name;
    double seconds;
    int skipped;
    const char *skip_reason;
} BenchResult;

static void bn_init(BigNum *a)
{
    a->d = NULL;
    a->n = 0;
}

static void bn_free(BigNum *a)
{
    free(a->d);
    a->d = NULL;
    a->n = 0;
}

static void bn_trim(BigNum *a)
{
    while (a->n > 0 && a->d[a->n - 1] == 0)
    {
        a->n--;
    }
    if (a->n == 0)
    {
        free(a->d);
        a->d = NULL;
    }
}

static BigNum bn_copy(const BigNum *a)
{
    BigNum out;
    bn_init(&out);
    if (a->n == 0)
    {
        return out;
    }
    out.d = (uint32_t *)malloc(a->n * sizeof(uint32_t));
    memcpy(out.d, a->d, a->n * sizeof(uint32_t));
    out.n = a->n;
    return out;
}

static int bn_cmp(const BigNum *a, const BigNum *b)
{
    size_t i;
    if (a->n > b->n)
        return 1;
    if (a->n < b->n)
        return -1;
    for (i = a->n; i-- > 0;)
    {
        if (a->d[i] > b->d[i])
            return 1;
        if (a->d[i] < b->d[i])
            return -1;
    }
    return 0;
}

static BigNum bn_add(const BigNum *a, const BigNum *b)
{
    size_t i;
    uint64_t carry = 0;
    size_t n = a->n > b->n ? a->n : b->n;
    BigNum out;
    bn_init(&out);
    out.d = (uint32_t *)calloc(n + 1, sizeof(uint32_t));
    out.n = n + 1;

    for (i = 0; i < n; i++)
    {
        uint64_t sum = carry;
        if (i < a->n)
            sum += a->d[i];
        if (i < b->n)
            sum += b->d[i];
        out.d[i] = (uint32_t)(sum % BASE);
        carry = sum / BASE;
    }
    out.d[n] = (uint32_t)carry;
    bn_trim(&out);
    return out;
}

static BigNum bn_sub(const BigNum *a, const BigNum *b)
{
    size_t i;
    int64_t borrow = 0;
    BigNum out;
    bn_init(&out);
    out.d = (uint32_t *)calloc(a->n, sizeof(uint32_t));
    out.n = a->n;

    for (i = 0; i < a->n; i++)
    {
        int64_t cur = (int64_t)a->d[i] - borrow - (i < b->n ? b->d[i] : 0);
        if (cur < 0)
        {
            cur += BASE;
            borrow = 1;
        }
        else
        {
            borrow = 0;
        }
        out.d[i] = (uint32_t)cur;
    }

    bn_trim(&out);
    return out;
}

static BigNum bn_mul_schoolbook(const BigNum *a, const BigNum *b)
{
    size_t i;
    BigNum out;
    bn_init(&out);

    if (a->n == 0 || b->n == 0)
    {
        return out;
    }

    out.n = a->n + b->n;
    out.d = (uint32_t *)calloc(out.n, sizeof(uint32_t));

    for (i = 0; i < a->n; i++)
    {
        size_t j;
        uint64_t carry = 0;
        for (j = 0; j < b->n || carry; j++)
        {
            uint64_t cur = out.d[i + j] + carry;
            if (j < b->n)
            {
                cur += (uint64_t)a->d[i] * b->d[j];
            }
            out.d[i + j] = (uint32_t)(cur % BASE);
            carry = cur / BASE;
        }
    }

    bn_trim(&out);
    return out;
}

static BigNum bn_slice(const BigNum *a, size_t start, size_t len)
{
    BigNum out;
    bn_init(&out);

    if (start >= a->n)
    {
        return out;
    }

    if (start + len > a->n)
    {
        len = a->n - start;
    }

    out.d = (uint32_t *)malloc(len * sizeof(uint32_t));
    memcpy(out.d, a->d + start, len * sizeof(uint32_t));
    out.n = len;
    bn_trim(&out);
    return out;
}

static BigNum bn_shift(const BigNum *a, size_t k)
{
    size_t i;
    BigNum out;
    bn_init(&out);

    if (a->n == 0)
    {
        return out;
    }

    out.n = a->n + k;
    out.d = (uint32_t *)calloc(out.n, sizeof(uint32_t));
    for (i = 0; i < a->n; i++)
    {
        out.d[i + k] = a->d[i];
    }
    bn_trim(&out);
    return out;
}

static BigNum bn_mul_karatsuba_rec(const BigNum *a, const BigNum *b, size_t threshold)
{
    size_t n = a->n > b->n ? a->n : b->n;
    if (a->n == 0 || b->n == 0)
    {
        BigNum z;
        bn_init(&z);
        return z;
    }
    if (n <= threshold)
    {
        return bn_mul_schoolbook(a, b);
    }

    size_t m = n / 2;

    BigNum a0 = bn_slice(a, 0, m);
    BigNum a1 = bn_slice(a, m, a->n - m);
    BigNum b0 = bn_slice(b, 0, m);
    BigNum b1 = bn_slice(b, m, b->n - m);

    BigNum z0 = bn_mul_karatsuba_rec(&a0, &b0, threshold);
    BigNum z2 = bn_mul_karatsuba_rec(&a1, &b1, threshold);

    BigNum a0a1 = bn_add(&a0, &a1);
    BigNum b0b1 = bn_add(&b0, &b1);

    BigNum z1 = bn_mul_karatsuba_rec(&a0a1, &b0b1, threshold);

    BigNum t = bn_sub(&z1, &z0);
    BigNum z1f = bn_sub(&t, &z2);

    BigNum z1s = bn_shift(&z1f, m);
    BigNum z2s = bn_shift(&z2, 2 * m);

    BigNum r0 = bn_add(&z0, &z1s);
    BigNum out = bn_add(&r0, &z2s);

    bn_free(&a0);
    bn_free(&a1);
    bn_free(&b0);
    bn_free(&b1);
    bn_free(&z0);
    bn_free(&z2);
    bn_free(&a0a1);
    bn_free(&b0b1);
    bn_free(&z1);
    bn_free(&t);
    bn_free(&z1f);
    bn_free(&z1s);
    bn_free(&z2s);
    bn_free(&r0);

    return out;
}

static BigNum bn_mul_karatsuba(const BigNum *a, const BigNum *b)
{
    return bn_mul_karatsuba_rec(a, b, 32);
}

static SignedBigNum sb_from_big(const BigNum *a, int sign)
{
    SignedBigNum s;
    s.sign = (a->n == 0) ? 0 : sign;
    s.mag = bn_copy(a);
    return s;
}

static void sb_free(SignedBigNum *s)
{
    bn_free(&s->mag);
    s->sign = 0;
}

static SignedBigNum sb_add(const SignedBigNum *a, const SignedBigNum *b)
{
    SignedBigNum out;
    if (a->sign == 0)
        return sb_from_big(&b->mag, b->sign);
    if (b->sign == 0)
        return sb_from_big(&a->mag, a->sign);

    if (a->sign == b->sign)
    {
        out.mag = bn_add(&a->mag, &b->mag);
        out.sign = a->sign;
        if (out.mag.n == 0)
            out.sign = 0;
        return out;
    }

    int cmp = bn_cmp(&a->mag, &b->mag);
    if (cmp == 0)
    {
        bn_init(&out.mag);
        out.sign = 0;
        return out;
    }
    if (cmp > 0)
    {
        out.mag = bn_sub(&a->mag, &b->mag);
        out.sign = a->sign;
    }
    else
    {
        out.mag = bn_sub(&b->mag, &a->mag);
        out.sign = b->sign;
    }
    if (out.mag.n == 0)
        out.sign = 0;
    return out;
}

static SignedBigNum sb_sub(const SignedBigNum *a, const SignedBigNum *b)
{
    SignedBigNum nb = sb_from_big(&b->mag, -b->sign);
    SignedBigNum out = sb_add(a, &nb);
    sb_free(&nb);
    return out;
}

static SignedBigNum sb_mul(const SignedBigNum *a, const SignedBigNum *b)
{
    SignedBigNum out;
    out.mag = bn_mul_karatsuba(&a->mag, &b->mag);
    if (out.mag.n == 0 || a->sign == 0 || b->sign == 0)
    {
        out.sign = 0;
    }
    else
    {
        out.sign = a->sign * b->sign;
    }
    return out;
}

static SignedBigNum sb_div_small_exact(const SignedBigNum *a, uint32_t div)
{
    size_t i;
    uint64_t rem = 0;
    SignedBigNum out;
    bn_init(&out.mag);

    if (a->sign == 0)
    {
        out.sign = 0;
        return out;
    }

    out.mag.n = a->mag.n;
    out.mag.d = (uint32_t *)calloc(out.mag.n, sizeof(uint32_t));

    for (i = a->mag.n; i-- > 0;)
    {
        uint64_t cur = a->mag.d[i] + rem * BASE;
        out.mag.d[i] = (uint32_t)(cur / div);
        rem = cur % div;
    }

    if (rem != 0)
    {
        fprintf(stderr, "Division no exacta en Toom-Cook\n");
        exit(1);
    }

    bn_trim(&out.mag);
    out.sign = out.mag.n == 0 ? 0 : a->sign;
    return out;
}

static BigNum bn_abs_from_signed(const SignedBigNum *a)
{
    return bn_copy(&a->mag);
}

static SignedBigNum sb_shift(const SignedBigNum *a, size_t k)
{
    SignedBigNum out;
    out.mag = bn_shift(&a->mag, k);
    out.sign = out.mag.n == 0 ? 0 : a->sign;
    return out;
}

static BigNum bn_mul_toom3_rec(const BigNum *a, const BigNum *b, size_t threshold)
{
    size_t n = a->n > b->n ? a->n : b->n;
    if (a->n == 0 || b->n == 0)
    {
        BigNum z;
        bn_init(&z);
        return z;
    }
    if (n <= threshold)
    {
        return bn_mul_schoolbook(a, b);
    }

    size_t k = (n + 2) / 3;

    BigNum a0 = bn_slice(a, 0, k);
    BigNum a1 = bn_slice(a, k, k);
    BigNum a2 = bn_slice(a, 2 * k, a->n > 2 * k ? a->n - 2 * k : 0);

    BigNum b0 = bn_slice(b, 0, k);
    BigNum b1 = bn_slice(b, k, k);
    BigNum b2 = bn_slice(b, 2 * k, b->n > 2 * k ? b->n - 2 * k : 0);

    SignedBigNum sa0 = sb_from_big(&a0, 1);
    SignedBigNum sa1 = sb_from_big(&a1, 1);
    SignedBigNum sa2 = sb_from_big(&a2, 1);

    SignedBigNum sb0 = sb_from_big(&b0, 1);
    SignedBigNum sb1 = sb_from_big(&b1, 1);
    SignedBigNum sb2 = sb_from_big(&b2, 1);

    SignedBigNum p0 = sb_from_big(&a0, 1);
    SignedBigNum p4 = sb_from_big(&a2, 1);

    SignedBigNum p1_tmp1 = sb_add(&sa0, &sa1);
    SignedBigNum p1 = sb_add(&p1_tmp1, &sa2);

    SignedBigNum pm1_tmp1 = sb_sub(&sa0, &sa1);
    SignedBigNum pm1 = sb_add(&pm1_tmp1, &sa2);

    SignedBigNum two_a1 = sb_add(&sa1, &sa1);
    SignedBigNum four_a2 = sb_add(&sa2, &sa2);
    SignedBigNum four_a2b = sb_add(&four_a2, &four_a2);
    SignedBigNum pm2_t0 = sb_sub(&sa0, &two_a1);
    SignedBigNum pm2 = sb_add(&pm2_t0, &four_a2b);

    SignedBigNum q0 = sb_from_big(&b0, 1);
    SignedBigNum q4 = sb_from_big(&b2, 1);

    SignedBigNum q1_tmp1 = sb_add(&sb0, &sb1);
    SignedBigNum q1 = sb_add(&q1_tmp1, &sb2);

    SignedBigNum qm1_tmp1 = sb_sub(&sb0, &sb1);
    SignedBigNum qm1 = sb_add(&qm1_tmp1, &sb2);

    SignedBigNum two_b1 = sb_add(&sb1, &sb1);
    SignedBigNum four_b2 = sb_add(&sb2, &sb2);
    SignedBigNum four_b2b = sb_add(&four_b2, &four_b2);
    SignedBigNum qm2_t0 = sb_sub(&sb0, &two_b1);
    SignedBigNum qm2 = sb_add(&qm2_t0, &four_b2b);

    SignedBigNum r0;
    r0.mag = bn_mul_toom3_rec(&p0.mag, &q0.mag, threshold);
    r0.sign = (r0.mag.n == 0) ? 0 : 1;

    SignedBigNum r4;
    r4.mag = bn_mul_toom3_rec(&p4.mag, &q4.mag, threshold);
    r4.sign = (r4.mag.n == 0) ? 0 : 1;

    SignedBigNum r1 = sb_mul(&p1, &q1);
    SignedBigNum rm1 = sb_mul(&pm1, &qm1);
    SignedBigNum rm2 = sb_mul(&pm2, &qm2);

    SignedBigNum c0 = sb_from_big(&r0.mag, 1);
    SignedBigNum c4 = sb_from_big(&r4.mag, 1);

    SignedBigNum s1_num = sb_sub(&r1, &rm1);
    SignedBigNum s1 = sb_div_small_exact(&s1_num, 2);

    SignedBigNum s2_num = sb_add(&r1, &rm1);
    SignedBigNum s2 = sb_div_small_exact(&s2_num, 2);

    SignedBigNum c2_t = sb_sub(&s2, &c0);
    SignedBigNum c2 = sb_sub(&c2_t, &c4);

    SignedBigNum t_num = sb_sub(&rm2, &r1);
    SignedBigNum t = sb_div_small_exact(&t_num, 3);

    SignedBigNum five_c4_t = sb_shift(&c4, 0);
    SignedBigNum five_c4_2 = sb_add(&five_c4_t, &c4);
    SignedBigNum five_c4_4 = sb_add(&five_c4_2, &five_c4_2);
    SignedBigNum five_c4 = sb_add(&five_c4_4, &c4);

    SignedBigNum u_t = sb_sub(&t, &c2);
    SignedBigNum u = sb_sub(&u_t, &five_c4);

    SignedBigNum c3_num = sb_add(&s1, &u);
    SignedBigNum c3_num_neg = sb_from_big(&c3_num.mag, -c3_num.sign);
    SignedBigNum c3 = sb_div_small_exact(&c3_num_neg, 2);

    SignedBigNum c1 = sb_sub(&s1, &c3);

    SignedBigNum c1s = sb_shift(&c1, k);
    SignedBigNum c2s = sb_shift(&c2, 2 * k);
    SignedBigNum c3s = sb_shift(&c3, 3 * k);
    SignedBigNum c4s = sb_shift(&c4, 4 * k);

    SignedBigNum acc1 = sb_add(&c0, &c1s);
    SignedBigNum acc2 = sb_add(&acc1, &c2s);
    SignedBigNum acc3 = sb_add(&acc2, &c3s);
    SignedBigNum acc4 = sb_add(&acc3, &c4s);

    if (acc4.sign < 0)
    {
        fprintf(stderr, "Toom-Cook produjo resultado negativo inesperado\n");
        exit(1);
    }

    BigNum out = bn_abs_from_signed(&acc4);

    bn_free(&a0);
    bn_free(&a1);
    bn_free(&a2);
    bn_free(&b0);
    bn_free(&b1);
    bn_free(&b2);

    sb_free(&sa0);
    sb_free(&sa1);
    sb_free(&sa2);
    sb_free(&sb0);
    sb_free(&sb1);
    sb_free(&sb2);

    sb_free(&p0);
    sb_free(&p4);
    sb_free(&p1_tmp1);
    sb_free(&p1);
    sb_free(&pm1_tmp1);
    sb_free(&pm1);
    sb_free(&two_a1);
    sb_free(&four_a2);
    sb_free(&four_a2b);
    sb_free(&pm2_t0);
    sb_free(&pm2);

    sb_free(&q0);
    sb_free(&q4);
    sb_free(&q1_tmp1);
    sb_free(&q1);
    sb_free(&qm1_tmp1);
    sb_free(&qm1);
    sb_free(&two_b1);
    sb_free(&four_b2);
    sb_free(&four_b2b);
    sb_free(&qm2_t0);
    sb_free(&qm2);

    sb_free(&r0);
    sb_free(&r4);
    sb_free(&r1);
    sb_free(&rm1);
    sb_free(&rm2);

    sb_free(&c0);
    sb_free(&c4);
    sb_free(&s1_num);
    sb_free(&s1);
    sb_free(&s2_num);
    sb_free(&s2);
    sb_free(&c2_t);
    sb_free(&c2);
    sb_free(&t_num);
    sb_free(&t);
    sb_free(&five_c4_t);
    sb_free(&five_c4_2);
    sb_free(&five_c4_4);
    sb_free(&five_c4);
    sb_free(&u_t);
    sb_free(&u);
    sb_free(&c3_num);
    sb_free(&c3_num_neg);
    sb_free(&c3);
    sb_free(&c1);
    sb_free(&c1s);
    sb_free(&c2s);
    sb_free(&c3s);
    sb_free(&c4s);
    sb_free(&acc1);
    sb_free(&acc2);
    sb_free(&acc3);
    sb_free(&acc4);

    return out;
}

static BigNum bn_mul_toom3(const BigNum *a, const BigNum *b)
{
    return bn_mul_toom3_rec(a, b, 48);
}

static size_t next_pow2(size_t n)
{
    size_t p = 1;
    while (p < n)
        p <<= 1;
    return p;
}

typedef struct
{
    double re;
    double im;
} Complex;

static Complex c_add(Complex a, Complex b)
{
    Complex c = {a.re + b.re, a.im + b.im};
    return c;
}

static Complex c_sub(Complex a, Complex b)
{
    Complex c = {a.re - b.re, a.im - b.im};
    return c;
}

static Complex c_mul(Complex a, Complex b)
{
    Complex c = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return c;
}

static void fft(Complex *a, size_t n, int invert)
{
    size_t i, j;
    for (i = 1, j = 0; i < n; i++)
    {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1)
        {
            j ^= bit;
        }
        j ^= bit;
        if (i < j)
        {
            Complex tmp = a[i];
            a[i] = a[j];
            a[j] = tmp;
        }
    }

    for (size_t len = 2; len <= n; len <<= 1)
    {
        double ang = 2 * PI_D / (double)len * (invert ? -1 : 1);
        Complex wlen = {cos(ang), sin(ang)};
        for (i = 0; i < n; i += len)
        {
            Complex w = {1.0, 0.0};
            for (j = 0; j < len / 2; j++)
            {
                Complex u = a[i + j];
                Complex v = c_mul(a[i + j + len / 2], w);
                a[i + j] = c_add(u, v);
                a[i + j + len / 2] = c_sub(u, v);
                w = c_mul(w, wlen);
            }
        }
    }

    if (invert)
    {
        for (i = 0; i < n; i++)
        {
            a[i].re /= (double)n;
            a[i].im /= (double)n;
        }
    }
}

static BigNum bn_mul_fft(const BigNum *a, const BigNum *b)
{
    BigNum out;
    bn_init(&out);

    if (a->n == 0 || b->n == 0)
    {
        return out;
    }

    size_t n = next_pow2(a->n + b->n);
    Complex *fa = (Complex *)calloc(n, sizeof(Complex));
    Complex *fb = (Complex *)calloc(n, sizeof(Complex));

    for (size_t i = 0; i < a->n; i++)
    {
        fa[i].re = (double)a->d[i];
    }
    for (size_t i = 0; i < b->n; i++)
    {
        fb[i].re = (double)b->d[i];
    }

    fft(fa, n, 0);
    fft(fb, n, 0);
    for (size_t i = 0; i < n; i++)
    {
        fa[i] = c_mul(fa[i], fb[i]);
    }
    fft(fa, n, 1);

    out.n = a->n + b->n + 2;
    out.d = (uint32_t *)calloc(out.n, sizeof(uint32_t));

    int64_t carry = 0;
    for (size_t i = 0; i < out.n; i++)
    {
        int64_t val = carry;
        if (i < n)
        {
            val += (int64_t)llround(fa[i].re);
        }
        int64_t digit = val % (int64_t)BASE;
        carry = val / (int64_t)BASE;
        if (digit < 0)
        {
            digit += BASE;
            carry--;
        }
        out.d[i] = (uint32_t)digit;
    }

    bn_trim(&out);
    free(fa);
    free(fb);
    return out;
}

static BigNum bn_from_decimal_str(const char *s)
{
    size_t len = strlen(s);
    size_t chunks = (len + BASE_DIGITS - 1) / BASE_DIGITS;
    BigNum out;
    bn_init(&out);

    out.d = (uint32_t *)calloc(chunks, sizeof(uint32_t));
    out.n = chunks;

    size_t pos = len;
    for (size_t i = 0; i < chunks; i++)
    {
        uint32_t val = 0;
        uint32_t mult = 1;
        for (size_t j = 0; j < BASE_DIGITS && pos > 0; j++)
        {
            char c = s[--pos];
            val += (uint32_t)(c - '0') * mult;
            mult *= 10;
        }
        out.d[i] = val;
    }

    bn_trim(&out);
    return out;
}

static char *bn_to_decimal_str(const BigNum *a)
{
    if (a->n == 0)
    {
        char *z = (char *)malloc(2);
        strcpy(z, "0");
        return z;
    }

    size_t buf_size = a->n * BASE_DIGITS + 2;
    char *buf = (char *)malloc(buf_size);
    size_t offset = 0;

    offset += (size_t)snprintf(buf + offset, buf_size - offset, "%u", a->d[a->n - 1]);
    for (size_t i = a->n - 1; i-- > 0;)
    {
        offset += (size_t)snprintf(buf + offset, buf_size - offset, "%04u", a->d[i]);
    }

    return buf;
}

static char *make_random_decimal(size_t digits, uint32_t *state)
{
    char *s = (char *)malloc(digits + 1);
    for (size_t i = 0; i < digits; i++)
    {
        *state ^= *state << 13;
        *state ^= *state >> 17;
        *state ^= *state << 5;
        uint32_t r = *state;
        uint32_t d = r % 10;
        if (i == 0 && d == 0)
            d = 1;
        s[i] = (char)('0' + d);
    }
    s[digits] = '\0';
    return s;
}

static double now_seconds(void)
{
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return ts.tv_sec + ts.tv_nsec / 1e9;
}

static double bench_bigint_983(const char *a_str, const char *b_str)
{
    bigint a[1], b[1], c[1];
    bigint_init(a);
    bigint_init(b);
    bigint_init(c);

    bigint_from_str(a, a_str);
    bigint_from_str(b, b_str);

    double t0 = now_seconds();
    bigint_mul(c, a, b);
    double t1 = now_seconds();

    bigint_free(a);
    bigint_free(b);
    bigint_free(c);

    return t1 - t0;
}

static int verify_small_case(const char *a_str, const char *b_str)
{
    BigNum a = bn_from_decimal_str(a_str);
    BigNum b = bn_from_decimal_str(b_str);

    BigNum m1 = bn_mul_schoolbook(&a, &b);
    BigNum m2 = bn_mul_karatsuba(&a, &b);
    BigNum m3 = bn_mul_toom3(&a, &b);
    BigNum m4 = bn_mul_fft(&a, &b);

    char *s1 = bn_to_decimal_str(&m1);
    char *s2 = bn_to_decimal_str(&m2);
    char *s3 = bn_to_decimal_str(&m3);
    char *s4 = bn_to_decimal_str(&m4);

    int ok = (strcmp(s1, s2) == 0) && (strcmp(s1, s3) == 0) && (strcmp(s1, s4) == 0);

    bigint ba[1], bb[1], bc[1];
    bigint_init(ba);
    bigint_init(bb);
    bigint_init(bc);
    bigint_from_str(ba, a_str);
    bigint_from_str(bb, b_str);
    bigint_mul(bc, ba, bb);
    int n = bigint_write_size(bc, 10);
    char *bs = (char *)malloc((size_t)n);
    bigint_write(bs, n, bc);

    if (strcmp(s1, bs) != 0)
    {
        ok = 0;
    }

    free(s1);
    free(s2);
    free(s3);
    free(s4);
    free(bs);

    bn_free(&a);
    bn_free(&b);
    bn_free(&m1);
    bn_free(&m2);
    bn_free(&m3);
    bn_free(&m4);

    bigint_free(ba);
    bigint_free(bb);
    bigint_free(bc);

    return ok;
}

static double bench_schoolbook(const BigNum *a, const BigNum *b)
{
    double t0 = now_seconds();
    BigNum c = bn_mul_schoolbook(a, b);
    double t1 = now_seconds();
    bn_free(&c);
    return t1 - t0;
}

static double bench_karatsuba(const BigNum *a, const BigNum *b)
{
    double t0 = now_seconds();
    BigNum c = bn_mul_karatsuba(a, b);
    double t1 = now_seconds();
    bn_free(&c);
    return t1 - t0;
}

static double bench_toom3(const BigNum *a, const BigNum *b)
{
    double t0 = now_seconds();
    BigNum c = bn_mul_toom3(a, b);
    double t1 = now_seconds();
    bn_free(&c);
    return t1 - t0;
}

static double bench_fft(const BigNum *a, const BigNum *b)
{
    double t0 = now_seconds();
    BigNum c = bn_mul_fft(a, b);
    double t1 = now_seconds();
    bn_free(&c);
    return t1 - t0;
}

int main(void)
{
    const size_t sizes_full[] = {50, 500, 5000, 50000, 500000, 5000000};
    const size_t sizes_quick[] = {50, 500, 5000};
    const size_t *sizes = sizes_full;
    size_t n_sizes = sizeof(sizes_full) / sizeof(sizes_full[0]);
    const char *quick_env = getenv("BENCH_QUICK");

    if (quick_env && strcmp(quick_env, "1") == 0)
    {
        sizes = sizes_quick;
        n_sizes = sizeof(sizes_quick) / sizeof(sizes_quick[0]);
        printf("Modo rapido activado (BENCH_QUICK=1)\n");
    }

    FILE *f = fopen("data/results.csv", "w");
    if (!f)
    {
        fprintf(stderr, "No se pudo abrir data/results.csv\n");
        return 1;
    }

    fprintf(f, "size_digits,algorithm,seconds,skipped,skip_reason\n");

    uint32_t rng = 0xC0FFEEu;

    const char *small_a = "12345678901234567890123456789012345678901234567890";
    const char *small_b = "98765432109876543210987654321098765432109876543210";
    if (!verify_small_case(small_a, small_b))
    {
        fprintf(stderr, "Fallo de verificacion de algoritmos en caso pequeno\n");
        fclose(f);
        return 1;
    }

    for (size_t i = 0; i < n_sizes; i++)
    {
        size_t digits = sizes[i];
        printf("Benchmark size=%zu digits\n", digits);

        char *a_str = make_random_decimal(digits, &rng);
        char *b_str = make_random_decimal(digits, &rng);

        BigNum a = bn_from_decimal_str(a_str);
        BigNum b = bn_from_decimal_str(b_str);

        if (digits <= 5000)
        {
            double t = bench_schoolbook(&a, &b);
            fprintf(f, "%zu,traditional_long_multiplication,%.9f,0,\n", digits, t);
        }
        else
        {
            fprintf(f, "%zu,traditional_long_multiplication,0,1,too_slow_over_5000_digits\n", digits);
        }

        if (digits <= 500000)
        {
            double t = bench_karatsuba(&a, &b);
            fprintf(f, "%zu,karatsuba,%.9f,0,\n", digits, t);
        }
        else
        {
            fprintf(f, "%zu,karatsuba,0,1,too_slow_over_500000_digits\n", digits);
        }

        if (digits <= 500000)
        {
            double t = bench_toom3(&a, &b);
            fprintf(f, "%zu,toom_cook_3,%.9f,0,\n", digits, t);
        }
        else
        {
            fprintf(f, "%zu,toom_cook_3,0,1,too_slow_over_500000_digits\n", digits);
        }

        {
            double t = bench_fft(&a, &b);
            fprintf(f, "%zu,schonhage_strassen_like_fft,%.9f,0,\n", digits, t);
        }

        if (digits <= 500000)
        {
            double t = bench_bigint_983(a_str, b_str);
            fprintf(f, "%zu,bigint_983_builtin_mul,%.9f,0,\n", digits, t);
        }
        else
        {
            fprintf(f, "%zu,bigint_983_builtin_mul,0,1,memory_time_limit_over_500000_digits\n", digits);
        }

        bn_free(&a);
        bn_free(&b);
        free(a_str);
        free(b_str);
    }

    fclose(f);
    printf("Resultados escritos en data/results.csv\n");
    return 0;
}
