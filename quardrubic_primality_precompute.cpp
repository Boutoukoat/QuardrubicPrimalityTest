// ------------------------------------------------------------------------------------------

#include <assert.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>

#include "quardrubic_primality_alloc.h"
#include "quardrubic_primality_precompute.h"

typedef unsigned __int128 uint128_t;

// Natural logarithm of a mpz_t number, with "double" accuracy +/- a few ulp
static double mpz_log(mpz_t n)
{
    uint64_t bl = mpz_sizeinbase(n, 2);
    double ll = 0.0;
    if (bl > 64)
    {
        // compute the log from the 64 most significant bits, and scale by the amount shifted.
        mpz_t tmp;
        mpz_init(tmp);
        mpz_div_2exp(tmp, n, bl - 64);
        ll = log((double)mpz_get_ui(tmp)) + (bl - 64) * log((double)2.0);
        mpz_clear(tmp);
    }
    else
    {
        // compute the log of the only limb
        ll = log((double)mpz_get_ui(n));
    }
    return ll;
}

// check a number of (B^N-1)/(B-1) (sign = -1)
// check a number of (B^N+1)/(B+1) (sign = +1)
// return true if found
static bool mpz_isrepunit(mpz_t n, mpz_t tmp, uint64_t *pB, uint64_t *pN, int64_t *pSign)
{
    uint64_t B = 0;
    uint64_t N = 0;
    bool found = false;
    // try different values of B < 64 (arbitrarily)
    for (B = 3; B < 32; B++)
    {
        uint64_t B4 = mpz_mod_ui(tmp, n, B * B * B * B);
        if (B4 == ((B + 1) * B + 1) * B + 1)
        {
            // a repunit signature  (b^n-1)/(b-1)
            // compute the log of B^N, i.e. find N
            mpz_mul_ui(tmp, n, B - 1);
            mpz_add_ui(tmp, tmp, 1);
            double ld = mpz_log(tmp);
            double lb = log((double)B);
            N = (uint64_t)floor(ld / lb + 0.5);
            if (N < 3)
            {
                // exponent is too small
                break;
            }
            // rebuild the modulus to check the accuracy of B and N
            mpz_set_ui(tmp, B);
            mpz_pow_ui(tmp, tmp, N);
            mpz_sub_ui(tmp, tmp, 1);
            mpz_div_ui(tmp, tmp, B - 1);
            if (mpz_cmp(n, tmp) != 0)
            {
                // not the right number
                break;
            }
            found = true;
            *pB = B;
            *pN = N;
            *pSign = -1;
            break;
        }
        else if (B4 == (((B - 1) * B + 1) * B - 1) * B + 1)
        {
            // a repunit signature   (b^n+1) / (b+1)
            // compute the log of B^N, i.e. find N
            mpz_mul_ui(tmp, n, B + 1);
            mpz_sub_ui(tmp, tmp, 1);
            double ld = mpz_log(tmp);
            double lb = log((double)B);
            N = (uint64_t)floor(ld / lb + 0.5);
            if (N < 5 || (N & 1) == 0)
            {
                // exponent is too small or even
                break;
            }
            // rebuild the modulus to check the accuracy of B and N
            mpz_set_ui(tmp, B);
            mpz_pow_ui(tmp, tmp, N);
            mpz_add_ui(tmp, tmp, 1);
            mpz_div_ui(tmp, tmp, B + 1);
            if (mpz_cmp(n, tmp) != 0)
            {
                // not the right number
                break;
            }
            found = true;
            *pB = B;
            *pN = N;
            *pSign = +1;
            break;
        }
    }

    return found;
}

struct mod_precompute_t *mpz_mod_precompute(mpz_t n, bool verbose)
{
    mpz_t tmp;
    mod_precompute_t *p = (mod_precompute_t *)quardrubic_allocate_function(sizeof(mod_precompute_t));

    p->special_case = false;
    p->prothp = false;
    p->prothm = false;
    p->montg = false;
    p->power2p = false;
    p->power2m = false;
    p->gmnp = false;
    p->gmnm = false;
    p->s = 0;
    p->repunitb = 0;
    p->repunits = 0;
    p->repunitn = 0;
    mpz_inits(p->m32, p->d32, p->m, p->inv, p->ma, p->mb, 0);
    mpz_inits(p->x_lo, p->x_hi, tmp, 0);

    p->n = mpz_sizeinbase(n, 2);
    // precompute a variant of Barrett reduction mod n
    // b = 2^(3n/2) / n
    // a = 2^(3n/2) % n
    p->n2 = p->n >> 1;
    p->n32 = p->n + p->n2;
    mpz_set(p->m, n);
    mpz_set_ui(tmp, 1);
    mpz_mul_2exp(tmp, tmp, p->n32);
    mpz_divmod(p->d32, p->m32, tmp, n);

    if (!p->special_case)
    {
        // check a close power of 2^s - b  with (1 << s) >= b^2
        mpz_set_ui(tmp, 1);
        mpz_mul_2exp(tmp, tmp, p->n);
        mpz_sub(p->mb, tmp, p->m); // tmp = 2^n - modulus
        p->power2m = (p->n >= 64 && mpz_sgn(p->mb) > 0 && mpz_sizeinbase(p->mb, 2) < p->n2);
        if (p->power2m)
        {
            p->s = p->n;
            p->special_case = true;
        }
    }

    if (!p->special_case)
    {
        // check a close power of 2^s + b  with (1 << s) >= b^2
        mpz_set_ui(tmp, 1);
        mpz_mul_2exp(tmp, tmp, p->n - 1);
        mpz_sub(p->mb, p->m, tmp); // tmp = modulus - 2^n
        p->power2p = (p->n >= 64 && mpz_sgn(p->mb) > 0 && mpz_sizeinbase(p->mb, 2) < p->n2);
        if (p->power2p)
        {
            p->s = p->n - 1;
            p->special_case = true;
        }
    }

    if (!p->special_case)
    {
        // check a Proth number  a * 2^s + 1 with (1 << s) >= a
        uint64_t s = p->n2;
        mpz_mod_2exp(tmp, n, s);
        if (s >= 64 && mpz_cmp_ui(tmp, 1) == 0)
        {
            while (s < p->n && mpz_tstbit(n, s) == 0)
            {
                s += 1;
            }
            // the least significant half of the number is 0x000...1
            // precompute the most significant part of the number
            mpz_div_2exp(p->ma, n, s);
            mpz_set_ui(tmp, 1);
            mpz_mul_2exp(tmp, tmp, s);
            p->prothp = (mpz_cmp_ui(p->ma, 2) > 0 && mpz_cmp(p->ma, tmp) < 0);
            if (p->prothp)
            {
                p->s = s;
                p->montg = true;
                p->special_case = true;
            }
        }
    }

    if (!p->special_case)
    {
        // check a Proth number  a * 2^s - 1 with (1 << s) >= a
        uint64_t s = p->n2;
        mpz_mod_2exp(tmp, n, s);
        mpz_add_ui(tmp, tmp, 1);
        mpz_div_2exp(tmp, tmp, s);
        if (s >= 64 && mpz_cmp_ui(tmp, 1) == 0)
        {
            while (mpz_tstbit(n, s) == 1)
            {
                s += 1;
            }
            // the least significant half of the number is 0xfff...f
            // precompute the most significant part of the number
            mpz_div_2exp(p->ma, n, s);
            mpz_add_ui(p->ma, p->ma, 1);
            mpz_set_ui(tmp, 1);
            mpz_mul_2exp(tmp, tmp, s);
            p->prothm = (mpz_cmp_ui(p->ma, 2) > 0 && mpz_cmp(p->ma, tmp) < 0);
            if (p->prothm)
            {
                p->s = s;
                p->montg = true;
                p->special_case = true;
            }
        }
    }

    if (!p->special_case)
    {
        // check a generalized mersenne number a * 2^s + b  with (1 << s) >= a*b^2
        // start from the middle of the modulus
        uint64_t s = p->n2;
        while (s < p->n && mpz_tstbit(n, s) == 0)
        {
            s += 1;
        }
        // make sure reduction is worth it
        if (s >= 64)
        {
            mpz_mod_2exp(p->mb, n, s);
            mpz_div_2exp(p->ma, n, s);
            // verify log2(a * b^2) < s      (quick approximation)
	    uint64_t size_a = mpz_sizeinbase(p->ma, 2);
            uint64_t size_b = mpz_sizeinbase(p->mb, 2);
            if (size_a > 1 && size_b > 1 && size_a + 2 * size_b < s)
            {
                mpz_mul(tmp, p->mb, p->mb);
                mpz_mul(p->inv, tmp, p->ma);
                mpz_set_ui(tmp, 1);
                mpz_mul_2exp(tmp, tmp, s);
                // verify a * b^2 < (1 << s)  (exact check)
                if (mpz_cmp(tmp, p->inv) > 0)
                {
                    mpz_gcd(tmp, p->ma, n);
                    if (mpz_cmp_ui(tmp, 1) == 0)
                    {
                        mpz_mul(tmp, p->ma, p->ma);
                        mpz_invert(p->inv, tmp, n);
                        p->s = s;
                        p->montg = true;
                        p->gmnp = true;
                        p->special_case = true;
                    }
                }
            }
        }
    }

    if (!p->special_case)
    {
        // check a generalized mersenne number a * 2^s - b
        // start from the middle of the modulus
        uint64_t s = p->n2;
        while (mpz_tstbit(n, s) == 1)
        {
            s += 1;
        }
        // make sure reduction is worth it
        if (s >= 64)
        {
            mpz_set_ui(tmp, 1);
            mpz_mul_2exp(tmp, tmp, s);
            mpz_mod_2exp(p->mb, n, s);
            mpz_sub(p->mb, tmp, p->mb);
            mpz_div_2exp(p->ma, n, s);
            mpz_add_ui(p->ma, p->ma, 1);
            // verify log2(a * b^2) < s      (quick approximation)
	    uint64_t size_a = mpz_sizeinbase(p->ma, 2);
            uint64_t size_b = mpz_sizeinbase(p->mb, 2);
            if (size_a > 1 && size_b > 1 && size_a + 2 * size_b < s)
            {
                mpz_mul(tmp, p->mb, p->mb);
                mpz_mul(p->inv, tmp, p->ma);
                mpz_set_ui(tmp, 1);
                mpz_mul_2exp(tmp, tmp, s);
                // verify a * b^2 < (1 << s)  (exact check)
                if (mpz_cmp(tmp, p->inv) > 0)
                {
                    mpz_gcd(tmp, p->ma, n);
                    if (mpz_cmp_ui(tmp, 1) == 0)
                    {
                        mpz_mul(tmp, p->ma, p->ma);
                        mpz_invert(p->inv, tmp, n);
                        p->s = s;
                        p->montg = true;
                        p->gmnm = true;
                        p->special_case = true;
                    }
                }
            }
        }
    }

    if (!p->special_case)
    {
        // detect a repunit (B^N - 1)/(B-1)
        // detect a repunit (B^N + 1)/(B+1)     N odd
        //
        // (repunit is prime iff N is prime)
        //
        // e.g. (10^15-1)/(10-1) = 111111111111111
        // e.g. (10^15+1)/(10+1) = 90909090909091
        //
        uint64_t b = 0;
        uint64_t k = 0;
        int64_t sign = 0;
        if (mpz_isrepunit(n, tmp, &b, &k, &sign))
        {
            // p->special_case = true;
            p->repunitb = b;
            p->repunitn = k;
            p->repunits = (sign > 0) ? 1 : -1;
            if (verbose)
            {
                printf("Repunit (%lu^%lu%s1)/(%lu%s1)\n", b, k, (sign > 0 ? "+" : "-"), k, (sign > 0 ? "+" : "-"));
                printf("Not yet optimized\n");
                // TODO figure out a modular reduction mod B^N
                // (when B is 2, the case is quite known)
                // TODO exponent optimizations
            }
        }
    }

    mpz_clears(tmp, 0);
    if (verbose)
    {
        if (p->power2p)
        {
            printf("Modular reduction optimized for numbers 2^s + b\n");
        }
        if (p->power2m)
        {
            printf("Modular reduction optimized for numbers 2^s - b\n");
        }
        if (p->prothp)
        {
            printf("Modular reduction optimized for numbers a*2^s + 1\n");
        }
        if (p->prothm)
        {
            printf("Modular reduction optimized for numbers a*2^s - 1\n");
        }
        if (p->gmnp)
        {
            printf("Modular reduction optimized for numbers a*2^s + b\n");
        }
        if (p->gmnm)
        {
            printf("Modular reduction optimized for numbers a*2^s - b\n");
        }
        if (!p->special_case)
        {
            printf("Modular reduction not optimized\n");
        }
        fflush(stdout);
    }
    return p;
}

void mpz_mod_uncompute(mod_precompute_t *p)
{
    if (p)
    {
        mpz_clears(p->ma, p->mb, p->m, p->inv, 0);
        mpz_clears(p->x_lo, p->x_hi, p->m32, p->d32, 0);
        memset(p, 0, sizeof(struct mod_precompute_t));
        quardrubic_free_function(p, sizeof(struct mod_precompute_t));
    }
}

// input
//     r   : a number to reduce, can be much larger than modulus^2 by magnitude orders
//     tmp : scratch area
//     p   : precomputed constants and flags where p->m is the modulus
// output
//     r   : a reduced number >= 0 and < 2*modulus
void mpz_mod_fast_reduce(mpz_t r, mpz_t tmp, struct mod_precompute_t *p)
{
    if (p->special_case)
    {
        // reduce the number to approx 2*n bits
        while (mpz_sizeinbase(r, 2) > p->n32 + p->n2 + 2)
        {
            // (p->x_hi * a) << n/2 + p->x_lo
            mpz_div_2exp(p->x_hi, r, p->n32 + p->n2);
            mpz_mod_2exp(p->x_lo, r, p->n32 + p->n2);
            mpz_mul(tmp, p->x_hi, p->m32);
            mpz_mul_2exp(p->x_hi, tmp, p->n2);
            mpz_add(r, p->x_hi, p->x_lo);
        }

        // special reduction for modulus = a * 2^n + 1
        if (p->prothp)
        {
            // reduce the number to approx n bits (Montgomery reduction)
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(tmp, p->x_lo, p->ma);
            mpz_sub(r, tmp, p->x_hi);
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(tmp, p->x_lo, p->ma);
            mpz_sub(r, tmp, p->x_hi);
        }

        // special reduction for modulus = a * 2^n - 1
        else if (p->prothm)
        {
            // reduce the number to approx n bits (Montgomery reduction)
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(tmp, p->x_lo, p->ma);
            mpz_add(r, tmp, p->x_hi);
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(tmp, p->x_lo, p->ma);
            mpz_add(r, tmp, p->x_hi);
        }

        // special reduction for modulus = 2^n - b
        else if (p->power2m)
        {
            // while (hi != 0) r = lo + hi * b
            while (mpz_sizeinbase(r, 2) > 2 + p->n)
            {
                mpz_div_2exp(p->x_hi, r, p->s);
                mpz_mod_2exp(p->x_lo, r, p->s);
                mpz_mul(tmp, p->x_hi, p->mb);
                mpz_add(r, p->x_lo, tmp);
            }
        }

        // special reduction for modulus = 2^n + b
        else if (p->power2p)
        {
            // while (hi != 0) r = lo - hi * b
            while (mpz_sizeinbase(r, 2) > 2 + p->n)
            {
                mpz_div_2exp(p->x_hi, r, p->s);
                mpz_mod_2exp(p->x_lo, r, p->s);
                mpz_mul(tmp, p->x_hi, p->mb);
                mpz_sub(r, p->x_lo, tmp);
            }
        }

        // special reduction for modulus = a*2^s - b for a, b small and s large enough
        else if (p->gmnm)
        {
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(p->x_hi, p->x_hi, p->mb);
            mpz_mul(p->x_lo, p->x_lo, p->ma);
            mpz_add(r, p->x_lo, p->x_hi);
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(p->x_hi, p->x_hi, p->mb);
            mpz_mul(p->x_lo, p->x_lo, p->ma);
            mpz_add(r, p->x_lo, p->x_hi);
        }

        // special reduction for modulus = a*2^s + b for a, b small and s large enough
        else if (p->gmnp)
        {
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(p->x_hi, p->x_hi, p->mb);
            mpz_mul(p->x_lo, p->x_lo, p->ma);
            mpz_sub(r, p->x_lo, p->x_hi);
            mpz_div_2exp(p->x_hi, r, p->s);
            mpz_mod_2exp(p->x_lo, r, p->s);
            mpz_mul(p->x_hi, p->x_hi, p->mb);
            mpz_mul(p->x_lo, p->x_lo, p->ma);
            mpz_sub(r, p->x_lo, p->x_hi);
        }
    }
    else
    {
        // barrett reduction does not like negative numbers
        mpz_mod_positive_reduce(r, tmp, p);

        // reduce the number to approx 3*n/2 bits
        while (mpz_sizeinbase(r, 2) > p->n32 + 2)
        {
            // p->x_hi * a + p->x_lo
            mpz_div_2exp(p->x_hi, r, p->n32);
            mpz_mod_2exp(p->x_lo, r, p->n32);
            mpz_mul(tmp, p->x_hi, p->m32);
            mpz_add(r, p->x_lo, tmp);
        }

        // reduce the number to approx n bits (Barrett reduction)
        mpz_div_2exp(p->x_hi, r, p->n);
        mpz_mul(tmp, p->x_hi, p->d32);
        mpz_div_2exp(p->x_hi, tmp, p->n2);
        mpz_mul(tmp, p->x_hi, p->m);
        mpz_sub(r, r, tmp);

        // reduce the number to approx n + 2 bits
        while (mpz_sizeinbase(r, 2) > p->n + 2)
        {
            mpz_sub(r, r, p->m);
        }
    }
}

void mpz_mod_oversized_reduce(mpz_t r, mpz_t tmp, struct mod_precompute_t *p)
{
    // reduce the number to approx 2*n bits
    while (mpz_sizeinbase(r, 2) > p->n32 + p->n2 + 2)
    {
        // (p->x_hi * a) << n/2 + p->x_lo
        mpz_div_2exp(p->x_hi, r, p->n32 + p->n2);
        mpz_mod_2exp(p->x_lo, r, p->n32 + p->n2);
        mpz_mul(tmp, p->x_hi, p->m32);
        mpz_mul_2exp(p->x_hi, tmp, p->n2);
        mpz_add(r, p->x_hi, p->x_lo);
    }
}

void mpz_mod_positive_reduce(mpz_t r, mpz_t tmp, struct mod_precompute_t *p)
{
    // check r < 0
    if (mpz_sgn(r) < 0)
    {
        // make number positive by adding a large multiple of the modulus
        int bits = mpz_sizeinbase(r, 2) - p->n;
        bits = bits < 0 ? 1 : bits + 1;
        mpz_mul_2exp(tmp, p->m, bits);
        mpz_add(r, r, tmp);
    }
}

void mpz_mod_div2(mpz_t r, struct mod_precompute_t *p)
{
    // check r odd
    if (mpz_get_ui(r) & 1)
    {
        // make number even by adding the modulus
        mpz_add(r, r, p->m);
    }
    // divide an even number by 2
    mpz_div_2exp(r, r, 1);
}

void mpz_mod_to_montg(mpz_t v, struct mod_precompute_t *p)
{
    if (p->montg)
    {
        if (p->prothm || p->prothp)
        {
            mpz_mul_2exp(v, v, 2 * p->s);
            mpz_mod(v, v, p->m);
        }
        else if (p->gmnm || p->gmnp)
        {
            mpz_mul(v, v, p->inv);
            mpz_mod(v, v, p->m);
        }
    }
}

void mpz_mod_from_montg(mpz_t v, mpz_t tmp, struct mod_precompute_t *p)
{
    if (p->montg)
    {
        if (p->prothm || p->prothp)
        {
            mpz_mod_fast_reduce(v, tmp, p);
            mpz_mod(v, v, p->m);
        }
        else if (p->gmnm || p->gmnp)
        {
            mpz_mul(tmp, p->ma, p->ma);
            mpz_mul(tmp, v, tmp);
            mpz_mod(v, tmp, p->m);
        }
    }
}

void mpz_mod_slow_reduce(mpz_t x, struct mod_precompute_t *p)
{
    if (!p->special_case)
    {
        mpz_mod(x, x, p->m);
    }
    else
    {
        // subtract the modulus until underflow
        while (mpz_cmp(x, p->m) >= 0)
        {
            mpz_sub(x, x, p->m);
        }
    }
}

// r = a^e mod p->m
void mpz_mod_pow(mpz_t r, mpz_t a, mpz_t e, mpz_t tmp, struct mod_precompute_t *p)
{
    if (p->special_case)
    {
        mpz_t b;
        mpz_init(b);
        mpz_set(b, a);
        mpz_mod_to_montg(b, p);
        mpz_set(r, b);

        // modulus with valid precomputation
        if (mpz_sizeinbase(a, 2) < 64)
        {
            uint64_t small_a = mpz_get_ui(a);
            if (small_a == 2)
            {
                // 2^e mod p->m , with fast reduction and NAF
                mpz_t e1, e3;
                mpz_inits(e1, e3, 0);
                mpz_mul_ui(e3, e, 3);
                mpz_xor(e1, e3, e);
                uint64_t bits = mpz_sizeinbase(e1, 2) - 1;
                while (bits-- > 1)
                {
                    mpz_mul(r, r, r);
                    if (mpz_tstbit(e1, bits))
                    {
                        if (mpz_tstbit(e3, bits))
                        {
                            // NAF +1
                            mpz_mul_2exp(r, r, 1);
                        }
                        else
                        {
                            // NAF -1
                            mpz_mod_div2(r, p);
                        }
                    }
                    mpz_mod_fast_reduce(r, tmp, p);
                }
                mpz_clears(e1, e3, 0);
            }
            else if (small_a == 3)
            {
                // 3^e mod p->m , with fast reduction
                uint64_t bits = mpz_sizeinbase(e, 2) - 1;
                while (bits--)
                {
                    mpz_mul(r, r, r);
                    if (mpz_tstbit(e, bits))
                    {
                        mpz_mul_ui(r, r, 3);
                    }
                    mpz_mod_fast_reduce(r, tmp, p);
                }
            }
            else
            {
                // small_a^e mod p->m , with fast reduction
                uint64_t bits = mpz_sizeinbase(e, 2) - 1;
                while (bits--)
                {
                    mpz_mul(r, r, r);
                    if (mpz_tstbit(e, bits))
                    {
                        mpz_mul_ui(r, r, small_a);
                    }
                    mpz_mod_fast_reduce(r, tmp, p);
                }
            }
        }
        else
        {
            // a^e mod p->m , with fast reduction
            uint64_t bits = mpz_sizeinbase(e, 2) - 1;
            while (bits--)
            {
                mpz_mul(r, r, r);
                mpz_mod_fast_reduce(r, tmp, p);
                if (mpz_tstbit(e, bits))
                {
                    mpz_mul(r, r, b);
                    mpz_mod_fast_reduce(r, tmp, p);
                }
            }
        }
        mpz_mod_positive_reduce(r, tmp, p);
        mpz_mod_from_montg(r, tmp, p);
        mpz_mod_slow_reduce(r, p);
        mpz_clear(b);
    }
    else
    {
        // no modulus precomputation, use default modexp from gmp
        // r = a^e mod m
        mpz_powm(r, a, e, p->m);
    }
}
