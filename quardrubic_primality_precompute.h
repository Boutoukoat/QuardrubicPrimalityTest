#pragma once

// -----------------------------------------------------------------------
// Simple primality test
//
// precompute for modular reduction
// -----------------------------------------------------------------------

#include "gmp.h"
#include <stdbool.h>
#include <stdint.h>

struct mod_precompute_t
{
    mpz_t m32;         // Barrett coefficient 2^n32 mod m
    mpz_t d32;         // Barrett coefficient 2^n32 div m
    mpz_t m;           // modulus
    mpz_t ma;          // when modulus = a * 2^s + b
    mpz_t mb;          // when modulus = a * 2^s + b
    uint64_t s;        // when modulus = a * 2^s + b
    mpz_t inv;         // precomputed modular inverse
    mpz_t x_lo;        // used to slice the input number into 2 parts
    mpz_t x_hi;        // used to slice the input number into 2 parts
    uint64_t n;        // log2(modulus)
    uint64_t n2;       // Reduction threshold (n/2) rounded down
    uint64_t n32;      // Barrett threshold (n * 3)/2, exactly n32 = n + n2
    bool special_case; // modulus has a special form
    bool montg;        // reduction requires montgomery form
    bool prothp;       // modulus is proth number a * 2^s + 1
    bool prothm;       // modulus is proth number second kind a * 2^s - 1
    bool power2m;      // modulus is 2^s - b
    bool power2p;      // modulus is 2^s + b
    bool gmnm;         // modulus is a * 2^s - b
    bool gmnp;         // modulus is a * 2^s + b
    int repunits;      // repunit sign (b^n-1)/(b-1) vs (b^n+1)/(b+1)
    uint64_t repunitb; // repunit base b
    uint64_t repunitn; // repunit exponent n
};

struct mod_precompute_t *mpz_mod_precompute(mpz_t n, bool verbose = false);
void mpz_mod_uncompute(mod_precompute_t *p);
void mpz_mod_fast_reduce(mpz_t r, mpz_t tmp, struct mod_precompute_t *p);
void mpz_mod_positive_reduce(mpz_t r, mpz_t tmp, struct mod_precompute_t *p);
void mpz_mod_oversized_reduce(mpz_t r, mpz_t tmp, struct mod_precompute_t *p);
void mpz_mod_div2(mpz_t r, struct mod_precompute_t *p);
void mpz_mod_to_montg(mpz_t v, struct mod_precompute_t *p);
void mpz_mod_from_montg(mpz_t v, mpz_t tmp, struct mod_precompute_t *p);
void mpz_mod_slow_reduce(mpz_t x, struct mod_precompute_t *p);
void mpz_mod_pow(mpz_t r, mpz_t a, mpz_t e, mpz_t tmp, struct mod_precompute_t *p);
