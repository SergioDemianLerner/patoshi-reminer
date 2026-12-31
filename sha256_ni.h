/* SHA-256 compression using Intel/AMD SHA extensions (SHA-NI).
   Derived from the standard public-domain intrinsics formulation. */
#ifndef SHA256_NI_H
#define SHA256_NI_H
#include <immintrin.h>
#include <stdint.h>
#include <string.h>

static const uint32_t K256[64] = {
0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};

static const uint32_t IV256[8] = {
0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};

/* state[8] big-endian words; block = 64 bytes big-endian */
static inline void sha256_ni_transform(uint32_t *state, const uint8_t *block)
{
    __m128i STATE0, STATE1, MSG, TMP, MASK;
    __m128i TMSG0, TMSG1, TMSG2, TMSG3, ABEF_SAVE, CDGH_SAVE;

    /* state is stored as {A,B,C,D,E,F,G,H}; SHA-NI wants ABEF / CDGH */
    TMP    = _mm_loadu_si128((const __m128i*)&state[0]);   /* D C B A */
    STATE1 = _mm_loadu_si128((const __m128i*)&state[4]);   /* H G F E */
    TMP    = _mm_shuffle_epi32(TMP, 0xB1);                 /* C D A B */
    STATE1 = _mm_shuffle_epi32(STATE1, 0x1B);              /* E F G H */
    STATE0 = _mm_alignr_epi8(TMP, STATE1, 8);              /* A B E F */
    STATE1 = _mm_blend_epi16(STATE1, TMP, 0xF0);           /* C D G H */

    MASK = _mm_set_epi64x(0x0c0d0e0f08090a0bULL, 0x0405060700010203ULL);

    ABEF_SAVE = STATE0;
    CDGH_SAVE = STATE1;

    #define RNDS(i, TMSG)                                                      \
        MSG    = _mm_add_epi32(TMSG, _mm_loadu_si128((const __m128i*)&K256[i]));\
        STATE1 = _mm_sha256rnds2_epu32(STATE1, STATE0, MSG);                   \
        MSG    = _mm_shuffle_epi32(MSG, 0x0E);                                 \
        STATE0 = _mm_sha256rnds2_epu32(STATE0, STATE1, MSG);

    #define SCHED(A, B, C, D)                                                  \
        A = _mm_sha256msg1_epu32(A, B);                                        \
        TMP = _mm_alignr_epi8(D, C, 4);                                        \
        A = _mm_add_epi32(A, TMP);                                             \
        A = _mm_sha256msg2_epu32(A, D);

    TMSG0 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i*)(block +  0)), MASK);
    TMSG1 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i*)(block + 16)), MASK);
    TMSG2 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i*)(block + 32)), MASK);
    TMSG3 = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i*)(block + 48)), MASK);

    RNDS( 0, TMSG0)  SCHED(TMSG0, TMSG1, TMSG2, TMSG3)
    RNDS( 4, TMSG1)  SCHED(TMSG1, TMSG2, TMSG3, TMSG0)
    RNDS( 8, TMSG2)  SCHED(TMSG2, TMSG3, TMSG0, TMSG1)
    RNDS(12, TMSG3)  SCHED(TMSG3, TMSG0, TMSG1, TMSG2)
    RNDS(16, TMSG0)  SCHED(TMSG0, TMSG1, TMSG2, TMSG3)
    RNDS(20, TMSG1)  SCHED(TMSG1, TMSG2, TMSG3, TMSG0)
    RNDS(24, TMSG2)  SCHED(TMSG2, TMSG3, TMSG0, TMSG1)
    RNDS(28, TMSG3)  SCHED(TMSG3, TMSG0, TMSG1, TMSG2)
    RNDS(32, TMSG0)  SCHED(TMSG0, TMSG1, TMSG2, TMSG3)
    RNDS(36, TMSG1)  SCHED(TMSG1, TMSG2, TMSG3, TMSG0)
    RNDS(40, TMSG2)  SCHED(TMSG2, TMSG3, TMSG0, TMSG1)
    RNDS(44, TMSG3)  SCHED(TMSG3, TMSG0, TMSG1, TMSG2)
    RNDS(48, TMSG0)
    RNDS(52, TMSG1)
    RNDS(56, TMSG2)
    RNDS(60, TMSG3)

    #undef RNDS
    #undef SCHED

    STATE0 = _mm_add_epi32(STATE0, ABEF_SAVE);
    STATE1 = _mm_add_epi32(STATE1, CDGH_SAVE);

    TMP    = _mm_shuffle_epi32(STATE0, 0x1B);              /* F E B A */
    STATE1 = _mm_shuffle_epi32(STATE1, 0xB1);              /* D C H G */
    STATE0 = _mm_blend_epi16(TMP, STATE1, 0xF0);           /* D C B A */
    STATE1 = _mm_alignr_epi8(STATE1, TMP, 8);              /* H G F E */

    _mm_storeu_si128((__m128i*)&state[0], STATE0);
    _mm_storeu_si128((__m128i*)&state[4], STATE1);
}
#endif
