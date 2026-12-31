/* Register-resident SHA-NI sha256d for 80-byte Bitcoin headers.
   State stays in ABEF/CDGH form; messages are built directly as words.
   Several independent nonces are kept in flight to cover sha256rnds2 latency. */
#ifndef SHA256D_NI_FAST_H
#define SHA256D_NI_FAST_H
#include <immintrin.h>
#include <stdint.h>
#include "sha256_ni.h"

typedef struct { __m128i abef, cdgh; } ni_state;

/* pack a conventional {A..H} state into SHA-NI ABEF/CDGH form */
static inline ni_state ni_pack(const uint32_t s[8]) {
    __m128i t  = _mm_loadu_si128((const __m128i*)&s[0]);
    __m128i s1 = _mm_loadu_si128((const __m128i*)&s[4]);
    t  = _mm_shuffle_epi32(t, 0xB1);
    s1 = _mm_shuffle_epi32(s1, 0x1B);
    ni_state r;
    r.abef = _mm_alignr_epi8(t, s1, 8);
    r.cdgh = _mm_blend_epi16(s1, t, 0xF0);
    return r;
}

/* final H word (last 4 bytes of the digest) */
static inline uint32_t ni_tail_word(ni_state s) {
    __m128i tmp = _mm_shuffle_epi32(s.abef, 0x1B);   /* F E B A */
    __m128i st1 = _mm_shuffle_epi32(s.cdgh, 0xB1);   /* D C H G */
    st1 = _mm_alignr_epi8(st1, tmp, 8);              /* H G F E -> lane3 = H */
    return (uint32_t)_mm_extract_epi32(st1, 3);
}

#define NI_RNDS(i, T)                                                        \
    msg = _mm_add_epi32(T, _mm_loadu_si128((const __m128i*)&K256[i]));       \
    cd  = _mm_sha256rnds2_epu32(cd, ab, msg);                                \
    msg = _mm_shuffle_epi32(msg, 0x0E);                                      \
    ab  = _mm_sha256rnds2_epu32(ab, cd, msg);

#define NI_SCHED(A, B, C, D)                                                 \
    A = _mm_sha256msg1_epu32(A, B);                                          \
    tmp = _mm_alignr_epi8(D, C, 4);                                          \
    A = _mm_add_epi32(A, tmp);                                               \
    A = _mm_sha256msg2_epu32(A, D);

static inline __attribute__((always_inline))
ni_state ni_compress(ni_state in, __m128i m0, __m128i m1, __m128i m2, __m128i m3)
{
    __m128i ab = in.abef, cd = in.cdgh, msg, tmp;
    __m128i t0 = m0, t1 = m1, t2 = m2, t3 = m3;

    NI_RNDS( 0, t0)  NI_SCHED(t0, t1, t2, t3)
    NI_RNDS( 4, t1)  NI_SCHED(t1, t2, t3, t0)
    NI_RNDS( 8, t2)  NI_SCHED(t2, t3, t0, t1)
    NI_RNDS(12, t3)  NI_SCHED(t3, t0, t1, t2)
    NI_RNDS(16, t0)  NI_SCHED(t0, t1, t2, t3)
    NI_RNDS(20, t1)  NI_SCHED(t1, t2, t3, t0)
    NI_RNDS(24, t2)  NI_SCHED(t2, t3, t0, t1)
    NI_RNDS(28, t3)  NI_SCHED(t3, t0, t1, t2)
    NI_RNDS(32, t0)  NI_SCHED(t0, t1, t2, t3)
    NI_RNDS(36, t1)  NI_SCHED(t1, t2, t3, t0)
    NI_RNDS(40, t2)  NI_SCHED(t2, t3, t0, t1)
    NI_RNDS(44, t3)  NI_SCHED(t3, t0, t1, t2)
    NI_RNDS(48, t0)
    NI_RNDS(52, t1)
    NI_RNDS(56, t2)
    NI_RNDS(60, t3)

    ni_state out;
    out.abef = _mm_add_epi32(ab, in.abef);
    out.cdgh = _mm_add_epi32(cd, in.cdgh);
    return out;
}
#endif
