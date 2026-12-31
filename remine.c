/* Patoshi re-miner: sweeps the byte-reversed (inner) nonce over early block
   headers and logs every nonce that solves the header at difficulty 1.
   Output format matches the 2020 tool:
        block,outerNonce,isRealSolution,innerNonce,nonceLSB
   plus a 6th field: the Patoshi partition index, innerNonce / PUNIT.
   Reimplemented on SHA-NI. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <time.h>
#include <getopt.h>
#include <sys/resource.h>
#include <sched.h>
#include <errno.h>
#include "sha256_ni.h"
#include "sha256d_ni_fast.h"

#define LANES 2
/* Patoshi's real partition unit: 0x4000 * 10^4.  His mining ranges are
   partitions 0,2,3,4,5 of this unit (partition 1 is the gap).  Sweeping to
   exactly 6*PUNIT keeps the upper boundary clean, unlike the old 59*2^24 cap
   which overshot by 6,815,744 nonces into partition 6. */
#define PUNIT      163840000u
#define PATOSHI_END (6u*PUNIT)
#define MAXHITS 256

static uint8_t *headers; static long nheaders;
static uint8_t *satmap;  static long satbytes;
static int mode = 0;                 /* 0=all 1=patoshi 2=nonpatoshi */
static uint32_t nonce_limit;
static long blk_from, blk_to;
static FILE *fout, *fdone;
static pthread_mutex_t outlock = PTHREAD_MUTEX_INITIALIZER;
static volatile long next_block;
static pthread_mutex_t qlock = PTHREAD_MUTEX_INITIALIZER;
static volatile long blocks_done, hits_total;
static int want_nice = 1;
static char *skip;                   /* 1 = already completed */
static double t_start;

static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static uint32_t be32(const uint8_t*p){return ((uint32_t)p[0]<<24)|((uint32_t)p[1]<<16)|((uint32_t)p[2]<<8)|p[3];}
static int bitSet(long i){ return (satmap[i>>3] & (1 << (7-(i&7)))) != 0; }

/* last two state words, needed for the exact difficulty-1 test */
static inline void ni_tail2(ni_state s, uint32_t *g, uint32_t *h){
    __m128i tmp = _mm_shuffle_epi32(s.abef, 0x1B);
    __m128i st1 = _mm_shuffle_epi32(s.cdgh, 0xB1);
    st1 = _mm_alignr_epi8(st1, tmp, 8);          /* E F G H */
    *g = (uint32_t)_mm_extract_epi32(st1, 2);
    *h = (uint32_t)_mm_extract_epi32(st1, 3);
}

/* sweep S (inner nonce) in [0, limit]; returns number of hits */
static int scan_block(const uint32_t mid[8], const uint32_t tail[4],
                      uint32_t limit, uint32_t *hits)
{
    ni_state ms = ni_pack(mid), iv = ni_pack(IV256);
    const __m128i m1a = _mm_set_epi32(0,0,0,(int)0x80000000u);
    const __m128i m2a = _mm_setzero_si128();
    const __m128i m3a = _mm_set_epi32(640,0,0,0);
    const __m128i m2b = _mm_set_epi32(0,0,0,(int)0x80000000u);
    const __m128i m3b = _mm_set_epi32(256,0,0,0);
    int nh = 0;

    for (uint64_t s = 0; s <= (uint64_t)limit; s += LANES) {
        ni_state h1[LANES], h2[LANES]; uint32_t S[LANES]; __m128i m0[LANES];
        for (int l=0;l<LANES;l++){
            S[l] = (uint32_t)(s + l);
            /* W3 IS the inner nonce - no byteswap, this is the 2020 sweep order */
            m0[l] = _mm_set_epi32((int)S[l], (int)tail[2], (int)tail[1], (int)tail[0]);
        }
        for (int l=0;l<LANES;l++) h1[l] = ni_compress(ms, m0[l], m1a, m2a, m3a);
        for (int l=0;l<LANES;l++){
            __m128i t = _mm_shuffle_epi32(h1[l].abef, 0x1B);
            __m128i u = _mm_shuffle_epi32(h1[l].cdgh, 0xB1);
            h2[l] = ni_compress(iv, _mm_blend_epi16(t,u,0xF0),
                                    _mm_alignr_epi8(u,t,8), m2b, m3b);
        }
        for (int l=0;l<LANES;l++){
            uint32_t g,h; ni_tail2(h2[l], &g, &h);
            if (h == 0 && __builtin_bswap32(g) <= 0xFFFF0000u) {     /* difficulty 1 */
                if (nh < MAXHITS) hits[nh++] = S[l];
            }
        }
    }
    return nh;
}

static void *worker(void *arg)
{
    (void)arg;
    uint32_t hits[MAXHITS];
    for (;;) {
        long b;
        pthread_mutex_lock(&qlock);
        do { b = next_block++; } while (b <= blk_to && skip[b - blk_from]);
        pthread_mutex_unlock(&qlock);
        if (b > blk_to) break;

        if (mode == 1 && !bitSet(b)) continue;
        if (mode == 2 &&  bitSet(b)) continue;

        const uint8_t *hdr = headers + b*80;
        uint32_t mid[8]; memcpy(mid, IV256, 32); sha256_ni_transform(mid, hdr);
        uint32_t tail[4]; for (int i=0;i<4;i++) tail[i] = be32(hdr+64+4*i);
        uint32_t real_outer = (uint32_t)hdr[76] | ((uint32_t)hdr[77]<<8)
                            | ((uint32_t)hdr[78]<<16) | ((uint32_t)hdr[79]<<24);
        uint32_t real_inner = __builtin_bswap32(real_outer);

        int n = scan_block(mid, tail, nonce_limit, hits);

        pthread_mutex_lock(&outlock);
        for (int i=0;i<n;i++){
            uint32_t S = hits[i], outer = __builtin_bswap32(S);
            fprintf(fout, "%ld,%u,%d,%u,%u,%u\n", b, outer, S==real_inner, S, outer & 0xff, S / PUNIT);
        }
        fflush(fout);
        fprintf(fdone, "%ld\n", b); fflush(fdone);
        hits_total += n; blocks_done++;
        if (blocks_done % 25 == 0) {
            double el = now()-t_start, rate = blocks_done/el;
            fprintf(stderr,"\r  %ld blocks  %ld hits  %.2f blk/s  eta %.1f h   ",
                    blocks_done, hits_total, rate,
                    (blk_to-blk_from+1-blocks_done)/rate/3600.0);
        }
        pthread_mutex_unlock(&outlock);
    }
    return NULL;
}

int main(int argc, char **argv)
{
    const char *hp="headers.dat", *sp="sat.map", *op="remine.csv", *dp=NULL;
    int nthreads = 4; blk_from = 0; blk_to = 49999; nonce_limit = 0;

    static struct option L[] = {
        {"headers",1,0,'H'},{"satmap",1,0,'s'},{"out",1,0,'o'},{"done",1,0,'d'},
        {"from",1,0,'f'},{"to",1,0,'t'},{"threads",1,0,'j'},
        {"patoshi",0,0,'x'},{"nonpatoshi",0,0,'y'},{"limit",1,0,'L'},{"no-nice",0,0,1000},{0,0,0,0}};
    int c;
    while ((c = getopt_long(argc, argv, "H:s:o:d:f:t:j:xyL:", L, NULL)) != -1)
        switch (c) {
        case 'H': hp=optarg; break;      case 's': sp=optarg; break;
        case 'o': op=optarg; break;      case 'd': dp=optarg; break;
        case 'f': blk_from=atol(optarg); break;
        case 't': blk_to=atol(optarg); break;
        case 'j': nthreads=atoi(optarg); break;
        case 'x': mode=1; break;         case 'y': mode=2; break;
        case 'L': nonce_limit=(uint32_t)strtoul(optarg,0,0); break;
        case 1000: want_nice=0; break;
        default: return 2; }

    if (want_nice) {
        /* SCHED_IDLE: runs only when nothing else wants the CPU.
           nice 19 as well, so the accounting is low-priority either way. */
        struct sched_param sp0; sp0.sched_priority = 0;
        int sched_ok = (sched_setscheduler(0, SCHED_IDLE, &sp0) == 0);
        errno = 0;
        int nice_ok = (setpriority(PRIO_PROCESS, 0, 19) == 0 && errno == 0);
        fprintf(stderr, "priority     : SCHED_IDLE %s, nice 19 %s\n",
                sched_ok?"ok":"FAILED", nice_ok?"ok":"FAILED");
    }

    if (!nonce_limit) nonce_limit = (mode==1) ? PATOSHI_END - 1u : 0xffffffffu;

    FILE *f=fopen(hp,"rb"); if(!f){perror(hp);return 1;}
    fseek(f,0,SEEK_END); long hs=ftell(f); fseek(f,0,SEEK_SET);
    headers=malloc(hs); if(fread(headers,1,hs,f)!=(size_t)hs){fprintf(stderr,"short read\n");return 1;}
    fclose(f); nheaders=hs/80;

    if (mode) {
        f=fopen(sp,"rb"); if(!f){perror(sp);return 1;}
        fseek(f,0,SEEK_END); satbytes=ftell(f); fseek(f,0,SEEK_SET);
        satmap=malloc(satbytes);
        if(fread(satmap,1,satbytes,f)!=(size_t)satbytes){fprintf(stderr,"short read\n");return 1;}
        fclose(f);
    }
    if (blk_to >= nheaders) blk_to = nheaders-1;

    /* resume: skip blocks already listed in the done file */
    long nb = blk_to-blk_from+1;
    skip = calloc(nb,1);
    char dbuf[512]; if(!dp){ snprintf(dbuf,sizeof dbuf,"%s.done",op); dp=dbuf; }
    long resumed=0;
    f=fopen(dp,"r");
    if (f){ long b; while(fscanf(f,"%ld",&b)==1) if(b>=blk_from&&b<=blk_to&&!skip[b-blk_from]){skip[b-blk_from]=1;resumed++;} fclose(f); }

    fout=fopen(op,"a"); fdone=fopen(dp,"a");
    if(!fout||!fdone){perror("output");return 1;}

    printf("headers      : %s (%ld blocks)\n", hp, nheaders);
    printf("mode         : %s\n", mode==1?"patoshi":mode==2?"non-patoshi":"all");
    printf("blocks       : %ld..%ld\n", blk_from, blk_to);
    printf("inner nonce  : 0..%u  (%.1f%% of 2^32)\n", nonce_limit, 100.0*((double)nonce_limit+1)/4294967296.0);
    printf("threads      : %d\nout          : %s\nresumed      : %ld blocks already done\n\n", nthreads, op, resumed);

    next_block = blk_from; t_start = now();
    pthread_t *th = malloc(sizeof(pthread_t)*nthreads);
    for (int i=0;i<nthreads;i++) pthread_create(&th[i],NULL,worker,NULL);
    for (int i=0;i<nthreads;i++) pthread_join(th[i],NULL);

    double el = now()-t_start;
    fprintf(stderr,"\n");
    printf("done: %ld blocks, %ld hits, %.1f s (%.2f blocks/s)\n", blocks_done, hits_total, el, blocks_done/el);
    fclose(fout); fclose(fdone);
    return 0;
}
