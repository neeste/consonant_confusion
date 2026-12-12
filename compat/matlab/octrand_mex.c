/*
 * octrand_mex.c  GNU Octave's "state" random number generators for MATLAB.
 *
 * The model runs behind the manuscript were made with GNU Octave, seeded with rand('state', s) and
 * randn('state', s). MATLAB's rand('state', s) is a different generator, so this MEX file reproduces
 * Octave's: a Mersenne Twister (MT19937) per distribution, seeded by init_by_array with the seed as a
 * one-element key, uniform deviates by randu53 and normal deviates by the 256-level ziggurat of
 * Marsaglia and Tsang with a 54-bit integer (53-bit mantissa plus sign), as in Octave's
 * liboctave/numeric/randmtzig.cc and oct-rand.cc. Octave keeps one generator state per distribution;
 * so does this file.
 *
 *   octrand_mex('state', d, s)   d = 0 uniform, 1 normal; s a nonnegative integer seed
 *   x = octrand_mex('rand', m, n)   m x n uniform deviates on (0, 1), column-major order
 *   x = octrand_mex('randn', m, n)  m x n standard normal deviates
 *
 * Build: mex -O octrand_mex.c   (cc_setup.m does this on first use)
 *
 * License: this file follows GNU Octave's randmtzig.cc closely, so it is distributed under the GNU General
 * Public License, version 3 or (at your option) any later version, as Octave is (https://www.gnu.org/licenses/),
 * and not under the MIT license of the rest of the repository. randmtzig.cc also carries this notice:
 *   Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
 *   Copyright (C) 2004, David Bateman. All rights reserved.
 *   Redistribution and use in source and binary forms, with or without modification, are permitted
 *   provided that the following conditions are met: 1. Redistributions of source code must retain the
 *   above copyright notice, this list of conditions and the following disclaimer. 2. Redistributions in
 *   binary form must reproduce the above copyright notice, this list of conditions and the following
 *   disclaimer in the documentation and/or other materials provided with the distribution. 3. The names
 *   of its contributors may not be used to endorse or promote products derived from this software
 *   without specific prior written permission.
 *   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR
 *   IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
 *   FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR
 *   CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 *   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
 *   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER
 *   IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
 *   OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
#include "mex.h"
#include <math.h>
#include <stdint.h>
#include <string.h>

#define MT_N 624
#define MT_M 397
#define MATRIX_A 0x9908b0dfUL
#define UMASK 0x80000000UL
#define LMASK 0x7fffffffUL
#define MIXBITS(u, v) (((u) & UMASK) | ((v) & LMASK))
#define TWIST(u, v) ((MIXBITS(u, v) >> 1) ^ ((v) & 1UL ? MATRIX_A : 0UL))

typedef struct { uint32_t state[MT_N]; int left; uint32_t *next; int init; } mt_t;
static mt_t G[2];   /* 0 uniform, 1 normal */

static void init_genrand(mt_t *g, uint32_t s)
{
    int j; g->state[0] = s;
    for (j = 1; j < MT_N; j++) g->state[j] = (1812433253UL * (g->state[j-1] ^ (g->state[j-1] >> 30)) + j);
    g->left = 1; g->init = 1;
}

static void init_by_array(mt_t *g, const uint32_t *key, int klen)
{
    int i = 1, j = 0, k;
    init_genrand(g, 19650218UL);
    for (k = (MT_N > klen ? MT_N : klen); k; k--) {
        g->state[i] = (g->state[i] ^ ((g->state[i-1] ^ (g->state[i-1] >> 30)) * 1664525UL)) + key[j] + j;
        i++; j++; if (i >= MT_N) { g->state[0] = g->state[MT_N-1]; i = 1; } if (j >= klen) j = 0;
    }
    for (k = MT_N - 1; k; k--) {
        g->state[i] = (g->state[i] ^ ((g->state[i-1] ^ (g->state[i-1] >> 30)) * 1566083941UL)) - i;
        i++; if (i >= MT_N) { g->state[0] = g->state[MT_N-1]; i = 1; }
    }
    g->state[0] = 0x80000000UL; g->left = 1; g->init = 1;
}

static void next_state(mt_t *g)
{
    uint32_t *p = g->state; int j;
    if (!g->init) init_genrand(g, 5489UL);   /* Octave seeds from entropy here; never reached after 'state' */
    g->left = MT_N; g->next = g->state;
    for (j = MT_N - MT_M + 1; --j; p++) *p = p[MT_M] ^ TWIST(p[0], p[1]);
    for (j = MT_M; --j; p++) *p = p[MT_M - MT_N] ^ TWIST(p[0], p[1]);
    *p = p[MT_M - MT_N] ^ TWIST(p[0], g->state[0]);
}

static uint32_t randi32(mt_t *g)
{
    uint32_t y;
    if (--g->left == 0) next_state(g);
    y = *g->next++;
    y ^= (y >> 11); y ^= (y << 7) & 0x9d2c5680UL; y ^= (y << 15) & 0xefc60000UL;
    return y ^ (y >> 18);
}

static uint64_t randi54(mt_t *g)
{
    const uint32_t lo = randi32(g); const uint32_t hi = randi32(g) & 0x3FFFFF;
    return ((uint64_t) hi << 32) | lo;
}

static double randu53(mt_t *g)
{
    int32_t a, b;
    do { a = randi32(g) >> 5; b = randi32(g) >> 6; } while (a == 0 && b == 0);
    return (a * 67108864.0 + b) * (1.0 / 9007199254740992.0);
}

#define ZIGGURAT_NOR_R 3.6541528853610088
#define ZIGGURAT_NOR_INV_R 0.27366123732975828
#define NOR_SECTION_AREA 0.00492867323399
#define NMANTISSA 9007199254740992.0
static uint64_t ki[256]; static double wi[256], fi[256]; static int tables = 0;

static void create_tables(void)
{
    int i; double x, x1 = ZIGGURAT_NOR_R;
    wi[255] = x1 / NMANTISSA; fi[255] = exp(-0.5 * x1 * x1);
    ki[0] = (uint64_t) (x1 * fi[255] / NOR_SECTION_AREA * NMANTISSA);
    wi[0] = NOR_SECTION_AREA / fi[255] / NMANTISSA; fi[0] = 1.;
    for (i = 254; i > 0; i--) {
        x = sqrt(-2. * log(NOR_SECTION_AREA / x1 + fi[i+1]));
        ki[i+1] = (uint64_t) (x / x1 * NMANTISSA); wi[i] = x / NMANTISSA; fi[i] = exp(-0.5 * x * x); x1 = x;
    }
    ki[1] = 0; tables = 1;
}

static double rand_normal(mt_t *g)
{
    if (!tables) create_tables();
    while (1) {
        const uint64_t r = randi54(g);
        const int64_t rabs = r >> 1;
        const int idx = (int) (rabs & 0xFF);
        const double x = ((r & 1) ? -rabs : rabs) * wi[idx];
        if (rabs < (int64_t) ki[idx]) return x;
        else if (idx == 0) {
            double xx, yy;
            do { xx = -ZIGGURAT_NOR_INV_R * log(randu53(g)); yy = -log(randu53(g)); } while (yy + yy <= xx * xx);
            return ((rabs & 0x100) ? -ZIGGURAT_NOR_R - xx : ZIGGURAT_NOR_R + xx);
        }
        else if ((fi[idx-1] - fi[idx]) * randu53(g) + fi[idx] < exp(-0.5 * x * x)) return x;
    }
}

static uint32_t seed_to_uint32(double d)
{   /* Octave converts the double seed to uint32 with rounding and saturation */
    if (!(d == d) || isinf(d)) return 0;
    d = floor(d + 0.5); if (d < 0) d = 0; if (d > 4294967295.0) d = 4294967295.0;
    return (uint32_t) d;
}

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    char cmd[16]; mwSize m, n, i; double *p;
    if (nrhs < 1 || mxGetString(prhs[0], cmd, sizeof(cmd))) mexErrMsgTxt("octrand_mex: first argument must be a command");
    if (!strcmp(cmd, "state")) {
        int d; size_t k, len; uint32_t key[MT_N + 1]; const double *s;
        if (nrhs != 3) mexErrMsgTxt("octrand_mex('state', d, s)");
        d = (int) mxGetScalar(prhs[1]); if (d < 0 || d > 1) mexErrMsgTxt("octrand_mex: d must be 0 or 1");
        len = mxGetNumberOfElements(prhs[2]); if (len < 1 || len > MT_N + 1) mexErrMsgTxt("octrand_mex: bad seed length");
        s = mxGetPr(prhs[2]); for (k = 0; k < len; k++) key[k] = seed_to_uint32(s[k]);
        if (len == MT_N + 1 && key[MT_N] <= MT_N && key[MT_N] > 0) {   /* a full saved state */
            memcpy(G[d].state, key, MT_N * sizeof(uint32_t)); G[d].left = key[MT_N];
            G[d].next = G[d].state + (MT_N - G[d].left + 1); G[d].init = 1;
        } else init_by_array(&G[d], key, (int) len);
        return;
    }
    if (nrhs != 3) mexErrMsgTxt("octrand_mex(cmd, m, n)");
    m = (mwSize) mxGetScalar(prhs[1]); n = (mwSize) mxGetScalar(prhs[2]);
    plhs[0] = mxCreateDoubleMatrix(m, n, mxREAL); p = mxGetPr(plhs[0]);
    if (!strcmp(cmd, "rand")) { for (i = 0; i < m * n; i++) p[i] = randu53(&G[0]); }
    else if (!strcmp(cmd, "randn")) { for (i = 0; i < m * n; i++) p[i] = rand_normal(&G[1]); }
    else mexErrMsgTxt("octrand_mex: unknown command");
}
