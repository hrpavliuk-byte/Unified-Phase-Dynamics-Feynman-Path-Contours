#!/usr/bin/env python3
"""
GPU OpenCL (FP64) 4D SU(3) Yang-Mills Horizon-Skin & Continuum-Limit Engine
Designed for NVIDIA GeForce GTX 1050 Ti (4 GB VRAM, cl_khr_fp64 = True).

Features:
  - Full double-precision (FP64) 4D SU(3) Wilson gauge action on L^4 (L even: 8, 12, 16, 20, 24)
  - Zero-race checkerboard parallel Cabibbo-Marinari heatbath + microcanonical overrelaxation
  - Exact counter-based Philox-4x32-10 GPU PRNG (zero inter-thread correlation)
  - Exact APE cooling on GPU with matched physical cooling radius across lattice spacings
  - Exact clover topological charge density q(x, t) and slice profiles:
      P_s(t)      : uncooled spatial plaquette
      q^2(t)      : local topological activity density <q(x,t)^2>
      chi_loc(t)  : correlated local topological susceptibility <q_slice(t) * Q> / L^3
  - 5 boundary modes:
      BC0  (0): Periodic T^4 (exact calibration reference)
      BC1  (1): Open Causal Cut between t = L-1 and t = 0
      BC2  (2): 1-Slice Tolman Hot Skin at t = 0 (beta_skin = 6.20, matches 12^4 CPU run)
      BC2P (4): Continuum-Matched Physical Tolman Hot Skin (delta_ell = 0.203 fm fixed in fm!)
      BC3  (3): Frozen Holonomy / Meissner Screen (U_{t=0, mu<3} == I, zero external width!)
  - Live [ X.X% ] progress, incremental JSON + NPZ checkpoints after every run.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import numpy as np
import pyopencl as cl

OPENCL_SRC = r"""
#pragma OPENCL EXTENSION cl_khr_fp64 : enable

#define PI 3.14159265358979323846264338327950288

typedef struct {
    double r[9];
    double i[9];
} su3;

inline su3 su3_zero(void) {
    su3 A;
    for (int k = 0; k < 9; ++k) { A.r[k] = 0.0; A.i[k] = 0.0; }
    return A;
}

inline su3 su3_load(__global const double *buf, int link_id) {
    su3 A;
    __global const double *p = buf + ((long)link_id) * 18L;
    for (int k = 0; k < 9; ++k) {
        A.r[k] = p[2*k];
        A.i[k] = p[2*k + 1];
    }
    return A;
}

inline void su3_store(__global double *buf, int link_id, su3 A) {
    __global double *p = buf + ((long)link_id) * 18L;
    for (int k = 0; k < 9; ++k) {
        p[2*k]     = A.r[k];
        p[2*k + 1] = A.i[k];
    }
}

inline su3 su3_mul(su3 A, su3 B) {
    su3 C;
    for (int row = 0; row < 3; ++row) {
        int r3 = 3 * row;
        for (int col = 0; col < 3; ++col) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 3; ++k) {
                double ar = A.r[r3 + k], ai = A.i[r3 + k];
                double br = B.r[3*k + col], bi = B.i[3*k + col];
                re += ar * br - ai * bi;
                im += ar * bi + ai * br;
            }
            C.r[r3 + col] = re;
            C.i[r3 + col] = im;
        }
    }
    return C;
}

inline su3 su3_mul_dag(su3 A, su3 B) {
    su3 C;
    for (int row = 0; row < 3; ++row) {
        int r3 = 3 * row;
        for (int col = 0; col < 3; ++col) {
            int c3 = 3 * col;
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 3; ++k) {
                double ar = A.r[r3 + k], ai = A.i[r3 + k];
                double br = B.r[c3 + k], bi = -B.i[c3 + k];
                re += ar * br - ai * bi;
                im += ar * bi + ai * br;
            }
            C.r[r3 + col] = re;
            C.i[r3 + col] = im;
        }
    }
    return C;
}

inline su3 su3_dag_mul(su3 A, su3 B) {
    su3 C;
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 3; ++k) {
                double ar = A.r[3*k + row], ai = -A.i[3*k + row];
                double br = B.r[3*k + col], bi = B.i[3*k + col];
                re += ar * br - ai * bi;
                im += ar * bi + ai * br;
            }
            C.r[3*row + col] = re;
            C.i[3*row + col] = im;
        }
    }
    return C;
}

inline su3 su3_dag_mul_dag(su3 A, su3 B) {
    su3 C;
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            int c3 = 3 * col;
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 3; ++k) {
                double ar = A.r[3*k + row], ai = -A.i[3*k + row];
                double br = B.r[c3 + k], bi = -B.i[c3 + k];
                re += ar * br - ai * bi;
                im += ar * bi + ai * br;
            }
            C.r[3*row + col] = re;
            C.i[3*row + col] = im;
        }
    }
    return C;
}

inline su3 su3_reunit(su3 U) {
    double n0 = sqrt(U.r[0]*U.r[0] + U.i[0]*U.i[0] +
                     U.r[1]*U.r[1] + U.i[1]*U.i[1] +
                     U.r[2]*U.r[2] + U.i[2]*U.i[2]);
    double inv0 = 1.0 / n0;
    for (int k = 0; k < 3; ++k) { U.r[k] *= inv0; U.i[k] *= inv0; }

    double dr = 0.0, di = 0.0;
    for (int k = 0; k < 3; ++k) {
        dr += U.r[k]*U.r[3+k] + U.i[k]*U.i[3+k];
        di += U.r[k]*U.i[3+k] - U.i[k]*U.r[3+k];
    }
    for (int k = 0; k < 3; ++k) {
        U.r[3+k] -= (dr * U.r[k] - di * U.i[k]);
        U.i[3+k] -= (dr * U.i[k] + di * U.r[k]);
    }
    double n1 = sqrt(U.r[3]*U.r[3] + U.i[3]*U.i[3] +
                     U.r[4]*U.r[4] + U.i[4]*U.i[4] +
                     U.r[5]*U.r[5] + U.i[5]*U.i[5]);
    double inv1 = 1.0 / n1;
    for (int k = 0; k < 3; ++k) { U.r[3+k] *= inv1; U.i[3+k] *= inv1; }

    // Row 2 = conj(Row 0 x Row 1)
    double c0r = (U.r[1]*U.r[5] - U.i[1]*U.i[5]) - (U.r[2]*U.r[4] - U.i[2]*U.i[4]);
    double c0i = (U.r[1]*U.i[5] + U.i[1]*U.r[5]) - (U.r[2]*U.i[4] + U.i[2]*U.r[4]);
    double c1r = (U.r[2]*U.r[3] - U.i[2]*U.i[3]) - (U.r[0]*U.r[5] - U.i[0]*U.i[5]);
    double c1i = (U.r[2]*U.i[3] + U.i[2]*U.r[3]) - (U.r[0]*U.i[5] + U.i[0]*U.r[5]);
    double c2r = (U.r[0]*U.r[4] - U.i[0]*U.i[4]) - (U.r[1]*U.r[3] - U.i[1]*U.i[3]);
    double c2i = (U.r[0]*U.i[4] + U.i[0]*U.r[4]) - (U.r[1]*U.i[3] + U.i[1]*U.r[3]);
    U.r[6] = c0r; U.i[6] = -c0i;
    U.r[7] = c1r; U.i[7] = -c1i;
    U.r[8] = c2r; U.i[8] = -c2i;
    return U;
}

// =============================================================================
// Exact Philox-4x32-10 counter-based GPU PRNG
// =============================================================================
typedef struct {
    uint c0, c1, c2, c3;
    uint k0, k1;
    uint out[4];
    int idx;
} philox_state;

inline void philox_gen(philox_state *st) {
    uint c0 = st->c0, c1 = st->c1, c2 = st->c2, c3 = st->c3;
    uint k0 = st->k0, k1 = st->k1;
    for (int round = 0; round < 10; ++round) {
        uint hi0 = mul_hi(0xD2511F53u, c0);
        uint lo0 = 0xD2511F53u * c0;
        uint hi1 = mul_hi(0xCD9E8D57u, c2);
        uint lo1 = 0xCD9E8D57u * c2;
        uint nc0 = hi1 ^ c1 ^ k0;
        uint nc1 = lo1;
        uint nc2 = hi0 ^ c3 ^ k1;
        uint nc3 = lo0;
        c0 = nc0; c1 = nc1; c2 = nc2; c3 = nc3;
        k0 += 0x9E3779B9u;
        k1 += 0xBB67AE85u;
    }
    st->out[0] = c0; st->out[1] = c1; st->out[2] = c2; st->out[3] = c3;
    st->idx = 0;
    st->c0 += 1u;
    if (st->c0 == 0u) st->c1 += 1u;
}

inline double rng_uniform(philox_state *st) {
    if (st->idx >= 4) philox_gen(st);
    uint u = st->out[st->idx++];
    // Map uint32 strictly to (0, 1) open interval
    return ((double)u + 0.5) * (1.0 / 4294967296.0);
}

inline int site_idx(int x, int y, int z, int t, int L) {
    return ((x * L + y) * L + z) * L + t;
}

inline int shift_site(int x, int y, int z, int t, int mu, int dir, int L) {
    if (mu == 0) x = (x + dir + L) % L;
    else if (mu == 1) y = (y + dir + L) % L;
    else if (mu == 2) z = (z + dir + L) % L;
    else t = (t + dir + L) % L;
    return site_idx(x, y, z, t, L);
}

inline double get_plaq_weight(int t_site, int mu, int nu,
                              __global const double *beta_s,
                              __global const double *beta_t) {
    if (mu == 3 || nu == 3) return beta_t[t_site];
    return beta_s[t_site];
}

inline su3 compute_weighted_staple(
    __global const double *U, int x, int y, int z, int t, int mu, int L,
    __global const double *beta_s, __global const double *beta_t)
{
    su3 W = su3_zero();
    int s0 = site_idx(x, y, z, t, L);
    int spm = shift_site(x, y, z, t, mu, +1, L);

    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;

        double w_pos = get_plaq_weight(t, mu, nu, beta_s, beta_t);
        if (w_pos > 0.0) {
            int spn = shift_site(x, y, z, t, nu, +1, L);
            su3 A = su3_load(U, spm * 4 + nu);
            su3 B = su3_load(U, spn * 4 + mu);
            su3 C = su3_load(U, s0  * 4 + nu);
            su3 T = su3_mul_dag(su3_mul_dag(A, B), C);
            for (int k = 0; k < 9; ++k) {
                W.r[k] += w_pos * T.r[k];
                W.i[k] += w_pos * T.i[k];
            }
        }

        int t_neg = (nu == 3) ? ((t - 1 + L) % L) : t;
        double w_neg = get_plaq_weight(t_neg, mu, nu, beta_s, beta_t);
        if (w_neg > 0.0) {
            int smn = shift_site(x, y, z, t, nu, -1, L);
            int xm = (mu == 0) ? (x + 1) % L : x;
            int ym = (mu == 1) ? (y + 1) % L : y;
            int zm = (mu == 2) ? (z + 1) % L : z;
            int tm = (mu == 3) ? (t + 1) % L : t;
            int spmn = shift_site(xm, ym, zm, tm, nu, -1, L);
            su3 A = su3_load(U, spmn * 4 + nu);
            su3 B = su3_load(U, smn  * 4 + mu);
            su3 C = su3_load(U, smn  * 4 + nu);
            su3 T = su3_mul(su3_dag_mul_dag(A, B), C);
            for (int k = 0; k < 9; ++k) {
                W.r[k] += w_neg * T.r[k];
                W.i[k] += w_neg * T.i[k];
            }
        }
    }
    return W;
}

inline su3 apply_su2_left(su3 Ul, int ii, int jj, double r0, double r1, double r2, double r3) {
    double R00r = r0,  R00i =  r3;
    double R01r = r2,  R01i =  r1;
    double R10r = -r2, R10i =  r1;
    double R11r = r0,  R11i = -r3;
    for (int col = 0; col < 3; ++col) {
        double uir = Ul.r[3*ii + col], uii = Ul.i[3*ii + col];
        double ujr = Ul.r[3*jj + col], uji = Ul.i[3*jj + col];
        Ul.r[3*ii + col] = (R00r*uir - R00i*uii) + (R01r*ujr - R01i*uji);
        Ul.i[3*ii + col] = (R00r*uii + R00i*uir) + (R01r*uji + R01i*ujr);
        Ul.r[3*jj + col] = (R10r*uir - R10i*uii) + (R11r*ujr - R11i*uji);
        Ul.i[3*jj + col] = (R10r*uii + R10i*uir) + (R11r*uji + R11i*ujr);
    }
    return Ul;
}

inline void kp_su2(double alpha, philox_state *rng,
                   double *x0_out, double *x1_out, double *x2_out, double *x3_out)
{
    double x0 = 0.0;
    if (alpha > 0.5) {
        for (int it = 0; it < 2000; ++it) {
            double r1 = rng_uniform(rng);
            double r2 = rng_uniform(rng);
            double r3 = rng_uniform(rng);
            double r4 = rng_uniform(rng);
            double c3 = cos(2.0 * PI * r3);
            double lam2 = -(log(r1) + c3 * c3 * log(r2)) / (2.0 * alpha);
            if (lam2 <= 1.0 && (r4 * r4) <= (1.0 - lam2)) {
                x0 = 1.0 - 2.0 * lam2;
                break;
            }
        }
    } else if (alpha > 1e-10) {
        double em = exp(-alpha), ep = exp(alpha);
        for (int it = 0; it < 2000; ++it) {
            x0 = log(em + (ep - em) * rng_uniform(rng)) / alpha;
            double s = 1.0 - x0 * x0;
            if (s > 0.0 && rng_uniform(rng) < sqrt(s)) break;
        }
    } else {
        for (int it = 0; it < 2000; ++it) {
            x0 = 2.0 * rng_uniform(rng) - 1.0;
            double s = 1.0 - x0 * x0;
            if (s > 0.0 && rng_uniform(rng) < sqrt(s)) break;
        }
    }
    double rmag = sqrt(fmax(0.0, 1.0 - x0 * x0));
    double cth = 2.0 * rng_uniform(rng) - 1.0;
    double sth = sqrt(fmax(0.0, 1.0 - cth * cth));
    double phi = 2.0 * PI * rng_uniform(rng);
    *x0_out = x0;
    *x1_out = rmag * sth * cos(phi);
    *x2_out = rmag * sth * sin(phi);
    *x3_out = rmag * cth;
}

// Checkerboard Cabibbo-Marinari update kernel:
// mode == 0 -> Heatbath, mode == 1 -> Microcanonical Overrelaxation
__kernel void su3_update_cb(
    __global double *U,
    __global const double *beta_s,
    __global const double *beta_t,
    int L, int mu, int parity, int bc_mode, int update_mode,
    uint seed_hi, uint sweep_counter)
{
    int gid = get_global_id(0);
    int halfV = (L * L * L * L) / 2;
    if (gid >= halfV) return;

    int s2 = gid * 2;
    int t_base = s2 % L;
    int rem = s2 / L;
    int z = rem % L; rem /= L;
    int y = rem % L;
    int x = rem / L;
    int t = t_base + ((x + y + z + parity) & 1);

    // Frozen boundary links
    if (bc_mode == 3 && t == 0 && mu < 3) return;
    if (bc_mode == 1 && t == L - 1 && mu == 3) return;

    int s0 = site_idx(x, y, z, t, L);
    su3 W = compute_weighted_staple(U, x, y, z, t, mu, L, beta_s, beta_t);
    su3 Ul = su3_load(U, s0 * 4 + mu);

    philox_state rng;
    if (update_mode == 0) {
        rng.c0 = 0u;
        rng.c1 = sweep_counter;
        rng.c2 = (uint)mu;
        rng.c3 = (uint)parity;
        rng.k0 = (uint)s0 ^ 0xA5A55A5Au;
        rng.k1 = seed_hi;
        rng.idx = 4;
    }

    const int i_sub[3] = {0, 0, 1};
    const int j_sub[3] = {1, 2, 2};

    for (int sub = 0; sub < 3; ++sub) {
        int ii = i_sub[sub], jj = j_sub[sub];
        su3 M = su3_mul(Ul, W);
        double m00r = M.r[3*ii + ii], m00i = M.i[3*ii + ii];
        double m01r = M.r[3*ii + jj], m01i = M.i[3*ii + jj];
        double m10r = M.r[3*jj + ii], m10i = M.i[3*jj + ii];
        double m11r = M.r[3*jj + jj], m11i = M.i[3*jj + jj];

        double a0 =  0.5 * (m00r + m11r);
        double a1 = -0.5 * (m01i + m10i);
        double a2 =  0.5 * (m10r - m01r);
        double a3 = -0.5 * (m00i - m11i);
        double k = sqrt(a0*a0 + a1*a1 + a2*a2 + a3*a3);
        if (k < 1e-14) continue;
        double invk = 1.0 / k;
        double b0 = a0 * invk, b1 = a1 * invk, b2 = a2 * invk, b3 = a3 * invk;

        double r0, r1, r2, r3;
        if (update_mode == 0) {
            double x0, x1, x2, x3;
            kp_su2((2.0 / 3.0) * k, &rng, &x0, &x1, &x2, &x3);
            r0 = x0*b0 - x1*b1 - x2*b2 - x3*b3;
            r1 = x0*b1 + x1*b0 - (x2*b3 - x3*b2);
            r2 = x0*b2 + x2*b0 - (x3*b1 - x1*b3);
            r3 = x0*b3 + x3*b0 - (x1*b2 - x2*b1);
        } else {
            // Exact microcanonical SU(2) overrelaxation: r = 2*(I.b)*b - I
            r0 = 2.0 * b0 * b0 - 1.0;
            r1 = 2.0 * b0 * b1;
            r2 = 2.0 * b0 * b2;
            r3 = 2.0 * b0 * b3;
        }
        Ul = apply_su2_left(Ul, ii, jj, r0, r1, r2, r3);
    }

    Ul = su3_reunit(Ul);
    su3_store(U, s0 * 4 + mu, Ul);
}

// =============================================================================
// APE Cooling step kernel (all 4*V links in parallel, ping-pong Uc -> Un)
// =============================================================================
__kernel void ape_cool_step(
    __global const double *Uc,
    __global double *Un,
    __global const double *unit_s,
    __global const double *unit_t,
    int L, int bc_mode, double alpha_ape)
{
    int gid = get_global_id(0);
    int V = L * L * L * L;
    if (gid >= V * 4) return;

    int s0 = gid / 4;
    int mu = gid % 4;
    int t = s0 % L;
    int rem = s0 / L;
    int z = rem % L; rem /= L;
    int y = rem % L;
    int x = rem / L;

    su3 Ulink = su3_load(Uc, gid);
    if ((bc_mode == 3 && t == 0 && mu < 3) || (bc_mode == 1 && t == L - 1 && mu == 3)) {
        su3_store(Un, gid, Ulink);
        return;
    }

    su3 W = compute_weighted_staple(Uc, x, y, z, t, mu, L, unit_s, unit_t);
    double c1 = 1.0 - alpha_ape;
    double c2 = alpha_ape / 6.0;
    su3 Unew;
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            // W^dag at (row, col) is conj(W[col, row])
            Unew.r[3*row + col] = c1 * Ulink.r[3*row + col] + c2 * W.r[3*col + row];
            Unew.i[3*row + col] = c1 * Ulink.i[3*row + col] - c2 * W.i[3*col + row];
        }
    }
    Unew = su3_reunit(Unew);
    su3_store(Un, gid, Unew);
}

// =============================================================================
// Measure uncooled spatial & total plaquette per site
// =============================================================================
__kernel void measure_plaquettes(
    __global const double *U,
    __global double *ps_site,
    __global double *pt_site,
    int L)
{
    int s0 = get_global_id(0);
    int V = L * L * L * L;
    if (s0 >= V) return;

    int t = s0 % L;
    int rem = s0 / L;
    int z = rem % L; rem /= L;
    int y = rem % L;
    int x = rem / L;

    double ps = 0.0;
    double pt = 0.0;
    for (int mu = 0; mu < 4; ++mu) {
        int spm = shift_site(x, y, z, t, mu, +1, L);
        for (int nu = mu + 1; nu < 4; ++nu) {
            int spn = shift_site(x, y, z, t, nu, +1, L);
            su3 A = su3_load(U, s0  * 4 + mu);
            su3 B = su3_load(U, spm * 4 + nu);
            su3 C = su3_load(U, spn * 4 + mu);
            su3 D = su3_load(U, s0  * 4 + nu);
            su3 P = su3_mul_dag(su3_mul_dag(su3_mul(A, B), C), D);
            double tr3 = (P.r[0] + P.r[4] + P.r[8]) / 3.0;
            if (mu < 3 && nu < 3) ps += tr3;
            else pt += tr3;
        }
    }
    ps_site[s0] = ps / 3.0;
    pt_site[s0] = pt / 3.0;
}

// =============================================================================
// Exact Clover Field-Strength F_{mu,nu}(x) and Topological Charge Density q(x)
// =============================================================================
inline su3 clover_F(__global const double *U, int x, int y, int z, int t, int mu, int nu, int L) {
    int s0   = site_idx(x, y, z, t, L);
    int spm  = shift_site(x, y, z, t, mu, +1, L);
    int smm  = shift_site(x, y, z, t, mu, -1, L);
    int spn  = shift_site(x, y, z, t, nu, +1, L);
    int smn  = shift_site(x, y, z, t, nu, -1, L);

    int xm = (mu == 0) ? (x - 1 + L) % L : x;
    int ym = (mu == 1) ? (y - 1 + L) % L : y;
    int zm = (mu == 2) ? (z - 1 + L) % L : z;
    int tm = (mu == 3) ? (t - 1 + L) % L : t;
    int smp  = shift_site(xm, ym, zm, tm, nu, +1, L);
    int smmm = shift_site(xm, ym, zm, tm, nu, -1, L);

    int xp = (mu == 0) ? (x + 1) % L : x;
    int yp = (mu == 1) ? (y + 1) % L : y;
    int zp = (mu == 2) ? (z + 1) % L : z;
    int tp = (mu == 3) ? (t + 1) % L : t;
    int spmn = shift_site(xp, yp, zp, tp, nu, -1, L);

    // Leaf 1: U_mu(x) U_nu(x+mu) U_mu^dag(x+nu) U_nu^dag(x)
    su3 C = su3_mul_dag(su3_mul_dag(su3_mul(
                su3_load(U, s0*4 + mu),
                su3_load(U, spm*4 + nu)),
                su3_load(U, spn*4 + mu)),
                su3_load(U, s0*4 + nu));

    // Leaf 2: U_nu(x) U_mu^dag(x-mu+nu) U_nu^dag(x-mu) U_mu(x-mu)
    su3 P2 = su3_mul(su3_mul_dag(su3_mul_dag(
                su3_load(U, s0*4 + nu),
                su3_load(U, smp*4 + mu)),
                su3_load(U, smm*4 + nu)),
                su3_load(U, smm*4 + mu));

    // Leaf 3: U_mu^dag(x-mu) U_nu^dag(x-mu-nu) U_mu(x-mu-nu) U_nu(x-nu)
    su3 P3 = su3_mul(su3_mul(su3_dag_mul_dag(
                su3_load(U, smm*4 + mu),
                su3_load(U, smmm*4 + nu)),
                su3_load(U, smmm*4 + mu)),
                su3_load(U, smn*4 + nu));

    // Leaf 4: U_nu^dag(x-nu) U_mu(x-nu) U_nu(x+mu-nu) U_mu^dag(x)
    su3 P4 = su3_mul_dag(su3_mul(su3_dag_mul(
                su3_load(U, smn*4 + nu),
                su3_load(U, smn*4 + mu)),
                su3_load(U, spmn*4 + nu)),
                su3_load(U, s0*4 + mu));

    for (int k = 0; k < 9; ++k) {
        C.r[k] += P2.r[k] + P3.r[k] + P4.r[k];
        C.i[k] += P2.i[k] + P3.i[k] + P4.i[k];
    }

    // Traceless anti-Hermitian part: F = (C - C^dag) / 8 - tr/3
    su3 F;
    for (int row = 0; row < 3; ++row) {
        for (int col = 0; col < 3; ++col) {
            F.r[3*row + col] = 0.125 * (C.r[3*row + col] - C.r[3*col + row]);
            F.i[3*row + col] = 0.125 * (C.i[3*row + col] + C.i[3*col + row]);
        }
    }
    double tr_r = (F.r[0] + F.r[4] + F.r[8]) / 3.0;
    double tr_i = (F.i[0] + F.i[4] + F.i[8]) / 3.0;
    F.r[0] -= tr_r; F.r[4] -= tr_r; F.r[8] -= tr_r;
    F.i[0] -= tr_i; F.i[4] -= tr_i; F.i[8] -= tr_i;
    return F;
}

inline double su3_real_trace_prod(su3 A, su3 B) {
    double tr = 0.0;
    for (int row = 0; row < 3; ++row) {
        for (int k = 0; k < 3; ++k) {
            tr += A.r[3*row + k] * B.r[3*k + row] - A.i[3*row + k] * B.i[3*k + row];
        }
    }
    return tr;
}

__kernel void measure_q_clover(
    __global const double *Uc,
    __global double *q_site,
    int L, int bc_mode)
{
    int s0 = get_global_id(0);
    int V = L * L * L * L;
    if (s0 >= V) return;

    int t = s0 % L;
    if (bc_mode == 1 && (t == 0 || t == L - 1)) {
        q_site[s0] = 0.0;
        return;
    }
    int rem = s0 / L;
    int z = rem % L; rem /= L;
    int y = rem % L;
    int x = rem / L;

    su3 F01 = clover_F(Uc, x, y, z, t, 0, 1, L);
    su3 F23 = clover_F(Uc, x, y, z, t, 2, 3, L);
    double tr = su3_real_trace_prod(F01, F23);

    su3 F02 = clover_F(Uc, x, y, z, t, 0, 2, L);
    su3 F13 = clover_F(Uc, x, y, z, t, 1, 3, L);
    tr -= su3_real_trace_prod(F02, F13);

    su3 F03 = clover_F(Uc, x, y, z, t, 0, 3, L);
    su3 F12 = clover_F(Uc, x, y, z, t, 1, 2, L);
    tr += su3_real_trace_prod(F03, F12);

    q_site[s0] = (-1.0 / (4.0 * PI * PI)) * tr;
}
"""


def make_gpu_context():
    plats = cl.get_platforms()
    dev = None
    for p in plats:
        for d in p.get_devices():
            if d.type & cl.device_type.GPU:
                dev = d
                break
        if dev is not None:
            break
    if dev is None:
        dev = plats[0].get_devices()[0]
    ctx = cl.Context([dev])
    queue = cl.CommandQueue(ctx)
    prg = cl.Program(ctx, OPENCL_SRC).build(options=["-cl-mad-enable"])
    return ctx, queue, prg, dev


def build_bc_weights(L: int, bc_mode: int, beta: float, beta_skin: float, a_fm: float):
    """
    Returns (beta_s, beta_t, unit_s, unit_t) of length L (float64).
      bc_mode = 0: BC0 Periodic T^4
      bc_mode = 1: BC1 Open Causal Cut between t=L-1 and t=0
      bc_mode = 2: BC2 1-Slice Tolman Hot Skin at t=0 (matches 12^4 CPU run)
      bc_mode = 3: BC3 Frozen Holonomy / Meissner Screen at t=0 (U_{t=0, mu<3} = I)
      bc_mode = 4: BC2P Continuum-Matched Physical Tolman Profile (delta_ell = 0.203 fm fixed!)
    """
    bs = np.full(L, beta, dtype=np.float64)
    bt = np.full(L, beta, dtype=np.float64)
    us = np.ones(L, dtype=np.float64)
    ut = np.ones(L, dtype=np.float64)

    if bc_mode == 1:  # Open Causal
        bt[L - 1] = 0.0
        bs[0] = 0.5 * beta
        bs[L - 1] = 0.5 * beta
        ut[L - 1] = 0.0
        us[0] = 0.5
        us[L - 1] = 0.5
    elif bc_mode == 2:  # 1-slice Tolman Hot Skin
        bs[0] = beta_skin
        bt[0] = beta_skin
        bt[L - 1] = beta_skin
    elif bc_mode == 4:  # Physical Continuum-Matched Tolman Hot Skin (delta_ell = 0.203 fm)
        delta_ell = 0.203  # hbar*c / (2*pi*T_c) at T_c = 155 MeV
        dbeta = beta_skin - beta  # +0.70 physical deconfining shift at horizon core
        for t in range(L):
            d_site = min(t, L - t) * a_fm
            bs[t] = beta + dbeta * math.exp(-d_site / delta_ell)
            d_mid = min(t + 0.5, L - 0.5 - t) * a_fm
            bt[t] = beta + dbeta * math.exp(-d_mid / delta_ell)
    return bs, bt, us, ut


class GPULatticeSU3:
    def __init__(self, ctx, queue, prg, L: int, bc_mode: int, beta: float,
                 beta_skin: float = 6.20, a_fm: float = 0.250, seed: int = 20261209):
        assert L % 2 == 0, "L must be even for checkerboard GPU kernel"
        self.ctx = ctx
        self.queue = queue
        self.prg = prg
        self.L = L
        self.V = L ** 4
        self.bc_mode = bc_mode
        self.beta = beta
        self.beta_skin = beta_skin
        self.a_fm = a_fm
        self.seed = np.uint32(seed)
        self.sweep_counter = 1

        # Pre-create kernel handles (avoid PyOpenCL repeated retrieval overhead)
        self.k_update = cl.Kernel(prg, "su3_update_cb")
        self.k_cool = cl.Kernel(prg, "ape_cool_step")
        self.k_plaq = cl.Kernel(prg, "measure_plaquettes")
        self.k_q = cl.Kernel(prg, "measure_q_clover")

        # Initialize cold start (identity 3x3)
        U_host = np.zeros((self.V, 4, 18), dtype=np.float64)
        U_host[:, :, 0] = 1.0   # (0,0).re
        U_host[:, :, 8] = 1.0   # (1,1).re
        U_host[:, :, 16] = 1.0  # (2,2).re

        mf = cl.mem_flags
        self.U_buf = cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=U_host)
        self.Uc_buf = cl.Buffer(ctx, mf.READ_WRITE, size=U_host.nbytes)
        self.Un_buf = cl.Buffer(ctx, mf.READ_WRITE, size=U_host.nbytes)
        self.ps_buf = cl.Buffer(ctx, mf.WRITE_ONLY, size=self.V * 8)
        self.pt_buf = cl.Buffer(ctx, mf.WRITE_ONLY, size=self.V * 8)
        self.q_buf = cl.Buffer(ctx, mf.WRITE_ONLY, size=self.V * 8)

        bs, bt, us, ut = build_bc_weights(L, bc_mode, beta, beta_skin, a_fm)
        self.bs_buf = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=bs)
        self.bt_buf = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=bt)
        self.us_buf = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=us)
        self.ut_buf = cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=ut)

        self.ps_host = np.empty(self.V, dtype=np.float64)
        self.pt_host = np.empty(self.V, dtype=np.float64)
        self.q_host = np.empty(self.V, dtype=np.float64)

        self.wg = 128
        self.gs_half = ((self.V // 2 + self.wg - 1) // self.wg) * self.wg
        self.gs_v = ((self.V + self.wg - 1) // self.wg) * self.wg
        self.gs_4v = ((4 * self.V + self.wg - 1) // self.wg) * self.wg

    def sweep_hb(self):
        cnt = np.uint32(self.sweep_counter)
        self.sweep_counter += 1
        bc_i = np.int32(self.bc_mode if self.bc_mode != 4 else 2)
        L_i = np.int32(self.L)
        for mu in range(4):
            for par in (0, 1):
                self.k_update(
                    self.queue, (self.gs_half,), (self.wg,),
                    self.U_buf, self.bs_buf, self.bt_buf,
                    L_i, np.int32(mu), np.int32(par), bc_i, np.int32(0),
                    self.seed, cnt
                )

    def sweep_or(self):
        bc_i = np.int32(self.bc_mode if self.bc_mode != 4 else 2)
        L_i = np.int32(self.L)
        for mu in range(4):
            for par in (0, 1):
                self.k_update(
                    self.queue, (self.gs_half,), (self.wg,),
                    self.U_buf, self.bs_buf, self.bt_buf,
                    L_i, np.int32(mu), np.int32(par), bc_i, np.int32(1),
                    self.seed, np.uint32(0)
                )

    def mc_step(self, n_or: int = 3):
        self.sweep_hb()
        for _ in range(n_or):
            self.sweep_or()

    def measure(self, n_cool_list=(10,), alpha_ape: float = 0.45):
        """
        Measures uncooled spatial/temporal plaquettes AND cooled clover q-profiles
        at one or more cooling steps n_cool_list (sorted ascending).
        """
        L = self.L
        L3 = float(L * L * L)
        L_i = np.int32(L)
        bc_i = np.int32(self.bc_mode if self.bc_mode != 4 else 2)

        # Uncooled plaquettes
        self.k_plaq(self.queue, (self.gs_v,), (self.wg,), self.U_buf, self.ps_buf, self.pt_buf, L_i)
        cl.enqueue_copy(self.queue, self.ps_host, self.ps_buf)
        cl.enqueue_copy(self.queue, self.pt_host, self.pt_buf)

        # Copy U -> Uc for incremental cooling
        cl.enqueue_copy(self.queue, self.Uc_buf, self.U_buf)
        cur_in, cur_out = self.Uc_buf, self.Un_buf
        done_cool = 0
        q_results = {}

        for target_cool in sorted(n_cool_list):
            steps = target_cool - done_cool
            for _ in range(steps):
                self.k_cool(
                    self.queue, (self.gs_4v,), (self.wg,),
                    cur_in, cur_out, self.us_buf, self.ut_buf,
                    L_i, bc_i, np.float64(alpha_ape)
                )
                cur_in, cur_out = cur_out, cur_in
            done_cool = target_cool
            self.k_q(self.queue, (self.gs_v,), (self.wg,), cur_in, self.q_buf, L_i, bc_i)
            cl.enqueue_copy(self.queue, self.q_host, self.q_buf)
            self.queue.finish()

            q_mat = self.q_host.reshape((L * L * L, L))
            q_slice = np.sum(q_mat, axis=0)
            q2_slice = np.mean(q_mat * q_mat, axis=0)
            q_results[target_cool] = (q_slice.copy(), q2_slice.copy())

        self.queue.finish()
        ps_mat = self.ps_host.reshape((L * L * L, L))
        pt_mat = self.pt_host.reshape((L * L * L, L))
        ps_slice = np.mean(ps_mat, axis=0)
        pt_slice = np.mean(pt_mat, axis=0)
        return ps_slice, pt_slice, q_results


def jackknife(arr: np.ndarray, nb: int = 20):
    n = len(arr)
    bs = max(1, n // nb)
    m = n // bs
    b = np.array([np.mean(arr[i * bs:(i + 1) * bs]) for i in range(m)])
    return float(np.mean(b)), (float(np.std(b, ddof=1) / math.sqrt(m)) if m > 1 else 0.0)


def autocorr_time(arr: np.ndarray) -> float:
    x = arr - np.mean(arr)
    var = float(np.dot(x, x))
    if var <= 1e-30:
        return 0.5
    n = len(x)
    tau = 0.5
    for lag in range(1, min(n // 4, 80)):
        rho = float(np.dot(x[:-lag], x[lag:])) / var
        if rho <= 0.0:
            break
        tau += rho
    return tau


def summarize_profile(name: str, L: int, bc_mode: int, a_fm: float,
                      P_t_mat: np.ndarray, q_t_mat: np.ndarray, q2_t_mat: np.ndarray,
                      n_cool: int, integ_max_fm: float = 0.90):
    N_MEAS = P_t_mat.shape[0]
    a_inv = 197.327 / a_fm
    Q_tot = np.sum(q_t_mat, axis=1)
    chi_t_mat = (q_t_mat * Q_tot[:, None]) / (L ** 3)

    if bc_mode == 1:
        d_max = L // 2 - 1
        bulk_d = [d for d in range(d_max + 1) if (d + 0.5) * a_fm >= 1.10]
        if not bulk_d:
            bulk_d = [d_max - 1, d_max]
        bulk_slices = sorted(set([d for d in bulk_d] + [L - 1 - d for d in bulk_d]))
        def slices_at_d(d): return [d, L - 1 - d]
    else:
        d_max = L // 2
        bulk_d = [d for d in range(d_max + 1) if d * a_fm >= 1.10]
        if not bulk_d:
            bulk_d = [d_max - 1, d_max]
        bulk_slices = sorted(set([s for d in bulk_d for s in ([0] if d == 0 else ([L // 2] if d == L // 2 else [d, L - d]))]))
        def slices_at_d(d): return [0] if d == 0 else ([L // 2] if d == L // 2 else [d, L - d])

    q2_bulk_cfg = np.mean(q2_t_mat[:, bulk_slices], axis=1)
    chi_bulk_cfg = np.mean(chi_t_mat[:, bulk_slices], axis=1)
    chi_bulk_mean = float(np.mean(chi_bulk_cfg))
    chi_bulk_mev4, chi_bulk_err_mev4 = jackknife(chi_bulk_cfg * (a_inv ** 4), 20)
    tau_Q = autocorr_time(Q_tot)
    tau_Q2 = autocorr_time(Q_tot * Q_tot)

    print(f"\n  >>> GPU HORIZON SKIN PROFILE -- {name} (L={L}, {L*a_fm:.2f} fm, a={a_fm:.3f} fm, n_cool={n_cool}, N={N_MEAS}) <<<", flush=True)
    print(f"      <Q> = {np.mean(Q_tot):+.3f}, <Q^2> = {np.mean(Q_tot**2):.2f}, tau_int(Q) = {tau_Q:.2f}, tau_int(Q^2) = {tau_Q2:.2f}", flush=True)
    print(f"      Bulk chi_top = ({chi_bulk_mev4:.3e} +/- {chi_bulk_err_mev4:.3e}) MeV^4  => chi^(1/4) = {max(chi_bulk_mev4,0)**0.25:.1f} MeV", flush=True)
    print(f"  {'d':>3s} | {'z (fm)':>6s} | {'<P_s(z)>':>15s} | {'<q^2(z)>/bulk (CORR)':>22s} | {'chi_loc(z) [MeV^4]':>24s} | {'Dep(q^2)':>16s} | {'Dep(chi)':>16s}", flush=True)
    print("  " + "-" * 116, flush=True)

    xi_q2_cfg = np.zeros(N_MEAS)
    xi_chi_cfg = np.zeros(N_MEAS)
    rows = []

    for d in range(d_max + 1):
        sl = slices_at_d(d)
        Ps_cfg = np.mean(P_t_mat[:, sl], axis=1)
        q2_cfg = np.mean(q2_t_mat[:, sl], axis=1)
        chi_cfg = np.mean(chi_t_mat[:, sl], axis=1)

        mp, ep = jackknife(Ps_cfg, 20)
        rat_cfg = q2_cfg / np.maximum(q2_bulk_cfg, 1e-30)
        mrat, erat = jackknife(rat_cfg, 20)
        dep_q2_cfg = 1.0 - rat_cfg
        mdq2, edq2 = jackknife(dep_q2_cfg, 20)

        mchi, echi = jackknife(chi_cfg * (a_inv ** 4), 20)
        dep_chi_cfg = (chi_bulk_cfg - chi_cfg) / max(chi_bulk_mean, 1e-30)
        mdchi, edchi = jackknife(dep_chi_cfg, 20)

        z_fm = (d + 0.5) * a_fm if bc_mode == 1 else d * a_fm
        wt_side = 0.5 if (bc_mode != 1 and (d == 0 or d == d_max)) else 1.0
        if z_fm <= integ_max_fm + 1e-9:
            xi_q2_cfg += wt_side * dep_q2_cfg * a_fm
            xi_chi_cfg += wt_side * dep_chi_cfg * a_fm

        sig_q2 = mdq2 / max(edq2, 1e-12)
        sig_chi = mdchi / max(edchi, 1e-12)
        print(f"  {d:3d} | {z_fm:6.3f} | {mp:7.5f}+/-{ep:.5f} | {mrat:8.4f} +/- {erat:.4f}    | "
              f"{mchi:+11.2e}+/-{echi:9.2e} | {100*mdq2:+5.1f}% ({sig_q2:+5.1f}s) | {100*mdchi:+5.1f}% ({sig_chi:+4.1f}s)", flush=True)
        rows.append({
            "d": d, "z_fm": round(z_fm, 4), "P_s": mp, "P_s_err": ep,
            "q2_ratio": mrat, "q2_ratio_err": erat,
            "chi_MeV4": mchi, "chi_MeV4_err": echi,
            "dep_q2": mdq2, "dep_q2_err": edq2, "dep_q2_sig": sig_q2,
            "dep_chi": mdchi, "dep_chi_err": edchi, "dep_chi_sig": sig_chi,
        })

    # Jackknife ratio for xi_chi cleanly with denominator inside jackknife blocks
    nb = 20
    bs = max(1, N_MEAS // nb)
    m = N_MEAS // bs
    xi_chi_blocks = []
    for b_idx in range(m):
        mask = np.ones(N_MEAS, dtype=bool)
        mask[b_idx * bs:(b_idx + 1) * bs] = False
        cb = float(np.mean(chi_bulk_cfg[mask]))
        acc = 0.0
        for d in range(d_max + 1):
            z_fm = (d + 0.5) * a_fm if bc_mode == 1 else d * a_fm
            if z_fm <= integ_max_fm + 1e-9:
                wt_side = 0.5 if (bc_mode != 1 and (d == 0 or d == d_max)) else 1.0
                sl = slices_at_d(d)
                cd = float(np.mean(chi_t_mat[mask][:, sl]))
                acc += wt_side * ((cb - cd) / max(cb, 1e-30)) * a_fm
        xi_chi_blocks.append(acc)
    xi_chi_blocks = np.array(xi_chi_blocks)
    xi_chi_m = float(np.mean(xi_chi_blocks))
    xi_chi_e = float(math.sqrt((m - 1) / m * np.sum((xi_chi_blocks - xi_chi_m) ** 2))) if m > 1 else 0.0

    xi_q2_m, xi_q2_e = jackknife(xi_q2_cfg, 20)
    sig_xi_q2 = xi_q2_m / max(xi_q2_e, 1e-12)
    sig_xi_chi = xi_chi_m / max(xi_chi_e, 1e-12)

    print(f"  => GPU SKIN THICKNESS ({name}, n_cool={n_cool}, z <= {integ_max_fm:.2f} fm):", flush=True)
    print(f"       xi_skin (from <q^2(z)>)   = ({xi_q2_m:.4f} +/- {xi_q2_e:.4f}) fm  [{sig_xi_q2:+.1f} sigma!]", flush=True)
    print(f"       xi_chi  (from chi_loc(z)) = ({xi_chi_m:.4f} +/- {xi_chi_e:.4f}) fm  [{sig_xi_chi:+.1f} sigma!]", flush=True)

    return {
        "name": name, "L": L, "bc_mode": bc_mode, "a_fm": a_fm, "L_fm": round(L * a_fm, 3),
        "n_cool": n_cool, "N_MEAS": N_MEAS,
        "Q_mean": float(np.mean(Q_tot)), "Q2_mean": float(np.mean(Q_tot ** 2)),
        "tau_int_Q": tau_Q, "tau_int_Q2": tau_Q2,
        "chi_bulk_MeV4": chi_bulk_mev4, "chi_bulk_err_MeV4": chi_bulk_err_mev4,
        "chi_bulk_14_MeV": float(max(chi_bulk_mev4, 0.0) ** 0.25),
        "xi_skin_fm": xi_q2_m, "xi_skin_err_fm": xi_q2_e, "xi_skin_sig": sig_xi_q2,
        "xi_chi_fm": xi_chi_m, "xi_chi_err_fm": xi_chi_e, "xi_chi_sig": sig_xi_chi,
        "profile": rows,
    }


def run_calibration(ctx, queue, prg, dev):
    print("=" * 112, flush=True)
    print(f"GPU CALIBRATION & SPEED BENCHMARK ON: {dev.name} ({dev.global_mem_size//1048576} MiB, FP64=True)", flush=True)
    print("=" * 112, flush=True)

    # 1. Exact textbook 4D SU(3) plaquette check on 8^4 (HB only vs HB+3*OR)
    tests = [
        (1.00, 0.0566, 0, "HB_only"),
        (5.50, 0.4967, 0, "HB_only"),
        (5.50, 0.4967, 3, "HB+3OR"),
        (5.70, 0.5490, 3, "HB+3OR"),
        (10.0, 0.7795, 3, "HB+3OR"),
    ]
    for beta, ref, n_or, tag in tests:
        lat = GPULatticeSU3(ctx, queue, prg, L=8, bc_mode=0, beta=beta, seed=12345 + int(beta * 100) + n_or)
        t0 = time.time()
        for _ in range(40):
            lat.mc_step(n_or=n_or)
        vals = []
        for _ in range(30):
            lat.mc_step(n_or=n_or)
            ps, pt, _ = lat.measure(n_cool_list=())
            vals.append(0.5 * (float(np.mean(ps)) + float(np.mean(pt))))
        dt = time.time() - t0
        m, e = jackknife(np.array(vals), 10)
        ok = "PASS" if abs(m - ref) < 0.008 else "CHECK"
        print(f"  [CAL 8^4] beta={beta:5.2f} ({tag:7s}): <P> = {m:.5f} +/- {e:.5f} (ref ~{ref:.4f}) | {dt:.2f}s | {ok}", flush=True)

    # 2. Speed benchmark on 12^4, 16^4, 20^4, 24^4
    print("\n  --- GPU KERNEL TIMING BENCHMARK (1 HB + 3 OR + 10 APE cool + clover q) ---", flush=True)
    for L in (12, 16, 20, 24):
        lat = GPULatticeSU3(ctx, queue, prg, L=L, bc_mode=2, beta=5.50, seed=777 + L)
        lat.mc_step(n_or=3)
        queue.finish()

        t0 = time.time()
        n_rep = 5 if L <= 16 else 3
        for _ in range(n_rep):
            lat.mc_step(n_or=3)
        queue.finish()
        ms_mc = 1000.0 * (time.time() - t0) / n_rep

        t1 = time.time()
        lat.measure(n_cool_list=(10,))
        ms_meas = 1000.0 * (time.time() - t1)

        vram_mb = (3 * (L**4) * 4 * 18 * 8 + 3 * (L**4) * 8) / (1024 * 1024)
        est_500 = (50 * ms_mc + 500 * (2 * ms_mc + ms_meas)) / 60000.0
        print(f"  L={L:2d}^4 ({L**4:6d} sites, {4*L**4:7d} links, {vram_mb:5.1f} MB VRAM): "
              f"1(HB+3OR)={ms_mc:6.1f} ms | meas(10cool)={ms_meas:6.1f} ms | 500-cfg ETA={est_500:5.2f} min", flush=True)

    # 3. Quick 12^4 BC2 cross-check vs CPU (20 meas)
    print("\n  --- QUICK 12^4 BC2 CROSS-CHECK vs CPU RESULT (xi_skin_CPU = 0.381 +/- 0.011 fm) ---", flush=True)
    lat = GPULatticeSU3(ctx, queue, prg, L=12, bc_mode=2, beta=5.50, beta_skin=6.20, a_fm=0.250, seed=9999)
    t0 = time.time()
    for _ in range(30):
        lat.mc_step(n_or=3)
    N = 40
    P_m = np.zeros((N, 12)); q_m = np.zeros((N, 12)); q2_m = np.zeros((N, 12))
    for k in range(N):
        lat.mc_step(n_or=3)
        lat.mc_step(n_or=3)
        ps, _, qr = lat.measure(n_cool_list=(10,))
        P_m[k] = ps; q_m[k], q2_m[k] = qr[10]
    print(f"  12^4 BC2 (30 therm + 40 meas on GPU) finished in {time.time()-t0:.1f}s (vs 432s on CPU!)", flush=True)
    summarize_profile("GPU_CAL_12x4_BC2", 12, 2, 0.250, P_m, q_m, q2_m, n_cool=10)


def run_production(ctx, queue, prg, dev, out_dir: str):
    os.makedirs(out_dir, exist_ok=True)
    summary_path = os.path.join(out_dir, "gpu_su3_horizon_results.json")

    # Complete scientific production campaign:
    # 1. High-stat 16^4 (L=4.00 fm, a=0.250 fm, beta=5.50):
    #    - BC2  (1-slice Tolman Hot Skin, 500 meas)  -> direct high-stat resolution of chi_loc(z) > 5 sigma!
    #    - BC2P (Physical Tolman delta_ell=0.203 fm, 500 meas) -> coarse anchor of continuum limit
    #    - BC3  (Frozen Holonomy / Meissner, 400 meas) -> zero-width boundary coarse anchor
    #    - BC1  (Open Causal Cut, 400 meas) -> open horizon high-stat check
    # 2. Continuum limit 24^4 (L=4.10 fm, a=0.171 fm, beta=5.70 -- SAME physical box size, 1.46x finer a!):
    #    - BC3  (Frozen Holonomy, 200 meas, n_cool=(10, 21)) -> pure QCD continuum invariance of xi_skin & xi_chi!
    #    - BC2P (Physical Tolman delta_ell=0.203 fm, 200 meas, n_cool=(10, 21)) -> physical Tolman continuum invariance!
    # 3. Large-volume 20^4 (L=5.00 fm, a=0.250 fm, beta=5.50):
    #    - BC2  (1-slice Tolman Hot Skin, 250 meas) -> confirm flat bulk plateau out to z = 2.50 fm!
    campaign = [
        {"tag": "L16_b550_BC2_Tolman1s",    "L": 16, "bc": 2, "beta": 5.50, "bskin": 6.20, "a": 0.250, "therm": 50, "n_meas": 1000, "gap": 2, "n_or": 3, "cools": (6, 10),  "seed": 1001},
        {"tag": "L16_b550_BC2P_PhysTolman", "L": 16, "bc": 4, "beta": 5.50, "bskin": 6.20, "a": 0.250, "therm": 50, "n_meas": 1000, "gap": 2, "n_or": 3, "cools": (6, 10),  "seed": 1002},
        {"tag": "L16_b550_BC3_Frozen",      "L": 16, "bc": 3, "beta": 5.50, "bskin": 6.20, "a": 0.250, "therm": 50, "n_meas": 1000, "gap": 2, "n_or": 3, "cools": (6, 10),  "seed": 1003},
        {"tag": "L16_b550_BC1_OpenCausal",  "L": 16, "bc": 1, "beta": 5.50, "bskin": 6.20, "a": 0.250, "therm": 50, "n_meas": 1000, "gap": 2, "n_or": 3, "cools": (6, 10),  "seed": 1004},
        {"tag": "L20_b550_BC2_5fm_Bulk",    "L": 20, "bc": 2, "beta": 5.50, "bskin": 6.20, "a": 0.250, "therm": 50, "n_meas": 500,  "gap": 2, "n_or": 3, "cools": (6, 10),  "seed": 2001},
        {"tag": "L24_b570_BC3_Continuum",   "L": 24, "bc": 3, "beta": 5.70, "bskin": 6.40, "a": 0.171, "therm": 70, "n_meas": 350,  "gap": 2, "n_or": 3, "cools": (13, 21), "seed": 3001},
        {"tag": "L24_b570_BC2P_Continuum",  "L": 24, "bc": 4, "beta": 5.70, "bskin": 6.40, "a": 0.171, "therm": 70, "n_meas": 350,  "gap": 2, "n_or": 3, "cools": (13, 21), "seed": 3002},
    ]

    # Weighted progress units ~ (L/16)^4 * n_meas
    weights = [((c["L"] / 16.0) ** 4) * (c["therm"] / 2.0 + c["n_meas"]) for c in campaign]
    tot_w = sum(weights)
    done_w = 0.0

    results = {"device": dev.name, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "runs": []}
    if os.path.exists(summary_path):
        try:
            with open(summary_path, "r", encoding="utf-8") as f:
                prev = json.load(f)
            if "runs" in prev:
                results["runs"] = prev["runs"]
        except Exception:
            pass
    done_tags = {r["tag"] for r in results["runs"]}

    t_global = time.time()
    print("=" * 116, flush=True)
    print(f"STARTING GPU 4D SU(3) PRODUCTION CAMPAIGN ON {dev.name} ({len(campaign)} runs, L=16..24, 4.00-5.00 fm)", flush=True)
    print("=" * 116, flush=True)

    for idx_run, cfg in enumerate(campaign):
        tag = cfg["tag"]
        L = cfg["L"]
        w_unit = ((L / 16.0) ** 4)

        if tag in done_tags:
            done_w += weights[idx_run]
            print(f"[{100.0*done_w/tot_w:5.1f}%] SKIP already completed: {tag}", flush=True)
            continue

        ts = time.time()
        lat = GPULatticeSU3(ctx, queue, prg, L=L, bc_mode=cfg["bc"], beta=cfg["beta"],
                            beta_skin=cfg["bskin"], a_fm=cfg["a"], seed=cfg["seed"])

        for _ in range(cfg["therm"]):
            lat.mc_step(n_or=cfg["n_or"])
        queue.finish()
        done_w += w_unit * (cfg["therm"] / 2.0)
        pct = 100.0 * done_w / tot_w
        print(f"[{pct:5.1f}%] {tag:26s} thermalized ({cfg['therm']} HB+{cfg['n_or']}OR on {L}^4={L*cfg['a']:.2f} fm, {time.time()-ts:.1f}s)", flush=True)

        N = cfg["n_meas"]
        cools = cfg["cools"]
        P_mat = np.zeros((N, L), dtype=np.float64)
        q_mats = {nc: np.zeros((N, L), dtype=np.float64) for nc in cools}
        q2_mats = {nc: np.zeros((N, L), dtype=np.float64) for nc in cools}

        step_report = max(25, N // 10)
        for k in range(N):
            for _ in range(cfg["gap"]):
                lat.mc_step(n_or=cfg["n_or"])
            ps, _, qr = lat.measure(n_cool_list=cools)
            P_mat[k] = ps
            for nc in cools:
                q_mats[nc][k], q2_mats[nc][k] = qr[nc]
            done_w += w_unit
            if (k + 1) % step_report == 0 or (k + 1) == N:
                pct = 100.0 * done_w / tot_w
                el = time.time() - t_global
                eta = el * (tot_w - done_w) / max(done_w, 1e-9)
                Q_last = float(np.sum(q_mats[cools[-1]][k]))
                print(f"[{pct:5.1f}%] {tag:26s} meas {k+1:3d}/{N} | Q={Q_last:+6.2f} | elapsed={el/60.0:5.1f}m | ETA={eta/60.0:5.1f}m", flush=True)

        # Save raw slices NPZ checkpoint
        npz_path = os.path.join(out_dir, f"{tag}.npz")
        save_dict = {"P_mat": P_mat}
        for nc in cools:
            save_dict[f"q_c{nc}"] = q_mats[nc]
            save_dict[f"q2_c{nc}"] = q2_mats[nc]
        np.savez_compressed(npz_path, **save_dict)

        run_entry = {"tag": tag, "config": cfg, "elapsed_sec": round(time.time() - ts, 1), "cooling_summaries": {}}
        for nc in cools:
            run_entry["cooling_summaries"][str(nc)] = summarize_profile(
                tag, L, cfg["bc"], cfg["a"], P_mat, q_mats[nc], q2_mats[nc], n_cool=nc
            )
        results["runs"].append(run_entry)
        results["updated_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        with open(summary_path, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)

    print("\n" + "=" * 116, flush=True)
    print("FINAL SUMMARY TABLE (PRIMARY PHYSICAL COOLING RADIUS R_cool ~ 0.43 fm)", flush=True)
    print(f"{'Tag':26s} | {'L^4':>4s} | {'L(fm)':>5s} | {'a(fm)':>5s} | {'N':>4s} | {'xi_skin (fm)':>20s} | {'xi_chi (fm)':>22s} | {'chi^(1/4)':>9s}", flush=True)
    print("-" * 116, flush=True)
    for r in results["runs"]:
        c = r["config"]
        nc_hi = str(c["cools"][-1])
        s = r["cooling_summaries"][nc_hi]
        print(f"{r['tag']:26s} | {c['L']:2d}^4 | {c['L']*c['a']:5.2f} | {c['a']:5.3f} | {c['n_meas']:4d} | "
              f"{s['xi_skin_fm']:+.4f}+/-{s['xi_skin_err_fm']:.4f} ({s['xi_skin_sig']:+5.1f}s) | "
              f"{s['xi_chi_fm']:+.4f}+/-{s['xi_chi_err_fm']:.4f} ({s['xi_chi_sig']:+5.1f}s) | {s['chi_bulk_14_MeV']:6.1f} MeV", flush=True)
    print("=" * 116, flush=True)
    print(f"\n[100.0%] FULL GPU PRODUCTION CAMPAIGN COMPLETE in {(time.time()-t_global)/60.0:.2f} min!", flush=True)
    print(f"Results saved to: {summary_path}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["calibrate", "production"], default="calibrate")
    ap.add_argument("--out-dir", default="gpu_qcd_results")
    args = ap.parse_args()

    ctx, queue, prg, dev = make_gpu_context()
    if args.mode == "calibrate":
        run_calibration(ctx, queue, prg, dev)
    else:
        run_production(ctx, queue, prg, dev, args.out_dir)


if __name__ == "__main__":
    main()
