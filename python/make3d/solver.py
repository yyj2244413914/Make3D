# -*- coding: utf-8 -*-
"""SigmoidLogBarrierSolver.m 的移植。

求解：min ||Aw - b||_1  s.t. Sw + q <= 0
（sigmoid 近似 + log-barrier 内点法，牛顿步 + 回溯线搜索。）
与 MATLAB 原版逐行对应（含 hessphi_t 除以 2*alfa、dw 再除以 2*alfa 等原版怪癖）。
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

__all__ = ['sigmoid_log_barrier_solver']

# 原版常量
EPSILON_GAP = 5e-5
MU_T = 3.0
NUMERICAL_LIMIT_EXP = 3e2
MU_ALPHA2 = 2.0
ALPHA_MAX = 3000.0
ALPHA_MIN = 500.0
MAX_TNT_ITER = 50
EPSILON = 1e-6
ALPHA_LINESEARCH = 0.01
BETA = 0.5
MAX_LS_ITER = 25
MAX_OUTER_ITER = 35           # 安全阀（MATLAB 原版无上限，已统一限 30~35）


def sigmoid_log_barrier_solver(Para, A, b, S, q, verbose=0):
    """→ (w, alfa, status)。Para: dict(ClosestDist, FarestDist, ptry, ptrz,
    Dist_Start)。ptry/ptrz 可为空（用原版默认 2:3:n / 3:3:n）或 bool 向量。
    """
    A = sp.csc_matrix(A, dtype=np.float64)
    S = sp.csc_matrix(S, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64).ravel()
    q = np.asarray(q, dtype=np.float64).ravel()

    m, n = A.shape
    if S.shape[1] != n:
        raise ValueError('size inconsistance')

    t = 500.0
    t0 = 500.0

    # ---- 初始可行点（与 MATLAB 完全一致）----
    ptry = Para.get('ptry')
    ptrz = Para.get('ptrz')
    dist_start = Para.get('Dist_Start')
    if ptry is None or np.asarray(ptry).size == 0:
        ptry = np.arange(2, n + 1, 3) - 1          # 1 基 2:3:n
    else:
        ptry = np.asarray(ptry).ravel().astype(bool)
    if ptrz is None or np.asarray(ptrz).size == 0:
        ptrz = np.arange(3, n + 1, 3) - 1          # 1 基 3:3:n
    else:
        ptrz = np.asarray(ptrz).ravel().astype(bool)
    if dist_start is None:
        dist_start = n / 3 + 1

    w = np.zeros(n)
    w[ptry] = -0.1
    w[ptrz] = 1.0
    ll = S @ w
    factor = np.max(ll[int(dist_start) - 1:])
    factor = 0.9 / factor
    w = w * factor
    q_tilde = q + 1e-15

    alpha_0 = 1.0 / np.max(np.abs(A @ w - b))
    alfa = alpha_0
    alfa_max = alfa

    if np.max(S @ w + q_tilde) >= 0:
        from scipy.optimize import linprog
        l_s = S.shape[0]
        c_lp = np.zeros(n + 1)
        c_lp[-1] = -1.0
        A_ub = sp.hstack([S, np.ones((l_s, 1))]).tocsc()
        bounds = [(-10.0, 10.0)] * n + [(0.0, 1.0)]
        res = linprog(c_lp, A_ub=A_ub, b_ub=-q, bounds=bounds, method='highs')
        if res.success and res.x[-1] > 1e-9:
            w = res.x[:n]
        else:
            raise RuntimeError(
                'INFEASIBLE Start：linprog 无法找到严格可行初值。')
        alpha_0 = 1.0 / max(np.max(np.abs(A @ w - b)), 1e-6)
        alfa = alpha_0
        alfa_max = alfa

    status = -1
    best_w = w.copy()
    outer_iter = 0
    while status != 2 and outer_iter < MAX_OUTER_ITER:
        outer_iter += 1

        # ---- 主循环初始化：当前 w 处的梯度 ----
        with np.errstate(over='ignore', invalid='ignore'):
            logExpTerm = np.clip(alfa * (A @ w - b), -NUMERICAL_LIMIT_EXP, NUMERICAL_LIMIT_EXP)
            expTerm = np.exp(logExpTerm)
            expTerm_Rec = 1.0 / (1.0 + expTerm)
            inequalityTerm = np.minimum(S @ w + q, -1e-15)
            expTermNeg_Rec = 1.0 / (1.0 + np.exp(-logExpTerm))
        g_sigmoid = (expTermNeg_Rec - expTerm_Rec) * t
        gradphi_sigmoid = A.T @ g_sigmoid
        g_t = -1.0 / inequalityTerm
        gradphi_t = S.T @ g_t
        gradphi = gradphi_sigmoid + gradphi_t

        ntiter = 0
        newton_loop = (ntiter <= MAX_TNT_ITER) and np.all(np.isfinite(gradphi))
        while newton_loop:
            ntiter += 1

            inf_pos = logExpTerm >= NUMERICAL_LIMIT_EXP
            inf_neg = logExpTerm <= -NUMERICAL_LIMIT_EXP
            with np.errstate(over='ignore', invalid='ignore'):
                h_sigmoid = t * expTerm * (expTerm_Rec ** 2)
            h_sigmoid[inf_pos | inf_neg] = 0.0

            hessphi_sigmoid = (sp.diags(h_sigmoid) @ A).T @ A
            h_t = g_t ** 2
            hessphi_t = (sp.diags(h_t) @ S).T @ S / (2.0 * alfa)
            hessphi = (hessphi_sigmoid + hessphi_t).tocsc()

            dw = -spsolve(hessphi, gradphi)
            reg_scale = 1e-8
            while (not np.all(np.isfinite(dw)) or -(gradphi @ dw) < 0) and reg_scale <= 1e2:
                dw = -spsolve(hessphi + reg_scale * sp.eye(n, format='csc'), gradphi)
                reg_scale *= 100.0
            if not np.all(np.isfinite(dw)):
                break
            dw = dw / (2.0 * alfa)

            lambdasqr = float(-(gradphi @ dw))
            if not np.isfinite(lambdasqr) or lambdasqr <= 0:
                break

            # ---- 回溯线搜索 ----
            s = 1.0
            while np.any(S @ (w + s * dw) + q_tilde >= 0) and s > 1e-12:
                s = BETA * s
            if s <= 1e-12:
                break
            normg = np.linalg.norm(gradphi)
            lsiter = 0
            back_loop = True
            new_w = w
            while back_loop:
                lsiter += 1
                new_w = w + s * dw
                inequalityTerm = S @ new_w + q
                if not np.all(np.isfinite(inequalityTerm)) or np.any(inequalityTerm >= 0):
                    s = BETA * s
                    back_loop = (lsiter <= MAX_LS_ITER) and (s > 1e-12)
                    continue
                with np.errstate(over='ignore', invalid='ignore'):
                    logExpTerm = np.clip(alfa * (A @ new_w - b), -NUMERICAL_LIMIT_EXP, NUMERICAL_LIMIT_EXP)
                    expTerm = np.exp(logExpTerm)
                    expTerm_Rec = 1.0 / (1.0 + expTerm)
                    expTermNeg_Rec = 1.0 / (1.0 + np.exp(-logExpTerm))
                g_sigmoid = (expTermNeg_Rec - expTerm_Rec) * t
                gradphi_sigmoid = A.T @ g_sigmoid
                g_t = -1.0 / inequalityTerm
                gradphi_t = S.T @ g_t
                gradphi = gradphi_sigmoid + gradphi_t
                if not np.all(np.isfinite(gradphi)):
                    s = BETA * s
                    back_loop = (lsiter <= MAX_LS_ITER) and (s > 1e-12)
                    continue
                back_loop = ((lsiter <= MAX_LS_ITER)
                             and (np.linalg.norm(gradphi)
                                  > (1.0 - ALPHA_LINESEARCH * s) * normg))
                s = BETA * s

            if lambdasqr / 2 <= EPSILON:
                status = 1
            if np.all(np.isfinite(new_w)) and np.all(S @ new_w + q_tilde < 0):
                w = new_w
                best_w = w.copy()
            else:
                break
            newton_loop = ((ntiter <= MAX_TNT_ITER)
                           and (lambdasqr / 2 > EPSILON)
                           and (lsiter < MAX_LS_ITER))

        gap = m / t
        if alfa > ALPHA_MIN and gap < EPSILON_GAP and status >= 1:
            status = 2
        t = MU_T * t
        alfa = min(alfa * MU_ALPHA2, ALPHA_MAX)
        alfa_max = min(alfa_max * MU_ALPHA2, ALPHA_MAX)

    return best_w, alfa, max(status, 1)
