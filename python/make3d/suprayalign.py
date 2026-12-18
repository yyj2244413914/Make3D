# -*- coding: utf-8 -*-
"""SupRayAlign.cpp 的移植：把规则采样网格「缝合」到直线段与超像素边界上。

输入（与 mex 完全一致）：
  Sup        55x305 超像素标签（0=天空）
  VBoundary  900x305（MedSup 列采样）
  HBoundary  55x1200（MedSup 行采样）
  StraightLine Nx4 [X1 Y1 X2 Y2]（55x305 像素坐标，1 基）
  TexCoorXOri / TexCoorYOri  55x305 原始采样坐标
  SupCountIn 55x305（FeatureSup 线性索引值，用于边界归属仲裁）

输出：TexCoorOut (55,305,2)。
"""
import numpy as np

__all__ = ['sup_ray_align']


def sup_ray_align(Sup, VBoundary, HBoundary, SupCountIn, StraightLine,
                  TexCoorXOri, TexCoorYOri):
    Sup = np.asarray(Sup)
    VSup, HSup = Sup.shape
    VB = VBoundary.shape[0]
    HB = HBoundary.shape[1]
    NuStr = 0 if StraightLine is None else StraightLine.shape[0]
    MaxSup = VSup * HSup

    moved = np.zeros(MaxSup, dtype=bool)
    Xout = TexCoorXOri.ravel(order='F').astype(np.float64).copy()
    Yout = TexCoorYOri.ravel(order='F').astype(np.float64).copy()
    sup_flat = Sup.ravel(order='F')
    vb = np.asarray(VBoundary).ravel(order='F')
    hb = np.asarray(HBoundary).ravel(order='F')
    supc = SupCountIn.ravel(order='F')

    # ---- 每条直线段：垂直 + 水平缝合 ----
    for i in range(NuStr):
        X1 = StraightLine[i, 0]
        Y1 = StraightLine[i, 1]
        X2 = StraightLine[i, 2]
        Y2 = StraightLine[i, 3]
        with np.errstate(divide='ignore', invalid='ignore'):
            Slope = (Y1 - Y2) / (X1 - X2)      # X1==X2 时 Slope=inf（与 C++ 一致）
        if X1 > X2:
            HStart, HEnd = int(np.ceil(X2)), int(np.floor(X1))
        else:
            HEnd, HStart = int(np.floor(X2)), int(np.ceil(X1))
        if HStart < 1:
            HStart = 1
        if HEnd > HSup:
            HEnd = HSup
        if HStart > HEnd:
            continue                      # C++ 的 continue 跳过整条线
        # 垂直缝合（沿列 k 放 Y）
        for k in range(HStart, HEnd + 1):
            if HStart == HEnd:
                break
            TarStitch = Slope * (k - X1) + Y1
            DownStitch = min(int(np.ceil(TarStitch)), VSup) - 1
            if DownStitch < 0:
                DownStitch = 0
            UpStitch = max(DownStitch - 1, 1) - 1
            p0 = DownStitch + VSup * (k - 1)
            p1 = UpStitch + VSup * (k - 1)
            if not moved[p0]:
                Yout[p0] = TarStitch
                moved[p0] = True
            if not moved[p1]:
                Yout[p1] = TarStitch
                moved[p1] = True
        # 水平缝合（沿行 k 放 X）
        if Y1 > Y2:
            VStart, VEnd = int(np.ceil(Y2)), int(np.floor(Y1))
        else:
            VEnd, VStart = int(np.floor(Y2)), int(np.ceil(Y1))
        if VStart < 1:
            VStart = 1
        if VEnd > VSup:
            VEnd = VSup
        if VStart > VEnd:
            continue
        for k in range(VStart, VEnd + 1):
            if VStart == VEnd:
                break
            TarStitch = (k - Y1) / Slope + X1
            LeftStitch = max(int(np.floor(TarStitch)), 1) - 1
            if LeftStitch < 0:
                LeftStitch = 0
            if LeftStitch >= HSup:
                LeftStitch = HSup - 1
            RightStitch = min(LeftStitch + 1, HSup) - 1
            p0 = LeftStitch * VSup + k - 1
            p1 = RightStitch * VSup + k - 1
            if not moved[p0]:
                Xout[p0] = TarStitch
                moved[p0] = True
            if not moved[p1]:
                Xout[p1] = TarStitch
                moved[p1] = True

    # ---- 超像素垂直边界缝合 ----
    for k in range(HSup):
        Shift = VSup * k
        ShiftVB = VB * k
        for i in range(VSup - 1):
            if (sup_flat[i + Shift] != sup_flat[i + 1 + Shift]
                    and (not moved[i + Shift] or not moved[i + Shift + 1])):
                UpVB = int(np.ceil((i + 0.5) * (VB / VSup) - 0.5))
                DownVB = int(np.floor((i + 1.5) * (VB / VSup) - 0.5))
                for j in range(UpVB, DownVB + 1):
                    if vb[j + ShiftVB] != vb[j + ShiftVB + 1]:
                        TarStitch = (j + 0.5) * (VSup / VB) - 0.5 + 1
                        if not moved[i + Shift]:
                            Yout[i + Shift] = TarStitch
                            moved[i + Shift] = True
                if supc[i + Shift] > supc[min(i + Shift + 2, MaxSup - 1)]:
                    for j in range(DownVB, UpVB - 1, -1):
                        if vb[j + ShiftVB] != vb[j + ShiftVB + 1]:
                            TarStitch = (j + 0.5) * (VSup / VB) - 0.5 + 1
                            if not moved[i + Shift + 1]:
                                Yout[i + Shift + 1] = TarStitch
                                moved[i + Shift + 1] = True

    # ---- 超像素水平边界缝合（原版循环边界逐字复刻：k<HSup-2, i<VSup-1）----
    for k in range(HSup - 2):
        Shift = VSup * k
        for i in range(VSup - 1):
            if (sup_flat[i + Shift] != sup_flat[i + VSup + Shift]
                    and (not moved[i + Shift] or not moved[i + VSup + Shift])):
                LeftVB = int(np.ceil((k + 0.5) * (HB / HSup) - 0.5))
                RightVB = int(np.floor((k + 1.5) * (HB / HSup) - 0.5))
                for j in range(LeftVB, RightVB + 1):
                    if hb[i + j * VSup] != hb[i + VSup + j * VSup]:
                        TarStitch = (j + 0.5) * (HSup / HB) - 0.5 + 1
                        if not moved[i + Shift]:
                            Xout[i + Shift] = TarStitch + 1
                            moved[i + Shift] = True
                if supc[i + Shift] > supc[i + Shift + VSup * 2]:
                    for j in range(RightVB, LeftVB - 1, -1):
                        if hb[i + j * VSup] != hb[i + VSup + j * VSup]:
                            TarStitch = (j + 0.5) * (HSup / HB) - 0.5 + 1
                            if not moved[i + VSup + Shift]:
                                Xout[i + VSup + Shift] = TarStitch + 1
                                moved[i + VSup + Shift] = True

    return (Xout.reshape(VSup, HSup, order='F'),
            Yout.reshape(VSup, HSup, order='F'))
