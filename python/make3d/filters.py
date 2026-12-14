# -*- coding: utf-8 -*-
"""17 通道纹理滤波器组（calculateFilterBanks_old.m 的 1:1 移植）。

Laws 掩模 + Navatia-Babu 方向滤波器，YCbCr 的 Y/Cb/Cr 通道，conv2 'valid'
后按核尺寸对称复制边缘补回原尺寸，最后取绝对值。
"""
import numpy as np

from .utils import rgb2ycbcr, conv2_same_replicate

__all__ = ['filter_banks']


def _kernels():
    MC = 0.2  # MatrixConditioner
    L3 = np.array([[1.0, 2.0, 1.0]]) / 128.0 / MC     # 1x3
    E3 = np.array([[-1.0, 0.0, 1.0]])                 # 1x3
    S3 = np.array([[-1.0, 2.0, -1.0]])                # 1x3

    NB1 = np.tile([[-100.0, -100.0, 0.0, 100.0, 100.0]], (5, 1)) / 2000.0
    NB2 = np.array([
        [-100.0, 32.0, 100.0, 100.0, 100.0],
        [-100.0, -78.0, 92.0, 100.0, 100.0],
        [-100.0, -100.0, 0.0, 100.0, 100.0],
        [-100.0, -100.0, -92.0, 78.0, 100.0],
        [-100.0, -100.0, -100.0, -32.0, 100.0],
    ]) / 2000.0
    NB3 = -NB2.T
    NB4 = -NB1.T
    NB5 = -NB3[::-1, :]
    NB6 = NB5.T
    return L3, E3, S3, NB1, NB2, NB3, NB4, NB5, NB6


def filter_banks(img):
    """img: uint8 HxWx3 → (H, W, 17) float64，绝对值滤波响应。"""
    L3, E3, S3, NB1, NB2, NB3, NB4, NB5, NB6 = _kernels()
    ycbcr = rgb2ycbcr(img)
    Y = ycbcr[..., 0]
    Cb = ycbcr[..., 1]
    Cr = ycbcr[..., 2]

    # (核, 输入通道)：顺序与 calculateFilterBanks_old 一致
    banks = [
        (L3.T @ L3, Y), (L3.T @ E3, Y), (L3.T @ S3, Y),
        (E3.T @ L3, Y), (E3.T @ E3, Y), (E3.T @ S3, Y),
        (S3.T @ L3, Y), (S3.T @ E3, Y), (S3.T @ S3, Y),
        (L3.T @ L3, Cb),
        (L3.T @ L3, Cr),
        (NB1, Y), (NB2, Y), (NB3, Y), (NB4, Y), (NB5, Y), (NB6, Y),
    ]
    H = np.zeros(Y.shape + (17,), dtype=np.float64)
    for m, (kernel, ch) in enumerate(banks):
        H[..., m] = np.abs(conv2_same_replicate(ch, kernel))
    return H
