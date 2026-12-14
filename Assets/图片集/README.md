# 图片集

把要做「多图 3D 重建」的照片放在这里（建议 3 张以上、两两有重叠的同一场景照片），
然后运行：

```bash
cd ../python
python multi3d.py ../Assets/图片集 -o output/多图
```

照片按**文件名排序**成链（`01.jpg`、`02.jpg`、`03.jpg` … 即按拍摄顺序拼接）。
